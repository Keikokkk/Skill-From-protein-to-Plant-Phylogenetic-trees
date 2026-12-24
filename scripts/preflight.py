#!/usr/bin/env python3
"""Stage 0: Environment preflight verification and reference cache initialization."""

from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import shutil
import sys
import urllib.request
from pathlib import Path
from typing import Any, Dict, List, Tuple

from Bio import SeqIO

from common import (
    clean_protein_seq,
    expand_path,
    load_config,
    log_info,
    make_seq_record,
    run_cmd,
    which_any,
    write_fasta,
)

REQUIRED_CLI_GROUPS = {
    "blastp": ["blastp"],
    "makeblastdb": ["makeblastdb"],
    "tblastn": ["tblastn"],
    "hmmsearch": ["hmmsearch"],
    "hmmscan": ["hmmscan"],
    "hmmbuild": ["hmmbuild"],
    "hmmpress": ["hmmpress"],
    "mafft": ["mafft"],
    "trimal": ["trimal"],
    "iqtree": ["iqtree3", "iqtree2", "iqtree"],
    "fasttree": ["FastTree", "fasttree"],
    "fastme": ["fastme"],
    "gotree": ["gotree"],
    "gffread": ["gffread"],
    "miniprot": ["miniprot"],
    "cd-hit": ["cd-hit"],
    "seqkit": ["seqkit"],
    "Rscript": ["Rscript"],
}

REQUIRED_PY_PACKAGES = [
    "Bio",
    "pandas",
    "numpy",
    "requests",
    "openpyxl",
    "yaml",
    "jinja2",
    "PIL",
]

REQUIRED_R_PACKAGES = [
    "ggtree",
    "ggtreeExtra",
    "treeio",
    "ape",
    "phangorn",
    "tidytree",
    "ggplot2",
    "ggnewscale",
    "ggrepel",
    "aplot",
    "gggenes",
    "svglite",
    "ragg",
    "RColorBrewer",
    "optparse",
    "dplyr",
    "tidyr",
    "readr",
    "scales",
    "jsonlite",
]

# Reliable official download mirrors for Arabidopsis thaliana representative proteome & symbols
ARABIDOPSIS_PROTEOME_URLS = [
    # Ensembl Plants TAIR10 official peptide FASTA (all transcripts, we collapse cleanly to 1 longest per ATxG locus)
    "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-60/fasta/arabidopsis_thaliana/pep/Arabidopsis_thaliana.TAIR10.pep.all.fa.gz",
    "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/fasta/arabidopsis_thaliana/pep/Arabidopsis_thaliana.TAIR10.pep.all.fa.gz",
    # EBI UniProt Arabidopsis reference proteome fallback
    "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000006548/UP000006548_3702.fasta.gz",
]

PFAM_URLS = [
    "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz",
    "http://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz",
]


def check_cli_tools() -> Dict[str, Any]:
    results = {}
    for label, candidates in REQUIRED_CLI_GROUPS.items():
        path = which_any(candidates)
        results[label] = {"ok": bool(path), "path": path}
    return results


def check_python_packages() -> Dict[str, bool]:
    results = {}
    for pkg in REQUIRED_PY_PACKAGES:
        try:
            __import__(pkg)
            results[pkg] = True
        except Exception:
            results[pkg] = False
    return results


def check_r_packages() -> Dict[str, bool]:
    if not which_any(["Rscript"]):
        return {pkg: False for pkg in REQUIRED_R_PACKAGES}
    pkg_vec = ", ".join(f'"{p}"' for p in REQUIRED_R_PACKAGES)
    r_code = (
        f"pkgs <- c({pkg_vec}); "
        f"ok <- sapply(pkgs, function(p) requireNamespace(p, quietly=TRUE)); "
        f"cat(jsonlite::toJSON(as.list(ok), auto_unbox=TRUE))"
    )
    proc = run_cmd(["Rscript", "-e", r_code], check=False)
    if proc.returncode != 0:
        # Fallback without jsonlite
        r_code2 = (
            f"pkgs <- c({pkg_vec}); "
            f"for (p in pkgs) cat(p, ':', requireNamespace(p, quietly=TRUE), '\\n', sep='')"
        )
        proc2 = run_cmd(["Rscript", "-e", r_code2], check=False)
        res = {p: False for p in REQUIRED_R_PACKAGES}
        if proc2.returncode == 0:
            for line in proc2.stdout.splitlines():
                if ":" in line:
                    k, v = line.split(":", 1)
                    res[k.strip()] = v.strip().upper() == "TRUE"
        return res
    try:
        return json.loads(proc.stdout.strip())
    except Exception:
        return {pkg: False for pkg in REQUIRED_R_PACKAGES}


def check_caches(cfg: Dict[str, Any]) -> Dict[str, Any]:
    at_dir = expand_path(cfg["caches"]["arabidopsis"]["dir"])
    at_fa = at_dir / cfg["caches"]["arabidopsis"]["proteome_fasta"]
    at_sym = at_dir / cfg["caches"]["arabidopsis"]["symbol_table"]
    at_db = at_dir / cfg["caches"]["arabidopsis"]["blast_db"]
    at_db_ok = any(at_dir.glob(f"{at_db.name}.p*"))

    pfam_dir = expand_path(cfg["caches"]["pfam"]["dir"])
    pfam_hmm = pfam_dir / cfg["caches"]["pfam"]["hmm_file"]
    pfam_pressed = all(
        (pfam_dir / f"{pfam_hmm.name}.{ext}").exists()
        for ext in ("h3f", "h3i", "h3m", "h3p")
    )
    return {
        "arabidopsis": {
            "dir": str(at_dir),
            "proteome_ok": at_fa.exists() and at_fa.stat().st_size > 1_000_000,
            "symbol_table_ok": at_sym.exists() and at_sym.stat().st_size > 10_000,
            "blast_db_ok": at_db_ok,
            "ready": (
                at_fa.exists()
                and at_fa.stat().st_size > 1_000_000
                and at_sym.exists()
                and at_db_ok
            ),
        },
        "pfam": {
            "dir": str(pfam_dir),
            "hmm_ok": pfam_hmm.exists() and pfam_hmm.stat().st_size > 100_000_000,
            "pressed_ok": pfam_pressed,
            "ready": (
                pfam_hmm.exists()
                and pfam_hmm.stat().st_size > 100_000_000
                and pfam_pressed
            ),
        },
    }


def _download_parallel_ranges(url: str, dest: Path, total_size: int, workers: int = 8, chunk_mb: int = 16) -> None:
    """Resumable multi-connection HTTP Range downloader for large reference files."""
    import concurrent.futures
    import requests

    chunks_dir = dest.parent / f".{dest.name}.chunks"
    chunks_dir.mkdir(parents=True, exist_ok=True)
    chunk_size = chunk_mb * 1024 * 1024
    ranges = []
    start = 0
    idx = 0
    while start < total_size:
        end = min(total_size - 1, start + chunk_size - 1)
        ranges.append((idx, start, end))
        start = end + 1
        idx += 1

    def fetch_chunk(item: Tuple[int, int, int]) -> int:
        cidx, cstart, cend = item
        expected = cend - cstart + 1
        cpath = chunks_dir / f"chunk_{cidx:04d}.bin"
        if cpath.exists() and cpath.stat().st_size == expected:
            return expected
        for attempt in range(1, 7):
            existing = cpath.stat().st_size if cpath.exists() else 0
            if existing > expected:
                cpath.unlink(missing_ok=True)
                existing = 0
            if existing == expected:
                return expected
            req_start = cstart + existing
            try:
                headers = {"Range": f"bytes={req_start}-{cend}"}
                with requests.get(url, headers=headers, stream=True, timeout=(20, 60)) as resp:
                    if resp.status_code not in (200, 206):
                        raise RuntimeError(f"HTTP {resp.status_code}")
                    mode = "ab" if (resp.status_code == 206 and existing > 0) else "wb"
                    with open(cpath, mode) as out_f:
                        for blk in resp.iter_content(chunk_size=262144):
                            if blk:
                                out_f.write(blk)
                if cpath.stat().st_size == expected:
                    return expected
            except Exception as exc:
                if attempt == 6:
                    raise RuntimeError(f"Chunk {cidx} failed after 6 attempts: {exc}")
        raise RuntimeError(f"Chunk {cidx} incomplete.")

    log_info(
        f"Parallel resumable download: {total_size / (1024*1024):.1f} MB in {len(ranges)} chunks ({workers} workers) ..."
    )
    done_bytes = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(fetch_chunk, r) for r in ranges]
        for fut in concurrent.futures.as_completed(futs):
            done_bytes += fut.result()
            log_info(f"Download progress: {done_bytes / (1024*1024):.1f} / {total_size / (1024*1024):.1f} MB ({done_bytes*100.0/total_size:.1f}%)")

    # Assemble all chunks atomically
    tmp_path = dest.with_suffix(dest.suffix + ".part")
    with open(tmp_path, "wb") as out_f:
        for cidx, _, _ in ranges:
            cpath = chunks_dir / f"chunk_{cidx:04d}.bin"
            with open(cpath, "rb") as in_f:
                shutil.copyfileobj(in_f, out_f, length=1024 * 1024)
    if tmp_path.stat().st_size != total_size:
        raise RuntimeError(f"Assembled file size mismatch: {tmp_path.stat().st_size} != {total_size}")
    tmp_path.replace(dest)
    shutil.rmtree(chunks_dir, ignore_errors=True)


def download_file_with_mirrors(urls: List[str], dest: Path, label: str) -> str:
    import requests

    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dest.with_suffix(dest.suffix + ".part")
    last_err = None
    for url in urls:
        log_info(f"Downloading {label} from {url} ...")
        try:
            # Check if server supports HTTP Range requests for large files (> 30 MB)
            head = requests.head(url, allow_redirects=True, timeout=20)
            clen = int(head.headers.get("Content-Length", "0") or "0")
            accept_ranges = head.headers.get("Accept-Ranges", "").lower() == "bytes"
            if head.ok and accept_ranges and clen > 30 * 1024 * 1024:
                _download_parallel_ranges(url, dest, clen, workers=8, chunk_mb=16)
                return url

            # Fallback: resumable curl (-C -)
            if shutil.which("curl"):
                proc = run_cmd(
                    [
                        "curl",
                        "-fL",
                        "-C",
                        "-",
                        "--retry",
                        "8",
                        "--retry-delay",
                        "5",
                        "--connect-timeout",
                        "20",
                        "-o",
                        str(tmp_path),
                        url,
                    ],
                    check=False,
                )
                if proc.returncode == 0 and tmp_path.exists() and tmp_path.stat().st_size > 10000:
                    tmp_path.replace(dest)
                    return url
                last_err = proc.stderr
            else:
                urllib.request.urlretrieve(url, str(tmp_path))
                if tmp_path.exists() and tmp_path.stat().st_size > 10000:
                    tmp_path.replace(dest)
                    return url
        except Exception as exc:
            last_err = str(exc)
    raise RuntimeError(f"Failed to download {label} from all mirrors. Last error: {last_err}")


def init_arabidopsis_cache(cfg: Dict[str, Any], force: bool = False) -> None:
    at_dir = expand_path(cfg["caches"]["arabidopsis"]["dir"])
    at_dir.mkdir(parents=True, exist_ok=True)
    at_fa = at_dir / cfg["caches"]["arabidopsis"]["proteome_fasta"]
    at_sym = at_dir / cfg["caches"]["arabidopsis"]["symbol_table"]
    at_db = at_dir / cfg["caches"]["arabidopsis"]["blast_db"]

    if not force and at_fa.exists() and at_sym.exists() and any(at_dir.glob(f"{at_db.name}.p*")):
        log_info("Arabidopsis cache already ready; skipping.")
        return

    raw_gz = at_dir / "raw_arabidopsis_pep.fa.gz"
    src_url = download_file_with_mirrors(ARABIDOPSIS_PROTEOME_URLS, raw_gz, "Arabidopsis TAIR10/Araport11 proteome")
    log_info(f"Processing Arabidopsis proteome downloaded from {src_url} ...")

    # Collapse to 1 longest representative protein per AGI gene locus (AT[1-5CM]G\d{5})
    best_by_locus: Dict[str, Tuple[int, str, str, str, str]] = {}
    # locus -> (length, transcript_id, symbol, description, cleaned_seq)
    agi_pat = re.compile(r"\b(AT[1-5CM]G\d{5})\b", re.IGNORECASE)
    sym_pat = re.compile(r"gene_symbol:(\S+)")
    desc_pat = re.compile(r"description:(.+?)(?:\s+\[Source:|$)")
    gn_pat = re.compile(r"\bGN=(\S+)")

    with gzip.open(raw_gz, "rt", encoding="utf-8", errors="ignore") as fh:
        for rec in SeqIO.parse(fh, "fasta"):
            header = rec.description
            seq_str, _, _ = clean_protein_seq(str(rec.seq))
            if len(seq_str) < 20:
                continue
            m_agi = agi_pat.search(header)
            if m_agi:
                locus = m_agi.group(1).upper()
            else:
                locus = rec.id.split(".")[0].upper()

            symbol = ""
            m_sym = sym_pat.search(header)
            if m_sym:
                symbol = m_sym.group(1).strip()
            else:
                m_gn = gn_pat.search(header)
                if m_gn:
                    symbol = m_gn.group(1).strip()

            desc = ""
            m_desc = desc_pat.search(header)
            if m_desc:
                desc = m_desc.group(1).strip()
            else:
                desc = header.replace(rec.id, "", 1).strip()

            prev = best_by_locus.get(locus)
            if prev is None or len(seq_str) > prev[0]:
                best_by_locus[locus] = (len(seq_str), rec.id, symbol, desc, seq_str)

    if len(best_by_locus) < 20000:
        raise RuntimeError(
            f"Arabidopsis representative locus count unexpectedly low ({len(best_by_locus)}). Check source file."
        )

    out_records = []
    sym_rows = ["agi_id\ttranscript_id\tsymbol\tdisplay_name\tdescription\tlength_aa"]
    for locus in sorted(best_by_locus.keys()):
        length, tid, sym, desc, seq_str = best_by_locus[locus]
        # Clean symbol if it's just the locus ID again
        clean_sym = sym if (sym and sym.upper() != locus and not agi_pat.fullmatch(sym)) else ""
        # Prefix At if symbol doesn't already start with At/AT and is short gene symbol
        if clean_sym:
            if not re.match(r"^At[A-Z]", clean_sym):
                display_name = f"At{clean_sym}" if not clean_sym.upper().startswith("AT") else clean_sym
            else:
                display_name = clean_sym
        else:
            display_name = locus
        rec_desc = f"transcript={tid} symbol={clean_sym or locus} {desc}".strip()
        out_records.append(make_seq_record(locus, seq_str, rec_desc))
        safe_desc = desc.replace("\t", " ").replace("\n", " ")
        sym_rows.append(f"{locus}\t{tid}\t{clean_sym}\t{display_name}\t{safe_desc}\t{length}")

    write_fasta(out_records, at_fa)
    at_sym.write_text("\n".join(sym_rows) + "\n", encoding="utf-8")
    raw_gz.unlink(missing_ok=True)

    log_info(f"Building Arabidopsis BLASTP database ({len(out_records)} representative proteins) ...")
    run_cmd(
        [
            "makeblastdb",
            "-in",
            str(at_fa),
            "-dbtype",
            "prot",
            "-out",
            str(at_db),
            "-title",
            "Arabidopsis_thaliana_representative",
        ]
    )
    log_info("Arabidopsis reference cache ready.")


def init_pfam_cache(cfg: Dict[str, Any], force: bool = False) -> None:
    pfam_dir = expand_path(cfg["caches"]["pfam"]["dir"])
    pfam_dir.mkdir(parents=True, exist_ok=True)
    pfam_hmm = pfam_dir / cfg["caches"]["pfam"]["hmm_file"]
    pressed = all((pfam_dir / f"{pfam_hmm.name}.{ext}").exists() for ext in ("h3f", "h3i", "h3m", "h3p"))

    if not force and pfam_hmm.exists() and pfam_hmm.stat().st_size > 100_000_000 and pressed:
        log_info("Pfam-A cache already ready; skipping.")
        return

    if force or not (pfam_hmm.exists() and pfam_hmm.stat().st_size > 100_000_000):
        gz_path = pfam_dir / "Pfam-A.hmm.gz"
        download_file_with_mirrors(PFAM_URLS, gz_path, "Pfam-A.hmm.gz")
        log_info("Decompressing Pfam-A.hmm.gz ...")
        with gzip.open(gz_path, "rb") as f_in, open(pfam_hmm, "wb") as f_out:
            shutil.copyfileobj(f_in, f_out, length=1024 * 1024)
        gz_path.unlink(missing_ok=True)

    log_info("Indexing Pfam-A.hmm with hmmpress ...")
    run_cmd(["hmmpress", "-f", str(pfam_hmm)])
    log_info("Pfam-A cache ready.")


def main() -> int:
    parser = argparse.ArgumentParser(description="Preflight check & cache init for plant phylogenetic trees")
    parser.add_argument("--config", default=None, help="Path to config.yaml")
    parser.add_argument("--init-cache", action="store_true", help="Download and index missing Arabidopsis & Pfam caches")
    parser.add_argument("--force-cache", action="store_true", help="Force re-download and re-index of caches")
    parser.add_argument("--json", action="store_true", help="Output structured JSON")
    args = parser.parse_args()

    cfg = load_config(args.config)
    cli = check_cli_tools()
    py_pkgs = check_python_packages()
    r_pkgs = check_r_packages()

    if args.init_cache or args.force_cache:
        if not cli["makeblastdb"]["ok"] or not cli["hmmpress"]["ok"]:
            raise RuntimeError("makeblastdb and hmmpress must be installed before initializing caches.")
        init_arabidopsis_cache(cfg, force=args.force_cache)
        init_pfam_cache(cfg, force=args.force_cache)

    caches = check_caches(cfg)

    all_cli_ok = all(v["ok"] for v in cli.values())
    all_py_ok = all(py_pkgs.values())
    all_r_ok = all(r_pkgs.values())
    all_cache_ok = caches["arabidopsis"]["ready"] and caches["pfam"]["ready"]
    overall_ok = all_cli_ok and all_py_ok and all_r_ok and all_cache_ok

    report = {
        "overall_ok": overall_ok,
        "all_cli_ok": all_cli_ok,
        "all_py_ok": all_py_ok,
        "all_r_ok": all_r_ok,
        "all_cache_ok": all_cache_ok,
        "cli": cli,
        "python_packages": py_pkgs,
        "r_packages": r_pkgs,
        "caches": caches,
    }

    if args.json:
        print(json.dumps(report, ensure_ascii=False, indent=2))
    else:
        print("=== plant phylogenetic trees (plant_phylo) Preflight ===")
        print(f"CLI tools    : {'OK' if all_cli_ok else 'MISSING'}")
        for k, v in cli.items():
            if not v["ok"]:
                print(f"  [MISSING] CLI: {k}")
        print(f"Python pkgs  : {'OK' if all_py_ok else 'MISSING'}")
        for k, v in py_pkgs.items():
            if not v:
                print(f"  [MISSING] Python: {k}")
        print(f"R packages   : {'OK' if all_r_ok else 'MISSING'}")
        for k, v in r_pkgs.items():
            if not v:
                print(f"  [MISSING] R: {k}")
        print(f"Arabidopsis  : {'READY' if caches['arabidopsis']['ready'] else 'NOT READY'} ({caches['arabidopsis']['dir']})")
        print(f"Pfam-A cache : {'READY' if caches['pfam']['ready'] else 'NOT READY'} ({caches['pfam']['dir']})")
        print(f"OVERALL      : {'PASS' if overall_ok else 'INCOMPLETE'}")

    return 0 if overall_ok else 1


if __name__ == "__main__":
    sys.exit(main())
