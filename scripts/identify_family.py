#!/usr/bin/env python3
"""Stage 2: Dual-evidence plant gene family identification (Arabidopsis + Target species)."""

from __future__ import annotations

import argparse
import hashlib
import re
import shutil
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import pandas as pd
from Bio import SeqIO

from common import (
    clean_protein_seq,
    compute_protparam,
    expand_path,
    load_config,
    log_info,
    make_seq_record,
    parse_hmmer_domtblout,
    pfam_base_acc,
    read_fasta_dict,
    read_json,
    run_cmd,
    sanitize_newick_id,
    write_fasta,
    write_json,
)
from prepare_inputs import resolve_non_overlapping_domains


def extract_pfam_sublibrary(pfam_hmm: Path, target_pfam_ids: List[str], out_hmm: Path) -> int:
    """Extract specific Pfam HMM profiles from Pfam-A.hmm into a fast sub-library."""
    want = {pfam_base_acc(x) for x in target_pfam_ids if x}
    if not want:
        return 0
    out_hmm.parent.mkdir(parents=True, exist_ok=True)
    # Fast streaming scan of Pfam-A.hmm (handles versioned ACC lines like PF03106.18)
    count = 0
    found: Set[str] = set()
    buf: List[str] = []
    cur_acc: Optional[str] = None
    with open(pfam_hmm, "r", encoding="utf-8", errors="ignore") as fin, open(
        out_hmm, "w", encoding="utf-8"
    ) as fout:
        for line in fin:
            buf.append(line)
            if line.startswith("ACC "):
                acc_tok = line.split()[1].strip()
                cur_acc = pfam_base_acc(acc_tok)
            elif line.startswith("//"):
                if cur_acc in want:
                    fout.writelines(buf)
                    count += 1
                    found.add(cur_acc)
                    if len(found) == len(want):
                        break
                buf = []
                cur_acc = None
    return count


def run_blastp(
    query_faa: Path,
    db_prefix: Path,
    out_tsv: Path,
    evalue: float,
    threads: int,
    max_target_seqs: int = 2000,
) -> List[Dict[str, Any]]:
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    fmt = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"
    # NCBI BLAST+ treats spaces inside -db as multiple DB names; run inside db_prefix.parent with bare DB name
    run_cmd(
        [
            "blastp",
            "-query",
            str(query_faa),
            "-db",
            db_prefix.name,
            "-evalue",
            str(evalue),
            "-max_target_seqs",
            str(max_target_seqs),
            "-num_threads",
            str(threads),
            "-outfmt",
            fmt,
            "-out",
            str(out_tsv),
        ],
        cwd=db_prefix.parent,
    )
    hits: List[Dict[str, Any]] = []
    if not out_tsv.exists():
        return hits
    with open(out_tsv, "r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 14:
                continue
            qstart, qend, sstart, send = int(parts[6]), int(parts[7]), int(parts[8]), int(parts[9])
            qlen, slen = int(parts[12]), int(parts[13])
            qcov = round(abs(qend - qstart + 1) / max(1, qlen) * 100.0, 1)
            scov = round(abs(send - sstart + 1) / max(1, slen) * 100.0, 1)
            hits.append(
                {
                    "qseqid": parts[0],
                    "sseqid": parts[1],
                    "pident": float(parts[2]),
                    "length": int(parts[3]),
                    "evalue": float(parts[10]),
                    "bitscore": float(parts[11]),
                    "qlen": qlen,
                    "slen": slen,
                    "qcov": qcov,
                    "scov": scov,
                }
            )
    return hits


def best_hit_per_subject(hits: List[Dict[str, Any]]) -> Dict[str, Dict[str, Any]]:
    best: Dict[str, Dict[str, Any]] = {}
    for h in hits:
        sid = h["sseqid"]
        prev = best.get(sid)
        if prev is None or (h["evalue"], -h["bitscore"]) < (prev["evalue"], -prev["bitscore"]):
            best[sid] = h
    return best


def run_hmmsearch_candidates(
    sub_hmm: Path,
    proteome_faa: Path,
    domtbl_out: Path,
    evalue: float,
    use_cut_ga: bool,
    threads: int,
) -> Set[str]:
    domtbl_out.parent.mkdir(parents=True, exist_ok=True)
    cmd = ["hmmsearch", "--cpu", str(threads), "--domtblout", str(domtbl_out)]
    if use_cut_ga:
        cmd.append("--cut_ga")
    else:
        cmd.extend(["-E", str(evalue), "--domE", str(evalue)])
    cmd.extend([str(sub_hmm), str(proteome_faa)])
    proc = run_cmd(cmd, check=False)
    if proc.returncode != 0 and use_cut_ga:
        # Some Pfam models lack GA cutoffs; gracefully fall back to E-value
        log_info("hmmsearch --cut_ga failed (missing GA cutoff); retrying with E-value threshold ...")
        cmd_fb = [
            "hmmsearch",
            "--cpu",
            str(threads),
            "-E",
            str(evalue),
            "--domE",
            str(evalue),
            "--domtblout",
            str(domtbl_out),
            str(sub_hmm),
            str(proteome_faa),
        ]
        run_cmd(cmd_fb)
    hits = parse_hmmer_domtblout(domtbl_out, evalue_cutoff=1.0 if use_cut_ga else evalue)
    return {h["target_name"] for h in hits}


def scan_candidates_pfam(
    cand_faa: Path,
    pfam_hmm: Path,
    domtbl_out: Path,
    evalue: float,
    threads: int,
) -> Dict[str, List[Dict[str, Any]]]:
    """Run full Pfam-A hmmscan on candidate sequences to verify domains and collect all domains for plotting."""
    if not cand_faa.exists() or cand_faa.stat().st_size == 0:
        return {}
    domtbl_out.parent.mkdir(parents=True, exist_ok=True)
    run_cmd(
        [
            "hmmscan",
            "--cpu",
            str(threads),
            "-E",
            str(evalue),
            "--domE",
            str(evalue),
            "--domtblout",
            str(domtbl_out),
            str(pfam_hmm),
            str(cand_faa),
        ]
    )
    raw_hits = parse_hmmer_domtblout(domtbl_out, evalue_cutoff=evalue)
    resolved = resolve_non_overlapping_domains(raw_hits)
    by_seq: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for d in resolved:
        d["pfam_id"] = pfam_base_acc(d["target_acc"])
        d["pfam_name"] = d["target_name"]
        d["model_coverage"] = round((d["hmm_to"] - d["hmm_from"] + 1) / max(1, d["tlen"]), 3)
        by_seq[d["query_name"]].append(d)
    return by_seq


def parse_required_domain_groups(raw_tokens: List[str]) -> List[List[str]]:
    """Parse required Pfam specs supporting ',' (AND) and '/' or '|' (OR clan alternatives)."""
    groups: List[List[str]] = []
    for tok in raw_tokens:
        alts = [pfam_base_acc(x.strip()) for x in re.split(r"[|/]", tok) if x.strip()]
        if alts:
            groups.append(alts)
    return groups


def evaluate_domain_membership(
    seq_len: int,
    domains: List[Dict[str, Any]],
    required_pfams: List[str],
    min_counts: Dict[str, int],
    min_domain_cov: float,
    min_protein_length: int,
    mode: str,
) -> Tuple[bool, str]:
    """Validate whether a candidate passes length and conserved domain criteria.
    Each item in required_pfams may be a single Pfam ID (PF01061) or an OR-group (PF01061|PF19055).
    """
    if seq_len < min_protein_length:
        return False, f"protein_too_short ({seq_len} aa < {min_protein_length} aa)"
    if mode == "blast-only" or not required_pfams:
        return True, "pass"

    valid_counts: Counter = Counter()
    max_cov_by_pfam: Dict[str, float] = defaultdict(float)
    for d in domains:
        pid = d["pfam_id"]
        cov = d["model_coverage"]
        if cov > max_cov_by_pfam[pid]:
            max_cov_by_pfam[pid] = cov
        if cov >= min_domain_cov:
            valid_counts[pid] += 1

    missing = []
    truncated = []
    under_count = []
    for group in parse_required_domain_groups(required_pfams):
        group_label = "|".join(group)
        need_n = max((min_counts.get(pid, 1) for pid in group), default=1)
        got_n = sum(valid_counts.get(pid, 0) for pid in group)
        best_cov = max((max_cov_by_pfam.get(pid, 0.0) for pid in group), default=0.0)
        if got_n < need_n:
            if best_cov == 0.0:
                missing.append(group_label)
            elif got_n == 0:
                truncated.append(f"{group_label}(cov={best_cov:.2f}<{min_domain_cov})")
            else:
                under_count.append(f"{group_label}(count={got_n}<{need_n})")

    if missing or truncated or under_count:
        reasons = []
        if missing:
            reasons.append("missing_domain:" + ",".join(missing))
        if truncated:
            reasons.append("truncated_domain:" + ",".join(truncated))
        if under_count:
            reasons.append("domain_count_mismatch:" + ",".join(under_count))
        return False, "; ".join(reasons)
    return True, "pass"


def load_arabidopsis_symbols(sym_tsv: Path) -> Dict[str, Dict[str, str]]:
    table: Dict[str, Dict[str, str]] = {}
    if not sym_tsv.exists():
        return table
    df = pd.read_csv(sym_tsv, sep="\t", dtype=str).fillna("")
    for _, row in df.iterrows():
        table[row["agi_id"]] = {
            "transcript_id": row.get("transcript_id", ""),
            "symbol": row.get("symbol", ""),
            "display_name": row.get("display_name", row["agi_id"]),
            "description": row.get("description", ""),
        }
    return table


def load_isoform_map(iso_tsv: Path) -> Dict[str, Dict[str, str]]:
    out: Dict[str, Dict[str, str]] = {}
    if not iso_tsv.exists():
        return out
    df = pd.read_csv(iso_tsv, sep="\t", dtype=str).fillna("")
    for _, row in df.iterrows():
        out[row["representative_transcript_id"]] = {
            "gene_id": row.get("gene_id", row["representative_transcript_id"]),
            "chrom": row.get("chrom", ""),
            "start": row.get("start", ""),
            "end": row.get("end", ""),
            "strand": row.get("strand", ""),
        }
    return out


def extract_proteins_from_unannotated_genome(
    seed_faa: Path,
    genome_fa: Path,
    out_faa: Path,
    work_dir: Path,
    threads: int,
) -> Path:
    """Fallback Mode C: extract homologous proteins from unannotated DNA genome via miniprot."""
    log_info("Running miniprot spliced protein-to-genome alignment on unannotated DNA genome ...")
    paf_out = work_dir / "miniprot_hits.gff"
    proc = run_cmd(
        ["miniprot", "-t", str(threads), "--gff", "--trans", str(genome_fa), str(seed_faa)],
        check=True,
    )
    paf_out.write_text(proc.stdout, encoding="utf-8")

    # Parse ##STA (translated amino acid) blocks from miniprot --gff --trans output
    records = []
    idx = 0
    cur_id = None
    cur_chrom = ""
    cur_start = ""
    cur_end = ""
    for line in proc.stdout.splitlines():
        if line.startswith("##PAF"):
            continue
        if not line.startswith("#"):
            parts = line.split("\t")
            if len(parts) >= 9 and parts[2] == "mRNA":
                idx += 1
                cur_chrom, cur_start, cur_end = parts[0], parts[3], parts[4]
                cur_id = f"MP_{cur_chrom}_{cur_start}_{cur_end}_{idx}"
        elif line.startswith("##STA\t") and cur_id:
            raw_aa = line.split("\t", 1)[1].strip()
            cleaned, _, _ = clean_protein_seq(raw_aa)
            if len(cleaned) >= 40:
                records.append(
                    make_seq_record(cur_id, cleaned, f"miniprot_locus={cur_chrom}:{cur_start}-{cur_end}")
                )
            cur_id = None
    # Deduplicate overlapping identical miniprot calls
    seen_seqs: Set[str] = set()
    dedup = []
    for r in records:
        s = str(r.seq)
        if s not in seen_seqs:
            seen_seqs.add(s)
            dedup.append(r)
    write_fasta(dedup, out_faa)
    log_info(f"Extracted {len(dedup)} candidate proteins from unannotated genome via miniprot.")
    return out_faa


def format_domain_summary(domains: List[Dict[str, Any]]) -> str:
    if not domains:
        return ""
    return "; ".join(f"{d['pfam_id']}:{d['pfam_name']}({d['env_from']}-{d['env_to']})" for d in domains)


def parse_min_counts_arg(raw: Optional[str]) -> Dict[str, int]:
    out: Dict[str, int] = {}
    if not raw:
        return out
    for item in raw.split(","):
        item = item.strip()
        if ":" in item:
            k, v = item.split(":", 1)
            out[pfam_base_acc(k.strip())] = int(v.strip())
    return out


def parse_id_list_arg(raw: Optional[str]) -> Set[str]:
    if not raw:
        return set()
    p = Path(raw)
    if p.exists() and p.is_file():
        return {ln.strip() for ln in p.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith("#")}
    return {x.strip() for x in raw.split(",") if x.strip()}


def load_arabidopsis_benchmark(bench_path: Path) -> Dict[str, Any]:
    """Load published Arabidopsis literature benchmark from JSON or TSV/TXT."""
    if not bench_path.exists():
        raise FileNotFoundError(f"Arabidopsis benchmark file not found: {bench_path}")
    agi_pat = re.compile(r"(AT[1-5CM]G\d{5})", re.IGNORECASE)

    if bench_path.suffix.lower() == ".json":
        raw = read_json(bench_path)
        members: Dict[str, Dict[str, str]] = {}
        for item in raw.get("members", []):
            if isinstance(item, str):
                m = agi_pat.search(item)
                if m:
                    agi = m.group(1).upper()
                    members[agi] = {"agi_id": agi, "lit_symbol": "", "lit_subfamily": ""}
            elif isinstance(item, dict):
                raw_agi = str(item.get("agi_id") or item.get("id") or "")
                m = agi_pat.search(raw_agi)
                if m:
                    agi = m.group(1).upper()
                    members[agi] = {
                        "agi_id": agi,
                        "lit_symbol": str(item.get("lit_symbol") or item.get("symbol") or "").strip(),
                        "lit_subfamily": str(item.get("lit_subfamily") or item.get("subfamily") or "").strip(),
                    }
        return {
            "family_name": raw.get("family_name", ""),
            "citation": raw.get("citation", "User/literature-supplied Arabidopsis benchmark"),
            "source_urls": raw.get("source_urls", []),
            "reported_total_count": int(raw.get("reported_total_count") or len(members)),
            "notes": raw.get("notes", ""),
            "members": members,
        }

    # TSV / plain-text fallback (first column or any ATxGxxxxx per line)
    members = {}
    for line in bench_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        m = agi_pat.search(line)
        if not m:
            continue
        agi = m.group(1).upper()
        parts = line.split("\t")
        lit_sym = parts[1].strip() if len(parts) >= 2 else ""
        lit_sub = parts[2].strip() if len(parts) >= 3 else ""
        members[agi] = {"agi_id": agi, "lit_symbol": lit_sym, "lit_subfamily": lit_sub}
    return {
        "family_name": "",
        "citation": f"Literature benchmark file ({bench_path.name})",
        "source_urls": [],
        "reported_total_count": len(members),
        "notes": "",
        "members": members,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Stage 2: Identify Arabidopsis & Target species gene family members")
    parser.add_argument("--config", default=None, help="Path to config.yaml")
    parser.add_argument("--run-dir", required=True, help="Project run directory (after Stage 1)")
    parser.add_argument("--mode", choices=["dual", "blast-only"], default=None, help="Search mode override")
    parser.add_argument(
        "--required-domains",
        default=None,
        help="Comma-separated Pfam IDs required for membership (supports '/' OR-groups, e.g. PF01061/PF19055)",
    )
    parser.add_argument(
        "--domain-policy",
        choices=["primary", "all"],
        default="primary",
        help="When Query has multiple distinct Pfams: require primary (highest-score) domain or all domains",
    )
    parser.add_argument(
        "--min-domain-counts",
        default=None,
        help="Optional repeat counts, e.g. PF00249:2 for strict R2R3-MYB",
    )
    parser.add_argument("--blast-evalue", type=float, default=None, help="BLASTP E-value threshold")
    parser.add_argument("--hmm-evalue", type=float, default=None, help="HMMER E-value threshold")
    parser.add_argument("--min-domain-cov", type=float, default=None, help="Minimum Pfam HMM model coverage (0-1)")
    parser.add_argument("--min-length", type=int, default=None, help="Minimum protein length (aa)")
    parser.add_argument("--keep-self-duplicate", action="store_true", help="Do not merge Query with self-matching target locus")
    parser.add_argument(
        "--at-benchmark",
        default=None,
        help="Path to published Arabidopsis family benchmark JSON/TSV (verified via literature lookup)",
    )
    parser.add_argument(
        "--at-benchmark-policy",
        choices=["literature", "skill", "union"],
        default=None,
        help="Baseline selection when --at-benchmark is supplied (default: literature)",
    )
    parser.add_argument("--manual-include", default=None, help="Comma-separated IDs or file path to rescue into family")
    parser.add_argument("--manual-exclude", default=None, help="Comma-separated IDs or file path to remove from family")
    parser.add_argument("--threads", type=int, default=None, help="CPU threads")
    args = parser.parse_args()

    cfg = load_config(args.config)
    threads = args.threads or cfg["environment"].get("default_threads", 8)
    run_dir = Path(args.run_dir).resolve()
    inputs_dir = run_dir / "01_inputs"
    fam_dir = run_dir / "02_family_id"
    work_dir = fam_dir / "work"
    fasta_dir = fam_dir / "fasta"
    work_dir.mkdir(parents=True, exist_ok=True)
    fasta_dir.mkdir(parents=True, exist_ok=True)

    query_info = read_json(inputs_dir / "query_info.json")
    gate1 = read_json(inputs_dir / "gate1_summary.json")
    query_faa = inputs_dir / "query.faa"
    query_id = query_info["query_id"]
    query_seq = query_info["cleaned_seq"]

    mode = args.mode or gate1["recommended_params"]["mode"]
    blast_evalue = args.blast_evalue if args.blast_evalue is not None else cfg["identification"]["blast_evalue"]
    hmm_evalue = args.hmm_evalue if args.hmm_evalue is not None else cfg["identification"]["hmm_evalue"]
    use_cut_ga = cfg["identification"].get("hmm_use_cut_ga", True)
    min_domain_cov = (
        args.min_domain_cov if args.min_domain_cov is not None else cfg["identification"]["min_domain_coverage"]
    )
    min_length = args.min_length if args.min_length is not None else cfg["identification"]["min_protein_length"]

    # Determine required Pfam ID(s) (preserving '|' OR-groups such as PF01061|PF19055)
    query_domains = query_info.get("domains", [])
    if args.required_domains:
        required_pfams = [x.strip() for x in args.required_domains.split(",") if x.strip()]
    elif query_domains:
        if args.domain_policy == "all":
            required_pfams = list(dict.fromkeys(d["pfam_id"] for d in query_domains))
        else:
            # Primary defining domain = lowest i-Evalue (ties broken by highest dom_score)
            best_d = min(query_domains, key=lambda d: (d["i_evalue"], -d["dom_score"]))
            required_pfams = [best_d["pfam_id"]]
    else:
        required_pfams = []
        mode = "blast-only"

    flat_pfam_ids = [pid for grp in parse_required_domain_groups(required_pfams) for pid in grp]

    min_counts = parse_min_counts_arg(args.min_domain_counts)
    manual_include = parse_id_list_arg(args.manual_include)
    manual_exclude = parse_id_list_arg(args.manual_exclude)

    at_dir = expand_path(cfg["caches"]["arabidopsis"]["dir"])
    at_fa = at_dir / cfg["caches"]["arabidopsis"]["proteome_fasta"]
    at_sym_tsv = at_dir / cfg["caches"]["arabidopsis"]["symbol_table"]
    at_db = at_dir / cfg["caches"]["arabidopsis"]["blast_db"]
    pfam_dir = expand_path(cfg["caches"]["pfam"]["dir"])
    pfam_hmm = pfam_dir / cfg["caches"]["pfam"]["hmm_file"]

    at_records = read_fasta_dict(at_fa)
    at_symbols = load_arabidopsis_symbols(at_sym_tsv)

    # Extract Pfam sub-library for fast genome-wide hmmsearch
    sub_hmm = work_dir / "defining_domains.hmm"
    n_extracted_hmm = 0
    if mode == "dual" and flat_pfam_ids:
        n_extracted_hmm = extract_pfam_sublibrary(pfam_hmm, flat_pfam_ids, sub_hmm)
        log_info(f"Extracted {n_extracted_hmm} defining Pfam HMM profile(s): {', '.join(flat_pfam_ids)}")

    # =====================================================================
    # STEP 2A: ARABIDOPSIS THALIANA FULL FAMILY IDENTIFICATION
    # =====================================================================
    log_info("Stage 2A: Searching Arabidopsis thaliana representative proteome ...")
    at_blast_hits = run_blastp(query_faa, at_db, work_dir / "query_vs_at.blastp.tsv", blast_evalue, threads)
    at_blast_best = best_hit_per_subject(at_blast_hits)
    at_blast_ids = set(at_blast_best.keys())

    at_hmm_ids: Set[str] = set()
    if mode == "dual" and n_extracted_hmm > 0:
        at_hmm_ids = run_hmmsearch_candidates(
            sub_hmm, at_fa, work_dir / "at_hmmsearch.domtblout", hmm_evalue, use_cut_ga, threads
        )
        log_info(f"Arabidopsis candidates: BLASTP={len(at_blast_ids)}, HMMER={len(at_hmm_ids)}")

    at_union_ids = (at_blast_ids | at_hmm_ids | (manual_include & set(at_records.keys()))) - manual_exclude
    at_cand_faa = work_dir / "at_candidates.faa"
    write_fasta([at_records[i] for i in sorted(at_union_ids) if i in at_records], at_cand_faa)

    at_domains_map = scan_candidates_pfam(at_cand_faa, pfam_hmm, work_dir / "at_candidates_pfam.domtblout", hmm_evalue, threads)

    confirmed_at: List[Dict[str, Any]] = []
    excluded_rows: List[Dict[str, Any]] = []

    for agi in sorted(at_union_ids):
        if agi not in at_records:
            continue
        seq_str = str(at_records[agi].seq)
        doms = at_domains_map.get(agi, [])
        bh = at_blast_best.get(agi)
        in_blast = agi in at_blast_ids
        in_hmm = agi in at_hmm_ids
        evidence = "Manual_Include" if (agi in manual_include and not (in_blast or in_hmm)) else (
            "BLAST+HMM" if (in_blast and in_hmm) else ("BLAST_only" if in_blast else "HMM_only")
        )
        passed, reason = evaluate_domain_membership(
            len(seq_str), doms, required_pfams, min_counts, min_domain_cov, min_length, mode
        )
        if agi in manual_include:
            passed, reason = True, "manual_include"
        sym_info = at_symbols.get(agi, {})
        if not passed:
            excluded_rows.append(
                {
                    "species": "Arabidopsis thaliana",
                    "seq_id": agi,
                    "symbol": sym_info.get("display_name", agi),
                    "length_aa": len(seq_str),
                    "evidence": evidence,
                    "blast_evalue": f"{bh['evalue']:.2e}" if bh else "",
                    "blast_pident": bh["pident"] if bh else "",
                    "detected_domains": format_domain_summary(doms),
                    "exclusion_reason": reason,
                }
            )
            continue

        pp = compute_protparam(seq_str)
        confirmed_at.append(
            {
                "agi_id": agi,
                "transcript_id": sym_info.get("transcript_id", agi),
                "symbol": sym_info.get("symbol", ""),
                "display_name": sym_info.get("display_name", agi),
                "description": sym_info.get("description", ""),
                **pp,
                "blast_evalue_to_query": f"{bh['evalue']:.2e}" if bh else "",
                "blast_pident_to_query": bh["pident"] if bh else "",
                "blast_qcov_to_query": bh["qcov"] if bh else "",
                "evidence": evidence,
                "pfam_domains": format_domain_summary(doms),
                "domains_list": doms,
                "seq": seq_str,
            }
        )

    # Record Skill dual-evidence Arabidopsis predictions BEFORE applying any literature benchmark override
    skill_at_by_agi: Dict[str, Dict[str, Any]] = {r["agi_id"]: r for r in confirmed_at}
    skill_at_excluded_reason: Dict[str, str] = {
        r["seq_id"]: r["exclusion_reason"]
        for r in excluded_rows
        if r["species"] == "Arabidopsis thaliana"
    }
    log_info(f"Skill dual-evidence Arabidopsis predictions: {len(skill_at_by_agi)}")

    # Optional: Reconcile against published Arabidopsis literature benchmark & adopt literature baseline
    at_benchmark_summary: Dict[str, Any] = {
        "benchmark_provided": False,
        "policy": "skill",
        "skill_predicted_count": len(skill_at_by_agi),
        "final_adopted_count": len(skill_at_by_agi),
    }
    if args.at_benchmark:
        bench_policy = args.at_benchmark_policy or cfg["identification"].get("at_benchmark_policy", "literature")
        bench = load_arabidopsis_benchmark(Path(args.at_benchmark).resolve())
        lit_members = bench["members"]
        lit_ids = set(lit_members.keys())
        skill_ids = set(skill_at_by_agi.keys())

        concordant_ids = sorted(lit_ids & skill_ids)
        lit_only_ids = sorted(lit_ids - skill_ids)
        skill_only_ids = sorted(skill_ids - lit_ids)

        # Scan Pfam domains for any Literature-Only coding proteins not yet scanned in at_domains_map
        need_scan_ids = [agi for agi in lit_only_ids if agi in at_records and agi not in at_domains_map]
        if need_scan_ids:
            extra_faa = work_dir / "at_lit_only_extra.faa"
            write_fasta([at_records[i] for i in need_scan_ids], extra_faa)
            extra_doms = scan_candidates_pfam(
                extra_faa, pfam_hmm, work_dir / "at_lit_only_pfam.domtblout", hmm_evalue, threads
            )
            at_domains_map.update(extra_doms)

        # Build full Arabidopsis records for Literature-Only coding genes
        lit_only_records: Dict[str, Dict[str, Any]] = {}
        lit_missing_araport: List[str] = []
        for agi in lit_only_ids:
            if agi not in at_records:
                lit_missing_araport.append(agi)
                continue
            seq_str = str(at_records[agi].seq)
            doms = at_domains_map.get(agi, [])
            bh = at_blast_best.get(agi)
            sym_info = at_symbols.get(agi, {})
            linfo = lit_members[agi]
            disp_name = sym_info.get("display_name") or linfo.get("lit_symbol") or agi
            if disp_name == agi and linfo.get("lit_symbol"):
                disp_name = linfo["lit_symbol"]
            pp = compute_protparam(seq_str)
            lit_only_records[agi] = {
                "agi_id": agi,
                "transcript_id": sym_info.get("transcript_id", agi),
                "symbol": sym_info.get("symbol") or linfo.get("lit_symbol", ""),
                "display_name": disp_name,
                "description": sym_info.get("description", ""),
                **pp,
                "blast_evalue_to_query": f"{bh['evalue']:.2e}" if bh else "",
                "blast_pident_to_query": bh["pident"] if bh else "",
                "blast_qcov_to_query": bh["qcov"] if bh else "",
                "evidence": "Literature_Benchmark",
                "pfam_domains": format_domain_summary(doms),
                "domains_list": doms,
                "seq": seq_str,
            }

        # Determine final adopted Arabidopsis set according to bench_policy (default: literature)
        if bench_policy == "literature":
            adopted_ids = [agi for agi in sorted(lit_ids) if agi in at_records and agi not in manual_exclude]
        elif bench_policy == "union":
            adopted_ids = [agi for agi in sorted(lit_ids | skill_ids) if agi in at_records and agi not in manual_exclude]
        else:
            adopted_ids = sorted(skill_ids)

        final_at_list: List[Dict[str, Any]] = []
        for agi in adopted_ids:
            if agi in skill_at_by_agi:
                rec_obj = dict(skill_at_by_agi[agi])
                if agi in lit_members:
                    linfo = lit_members[agi]
                    if linfo.get("lit_symbol") and rec_obj["display_name"] == agi:
                        rec_obj["display_name"] = linfo["lit_symbol"]
                    rec_obj["evidence"] = f"{rec_obj['evidence']}+Literature"
                final_at_list.append(rec_obj)
            elif agi in lit_only_records:
                final_at_list.append(lit_only_records[agi])
        confirmed_at = final_at_list

        # Build gene-by-gene comparison table (Skill dual-evidence method vs Published Literature)
        comp_rows = []
        adopted_set = set(adopted_ids)
        for agi in sorted(lit_ids | skill_ids):
            in_sk = agi in skill_ids
            in_lt = agi in lit_ids
            status = "Concordant" if (in_sk and in_lt) else ("Literature_Only" if in_lt else "Skill_Only")
            in_araport = agi in at_records
            sym_info = at_symbols.get(agi, {})
            linfo = lit_members.get(agi, {})
            bh = at_blast_best.get(agi)
            doms = at_domains_map.get(agi, [])
            sk_ev = skill_at_by_agi[agi]["evidence"] if in_sk else (
                "BLAST_only(filtered)" if agi in at_blast_ids else ("HMM_only(filtered)" if agi in at_hmm_ids else "Not_hit")
            )
            if status == "Concordant":
                note = "Matched by both Skill dual-evidence method and published literature"
            elif status == "Literature_Only":
                if not in_araport:
                    note = "Reported in literature but absent from Araport11 representative coding proteome (pseudogene/obsolete locus)"
                elif agi in skill_at_excluded_reason:
                    note = f"Hit in BLAST/HMM but filtered by Skill domain rule ({skill_at_excluded_reason[agi]}); rescued under literature baseline"
                else:
                    note = "Not recovered above Skill BLAST/HMM thresholds; rescued under literature baseline"
            else:
                note = "Predicted by Skill dual-evidence method (intact defining Pfam domain) but absent from cited literature list"
            comp_rows.append(
                {
                    "agi_id": agi,
                    "lit_symbol": linfo.get("lit_symbol", ""),
                    "tair_display_name": sym_info.get("display_name", agi),
                    "lit_subfamily": linfo.get("lit_subfamily", ""),
                    "in_skill_method": in_sk,
                    "in_literature": in_lt,
                    "comparison_status": status,
                    "protein_in_araport11": in_araport,
                    "used_in_downstream_trees": agi in adopted_set,
                    "skill_evidence": sk_ev,
                    "blast_evalue_to_query": f"{bh['evalue']:.2e}" if bh else "",
                    "pfam_domains": format_domain_summary(doms),
                    "discrepancy_note": note,
                }
            )
        df_comp = pd.DataFrame(comp_rows)
        df_comp.to_csv(fam_dir / "arabidopsis_benchmark_comparison.tsv", sep="\t", index=False)
        df_comp.to_excel(fam_dir / "arabidopsis_benchmark_comparison.xlsx", index=False)

        recall_pct = round(len(concordant_ids) / max(1, len(lit_ids)) * 100.0, 1)
        prec_pct = round(len(concordant_ids) / max(1, len(skill_ids)) * 100.0, 1)
        at_benchmark_summary = {
            "benchmark_provided": True,
            "policy": bench_policy,
            "family_name": bench["family_name"],
            "citation": bench["citation"],
            "source_urls": bench["source_urls"],
            "notes": bench["notes"],
            "reported_total_count": bench["reported_total_count"],
            "literature_agi_count": len(lit_ids),
            "literature_missing_from_araport11": lit_missing_araport,
            "skill_predicted_count": len(skill_ids),
            "concordant_count": len(concordant_ids),
            "literature_only_count": len(lit_only_ids),
            "literature_only_ids": lit_only_ids,
            "skill_only_count": len(skill_only_ids),
            "skill_only_ids": skill_only_ids,
            "skill_recall_vs_literature_pct": recall_pct,
            "skill_precision_vs_literature_pct": prec_pct,
            "final_adopted_count": len(confirmed_at),
            "comparison_table": str(fam_dir / "arabidopsis_benchmark_comparison.tsv"),
        }
        write_json(at_benchmark_summary, fam_dir / "arabidopsis_benchmark_summary.json")
        log_info(
            f"Arabidopsis Literature Benchmark Reconciliation ({bench_policy} baseline): "
            f"Literature={len(lit_ids)}, Skill={len(skill_ids)}, Concordant={len(concordant_ids)} "
            f"(Recall={recall_pct}%, Precision={prec_pct}%), Lit-only={len(lit_only_ids)}, Skill-only={len(skill_only_ids)} "
            f"-> Adopted {len(confirmed_at)} Arabidopsis members for downstream seeding & trees."
        )
    else:
        log_info(f"Confirmed Arabidopsis family members (Skill method, no benchmark file passed): {len(confirmed_at)}")

    # Write temporary confirmed Arabidopsis FASTA as multi-query BLASTP seeds for target species
    at_seed_faa = work_dir / "at_confirmed_seeds.faa"
    write_fasta([make_seq_record(r["agi_id"], r["seq"], r["display_name"]) for r in confirmed_at], at_seed_faa)

    # =====================================================================
    # STEP 2B: TARGET SPECIES FULL FAMILY IDENTIFICATION
    # =====================================================================
    target_meta = gate1["target"]
    target_faa = Path(target_meta["representative_fasta"])
    if target_meta["input_mode"] == "genome_dna_only":
        combined_seed_faa = work_dir / "miniprot_seeds.faa"
        seed_recs = [make_seq_record(query_id, query_seq)] + [
            make_seq_record(r["agi_id"], r["seq"]) for r in confirmed_at
        ]
        write_fasta(seed_recs, combined_seed_faa)
        extract_proteins_from_unannotated_genome(
            combined_seed_faa, Path(target_meta["target_genome"]), target_faa, work_dir, threads
        )

    target_records = read_fasta_dict(target_faa)
    isoform_meta = load_isoform_map(inputs_dir / "target_isoform_map.tsv")

    log_info(f"Stage 2B: Building target BLASTP DB ({len(target_records)} representative proteins) ...")
    # NCBI BLAST+ cannot resolve absolute paths containing spaces (even via cwd).
    # Build the transient BLAST DB in a guaranteed space-free native Linux temp directory.
    db_hash = hashlib.md5(str(run_dir).encode("utf-8")).hexdigest()[:12]
    tmp_db_dir = Path(tempfile.gettempdir()) / f"plant_phylo_blastdb_{db_hash}"
    tmp_db_dir.mkdir(parents=True, exist_ok=True)
    tmp_in_faa = tmp_db_dir / "target_proteome.faa"
    shutil.copyfile(target_faa, tmp_in_faa)
    target_db = tmp_db_dir / "target_proteome_db"
    run_cmd(
        ["makeblastdb", "-in", str(tmp_in_faa), "-dbtype", "prot", "-out", str(target_db)],
        cwd=tmp_db_dir,
    )

    # Path 1: Direct Query -> Target BLASTP
    sp_direct_hits = run_blastp(query_faa, target_db, work_dir / "query_vs_target.blastp.tsv", blast_evalue, threads)
    sp_direct_best = best_hit_per_subject(sp_direct_hits)
    sp_direct_ids = set(sp_direct_best.keys())

    # Path 2: All confirmed Arabidopsis family -> Target BLASTP
    sp_atseed_hits: List[Dict[str, Any]] = []
    sp_atseed_best: Dict[str, Dict[str, Any]] = {}
    if confirmed_at:
        sp_atseed_hits = run_blastp(
            at_seed_faa, target_db, work_dir / "at_seeds_vs_target.blastp.tsv", blast_evalue, threads
        )
        sp_atseed_best = best_hit_per_subject(sp_atseed_hits)
    sp_atseed_ids = set(sp_atseed_best.keys())

    # Path 3: HMMER hmmsearch on target proteome
    sp_hmm_ids: Set[str] = set()
    if mode == "dual" and n_extracted_hmm > 0:
        sp_hmm_ids = run_hmmsearch_candidates(
            sub_hmm, target_faa, work_dir / "target_hmmsearch.domtblout", hmm_evalue, use_cut_ga, threads
        )

    log_info(
        f"Target candidates: Query_BLASTP={len(sp_direct_ids)}, "
        f"AtSeed_BLASTP={len(sp_atseed_ids)}, HMMER={len(sp_hmm_ids)}"
    )

    sp_union_ids = (sp_direct_ids | sp_atseed_ids | sp_hmm_ids | (manual_include & set(target_records.keys()))) - manual_exclude
    sp_cand_faa = work_dir / "target_candidates.faa"
    write_fasta([target_records[i] for i in sorted(sp_union_ids) if i in target_records], sp_cand_faa)

    sp_domains_map = scan_candidates_pfam(
        sp_cand_faa, pfam_hmm, work_dir / "target_candidates_pfam.domtblout", hmm_evalue, threads
    )

    # Check if Query matches an existing locus in target proteome (>=99.5% id & >=98% cov)
    self_id_thresh = cfg["identification"].get("self_match_identity", 99.5)
    self_cov_thresh = cfg["identification"].get("self_match_coverage", 98.0)
    matched_target_self_id: Optional[str] = None
    if not args.keep_self_duplicate and sp_direct_hits:
        perfect_cands = [
            h
            for h in sp_direct_hits
            if h["pident"] >= self_id_thresh and h["qcov"] >= self_cov_thresh and h["scov"] >= self_cov_thresh
        ]
        if perfect_cands:
            best_self = max(perfect_cands, key=lambda h: (h["pident"], h["bitscore"]))
            matched_target_self_id = best_self["sseqid"]
            log_info(
                f"Detected Query self-match in target genome: {matched_target_self_id} "
                f"(pident={best_self['pident']}%, qcov={best_self['qcov']}%, scov={best_self['scov']}%)"
            )

    # Also check if Query itself matches an Arabidopsis locus identically
    matched_at_self_id: Optional[str] = None
    if not args.keep_self_duplicate and at_blast_hits:
        at_perfect = [
            h
            for h in at_blast_hits
            if h["pident"] >= self_id_thresh and h["qcov"] >= self_cov_thresh and h["scov"] >= self_cov_thresh
        ]
        if at_perfect:
            best_at_self = max(at_perfect, key=lambda h: (h["pident"], h["bitscore"]))
            matched_at_self_id = best_at_self["sseqid"]
            log_info(
                f"Notice: Query protein matches Arabidopsis locus {matched_at_self_id} "
                f"({best_at_self['pident']}% identity)."
            )

    confirmed_sp: List[Dict[str, Any]] = []
    for sid in sorted(sp_union_ids):
        if sid not in target_records:
            continue
        seq_str = str(target_records[sid].seq)
        doms = sp_domains_map.get(sid, [])
        dh = sp_direct_best.get(sid)
        ah = sp_atseed_best.get(sid)
        bh = dh if dh else ah

        ev_tags = []
        if sid in sp_direct_ids:
            ev_tags.append("Query_BLASTP")
        if sid in sp_atseed_ids:
            ev_tags.append("AtSeed_BLASTP")
        if sid in sp_hmm_ids:
            ev_tags.append("HMMER")
        if sid in manual_include and not ev_tags:
            ev_tags.append("Manual_Include")
        evidence = "+".join(ev_tags)

        passed, reason = evaluate_domain_membership(
            len(seq_str), doms, required_pfams, min_counts, min_domain_cov, min_length, mode
        )
        # Never accidentally exclude the Query's own self-match locus
        if sid == matched_target_self_id or sid in manual_include:
            passed, reason = True, "pass"

        iso = isoform_meta.get(sid, {})
        gid = iso.get("gene_id", sid)
        if not passed:
            excluded_rows.append(
                {
                    "species": query_info.get("species_name", "Target_species"),
                    "seq_id": sid,
                    "symbol": gid,
                    "length_aa": len(seq_str),
                    "evidence": evidence,
                    "blast_evalue": f"{bh['evalue']:.2e}" if bh else "",
                    "blast_pident": bh["pident"] if bh else "",
                    "detected_domains": format_domain_summary(doms),
                    "exclusion_reason": reason,
                }
            )
            continue

        pp = compute_protparam(seq_str)
        # Best Arabidopsis ortholog from AtSeed BLASTP (or fill via reverse BLAST below)
        best_at_agi = ah["qseqid"] if ah else ""
        best_at_sym = at_symbols.get(best_at_agi, {}).get("display_name", best_at_agi) if best_at_agi else ""
        confirmed_sp.append(
            {
                "gene_id": gid,
                "transcript_id": sid,
                "is_query": sid == matched_target_self_id,
                **pp,
                "blast_evalue_to_query": f"{dh['evalue']:.2e}" if dh else "",
                "blast_pident_to_query": dh["pident"] if dh else "",
                "blast_qcov_to_query": dh["qcov"] if dh else "",
                "best_at_ortholog_agi": best_at_agi,
                "best_at_ortholog_symbol": best_at_sym,
                "best_at_pident": ah["pident"] if ah else "",
                "chrom": iso.get("chrom", ""),
                "start": iso.get("start", ""),
                "end": iso.get("end", ""),
                "strand": iso.get("strand", ""),
                "evidence": evidence,
                "pfam_domains": format_domain_summary(doms),
                "domains_list": doms,
                "seq": seq_str,
            }
        )

    # For HMM-only target hits lacking an At ortholog, run quick BLASTP against Arabidopsis DB
    missing_at_ortho = [r for r in confirmed_sp if not r["best_at_ortholog_agi"]]
    if missing_at_ortho:
        tmp_q = work_dir / "missing_ortho_q.faa"
        write_fasta([make_seq_record(r["transcript_id"], r["seq"]) for r in missing_at_ortho], tmp_q)
        ortho_hits = run_blastp(tmp_q, at_db, work_dir / "target_vs_at_ortho.tsv", 1e-3, threads, max_target_seqs=5)
        best_by_q: Dict[str, Dict[str, Any]] = {}
        for h in ortho_hits:
            q = h["qseqid"]
            if q not in best_by_q or (h["evalue"], -h["bitscore"]) < (best_by_q[q]["evalue"], -best_by_q[q]["bitscore"]):
                best_by_q[q] = h
        for r in missing_at_ortho:
            oh = best_by_q.get(r["transcript_id"])
            if oh:
                r["best_at_ortholog_agi"] = oh["sseqid"]
                r["best_at_ortholog_symbol"] = at_symbols.get(oh["sseqid"], {}).get("display_name", oh["sseqid"])
                r["best_at_pident"] = oh["pident"]

    log_info(f"Confirmed target species family members: {len(confirmed_sp)}")

    # =====================================================================
    # STEP 2C: STANDARDIZED TREE-SAFE IDS, FASTAS, DOMAINS & TABLES
    # =====================================================================
    used_tree_ids: Set[str] = set()

    def alloc_tree_id(raw: str, prefix: str) -> str:
        base = sanitize_newick_id(raw, prefix=prefix)
        cand = base
        n = 2
        while cand in used_tree_ids:
            cand = f"{base}_{n}"
            n += 1
        used_tree_ids.add(cand)
        return cand

    # Ensure unique Arabidopsis display labels (append AGI if duplicate symbol)
    at_disp_counts = Counter(r["display_name"] for r in confirmed_at)

    id_map_rows: List[Dict[str, Any]] = []
    all_domain_rows: List[Dict[str, Any]] = []

    query_tree_id = alloc_tree_id(query_id, prefix="QRY_")
    query_display = f"[Query] {query_id}"
    query_merged_into_target = bool(matched_target_self_id and any(r["is_query"] for r in confirmed_sp))

    # Query mapping entry (if merged into target, that target row gets query_tree_id!)
    if not query_merged_into_target:
        id_map_rows.append(
            {
                "tree_id": query_tree_id,
                "original_id": query_id,
                "gene_id": query_id,
                "species_group": "Query",
                "species_name": query_info.get("species_name", "Query"),
                "is_query": True,
                "display_label": query_display,
                "length_aa": len(query_seq),
            }
        )
        for d in query_domains:
            all_domain_rows.append(
                {
                    "tree_id": query_tree_id,
                    "original_id": query_id,
                    "species_group": "Query",
                    "protein_length": len(query_seq),
                    "pfam_id": d["pfam_id"],
                    "pfam_name": d["pfam_name"],
                    "start": d["env_from"],
                    "end": d["env_to"],
                    "i_evalue": f"{d['i_evalue']:.2e}",
                    "model_coverage": d["model_coverage"],
                }
            )

    sp_prefix = query_info.get("species_prefix", "")
    sp_name = query_info.get("species_name", "Target_species")
    target_fasta_recs = []
    if not query_merged_into_target:
        target_fasta_recs.append(make_seq_record(query_tree_id, query_seq, query_display))

    for r in confirmed_sp:
        if r["is_query"]:
            tid = query_tree_id
            disp = f"[Query] {query_id}" if query_id == r["gene_id"] else f"[Query] {query_id} ({r['gene_id']})"
            sgroup = "Query"
        else:
            tid = alloc_tree_id(r["gene_id"], prefix="SP_")
            disp = f"{sp_prefix}{r['gene_id']}" if (sp_prefix and not r["gene_id"].startswith(sp_prefix)) else r["gene_id"]
            sgroup = "Target"
        r["tree_id"] = tid
        r["display_label"] = disp
        id_map_rows.append(
            {
                "tree_id": tid,
                "original_id": r["transcript_id"],
                "gene_id": r["gene_id"],
                "species_group": sgroup,
                "species_name": sp_name,
                "is_query": r["is_query"],
                "display_label": disp,
                "length_aa": r["length_aa"],
            }
        )
        target_fasta_recs.append(make_seq_record(tid, r["seq"], disp))
        for d in r["domains_list"]:
            all_domain_rows.append(
                {
                    "tree_id": tid,
                    "original_id": r["transcript_id"],
                    "species_group": sgroup,
                    "protein_length": r["length_aa"],
                    "pfam_id": d["pfam_id"],
                    "pfam_name": d["pfam_name"],
                    "start": d["env_from"],
                    "end": d["env_to"],
                    "i_evalue": f"{d['i_evalue']:.2e}",
                    "model_coverage": d["model_coverage"],
                }
            )

    at_fasta_recs = []
    query_plus_at_recs = [make_seq_record(query_tree_id, query_seq, query_display)]
    for r in confirmed_at:
        tid = alloc_tree_id(r["agi_id"], prefix="AT_")
        disp = r["display_name"]
        if at_disp_counts[disp] > 1 and disp != r["agi_id"]:
            disp = f"{disp} ({r['agi_id']})"
        r["tree_id"] = tid
        r["display_label"] = disp
        is_at_self = (r["agi_id"] == matched_at_self_id)
        id_map_rows.append(
            {
                "tree_id": tid,
                "original_id": r["agi_id"],
                "gene_id": r["agi_id"],
                "species_group": "Arabidopsis",
                "species_name": "Arabidopsis thaliana",
                "is_query": False,
                "display_label": disp,
                "length_aa": r["length_aa"],
            }
        )
        at_fasta_recs.append(make_seq_record(tid, r["seq"], disp))
        if not is_at_self:
            query_plus_at_recs.append(make_seq_record(tid, r["seq"], disp))
        for d in r["domains_list"]:
            all_domain_rows.append(
                {
                    "tree_id": tid,
                    "original_id": r["agi_id"],
                    "species_group": "Arabidopsis",
                    "protein_length": r["length_aa"],
                    "pfam_id": d["pfam_id"],
                    "pfam_name": d["pfam_name"],
                    "start": d["env_from"],
                    "end": d["env_to"],
                    "i_evalue": f"{d['i_evalue']:.2e}",
                    "model_coverage": d["model_coverage"],
                }
            )

    # Combined FASTA = Tree 1 (Query + Target) + Arabidopsis (skipping identical Arabidopsis self-match if Query is At)
    combined_recs = list(target_fasta_recs) + [
        make_seq_record(r["tree_id"], r["seq"], r["display_label"])
        for r in confirmed_at
        if r["agi_id"] != matched_at_self_id
    ]

    # Write FASTA deliverables
    write_fasta([make_seq_record(query_tree_id, query_seq, query_display)], fasta_dir / "query.faa")
    write_fasta(target_fasta_recs, fasta_dir / "target_species_family.faa")
    write_fasta(at_fasta_recs, fasta_dir / "arabidopsis_family.faa")
    write_fasta(query_plus_at_recs, fasta_dir / "query_plus_arabidopsis.faa")
    write_fasta(combined_recs, fasta_dir / "combined_target_arabidopsis.faa")

    # Write structured tables (TSV + XLSX)
    sp_cols = [
        "tree_id",
        "gene_id",
        "transcript_id",
        "display_label",
        "is_query",
        "length_aa",
        "mw_kda",
        "pi",
        "gravy",
        "instability_index",
        "blast_evalue_to_query",
        "blast_pident_to_query",
        "blast_qcov_to_query",
        "best_at_ortholog_agi",
        "best_at_ortholog_symbol",
        "best_at_pident",
        "chrom",
        "start",
        "end",
        "strand",
        "evidence",
        "pfam_domains",
    ]
    df_sp = pd.DataFrame([{k: r.get(k, "") for k in sp_cols} for r in confirmed_sp], columns=sp_cols)
    df_sp.to_csv(fam_dir / "target_species_members.tsv", sep="\t", index=False)
    df_sp.to_excel(fam_dir / "target_species_members.xlsx", index=False)

    at_cols = [
        "tree_id",
        "agi_id",
        "transcript_id",
        "symbol",
        "display_label",
        "description",
        "length_aa",
        "mw_kda",
        "pi",
        "gravy",
        "instability_index",
        "blast_evalue_to_query",
        "blast_pident_to_query",
        "blast_qcov_to_query",
        "evidence",
        "pfam_domains",
    ]
    df_at = pd.DataFrame([{k: r.get(k, "") for k in at_cols} for r in confirmed_at], columns=at_cols)
    df_at.to_csv(fam_dir / "arabidopsis_members.tsv", sep="\t", index=False)
    df_at.to_excel(fam_dir / "arabidopsis_members.xlsx", index=False)

    df_excl = pd.DataFrame(
        excluded_rows,
        columns=[
            "species",
            "seq_id",
            "symbol",
            "length_aa",
            "evidence",
            "blast_evalue",
            "blast_pident",
            "detected_domains",
            "exclusion_reason",
        ],
    )
    df_excl.to_csv(fam_dir / "excluded_candidates.tsv", sep="\t", index=False)

    df_map = pd.DataFrame(id_map_rows)
    df_map.to_csv(fam_dir / "id_mapping.tsv", sep="\t", index=False)

    df_dom = pd.DataFrame(
        all_domain_rows,
        columns=[
            "tree_id",
            "original_id",
            "species_group",
            "protein_length",
            "pfam_id",
            "pfam_name",
            "start",
            "end",
            "i_evalue",
            "model_coverage",
        ],
    )
    df_dom.to_csv(fam_dir / "all_domains.tsv", sep="\t", index=False)

    # Gate 2 summary JSON + console block
    rect_max = cfg["visualization"].get("rect_max_tips", 20)
    tree_counts = {
        "tree1_target_species": len(target_fasta_recs),
        "tree2_query_vs_arabidopsis": len(query_plus_at_recs),
        "tree3_combined_species_arabidopsis": len(combined_recs),
    }
    warnings = []
    for tname, cnt in tree_counts.items():
        if cnt < cfg["tree"].get("min_taxa", 4):
            warnings.append(f"{tname} has only {cnt} sequence(s) (< 4); ML phylogenetic tree cannot be built for this set.")
        elif cnt > 250:
            warnings.append(
                f"{tname} has {cnt} sequences (> 250); verify whether domain boundary captured a broad superfamily or polyploid expansion."
            )

    gate2 = {
        "run_dir": str(run_dir),
        "mode": mode,
        "required_pfams": required_pfams,
        "min_domain_counts": min_counts,
        "blast_evalue": blast_evalue,
        "hmm_evalue": hmm_evalue,
        "min_domain_coverage": min_domain_cov,
        "query_tree_id": query_tree_id,
        "query_merged_into_target_locus": matched_target_self_id if query_merged_into_target else None,
        "query_matched_arabidopsis_locus": matched_at_self_id,
        "counts": {
            "target_species_confirmed": len(confirmed_sp),
            "arabidopsis_confirmed": len(confirmed_at),
            "excluded_candidates": len(excluded_rows),
            **tree_counts,
        },
        "planned_rooted_layouts": {
            k: ("rectangular" if v <= rect_max else "circular") for k, v in tree_counts.items()
        },
        "arabidopsis_benchmark": at_benchmark_summary,
        "warnings": warnings,
    }
    write_json(gate2, fam_dir / "gate2_summary.json")

    print("\n================ GATE 2: GENE FAMILY MEMBER SUMMARY ================")
    print(f"Search Mode         : {mode} | Required Pfam(s): {', '.join(required_pfams) or 'None (BLAST-only)'}")
    print(f"Target Species Hits : {len(confirmed_sp)} confirmed members")
    print(f"Arabidopsis Hits    : {len(confirmed_at)} adopted members")
    if at_benchmark_summary.get("benchmark_provided"):
        print(
            f"At Benchmark Check  : Lit={at_benchmark_summary['literature_agi_count']} | "
            f"Skill={at_benchmark_summary['skill_predicted_count']} | "
            f"Concordant={at_benchmark_summary['concordant_count']} "
            f"(Recall {at_benchmark_summary['skill_recall_vs_literature_pct']}%, "
            f"Precision {at_benchmark_summary['skill_precision_vs_literature_pct']}%) | "
            f"Lit-only={at_benchmark_summary['literature_only_count']} | "
            f"Skill-only={at_benchmark_summary['skill_only_count']} | "
            f"Policy={at_benchmark_summary['policy']}"
        )
    print(f"Excluded Candidates : {len(excluded_rows)} (logged in 02_family_id/excluded_candidates.tsv)")
    if query_merged_into_target:
        print(f"Query Self-Match    : Merged with target locus {matched_target_self_id} -> {query_tree_id}")
    print("Planned 3 Trees (Each produces Rooted + Unrooted trees with Bootstrap values):")
    for tname, cnt in tree_counts.items():
        lay = "Rectangular (<=20)" if cnt <= rect_max else "Circular (>20)"
        print(f"  - {tname:<36}: {cnt:>4} taxa | Rooted layout: {lay} + Unrooted radial")
    print("  - Tree 1 Bonus Composite               : Rooted Rectangular + Pfam Domains"
          + (" + Exon-Intron Structure" if target_meta.get("has_gene_structure") else ""))
    if warnings:
        for w in warnings:
            print(f"[WARNING] {w}")
    print("Review 02_family_id/target_species_members.tsv, arabidopsis_members.tsv, excluded_candidates.tsv")
    print("before proceeding to Stage 3 (tree inference).")
    print("====================================================================\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
