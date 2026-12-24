#!/usr/bin/env python3
"""Shared utilities for the plant phylogenetic trees (plant-phylogenetic-trees) pipeline."""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

import yaml
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# Ensure the active Conda env's bin/ directory is always first on PATH even in non-interactive WSL invocations
_ENV_BIN = str(Path(sys.executable).resolve().parent)
if _ENV_BIN not in os.environ.get("PATH", "").split(os.pathsep):
    os.environ["PATH"] = _ENV_BIN + os.pathsep + os.environ.get("PATH", "")

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS_MAP = {"U": "C", "O": "K", "B": "D", "Z": "E", "J": "L"}

# Plant transcript/isoform suffix regex patterns (ordered from most specific to general)
ISOFORM_PATTERNS = [
    re.compile(r"^(.+?)(?:\.t\d+|\.p\d+|\.mRNA\d+|\.iso\d+)$", re.IGNORECASE),
    re.compile(r"^(.+?)(?:-P\d+|-T\d+|_T\d+|_P\d+|_mRNA\d+)$", re.IGNORECASE),
    re.compile(r"^(.+?)(?:\.\d+)$"),
]


def load_config(config_path: Optional[str] = None) -> Dict[str, Any]:
    """Load YAML configuration, defaulting to sibling config.yaml."""
    if config_path is None:
        cfg_file = Path(__file__).resolve().parent.parent / "config.yaml"
    else:
        cfg_file = Path(config_path).resolve()
    with open(cfg_file, "r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def expand_path(path_str: str) -> Path:
    """Expand ~ and environment variables cleanly."""
    return Path(os.path.expandvars(os.path.expanduser(path_str))).resolve()


def run_cmd(
    cmd: List[str],
    cwd: Optional[Path] = None,
    check: bool = True,
    capture_output: bool = True,
    env: Optional[Dict[str, str]] = None,
) -> subprocess.CompletedProcess:
    """Execute a subprocess command with clear error diagnostics."""
    merged_env = os.environ.copy()
    if env:
        merged_env.update(env)
    proc = subprocess.run(
        cmd,
        cwd=str(cwd) if cwd else None,
        check=False,
        capture_output=capture_output,
        text=True,
        env=merged_env,
    )
    if check and proc.returncode != 0:
        cmd_str = " ".join(str(x) for x in cmd)
        raise RuntimeError(
            f"Command failed (exit {proc.returncode}): {cmd_str}\n"
            f"STDOUT:\n{(proc.stdout or '')[-2000:]}\n"
            f"STDERR:\n{(proc.stderr or '')[-2000:]}"
        )
    return proc


def which_any(candidates: Iterable[str]) -> Optional[str]:
    """Return the first executable found on PATH from candidates."""
    for name in candidates:
        found = shutil.which(name)
        if found:
            return found
    return None


def clean_protein_seq(raw_seq: str) -> Tuple[str, int, int]:
    """Clean protein sequence, returning (cleaned_seq, internal_stops, nonstandard_count)."""
    s = re.sub(r"\s+", "", raw_seq.upper())
    # Strip trailing stop symbols
    s = s.rstrip("*")
    internal_stops = s.count("*")
    # Remove internal stop symbols for downstream tool safety, but report count
    s_no_stop = s.replace("*", "")
    nonstandard = sum(1 for ch in s_no_stop if ch not in STANDARD_AA)
    # Keep standard letters + X (replace unusual chars with X)
    cleaned = "".join(ch if ch in STANDARD_AA else "X" for ch in s_no_stop)
    return cleaned, internal_stops, nonstandard


def compute_protparam(seq: str) -> Dict[str, Any]:
    """Compute length, MW (kDa), pI, GRAVY, and instability index safely."""
    clean = seq.upper().rstrip("*").replace("*", "")
    length = len(clean)
    if length == 0:
        return {
            "length_aa": 0,
            "mw_kda": None,
            "pi": None,
            "gravy": None,
            "instability_index": None,
        }
    # Replace ambiguous residues so ProteinAnalysis does not raise ValueError
    safe_chars = []
    for ch in clean:
        if ch in STANDARD_AA:
            safe_chars.append(ch)
        elif ch in AMBIGUOUS_MAP:
            safe_chars.append(AMBIGUOUS_MAP[ch])
        # Skip X when computing ProtParam statistics
    safe_seq = "".join(safe_chars)
    if len(safe_seq) < 5:
        return {
            "length_aa": length,
            "mw_kda": None,
            "pi": None,
            "gravy": None,
            "instability_index": None,
        }
    pa = ProteinAnalysis(safe_seq)
    return {
        "length_aa": length,
        "mw_kda": round(pa.molecular_weight() / 1000.0, 2),
        "pi": round(pa.isoelectric_point(), 2),
        "gravy": round(pa.gravy(), 3),
        "instability_index": round(pa.instability_index(), 2),
    }


def infer_gene_locus_from_id(seq_id: str) -> str:
    """Heuristically collapse common plant splice isoform IDs to a gene locus ID."""
    # Guard against collapsing versioned NCBI/RefSeq accessions like XP_015612345.1
    if re.match(r"^(?:XP|NP|YP|WP|AP|ZP|K[A-Z]{2})_[A-Za-z0-9]+\.\d+$", seq_id):
        return seq_id
    # Guard against GenBank 3-letter+5-digit accessions like CAA12345.1
    if re.match(r"^[A-Z]{3}\d{5,}\.\d+$", seq_id):
        return seq_id
    # Guard against UniProt-style headers sp|P12345|NAME
    if "|" in seq_id:
        parts = seq_id.split("|")
        if len(parts) >= 2 and parts[1]:
            return parts[1].split("-")[0]
    for pat in ISOFORM_PATTERNS:
        m = pat.match(seq_id)
        if m:
            base = m.group(1)
            # Ensure base still looks like a gene ID (at least 4 chars)
            if len(base) >= 4:
                return base
    return seq_id


def sanitize_newick_id(raw_id: str, prefix: str = "") -> str:
    """Produce a strictly Newick- and iTOL-safe identifier (alphanumeric + underscore)."""
    s = re.sub(r"[^A-Za-z0-9_.-]+", "_", raw_id.strip())
    s = re.sub(r"_+", "_", s).strip("_")
    if prefix and not s.startswith(prefix):
        s = f"{prefix}{s}"
    if not s:
        s = "SEQ"
    return s


def read_fasta_dict(fasta_path: Path) -> Dict[str, SeqRecord]:
    """Read a FASTA file into an ordered dictionary keyed by record.id."""
    records: Dict[str, SeqRecord] = {}
    for rec in SeqIO.parse(str(fasta_path), "fasta"):
        if rec.id not in records:
            records[rec.id] = rec
    return records


def write_fasta(records: Iterable[SeqRecord], out_path: Path) -> int:
    """Write SeqRecord objects to FASTA, returning count written."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    recs = list(records)
    SeqIO.write(recs, str(out_path), "fasta")
    return len(recs)


def write_json(data: Any, out_path: Path) -> None:
    """Write formatted UTF-8 JSON."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=2)


def read_json(in_path: Path) -> Any:
    """Read UTF-8 JSON."""
    with open(in_path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def parse_hmmer_domtblout(domtbl_path: Path, evalue_cutoff: float = 1e-5) -> List[Dict[str, Any]]:
    """Parse HMMER3 --domtblout file (works for both hmmscan and hmmsearch)."""
    hits: List[Dict[str, Any]] = []
    if not domtbl_path.exists():
        return hits
    with open(domtbl_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 23:
                continue
            target_name = parts[0]
            target_acc = parts[1]
            tlen = int(parts[2])
            query_name = parts[3]
            query_acc = parts[4]
            qlen = int(parts[5])
            full_evalue = float(parts[6])
            full_score = float(parts[7])
            dom_num = int(parts[9])
            dom_of = int(parts[10])
            c_evalue = float(parts[11])
            i_evalue = float(parts[12])
            dom_score = float(parts[13])
            hmm_from = int(parts[15])
            hmm_to = int(parts[16])
            ali_from = int(parts[17])
            ali_to = int(parts[18])
            env_from = int(parts[19])
            env_to = int(parts[20])
            acc = float(parts[21])
            desc = " ".join(parts[22:])
            if full_evalue > evalue_cutoff and i_evalue > evalue_cutoff:
                continue
            hits.append(
                {
                    "target_name": target_name,
                    "target_acc": target_acc,
                    "tlen": tlen,
                    "query_name": query_name,
                    "query_acc": query_acc,
                    "qlen": qlen,
                    "full_evalue": full_evalue,
                    "full_score": full_score,
                    "dom_num": dom_num,
                    "dom_of": dom_of,
                    "c_evalue": c_evalue,
                    "i_evalue": i_evalue,
                    "dom_score": dom_score,
                    "hmm_from": hmm_from,
                    "hmm_to": hmm_to,
                    "ali_from": ali_from,
                    "ali_to": ali_to,
                    "env_from": env_from,
                    "env_to": env_to,
                    "acc": acc,
                    "description": desc,
                }
            )
    return hits


def pfam_base_acc(acc: str) -> str:
    """Strip version suffix from Pfam accession (PF03106.18 -> PF03106)."""
    if not acc or acc == "-":
        return acc
    return acc.split(".")[0]


def make_seq_record(seq_id: str, seq_str: str, description: str = "") -> SeqRecord:
    """Create a Biopython SeqRecord cleanly."""
    return SeqRecord(Seq(seq_str), id=seq_id, name=seq_id, description=description)


def log_info(msg: str) -> None:
    print(f"[plant-phylo] {msg}", file=sys.stderr, flush=True)
