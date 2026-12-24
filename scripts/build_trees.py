#!/usr/bin/env python3
"""Stage 3: Independent MSA (MAFFT/MUSCLE), trimming (trimAl), and tree inference (IQ-TREE 2 / NJ / FastTree)
with simultaneous Rooted + Unrooted tree generation and bipartition support verification."""

from __future__ import annotations

import argparse
import re
import shutil
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

import pandas as pd
from Bio import AlignIO, SeqIO

from common import (
    load_config,
    log_info,
    make_seq_record,
    read_fasta_dict,
    read_json,
    run_cmd,
    which_any,
    write_fasta,
    write_json,
)

TREE_SPECS = [
    ("tree1_target_species", "target_species_family.faa", "Tree 1: Query + Target Species"),
    ("tree2_query_vs_arabidopsis", "query_plus_arabidopsis.faa", "Tree 2: Query + Arabidopsis"),
    ("tree3_combined_species_arabidopsis", "combined_target_arabidopsis.faa", "Tree 3: Combined (Query + Target + Arabidopsis)"),
]


def extract_domain_only_fasta(
    in_faa: Path,
    domains_tsv: Path,
    required_pfams: List[str],
    out_faa: Path,
) -> Path:
    """Slice each sequence strictly to its defining Pfam domain span(s) for --domain-only mode."""
    recs = read_fasta_dict(in_faa)
    df = pd.read_csv(domains_tsv, sep="\t")
    req_set = set(required_pfams)
    sliced = []
    for tid, rec in recs.items():
        sub = df[(df["tree_id"] == tid) & (df["pfam_id"].isin(req_set))] if req_set else df[df["tree_id"] == tid]
        if sub.empty:
            sliced.append(rec)
            continue
        sub = sub.sort_values("start")
        pieces = []
        seq_s = str(rec.seq)
        for _, row in sub.iterrows():
            st = max(0, int(row["start"]) - 1)
            en = min(len(seq_s), int(row["end"]))
            pieces.append(seq_s[st:en])
        joined = "".join(pieces)
        sliced.append(make_seq_record(tid, joined if len(joined) >= 20 else seq_s, rec.description))
    write_fasta(sliced, out_faa)
    return out_faa


def run_msa(
    in_faa: Path,
    aligned_faa: Path,
    aligner: str,
    linsi_max_seqs: int,
    threads: int,
) -> Dict[str, Any]:
    n_seqs = sum(1 for _ in SeqIO.parse(str(in_faa), "fasta"))
    aligned_faa.parent.mkdir(parents=True, exist_ok=True)
    if aligner == "mafft":
        if n_seqs <= linsi_max_seqs:
            algo = "MAFFT L-INS-i"
            cmd = ["mafft", "--maxiterate", "1000", "--localpair", "--thread", str(threads), str(in_faa)]
        else:
            algo = "MAFFT --auto"
            cmd = ["mafft", "--auto", "--thread", str(threads), str(in_faa)]
        proc = run_cmd(cmd)
        aligned_faa.write_text(proc.stdout, encoding="utf-8")
    elif aligner == "muscle":
        algo = "MUSCLE"
        cmd = ["muscle", "-align", str(in_faa), "-output", str(aligned_faa), "-threads", str(threads)]
        run_cmd(cmd)
    else:
        algo = "MAFFT --auto"
        proc = run_cmd(["mafft", "--auto", "--thread", str(threads), str(in_faa)])
        aligned_faa.write_text(proc.stdout, encoding="utf-8")
    return {"n_seqs": n_seqs, "algorithm": algo}


def run_trimal(aligned_faa: Path, trimmed_faa: Path, mode: str, min_cols: int) -> Dict[str, Any]:
    aln_raw = AlignIO.read(str(aligned_faa), "fasta")
    raw_cols = aln_raw.get_alignment_length()

    if mode == "none":
        shutil.copyfile(aligned_faa, trimmed_faa)
        used_mode = "none"
    else:
        flag = "-automated1" if mode == "automated1" else ("-gappyout" if mode == "gappyout" else "-gt 0.5")
        cmd = ["trimal", "-in", str(aligned_faa), "-out", str(trimmed_faa)] + flag.split()
        run_cmd(cmd)
        used_mode = flag
        # Guard against over-trimming very divergent families
        if not trimmed_faa.exists() or trimmed_faa.stat().st_size == 0:
            used_mode = "-gt 0.3 (fallback)"
            run_cmd(["trimal", "-in", str(aligned_faa), "-out", str(trimmed_faa), "-gt", "0.3"])
        else:
            aln_chk = AlignIO.read(str(trimmed_faa), "fasta")
            if aln_chk.get_alignment_length() < min_cols:
                log_info(
                    f"trimAl {flag} retained only {aln_chk.get_alignment_length()} cols (< {min_cols}); "
                    "relaxing to -gt 0.3 ..."
                )
                run_cmd(["trimal", "-in", str(aligned_faa), "-out", str(trimmed_faa), "-gt", "0.3"])
                used_mode = "-gt 0.3 (relaxed)"

    aln_trim = AlignIO.read(str(trimmed_faa), "fasta")
    trim_cols = aln_trim.get_alignment_length()

    # Guard against all-gap sequences after trimming (which can cause IQ-TREE warnings/errors)
    high_gap_seqs = []
    for rec in aln_trim:
        s = str(rec.seq)
        gap_frac = s.count("-") / max(1, len(s))
        if gap_frac > 0.5:
            high_gap_seqs.append(rec.id)

    # Compute mean pairwise identity on a fast sample (up to 40 sequences)
    sample = list(aln_trim)[:40]
    ident_sum = 0.0
    pairs = 0
    for i in range(len(sample)):
        si = str(sample[i].seq)
        for j in range(i + 1, len(sample)):
            sj = str(sample[j].seq)
            valid = 0
            matches = 0
            for a, b in zip(si, sj):
                if a != "-" and b != "-":
                    valid += 1
                    if a == b:
                        matches += 1
            if valid > 0:
                ident_sum += matches / valid
                pairs += 1
    mean_pid = round((ident_sum / pairs) * 100.0, 1) if pairs > 0 else 0.0

    return {
        "raw_cols": raw_cols,
        "trimmed_cols": trim_cols,
        "retained_pct": round(trim_cols / max(1, raw_cols) * 100.0, 1),
        "trimal_mode": used_mode,
        "mean_pairwise_identity_pct": mean_pid,
        "high_gap_seq_count": len(high_gap_seqs),
        "high_gap_seqs": high_gap_seqs[:10],
    }


def parse_iqtree_best_model(iqtree_report: Path) -> str:
    if not iqtree_report.exists():
        return "Unknown"
    for line in iqtree_report.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("Best-fit model according to BIC:"):
            return line.split(":", 1)[1].strip()
        if line.startswith("Model of substitution:"):
            return line.split(":", 1)[1].strip()
    return "Unknown"


def infer_tree_iqtree(
    trimmed_faa: Path,
    tree_dir: Path,
    cfg: Dict[str, Any],
    threads: int,
) -> Dict[str, Any]:
    iqtree_bin = which_any(["iqtree3", "iqtree2", "iqtree"])
    if not iqtree_bin:
        raise RuntimeError("Neither iqtree3, iqtree2, nor iqtree found on PATH.")
    prefix = tree_dir / "iqtree"
    tcfg = cfg["tree"]
    # Copy alignment locally inside tree_dir so IQ-TREE arguments contain zero spaces
    local_aln = tree_dir / "input_trimmed.faa"
    shutil.copyfile(trimmed_faa, local_aln)
    cmd = [
        iqtree_bin,
        "-s",
        local_aln.name,
        "-m",
        tcfg.get("iqtree_model", "MFP"),
        "-mset",
        tcfg.get("iqtree_mset", "JTT,LG,WAG,VT,Q.plant"),
        "-B",
        str(tcfg.get("ufboot", 1000)),
        "--alrt",
        str(tcfg.get("alrt", 1000)),
        "-T",
        str(threads),
        "--seed",
        str(tcfg.get("seed", 42)),
        "--prefix",
        "iqtree",
        "--redo",
    ]
    if tcfg.get("bnni", True):
        cmd.append("-bnni")
    run_cmd(cmd, cwd=tree_dir)
    treefile = Path(f"{prefix}.treefile")
    if not treefile.exists():
        raise RuntimeError(f"IQ-TREE finished but {treefile} not found.")
    best_model = parse_iqtree_best_model(Path(f"{prefix}.iqtree"))
    return {
        "method": "IQ-TREE 2 (ML)",
        "best_model": best_model,
        "treefile": str(treefile),
        "support_type": f"SH-aLRT({tcfg.get('alrt',1000)}) / UFBoot2({tcfg.get('ufboot',1000)})",
    }


def infer_tree_fasttree(trimmed_faa: Path, tree_dir: Path) -> Dict[str, Any]:
    ft_bin = which_any(["FastTree", "fasttree"])
    if not ft_bin:
        raise RuntimeError("FastTree not found on PATH.")
    treefile = tree_dir / "fasttree.treefile"
    proc = run_cmd([ft_bin, "-lg", "-gamma", str(trimmed_faa)])
    treefile.write_text(proc.stdout, encoding="utf-8")
    return {
        "method": "FastTree 2 (ML)",
        "best_model": "LG+G",
        "treefile": str(treefile),
        "support_type": "SH-like local support (0-100)",
    }


def infer_tree_nj(trimmed_faa: Path, tree_dir: Path, seed: int = 42) -> Dict[str, Any]:
    """Neighbor-Joining tree with 1000 bootstrap replicates via R phangorn/ape."""
    treefile = tree_dir / "nj.treefile"
    r_code = f"""
    suppressPackageStartupMessages({{ library(ape); library(phangorn) }})
    set.seed({seed})
    aln <- read.phyDat("{str(trimmed_faa)}", format="fasta", type="AA")
    dm <- dist.ml(aln, model="JTT")
    tr <- nj(dm)
    tr$edge.length[tr$edge.length < 0] <- 0
    bs_trees <- bootstrap.phyDat(aln, FUN=function(x) nj(dist.ml(x, model="JTT")), bs=1000)
    tr_bs <- plotBS(tr, bs_trees, type="none")
    write.tree(tr_bs, file="{str(treefile)}")
    """
    run_cmd(["Rscript", "-e", r_code])
    return {
        "method": "Neighbor-Joining (NJ)",
        "best_model": "JTT distance",
        "treefile": str(treefile),
        "support_type": "Bootstrap(1000)",
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Stage 3: MSA, trimming, and 3-tree inference (Rooted + Unrooted)")
    parser.add_argument("--config", default=None, help="Path to config.yaml")
    parser.add_argument("--run-dir", required=True, help="Project run directory (after Stage 2)")
    parser.add_argument("--aligner", choices=["mafft", "muscle"], default=None, help="MSA tool override")
    parser.add_argument("--trimal-mode", choices=["automated1", "gappyout", "gt05", "none"], default=None)
    parser.add_argument("--domain-only", action="store_true", help="Align only defining Pfam domain regions")
    parser.add_argument("--method", choices=["iqtree", "nj", "fasttree"], default=None, help="Tree inference method")
    parser.add_argument("--rooting", choices=["midpoint", "outgroup"], default=None, help="Rooting method")
    parser.add_argument("--outgroup-ids", default="", help="Comma-separated tree_ids for outgroup rooting")
    parser.add_argument("--threads", type=int, default=None, help="CPU threads")
    parser.add_argument("--force", action="store_true", help="Overwrite existing tree outputs")
    args = parser.parse_args()

    cfg = load_config(args.config)
    threads = args.threads or cfg["environment"].get("default_threads", 8)
    aligner = args.aligner or cfg["alignment"].get("aligner", "mafft")
    trimal_mode = args.trimal_mode or cfg["alignment"].get("trimal_mode", "automated1")
    linsi_max = cfg["alignment"].get("linsi_max_seqs", 200)
    min_cols = cfg["alignment"].get("min_trimmed_cols", 30)
    method = args.method or cfg["tree"].get("method", "iqtree")
    rooting = args.rooting or cfg["tree"].get("rooting", "midpoint")
    min_taxa = cfg["tree"].get("min_taxa", 4)
    domain_only = args.domain_only or cfg["alignment"].get("domain_only", False)

    run_dir = Path(args.run_dir).resolve()
    fam_dir = run_dir / "02_family_id"
    fasta_dir = fam_dir / "fasta"
    msa_dir = run_dir / "03_msa"
    trees_dir = run_dir / "04_trees"
    msa_dir.mkdir(parents=True, exist_ok=True)
    trees_dir.mkdir(parents=True, exist_ok=True)

    gate2 = read_json(fam_dir / "gate2_summary.json")
    script_dir = Path(__file__).resolve().parent
    root_script = script_dir / "root_and_clade.R"

    msa_qc_rows = []
    tree_summary: Dict[str, Any] = {}

    for tkey, faa_name, tlabel in TREE_SPECS:
        in_faa = fasta_dir / faa_name
        tdir = trees_dir / tkey
        tdir.mkdir(parents=True, exist_ok=True)
        out_prefix = tdir / tkey

        n_seqs = sum(1 for _ in SeqIO.parse(str(in_faa), "fasta")) if in_faa.exists() else 0
        if n_seqs < min_taxa:
            log_info(f"Skipping {tkey}: only {n_seqs} taxa (< {min_taxa} required for phylogenetic inference).")
            tree_summary[tkey] = {"status": "skipped_too_few_taxa", "n_taxa": n_seqs, "label": tlabel}
            continue

        rooted_itol = Path(f"{out_prefix}_rooted_itol.nwk")
        unrooted_itol = Path(f"{out_prefix}_unrooted_itol.nwk")
        audit_json = Path(f"{out_prefix}_rooting_audit.json")

        if not args.force and rooted_itol.exists() and unrooted_itol.exists() and audit_json.exists():
            log_info(f"{tkey} already completed (use --force to rebuild); skipping.")
            tree_summary[tkey] = {
                "status": "reused",
                "n_taxa": n_seqs,
                "label": tlabel,
                "audit": read_json(audit_json),
            }
            continue

        log_info(f"=== Processing {tlabel} ({n_seqs} sequences) ===")
        msa_input = in_faa
        if domain_only:
            msa_input = msa_dir / f"{tkey}_domain_only.faa"
            extract_domain_only_fasta(in_faa, fam_dir / "all_domains.tsv", gate2.get("required_pfams", []), msa_input)

        aligned_faa = msa_dir / f"{tkey}_aligned.faa"
        trimmed_faa = msa_dir / f"{tkey}_trimmed.faa"

        msa_info = run_msa(msa_input, aligned_faa, aligner, linsi_max, threads)
        trim_info = run_trimal(aligned_faa, trimmed_faa, trimal_mode, min_cols)
        msa_qc_rows.append({"tree": tkey, "n_seqs": n_seqs, "aligner": msa_info["algorithm"], **trim_info})
        log_info(
            f"{tkey} MSA: {trim_info['raw_cols']} -> {trim_info['trimmed_cols']} cols "
            f"({trim_info['retained_pct']}% retained, mean identity {trim_info['mean_pairwise_identity_pct']}%)"
        )

        # Infer ML / NJ tree
        if method == "iqtree":
            inf_info = infer_tree_iqtree(trimmed_faa, tdir, cfg, threads)
        elif method == "fasttree":
            inf_info = infer_tree_fasttree(trimmed_faa, tdir)
        else:
            inf_info = infer_tree_nj(trimmed_faa, tdir, seed=cfg["tree"].get("seed", 42))

        log_info(f"{tkey} Tree inferred via {inf_info['method']} | Model: {inf_info['best_model']}")

        # Generate BOTH Unrooted & Bipartition-Safe Rooted Newick + Clade Assignments
        run_cmd(
            [
                "Rscript",
                str(root_script),
                "--treefile",
                inf_info["treefile"],
                "--out-prefix",
                str(out_prefix),
                "--rooting",
                rooting,
                "--outgroup",
                args.outgroup_ids,
                "--id-map",
                str(fam_dir / "id_mapping.tsv"),
                "--support-threshold",
                str(cfg["tree"].get("clade_support_threshold", 80.0)),
            ]
        )

        audit = read_json(audit_json)
        tree_summary[tkey] = {
            "status": "completed",
            "label": tlabel,
            "n_taxa": n_seqs,
            "domain_only": domain_only,
            "msa": {**msa_info, **trim_info},
            "inference": inf_info,
            "files": {
                "rooted_itol_nwk": str(rooted_itol),
                "rooted_dual_nwk": str(Path(f"{out_prefix}_rooted_dual_support.nwk")),
                "unrooted_itol_nwk": str(unrooted_itol),
                "unrooted_dual_nwk": str(Path(f"{out_prefix}_unrooted_dual_support.nwk")),
                "clade_assignment_tsv": str(Path(f"{out_prefix}_clade_assignment.tsv")),
            },
            "audit": audit,
        }

    if msa_qc_rows:
        pd.DataFrame(msa_qc_rows).to_csv(msa_dir / "msa_qc_summary.tsv", sep="\t", index=False)
    write_json(tree_summary, trees_dir / "trees_summary.json")
    log_info("Stage 3 complete for all trees (Rooted + Unrooted verified).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
