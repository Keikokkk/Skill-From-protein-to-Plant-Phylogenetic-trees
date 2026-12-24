#!/usr/bin/env python3
"""Unified CLI orchestrator for the plant phylogenetic trees (plant-phylogenetic-trees) skill."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List

from common import load_config, log_info, run_cmd


def script_path(name: str) -> str:
    return str(Path(__file__).resolve().parent / name)


def run_step(cmd: List[str]) -> None:
    proc = run_cmd(cmd, check=False, capture_output=False)
    if proc.returncode != 0:
        sys.exit(proc.returncode)


def main() -> int:
    parser = argparse.ArgumentParser(
        prog="pipeline.py",
        description="plant phylogenetic trees (V2.0) — End-to-End Plant Gene Family Phylogenetic Analysis",
    )
    parser.add_argument("--config", default=None, help="Path to config.yaml")
    sub = parser.add_subparsers(dest="command", required=True)

    # 0. preflight
    p0 = sub.add_parser("preflight", help="Check WSL tools, R/Python packages, and Arabidopsis/Pfam caches")
    p0.add_argument("--init-cache", action="store_true")
    p0.add_argument("--force-cache", action="store_true")
    p0.add_argument("--json", action="store_true")

    # 1. prepare (Stage 1 -> Gate 1)
    p1 = sub.add_parser("prepare", help="Stage 1: Resolve Query protein, Pfam domains, and deduplicate target proteome")
    p1.add_argument("--run-dir", required=True)
    p1.add_argument("--query-id", default=None)
    p1.add_argument("--query-fasta", default=None)
    p1.add_argument("--query-seq", default=None)
    p1.add_argument("--query-name", default=None)
    p1.add_argument("--target-proteome", default=None)
    p1.add_argument("--target-genome", default=None)
    p1.add_argument("--target-gff", default=None)
    p1.add_argument("--species-name", default="Target_species")
    p1.add_argument("--species-prefix", default="")
    p1.add_argument("--no-isoform-dedup", action="store_true")
    p1.add_argument("--threads", type=int, default=None)

    # 2. identify (Stage 2 -> Gate 2)
    p2 = sub.add_parser("identify", help="Stage 2: Identify Arabidopsis + Target species gene family members")
    p2.add_argument("--run-dir", required=True)
    p2.add_argument("--mode", choices=["dual", "blast-only"], default=None)
    p2.add_argument("--required-domains", default=None)
    p2.add_argument("--domain-policy", choices=["primary", "all"], default="primary")
    p2.add_argument("--min-domain-counts", default=None)
    p2.add_argument("--blast-evalue", type=float, default=None)
    p2.add_argument("--hmm-evalue", type=float, default=None)
    p2.add_argument("--min-domain-cov", type=float, default=None)
    p2.add_argument("--min-length", type=int, default=None)
    p2.add_argument("--keep-self-duplicate", action="store_true")
    p2.add_argument("--at-benchmark", default=None)
    p2.add_argument("--at-benchmark-policy", choices=["literature", "skill", "union"], default=None)
    p2.add_argument("--manual-include", default=None)
    p2.add_argument("--manual-exclude", default=None)
    p2.add_argument("--threads", type=int, default=None)

    # 3. execute (Stages 3 + 4 + 5 after Gate 2 approval)
    p3 = sub.add_parser("execute", help="Stages 3-5: Build 3 Rooted+Unrooted trees, render figures, export iTOL, report")
    p3.add_argument("--run-dir", required=True)
    p3.add_argument("--confirm", action="store_true", required=True, help="Explicit Gate 2 confirmation flag")
    p3.add_argument("--aligner", choices=["mafft", "muscle"], default=None)
    p3.add_argument("--trimal-mode", choices=["automated1", "gappyout", "gt05", "none"], default=None)
    p3.add_argument("--domain-only", action="store_true")
    p3.add_argument("--method", choices=["iqtree", "nj", "fasttree"], default=None)
    p3.add_argument("--rooting", choices=["midpoint", "outgroup"], default=None)
    p3.add_argument("--outgroup-ids", default="")
    p3.add_argument("--palette", default=None)
    p3.add_argument("--rect-max-tips", type=int, default=None)
    p3.add_argument("--layout-override", choices=["auto", "rectangular", "circular"], default="auto")
    p3.add_argument("--bs-min", type=float, default=None)
    p3.add_argument("--bs-alpha", type=float, default=None)
    p3.add_argument("--support-metric", choices=["ufboot", "both"], default=None)
    p3.add_argument("--threads", type=int, default=None)
    p3.add_argument("--force", action="store_true")

    # 4. restyle (Fast 5-10s re-rendering & iTOL regeneration without rebuilding trees)
    p4 = sub.add_parser("restyle", help="Fast re-rendering of figures, iTOL bundles, and report without rebuilding trees")
    p4.add_argument("--run-dir", required=True)
    p4.add_argument("--palette", default=None)
    p4.add_argument("--rect-max-tips", type=int, default=None)
    p4.add_argument("--layout-override", choices=["auto", "rectangular", "circular"], default="auto")
    p4.add_argument("--bs-min", type=float, default=None)
    p4.add_argument("--bs-alpha", type=float, default=None)
    p4.add_argument("--support-metric", choices=["ufboot", "both"], default=None)
    p4.add_argument("--dpi", type=int, default=None)

    # 5. validate (Re-run Gate 3 QA & report)
    p5 = sub.add_parser("validate", help="Re-run Gate 3 QA validation and regenerate HTML/MD reports")
    p5.add_argument("--run-dir", required=True)

    args = parser.parse_args()
    cfg = load_config(args.config)
    cfg_args = ["--config", args.config] if args.config else []

    if args.command == "preflight":
        cmd = [sys.executable, script_path("preflight.py"), *cfg_args]
        if args.init_cache:
            cmd.append("--init-cache")
        if args.force_cache:
            cmd.append("--force-cache")
        if args.json:
            cmd.append("--json")
        run_step(cmd)
        return 0

    if args.command == "prepare":
        cmd = [sys.executable, script_path("prepare_inputs.py"), *cfg_args, "--run-dir", args.run_dir]
        for flag, val in [
            ("--query-id", args.query_id),
            ("--query-fasta", args.query_fasta),
            ("--query-seq", args.query_seq),
            ("--query-name", args.query_name),
            ("--target-proteome", args.target_proteome),
            ("--target-genome", args.target_genome),
            ("--target-gff", args.target_gff),
            ("--species-name", args.species_name),
            ("--species-prefix", args.species_prefix),
            ("--threads", args.threads),
        ]:
            if val is not None and val != "":
                cmd.extend([flag, str(val)])
        if args.no_isoform_dedup:
            cmd.append("--no-isoform-dedup")
        run_step(cmd)
        return 0

    if args.command == "identify":
        cmd = [sys.executable, script_path("identify_family.py"), *cfg_args, "--run-dir", args.run_dir]
        for flag, val in [
            ("--mode", args.mode),
            ("--required-domains", args.required_domains),
            ("--domain-policy", args.domain_policy),
            ("--min-domain-counts", args.min_domain_counts),
            ("--blast-evalue", args.blast_evalue),
            ("--hmm-evalue", args.hmm_evalue),
            ("--min-domain-cov", args.min_domain_cov),
            ("--min-length", args.min_length),
            ("--at-benchmark", args.at_benchmark),
            ("--at-benchmark-policy", args.at_benchmark_policy),
            ("--manual-include", args.manual_include),
            ("--manual-exclude", args.manual_exclude),
            ("--threads", args.threads),
        ]:
            if val is not None and val != "":
                cmd.extend([flag, str(val)])
        if args.keep_self_duplicate:
            cmd.append("--keep-self-duplicate")
        run_step(cmd)
        return 0

    if args.command == "execute":
        # Stage 3: MSA + Trees (Rooted + Unrooted)
        cmd3 = [sys.executable, script_path("build_trees.py"), *cfg_args, "--run-dir", args.run_dir]
        for flag, val in [
            ("--aligner", args.aligner),
            ("--trimal-mode", args.trimal_mode),
            ("--method", args.method),
            ("--rooting", args.rooting),
            ("--outgroup-ids", args.outgroup_ids),
            ("--threads", args.threads),
        ]:
            if val is not None and val != "":
                cmd3.extend([flag, str(val)])
        if args.domain_only:
            cmd3.append("--domain-only")
        if args.force:
            cmd3.append("--force")
        run_step(cmd3)

        # Stage 4A: Publication figures
        palette = args.palette or cfg["visualization"].get("palette", "nature")
        rect_max = args.rect_max_tips if args.rect_max_tips is not None else cfg["visualization"].get("rect_max_tips", 20)
        bs_min = args.bs_min if args.bs_min is not None else cfg["visualization"].get("bootstrap_min_display", 50)
        bs_alpha = args.bs_alpha if args.bs_alpha is not None else cfg["visualization"].get("bootstrap_alpha", 0.70)
        sup_metric = args.support_metric or cfg["visualization"].get("support_metric", "ufboot")
        dpi = cfg["visualization"].get("dpi", 300)
        run_step(
            [
                "Rscript",
                script_path("plot_trees.R"),
                "--run-dir",
                args.run_dir,
                "--palette",
                palette,
                "--rect-max-tips",
                str(rect_max),
                "--layout-override",
                args.layout_override,
                "--bs-min",
                str(bs_min),
                "--bs-alpha",
                str(bs_alpha),
                "--support-metric",
                sup_metric,
                "--dpi",
                str(dpi),
            ]
        )

        # Stage 4B: iTOL bundles
        run_step(
            [
                sys.executable,
                script_path("export_itol.py"),
                *cfg_args,
                "--run-dir",
                args.run_dir,
                "--palette",
                palette,
            ]
        )

        # Stage 5: Gate 3 QA & Report
        run_step([sys.executable, script_path("build_report.py"), *cfg_args, "--run-dir", args.run_dir])
        return 0

    if args.command == "restyle":
        palette = args.palette or cfg["visualization"].get("palette", "nature")
        rect_max = args.rect_max_tips if args.rect_max_tips is not None else cfg["visualization"].get("rect_max_tips", 20)
        bs_min = args.bs_min if args.bs_min is not None else cfg["visualization"].get("bootstrap_min_display", 50)
        bs_alpha = args.bs_alpha if args.bs_alpha is not None else cfg["visualization"].get("bootstrap_alpha", 0.70)
        sup_metric = args.support_metric or cfg["visualization"].get("support_metric", "ufboot")
        dpi = args.dpi or cfg["visualization"].get("dpi", 300)
        run_step(
            [
                "Rscript",
                script_path("plot_trees.R"),
                "--run-dir",
                args.run_dir,
                "--palette",
                palette,
                "--rect-max-tips",
                str(rect_max),
                "--layout-override",
                args.layout_override,
                "--bs-min",
                str(bs_min),
                "--bs-alpha",
                str(bs_alpha),
                "--support-metric",
                sup_metric,
                "--dpi",
                str(dpi),
            ]
        )
        run_step(
            [
                sys.executable,
                script_path("export_itol.py"),
                *cfg_args,
                "--run-dir",
                args.run_dir,
                "--palette",
                palette,
            ]
        )
        run_step([sys.executable, script_path("build_report.py"), *cfg_args, "--run-dir", args.run_dir])
        return 0

    if args.command == "validate":
        run_step([sys.executable, script_path("build_report.py"), *cfg_args, "--run-dir", args.run_dir])
        return 0

    return 0


if __name__ == "__main__":
    sys.exit(main())
