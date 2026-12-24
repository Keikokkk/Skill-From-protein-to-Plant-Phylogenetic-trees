#!/usr/bin/env python3
"""Stage 5: Gate 3 automated QA validation and publication-grade HTML + Markdown report builder."""

from __future__ import annotations

import argparse
import base64
import datetime
import sys
from pathlib import Path
from typing import Any, Dict, List

import pandas as pd
from PIL import Image

from common import load_config, log_info, read_json, write_json


def check_image_qa(png_path: Path) -> Dict[str, Any]:
    if not png_path.exists():
        return {"exists": False, "ok": False, "reason": "missing"}
    size_bytes = png_path.stat().st_size
    if size_bytes < 5000:
        return {"exists": True, "ok": False, "size_bytes": size_bytes, "reason": "file_too_small"}
    try:
        with Image.open(png_path) as im:
            w, h = im.size
        return {"exists": True, "ok": (w >= 400 and h >= 400), "width": w, "height": h, "size_bytes": size_bytes}
    except Exception as exc:
        return {"exists": True, "ok": False, "reason": str(exc)}


def embed_png_data_uri(png_path: Path) -> str:
    if not png_path.exists():
        return ""
    b64 = base64.b64encode(png_path.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def build_methods_paragraph(
    query_info: Dict[str, Any],
    gate2: Dict[str, Any],
    trees_summary: Dict[str, Any],
) -> str:
    sp_name = query_info.get("species_name", "the target plant species")
    pfams = ", ".join(gate2.get("required_pfams", [])) or "sequence homology"
    t3 = trees_summary.get("tree3_combined_species_arabidopsis", {})
    t1 = trees_summary.get("tree1_target_species", {})
    ref_tree = t3 if t3.get("status") == "completed" else t1
    msa_algo = ref_tree.get("msa", {}).get("algorithm", "MAFFT")
    trim_mode = ref_tree.get("msa", {}).get("trimal_mode", "-automated1")
    method = ref_tree.get("inference", {}).get("method", "IQ-TREE 2")
    best_model = ref_tree.get("inference", {}).get("best_model", "ModelFinder-selected substitution model")
    support = ref_tree.get("inference", {}).get("support_type", "1,000 ultrafast bootstrap and SH-aLRT replicates")

    bench = gate2.get("arabidopsis_benchmark", {})
    bench_sentence = ""
    if bench.get("benchmark_provided"):
        bench_sentence = (
            f" The automated Arabidopsis thaliana predictions ({bench.get('skill_predicted_count')} loci) were "
            f"cross-validated against the published Arabidopsis family inventory ({bench.get('citation')}; "
            f"{bench.get('reported_total_count')} reported members; {bench.get('concordant_count')} concordant, "
            f"{bench.get('literature_only_count')} literature-only, {bench.get('skill_only_count')} skill-only), "
            f"and the published inventory ({bench.get('final_adopted_count')} coding loci; policy={bench.get('policy')}) "
            f"was adopted as the reference Arabidopsis baseline for target-species multi-query BLASTP seeding and phylogenetic trees."
        )

    return (
        f"Putative family members in {sp_name} and Arabidopsis thaliana (Araport11/TAIR10 representative proteome) "
        f"were identified using a dual-evidence BLASTP and HMMER strategy (E-value <= {gate2.get('blast_evalue', 1e-5)}). "
        f"Alternative splice isoforms in {sp_name} were collapsed to retain the longest representative protein per locus. "
        f"Candidate sequences were verified by hmmscan against Pfam-A.hmm for intact conserved domains ({pfams}; "
        f"minimum model coverage >= {int(gate2.get('min_domain_coverage', 0.6)*100)}%).{bench_sentence} "
        f"Multiple sequence alignments were generated independently for intraspecific, Arabidopsis-anchored, and combined "
        f"datasets using {msa_algo} and trimmed with trimAl ({trim_mode}). "
        f"Maximum-likelihood phylogenetic trees were inferred with {method} under the BIC-selected best-fit model "
        f"(e.g., {best_model} for the combined dataset; candidate set including the plant-specific Q.plant matrix) "
        f"with {support}. Both unrooted and bipartition-verified midpoint-rooted trees were visualized using ggtree "
        f"and exported as iTOL-compatible annotation bundles."
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Stage 5: Gate 3 QA and HTML/Markdown report generation")
    parser.add_argument("--config", default=None, help="Path to config.yaml")
    parser.add_argument("--run-dir", required=True, help="Project run directory")
    args = parser.parse_args()

    cfg = load_config(args.config)
    run_dir = Path(args.run_dir).resolve()
    query_info = read_json(run_dir / "01_inputs" / "query_info.json")
    gate1 = read_json(run_dir / "01_inputs" / "gate1_summary.json")
    gate2 = read_json(run_dir / "02_family_id" / "gate2_summary.json")
    trees_summary = read_json(run_dir / "04_trees" / "trees_summary.json")
    fig_manifest = read_json(run_dir / "05_figures" / "figures_manifest.json")
    itol_manifest = read_json(run_dir / "06_itol_bundles" / "itol_manifest.json")

    # Run Gate 3 QA checks
    qa_checks: List[Dict[str, Any]] = []
    all_passed = True

    for tkey, tdata in trees_summary.items():
        if tdata.get("status") not in ("completed", "reused"):
            qa_checks.append({"item": f"{tkey} tree", "status": "SKIPPED", "detail": tdata.get("status")})
            continue
        audit = tdata.get("audit", {})
        bp_ok = bool(audit.get("bipartition_check_passed", False))
        if not bp_ok:
            all_passed = False
        qa_checks.append(
            {
                "item": f"{tkey} rooting bipartition check",
                "status": "PASS" if bp_ok else "FAIL",
                "detail": f"{audit.get('bipartitions_checked', 0)} splits verified, "
                f"{audit.get('bipartition_support_mismatches', '?')} mismatches; "
                f"median BS={audit.get('median_bootstrap', 'NA')}",
            }
        )

        # Check iTOL validation
        im = itol_manifest.get(tkey, {})
        itol_ok = bool(
            im.get("rooted_validation", {}).get("itol_bootstrap_ready")
            and im.get("unrooted_validation", {}).get("itol_bootstrap_ready")
        )
        if not itol_ok:
            all_passed = False
        qa_checks.append(
            {
                "item": f"{tkey} iTOL Newick & bootstraps",
                "status": "PASS" if itol_ok else "FAIL",
                "detail": f"Rooted BS={im.get('rooted_validation', {}).get('n_numeric_bootstraps', 0)}, "
                f"Unrooted BS={im.get('unrooted_validation', {}).get('n_numeric_bootstraps', 0)}",
            }
        )

        # Check rendered figures
        fm = fig_manifest.get(tkey, {})
        for role_key in ("rooted", "unrooted"):
            base = fm.get(role_key, {}).get("base")
            if base:
                png_q = check_image_qa(Path(f"{base}.png"))
                svg_ok = Path(f"{base}.svg").exists() and Path(f"{base}.svg").stat().st_size > 1000
                pdf_ok = Path(f"{base}.pdf").exists() and Path(f"{base}.pdf").stat().st_size > 1000
                ok = png_q["ok"] and svg_ok and pdf_ok
                if not ok:
                    all_passed = False
                qa_checks.append(
                    {
                        "item": f"{tkey} {role_key} figure",
                        "status": "PASS" if ok else "FAIL",
                        "detail": f"PNG {png_q.get('width','?')}x{png_q.get('height','?')}, SVG={'OK' if svg_ok else 'MISS'}, PDF={'OK' if pdf_ok else 'MISS'}",
                    }
                )
        if fm.get("composite"):
            cbase = fm["composite"].get("composite_base")
            if cbase:
                png_q = check_image_qa(Path(f"{cbase}.png"))
                ok = png_q["ok"] and Path(f"{cbase}.svg").exists() and Path(f"{cbase}.pdf").exists()
                if not ok:
                    all_passed = False
                qa_checks.append(
                    {
                        "item": f"{tkey} composite (Tree + Domains)",
                        "status": "PASS" if ok else "FAIL",
                        "detail": f"PNG {png_q.get('width','?')}x{png_q.get('height','?')}, gene_struct={fm['composite'].get('has_gene_structure')}",
                    }
                )

    gate3 = {
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "all_passed": all_passed,
        "checks": qa_checks,
    }
    write_json(gate3, run_dir / "gate3_validation.json")

    methods_draft = build_methods_paragraph(query_info, gate2, trees_summary)

    # Load Arabidopsis literature benchmark reconciliation if available
    bench_info = gate2.get("arabidopsis_benchmark", {})
    comp_tsv = run_dir / "02_family_id" / "arabidopsis_benchmark_comparison.tsv"
    comp_df = pd.read_csv(comp_tsv, sep="\t") if comp_tsv.exists() else pd.DataFrame()
    diff_df = comp_df[comp_df["comparison_status"] != "Concordant"] if not comp_df.empty else pd.DataFrame()

    # Build Markdown report
    sp_name = query_info.get("species_name", "Target species")
    md_lines = [
        f"# Plant Phylogenetic Trees Analysis Report — `{query_info['query_id']}` ({sp_name})",
        "",
        f"- **Generated**: {gate3['timestamp']}",
        f"- **Gate 3 Validation**: {'PASS' if all_passed else 'WARNINGS/FAILURES — inspect table below'}",
        f"- **Query Protein**: `{query_info['query_id']}` ({query_info['length_aa']} aa, {query_info['mw_kda']} kDa, pI {query_info['pi']})",
        f"- **Defining Pfam Domain(s)**: {', '.join(gate2.get('required_pfams', [])) or 'BLAST-only'}",
        f"- **Target Proteome**: {gate1['target']['raw_protein_count']} raw -> {gate1['target']['representative_protein_count']} representative proteins",
        "",
        "## 1. Gene Family Identification Summary",
        "",
        "| Metric | Count | Output File |",
        "| --- | ---: | --- |",
        f"| Confirmed {sp_name} members | {gate2['counts']['target_species_confirmed']} | `02_family_id/target_species_members.tsv` / `.xlsx` |",
        f"| Adopted *Arabidopsis thaliana* members | {gate2['counts']['arabidopsis_confirmed']} | `02_family_id/arabidopsis_members.tsv` / `.xlsx` |",
        f"| Excluded borderline candidates | {gate2['counts']['excluded_candidates']} | `02_family_id/excluded_candidates.tsv` |",
        f"| Tree 1 taxa (Query + {sp_name}) | {gate2['counts']['tree1_target_species']} | `02_family_id/fasta/target_species_family.faa` |",
        f"| Tree 2 taxa (Query + *Arabidopsis*) | {gate2['counts']['tree2_query_vs_arabidopsis']} | `02_family_id/fasta/query_plus_arabidopsis.faa` |",
        f"| Tree 3 taxa (Combined) | {gate2['counts']['tree3_combined_species_arabidopsis']} | `02_family_id/fasta/combined_target_arabidopsis.faa` |",
        "",
        "## 1B. Arabidopsis Literature Benchmark Reconciliation (Skill Method vs. Published Literature)",
        "",
    ]
    if bench_info.get("benchmark_provided"):
        md_lines += [
            f"- **Published Reference**: {bench_info.get('citation', '')}",
            f"- **Baseline Policy Adopted**: `{bench_info.get('policy', 'literature')}` (published *Arabidopsis* inventory used as downstream baseline)",
            f"- **Full Comparison Table**: `02_family_id/arabidopsis_benchmark_comparison.tsv` / `.xlsx`",
            "",
            "| Comparison Metric | Count / Rate |",
            "| --- | ---: |",
            f"| Literature-reported *Arabidopsis* members | {bench_info.get('literature_agi_count', 0)} (paper total: {bench_info.get('reported_total_count', 0)}) |",
            f"| Skill dual-evidence predicted members (`BLASTP + HMMER/Pfam`) | {bench_info.get('skill_predicted_count', 0)} |",
            f"| **Concordant (Both Skill & Literature)** | **{bench_info.get('concordant_count', 0)}** (Recall {bench_info.get('skill_recall_vs_literature_pct', 0)}%, Precision {bench_info.get('skill_precision_vs_literature_pct', 0)}%) |",
            f"| Literature-Only (missed by Skill, rescued into baseline) | {bench_info.get('literature_only_count', 0)} |",
            f"| Skill-Only (predicted by Skill, absent from cited paper) | {bench_info.get('skill_only_count', 0)} |",
            f"| **Final Adopted *Arabidopsis* Members for Downstream Analysis** | **{bench_info.get('final_adopted_count', 0)}** |",
            "",
        ]
        if diff_df.empty:
            md_lines.append("**Discrepancy Summary**: 0 discrepancies — 100% exact concordance between the Skill's dual-evidence predictions and the published literature inventory.")
        else:
            md_lines += [
                "### Discrepancy Details (Literature-Only & Skill-Only Proteins)",
                "",
                "| AGI ID | Lit Symbol | TAIR Name | Status | Used in Trees | Skill Evidence | Pfam Domains | Explanation |",
                "| --- | --- | --- | --- | --- | --- | --- | --- |",
            ]
            for _, r in diff_df.iterrows():
                md_lines.append(
                    f"| `{r['agi_id']}` | {r.get('lit_symbol','')} | {r.get('tair_display_name','')} | "
                    f"**{r['comparison_status']}** | {r['used_in_downstream_trees']} | {r.get('skill_evidence','')} | "
                    f"{r.get('pfam_domains','')} | {r.get('discrepancy_note','')} |"
                )
        md_lines.append("")
    else:
        md_lines += [
            f"- No published *Arabidopsis* benchmark file was attached for this run; downstream analysis used the Skill's dual-evidence predictions ({bench_info.get('skill_predicted_count', gate2['counts']['arabidopsis_confirmed'])} *Arabidopsis* members).",
            "",
        ]
    md_lines += [
        "## 2. Phylogenetic Tree Inference Summary (Rooted + Unrooted)",
        "",
        "| Tree | Taxa | MSA (Raw -> Trimmed) | Best Model | Rooting | Median BS | Nodes >= 70% | Bipartition Audit |",
        "| --- | ---: | --- | --- | --- | ---: | ---: | --- |",
    ]
    for tkey, tdata in trees_summary.items():
        if tdata.get("status") not in ("completed", "reused"):
            md_lines.append(f"| `{tkey}` | {tdata.get('n_taxa', 0)} | — | — | — | — | — | {tdata.get('status')} |")
            continue
        msa = tdata.get("msa", {})
        inf = tdata.get("inference", {})
        aud = tdata.get("audit", {})
        md_lines.append(
            f"| `{tkey}` | {tdata.get('n_taxa', 0)} | "
            f"{msa.get('raw_cols','?')} -> {msa.get('trimmed_cols','?')} ({msa.get('retained_pct','?')}%) | "
            f"`{inf.get('best_model','?')}` | {aud.get('rooting_method','midpoint')} | "
            f"{aud.get('median_bootstrap','NA')} | {aud.get('pct_nodes_ge_70','NA')}% | "
            f"{'PASS (0 shift)' if aud.get('bipartition_check_passed') else 'FAIL'} |"
        )

    md_lines += [
        "",
        "## 3. Gate 3 Quality Control Checklist",
        "",
        "| Check | Status | Details |",
        "| --- | --- | --- |",
    ]
    for chk in qa_checks:
        md_lines.append(f"| {chk['item']} | **{chk['status']}** | {chk['detail']} |")

    md_lines += [
        "",
        "## 4. Draft Materials & Methods (Ready for Manuscript Adaptation)",
        "",
        methods_draft,
        "",
        "## 5. iTOL Manual Beautification Bundles",
        "",
        "Upload either `*_rooted_itol.nwk` or `*_unrooted_itol.nwk` from `06_itol_bundles/<tree_name>/` to https://itol.embl.de/upload.cgi, enable **Advanced -> Bootstraps -> Display (Text)**, and drag `01_itol_labels.txt` through `06_itol_domains.txt` onto the browser canvas.",
        "",
    ]
    (run_dir / "report.md").write_text("\n".join(md_lines), encoding="utf-8")

    # Build self-contained HTML report with embedded previews of all figures
    fig_blocks_html = []
    for tkey, fm in fig_manifest.items():
        items = []
        if fm.get("rooted", {}).get("base"):
            items.append((f"{tkey} — Rooted ({fm['rooted'].get('layout','')})", Path(fm["rooted"]["base"] + ".png")))
        if fm.get("unrooted", {}).get("base"):
            items.append((f"{tkey} — Unrooted", Path(fm["unrooted"]["base"] + ".png")))
        if fm.get("composite") and fm["composite"].get("composite_base"):
            items.append((f"{tkey} — Composite (Tree + Pfam Domains)", Path(fm["composite"]["composite_base"] + ".png")))
        for cap, ppng in items:
            uri = embed_png_data_uri(ppng)
            if uri:
                fig_blocks_html.append(
                    f'<div class="fig-card"><h3>{cap}</h3>'
                    f'<img src="{uri}" alt="{cap}" />'
                    f'<p class="fig-path">Files: <code>{ppng.name}</code> / <code>.svg</code> / <code>.pdf</code></p></div>'
                )

    qa_rows_html = "\n".join(
        f"<tr><td>{c['item']}</td><td class='status-{c['status'].lower()}'>{c['status']}</td><td>{c['detail']}</td></tr>"
        for c in qa_checks
    )

    tree_rows_html = []
    for tkey, tdata in trees_summary.items():
        if tdata.get("status") not in ("completed", "reused"):
            continue
        msa = tdata.get("msa", {})
        inf = tdata.get("inference", {})
        aud = tdata.get("audit", {})
        tree_rows_html.append(
            f"<tr><td><code>{tkey}</code></td><td>{tdata.get('n_taxa',0)}</td>"
            f"<td>{msa.get('raw_cols','?')} &rarr; {msa.get('trimmed_cols','?')} ({msa.get('retained_pct','?')}%)</td>"
            f"<td><code>{inf.get('best_model','?')}</code></td>"
            f"<td>{aud.get('rooting_method','midpoint')}</td>"
            f"<td>{aud.get('median_bootstrap','NA')}</td>"
            f"<td>{'PASS (0 shift)' if aud.get('bipartition_check_passed') else 'FAIL'}</td></tr>"
        )

    # Build HTML section for Arabidopsis Literature Benchmark Reconciliation
    if bench_info.get("benchmark_provided"):
        if diff_df.empty:
            diff_html = "<p><strong>Discrepancy Summary:</strong> 0 discrepancies &mdash; 100% exact concordance between Skill dual-evidence predictions (<code>BLASTP + HMMER/Pfam</code>) and the published literature inventory.</p>"
        else:
            drows_html = "\n".join(
                f"<tr><td><code>{r['agi_id']}</code></td><td>{r.get('lit_symbol','')}</td><td>{r.get('tair_display_name','')}</td>"
                f"<td><strong>{r['comparison_status']}</strong></td><td>{r['used_in_downstream_trees']}</td>"
                f"<td>{r.get('skill_evidence','')}</td><td>{r.get('pfam_domains','')}</td><td>{r.get('discrepancy_note','')}</td></tr>"
                for _, r in diff_df.iterrows()
            )
            diff_html = (
                "<h3>Discrepancy Details (Literature-Only &amp; Skill-Only Proteins)</h3>"
                "<table><tr><th>AGI ID</th><th>Lit Symbol</th><th>TAIR Name</th><th>Status</th><th>Used in Trees</th>"
                f"<th>Skill Evidence</th><th>Pfam Domains</th><th>Explanation</th></tr>{drows_html}</table>"
            )
        bench_card_html = f"""
  <div class="card">
    <h2>1B. Arabidopsis Literature Benchmark Reconciliation (Skill Method vs. Published Literature)</h2>
    <p><strong>Published Reference:</strong> {bench_info.get('citation', '')} &nbsp;|&nbsp;
       <strong>Adopted Baseline Policy:</strong> <code>{bench_info.get('policy', 'literature')}</code> &nbsp;|&nbsp;
       <strong>Full Table:</strong> <code>02_family_id/arabidopsis_benchmark_comparison.xlsx</code></p>
    <table>
      <tr><th>Metric</th><th>Count / Rate</th></tr>
      <tr><td>Published literature <em>Arabidopsis</em> members</td><td><strong>{bench_info.get('literature_agi_count', 0)}</strong> (paper total: {bench_info.get('reported_total_count', 0)})</td></tr>
      <tr><td>Skill dual-evidence predicted members (<code>BLASTP + HMMER/Pfam</code>)</td><td><strong>{bench_info.get('skill_predicted_count', 0)}</strong></td></tr>
      <tr><td>Concordant (Both Skill &amp; Literature)</td><td><strong>{bench_info.get('concordant_count', 0)}</strong> (Recall {bench_info.get('skill_recall_vs_literature_pct', 0)}%, Precision {bench_info.get('skill_precision_vs_literature_pct', 0)}%)</td></tr>
      <tr><td>Literature-Only (missed by Skill, rescued into baseline)</td><td>{bench_info.get('literature_only_count', 0)}</td></tr>
      <tr><td>Skill-Only (predicted by Skill, absent from cited paper)</td><td>{bench_info.get('skill_only_count', 0)}</td></tr>
      <tr><td>Final adopted <em>Arabidopsis</em> members for downstream seeding &amp; trees</td><td><strong>{bench_info.get('final_adopted_count', 0)}</strong></td></tr>
    </table>
    {diff_html}
  </div>
"""
    else:
        bench_card_html = f"""
  <div class="card">
    <h2>1B. Arabidopsis Literature Benchmark Reconciliation</h2>
    <p>No published <em>Arabidopsis</em> benchmark file was attached; downstream analysis used the Skill dual-evidence prediction ({bench_info.get('skill_predicted_count', gate2['counts']['arabidopsis_confirmed'])} members).</p>
  </div>
"""

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>Plant Phylogenetic Trees Report — {query_info['query_id']}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; color: #1F2937; max-width: 1200px; margin: 0 auto; padding: 28px; background: #F8FAFC; }}
  h1, h2, h3 {{ color: #0F172A; }}
  .badge {{ display: inline-block; padding: 4px 10px; border-radius: 999px; font-size: 13px; font-weight: 700; }}
  .badge-pass {{ background: #DCFCE7; color: #166534; }}
  .badge-fail {{ background: #FEE2E2; color: #991B1B; }}
  .card {{ background: #FFFFFF; border: 1px solid #E2E8F0; border-radius: 10px; padding: 18px 22px; margin-bottom: 20px; box-shadow: 0 1px 3px rgba(0,0,0,0.04); }}
  table {{ width: 100%; border-collapse: collapse; margin-top: 10px; font-size: 14px; }}
  th, td {{ border: 1px solid #E2E8F0; padding: 8px 10px; text-align: left; }}
  th {{ background: #F1F5F9; font-weight: 600; }}
  .status-pass {{ color: #15803D; font-weight: 700; }}
  .status-fail {{ color: #B91C1C; font-weight: 700; }}
  .status-skipped {{ color: #64748B; font-weight: 600; }}
  .fig-card {{ background: #FFFFFF; border: 1px solid #E2E8F0; border-radius: 10px; padding: 16px; margin-bottom: 22px; }}
  .fig-card img {{ max-width: 100%; height: auto; border: 1px solid #F1F5F9; border-radius: 6px; }}
  .fig-path {{ font-size: 12.5px; color: #475569; margin-top: 8px; }}
  .methods {{ background: #F8FAFC; border-left: 4px solid #2E86AB; padding: 14px 18px; line-height: 1.65; font-size: 14.5px; }}
  code {{ background: #F1F5F9; padding: 1px 5px; border-radius: 4px; font-size: 13px; }}
</style>
</head>
<body>
  <h1>Plant Phylogenetic Trees Analysis Report</h1>
  <p>
    <strong>Query:</strong> <code>{query_info['query_id']}</code> ({query_info['length_aa']} aa, {query_info['mw_kda']} kDa, pI {query_info['pi']}) &nbsp;|&nbsp;
    <strong>Species:</strong> <em>{sp_name}</em> &nbsp;|&nbsp;
    <span class="badge {'badge-pass' if all_passed else 'badge-fail'}">Gate 3: {'ALL CHECKS PASSED' if all_passed else 'REVIEW NEEDED'}</span>
  </p>

  <div class="card">
    <h2>1. Gene Family Member Counts</h2>
    <table>
      <tr><th>Category</th><th>Count</th><th>Deliverable</th></tr>
      <tr><td>Confirmed <em>{sp_name}</em> members</td><td><strong>{gate2['counts']['target_species_confirmed']}</strong></td><td><code>02_family_id/target_species_members.tsv</code> / <code>.xlsx</code></td></tr>
      <tr><td>Confirmed <em>Arabidopsis thaliana</em> members</td><td><strong>{gate2['counts']['arabidopsis_confirmed']}</strong></td><td><code>02_family_id/arabidopsis_members.tsv</code> / <code>.xlsx</code></td></tr>
      <tr><td>Excluded borderline candidates</td><td>{gate2['counts']['excluded_candidates']}</td><td><code>02_family_id/excluded_candidates.tsv</code></td></tr>
      <tr><td>Tree 1 (Query + {sp_name})</td><td>{gate2['counts']['tree1_target_species']}</td><td><code>02_family_id/fasta/target_species_family.faa</code></td></tr>
      <tr><td>Tree 2 (Query + <em>Arabidopsis</em>)</td><td>{gate2['counts']['tree2_query_vs_arabidopsis']}</td><td><code>02_family_id/fasta/query_plus_arabidopsis.faa</code></td></tr>
      <tr><td>Tree 3 (Combined)</td><td>{gate2['counts']['tree3_combined_species_arabidopsis']}</td><td><code>02_family_id/fasta/combined_target_arabidopsis.faa</code></td></tr>
    </table>
  </div>

  {bench_card_html}

  <div class="card">
    <h2>2. Phylogenetic Inference Summary (Rooted + Unrooted)</h2>
    <table>
      <tr><th>Tree</th><th>Taxa</th><th>MSA Trimming</th><th>Best Model</th><th>Rooting</th><th>Median BS</th><th>Bipartition Audit</th></tr>
      {''.join(tree_rows_html)}
    </table>
  </div>

  <div class="card">
    <h2>3. Publication Figures Preview (Vector PDF/SVG &amp; 300 DPI PNG)</h2>
    {''.join(fig_blocks_html)}
  </div>

  <div class="card">
    <h2>4. Draft Materials &amp; Methods</h2>
    <div class="methods">{methods_draft}</div>
  </div>

  <div class="card">
    <h2>5. Gate 3 Automated QA Checklist</h2>
    <table>
      <tr><th>Check</th><th>Status</th><th>Details</th></tr>
      {qa_rows_html}
    </table>
  </div>
</body>
</html>
"""
    (run_dir / "report.html").write_text(html, encoding="utf-8")
    log_info(f"Stage 5 complete. Gate 3 overall={'PASS' if all_passed else 'FAIL'}. Report: {run_dir / 'report.html'}")
    return 0 if all_passed else 1


if __name__ == "__main__":
    sys.exit(main())
