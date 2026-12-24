#!/usr/bin/env python3
"""Stage 4B: Export validated iTOL v6/v7 drag-and-drop manual beautification bundles for all 3 trees."""

from __future__ import annotations

import argparse
import shutil
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List

import pandas as pd
from Bio import Phylo

from common import load_config, log_info, read_json, write_json

PALETTES = {
    "nature": ["#4E79A7", "#59A14F", "#F28E2B", "#B07AA1", "#76B7B2", "#E15759", "#EDC948", "#9C755F", "#FF9DA7", "#BAB0AC"],
    "morandi": ["#6B8E9B", "#8DA399", "#C5A880", "#A68BA5", "#7FA6A6", "#C07A72", "#B5B289", "#8E7F76", "#B39398", "#9AA5B1"],
    "okabe-ito": ["#0072B2", "#009E73", "#E69F00", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#999999", "#332288", "#882255"],
    "pastel": ["#7AA6C2", "#88C999", "#F4B886", "#C39BD3", "#85C1E9", "#F1948A", "#F7DC6F", "#BFC9CA", "#D7BDE2", "#A3E4D7"],
}

DOMAIN_COLORS = ["#2A9D8F", "#E9C46A", "#E76F51", "#457B9D", "#8E7DBE", "#F4A261", "#6D597A", "#52B788"]

TREE_KEYS = [
    "tree1_target_species",
    "tree2_query_vs_arabidopsis",
    "tree3_combined_species_arabidopsis",
]


def validate_itol_newick(nwk_path: Path) -> Dict[str, Any]:
    """Validate that a Newick file parses cleanly and contains numeric 0-100 bootstrap values."""
    tree = Phylo.read(str(nwk_path), "newick")
    tips = [t.name for t in tree.get_terminals()]
    supports = []
    non_numeric = []
    for clade in tree.get_nonterminals():
        if clade.confidence is not None:
            supports.append(float(clade.confidence))
        elif clade.name:
            try:
                supports.append(float(clade.name))
            except ValueError:
                non_numeric.append(clade.name)
    out_of_range = [v for v in supports if v < 0 or v > 100]
    return {
        "valid_newick": len(tips) >= 4,
        "n_tips": len(tips),
        "n_numeric_bootstraps": len(supports),
        "non_numeric_labels": non_numeric,
        "out_of_range_values": out_of_range,
        "itol_bootstrap_ready": len(tips) >= 4 and len(non_numeric) == 0 and len(out_of_range) == 0,
    }


def export_bundle_for_tree(
    tkey: str,
    trees_dir: Path,
    itol_root: Path,
    id_df: pd.DataFrame,
    dom_df: pd.DataFrame,
    palette_name: str,
    sp_name: str,
) -> Dict[str, Any]:
    tdir = trees_dir / tkey
    rt_itol = tdir / f"{tkey}_rooted_itol.nwk"
    un_itol = tdir / f"{tkey}_unrooted_itol.nwk"
    rt_dual = tdir / f"{tkey}_rooted_dual_support.nwk"
    un_dual = tdir / f"{tkey}_unrooted_dual_support.nwk"
    clade_tsv = tdir / f"{tkey}_clade_assignment.tsv"

    if not rt_itol.exists() or not un_itol.exists():
        return {"status": "skipped"}

    bdir = itol_root / tkey
    bdir.mkdir(parents=True, exist_ok=True)

    # Copy both Rooted and Unrooted iTOL-optimized Newick files (+ dual-support archival copies)
    for src in (rt_itol, un_itol, rt_dual, un_dual):
        if src.exists():
            shutil.copyfile(src, bdir / src.name)

    val_rt = validate_itol_newick(bdir / rt_itol.name)
    val_un = validate_itol_newick(bdir / un_itol.name)

    clade_df = pd.read_csv(clade_tsv, sep="\t")
    tips = list(clade_df["tree_id"].astype(str))
    tip_set = set(tips)

    sub_map = id_df[id_df["tree_id"].isin(tip_set)].copy()
    sub_map = sub_map.set_index("tree_id")

    pal = PALETTES.get(palette_name, PALETTES["nature"])
    unique_clades = list(dict.fromkeys(clade_df["clade"].astype(str)))
    clade_color = {c: pal[i % len(pal)] for i, c in enumerate(unique_clades)}

    # 1. 01_itol_labels.txt (LABELS)
    lines_labels = [
        "LABELS",
        "SEPARATOR TAB",
        "DATA",
    ]
    for tid in tips:
        disp = str(sub_map.loc[tid, "display_label"]) if tid in sub_map.index else tid
        lines_labels.append(f"{tid}\t{disp}")
    (bdir / "01_itol_labels.txt").write_text("\n".join(lines_labels) + "\n", encoding="utf-8")

    # 2. 02_itol_clade_colors.txt (TREE_COLORS: range + clade)
    lines_clade = [
        "TREE_COLORS",
        "SEPARATOR TAB",
        "DATA",
    ]
    clade_to_tips: Dict[str, List[str]] = defaultdict(list)
    for _, row in clade_df.iterrows():
        clade_to_tips[str(row["clade"])].append(str(row["tree_id"]))

    for cname, ctips in clade_to_tips.items():
        col = clade_color[cname]
        if len(ctips) >= 2:
            # Pair first & last tip of clade -> iTOL resolves their exact MRCA node automatically!
            node_spec = f"{ctips[0]}|{ctips[-1]}"
            lines_clade.append(f"{node_spec}\trange\t{col}\t{cname}")
            lines_clade.append(f"{node_spec}\tclade\t{col}\tnormal\t1.5")
        else:
            lines_clade.append(f"{ctips[0]}\trange\t{col}\t{cname}")
            lines_clade.append(f"{ctips[0]}\tbranch\t{col}\tnormal\t1.5")
    (bdir / "02_itol_clade_colors.txt").write_text("\n".join(lines_clade) + "\n", encoding="utf-8")

    # 3. 03_itol_label_styles.txt (TREE_COLORS: label styling + Query bold highlight)
    lines_lstyle = [
        "TREE_COLORS",
        "SEPARATOR TAB",
        "DATA",
    ]
    for tid in tips:
        sgrp = str(sub_map.loc[tid, "species_group"]) if tid in sub_map.index else "Target"
        if sgrp == "Query":
            lines_lstyle.append(f"{tid}\tlabel\t#C1121F\tbold\t1.15")
            lines_lstyle.append(f"{tid}\tlabel_background\t#FDE2E4")
        elif sgrp == "Arabidopsis":
            lines_lstyle.append(f"{tid}\tlabel\t#2D6A4F\tnormal\t1.0")
        else:
            lines_lstyle.append(f"{tid}\tlabel\t#1D3557\tnormal\t1.0")
    (bdir / "03_itol_label_styles.txt").write_text("\n".join(lines_lstyle) + "\n", encoding="utf-8")

    # 4. 04_itol_species_symbols.txt (DATASET_SYMBOL)
    lines_sym = [
        "DATASET_SYMBOL",
        "SEPARATOR TAB",
        "DATASET_LABEL\tSpecies_and_Query",
        "COLOR\t#2E86AB",
        "MAXIMUM_SIZE\t10",
        "LEGEND_TITLE\tTaxon / Role",
        "LEGEND_SHAPES\t2\t5\t3",
        "LEGEND_COLORS\t#2E86AB\t#52B788\t#E63946",
        f"LEGEND_LABELS\t{sp_name}\tArabidopsis thaliana\tQuery Protein",
        "DATA",
    ]
    # iTOL shapes: 2=circle, 5=left-pointing triangle, 3=star
    for tid in tips:
        sgrp = str(sub_map.loc[tid, "species_group"]) if tid in sub_map.index else "Target"
        if sgrp == "Query":
            lines_sym.append(f"{tid}\t3\t10\t#E63946\t1\t1\tQuery")
        elif sgrp == "Arabidopsis":
            lines_sym.append(f"{tid}\t5\t7\t#52B788\t1\t1\tArabidopsis")
        else:
            lines_sym.append(f"{tid}\t2\t7\t#2E86AB\t1\t1\t{sp_name}")
    (bdir / "04_itol_species_symbols.txt").write_text("\n".join(lines_sym) + "\n", encoding="utf-8")

    # 5. 05_itol_colorstrip.txt (DATASET_COLORSTRIP)
    leg_shapes = "\t".join(["1"] * len(unique_clades))
    leg_cols = "\t".join(clade_color[c] for c in unique_clades)
    leg_lbls = "\t".join(unique_clades)
    lines_strip = [
        "DATASET_COLORSTRIP",
        "SEPARATOR TAB",
        "DATASET_LABEL\tSubfamily_Clades",
        "COLOR\t#4E79A7",
        "STRIP_WIDTH\t25",
        "MARGIN\t8",
        "SHOW_STRIP_LABELS\t1",
        "LEGEND_TITLE\tSubfamilies",
        f"LEGEND_SHAPES\t{leg_shapes}",
        f"LEGEND_COLORS\t{leg_cols}",
        f"LEGEND_LABELS\t{leg_lbls}",
        "DATA",
    ]
    for _, row in clade_df.iterrows():
        tid = str(row["tree_id"])
        cl = str(row["clade"])
        lines_strip.append(f"{tid}\t{clade_color[cl]}\t{cl}")
    (bdir / "05_itol_colorstrip.txt").write_text("\n".join(lines_strip) + "\n", encoding="utf-8")

    # 6. 06_itol_domains.txt (DATASET_DOMAINS)
    sub_dom = dom_df[dom_df["tree_id"].isin(tip_set)] if not dom_df.empty else pd.DataFrame()
    dom_names = list(dict.fromkeys(sub_dom["pfam_name"].astype(str))) if not sub_dom.empty else []
    dom_col_map = {dn: DOMAIN_COLORS[i % len(DOMAIN_COLORS)] for i, dn in enumerate(dom_names)}
    lines_dom = [
        "DATASET_DOMAINS",
        "SEPARATOR TAB",
        "DATASET_LABEL\tPfam_Domains",
        "COLOR\t#2A9D8F",
        "BACKBONE_HEIGHT\t6",
        "BACKBONE_COLOR\t#CBD5E1",
        "SHOW_DOMAIN_LABELS\t0",
    ]
    if dom_names:
        lines_dom.append("LEGEND_TITLE\tPfam Domains")
        lines_dom.append("LEGEND_SHAPES\t" + "\t".join(["RE"] * len(dom_names)))
        lines_dom.append("LEGEND_COLORS\t" + "\t".join(dom_col_map[d] for d in dom_names))
        lines_dom.append("LEGEND_LABELS\t" + "\t".join(dom_names))
    lines_dom.append("DATA")

    dom_by_tid = defaultdict(list)
    if not sub_dom.empty:
        for _, row in sub_dom.iterrows():
            dom_by_tid[str(row["tree_id"])].append(row)

    for tid in tips:
        plen = int(sub_map.loc[tid, "length_aa"]) if tid in sub_map.index else 300
        drows = dom_by_tid.get(tid, [])
        if drows:
            dom_tokens = [
                f"RE|{int(r['start'])}|{int(r['end'])}|{dom_col_map[str(r['pfam_name'])]}|{r['pfam_name']}"
                for r in drows
            ]
            lines_dom.append(f"{tid}\t{plen}\t" + "\t".join(dom_tokens))
        else:
            lines_dom.append(f"{tid}\t{plen}")
    (bdir / "06_itol_domains.txt").write_text("\n".join(lines_dom) + "\n", encoding="utf-8")

    # 7. Chinese step-by-step guide
    guide_text = f"""iTOL 手动美化快速操作指南（{tkey}）
=================================================================

1. 上传进化树文件：
   打开 https://itol.embl.de/upload.cgi
   - 如需美化【有根树】（矩形 / 环形），上传：{rt_itol.name}
   - 如需美化【无根树】（放射状），上传：{un_itol.name}
   （注：两份 *_itol.nwk 均已规范为标准 0-100 单数值自展值，iTOL 可原生识别）

2. 开启自展值显示：
   在右侧控制面板点击 Advanced -> Bootstraps / metadata：
   - 勾选 Display -> 选择 Text（直接显示数字）或 Symbols / Color range
   - 可通过 Display range 滑块自由设置显示阈值（例如 50 - 100）

3. 一键拖拽导入全套美化注释：
   直接将以下文件（可一次多选）拖放到 iTOL 网页画布中：
   - 01_itol_labels.txt          : 替换树安全 ID 为标准展示标签（含 At 官方名与 [Query]）
   - 02_itol_clade_colors.txt    : 亚家族扇区底色与枝条着色（有根/无根均适用）
   - 03_itol_label_styles.txt    : 物种标签配色与 Query 蛋白加粗底色高亮
   - 04_itol_species_symbols.txt : 物种几何符号与 Query 五角星
   - 05_itol_colorstrip.txt      : 外圈亚家族彩色环带与图例
   - 06_itol_domains.txt         : Pfam 保守结构域外圈（矩形/环形模式适用）

4. 导出发表级矢量图：
   在右侧控制面板点击 Export -> 选择 SVG 或 PDF 导出，可进一步导入 Adobe Illustrator 精修。
"""
    (bdir / "README_iTOL_guide.txt").write_text(guide_text, encoding="utf-8")

    return {
        "status": "exported",
        "bundle_dir": str(bdir),
        "rooted_validation": val_rt,
        "unrooted_validation": val_un,
        "files": [
            rt_itol.name,
            un_itol.name,
            "01_itol_labels.txt",
            "02_itol_clade_colors.txt",
            "03_itol_label_styles.txt",
            "04_itol_species_symbols.txt",
            "05_itol_colorstrip.txt",
            "06_itol_domains.txt",
            "README_iTOL_guide.txt",
        ],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Stage 4B: Export validated iTOL v6/v7 annotation bundles")
    parser.add_argument("--config", default=None, help="Path to config.yaml")
    parser.add_argument("--run-dir", required=True, help="Project run directory")
    parser.add_argument("--palette", default=None, help="Palette override")
    args = parser.parse_args()

    cfg = load_config(args.config)
    palette = args.palette or cfg["visualization"].get("palette", "nature")
    run_dir = Path(args.run_dir).resolve()
    fam_dir = run_dir / "02_family_id"
    trees_dir = run_dir / "04_trees"
    itol_root = run_dir / "06_itol_bundles"
    itol_root.mkdir(parents=True, exist_ok=True)

    query_info = read_json(run_dir / "01_inputs" / "query_info.json")
    sp_name = query_info.get("species_name", "Target species")
    id_df = pd.read_csv(fam_dir / "id_mapping.tsv", sep="\t")
    dom_path = fam_dir / "all_domains.tsv"
    dom_df = pd.read_csv(dom_path, sep="\t") if dom_path.exists() else pd.DataFrame()

    manifest = {}
    for tkey in TREE_KEYS:
        log_info(f"Exporting & validating iTOL bundle for {tkey} ...")
        manifest[tkey] = export_bundle_for_tree(tkey, trees_dir, itol_root, id_df, dom_df, palette, sp_name)

    write_json(manifest, itol_root / "itol_manifest.json")
    log_info("Stage 4B iTOL export & validation completed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
