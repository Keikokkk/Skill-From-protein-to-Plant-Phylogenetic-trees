#!/usr/bin/env python3
"""Stage 1: Resolve Query protein, detect Pfam defining domains, and prepare target proteome."""

from __future__ import annotations

import argparse
import gzip
import re
import sys
import urllib.parse
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import requests
from Bio import SeqIO

from common import (
    clean_protein_seq,
    compute_protparam,
    expand_path,
    infer_gene_locus_from_id,
    load_config,
    log_info,
    make_seq_record,
    parse_hmmer_domtblout,
    pfam_base_acc,
    run_cmd,
    write_fasta,
    write_json,
)

NCBI_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
NCBI_ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
UNIPROT_API = "https://rest.uniprot.org/uniprotkb"


def open_text_auto(path: Path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="ignore")
    return open(path, "r", encoding="utf-8", errors="ignore")


def resolve_non_overlapping_domains(hits: List[Dict[str, Any]], overlap_frac: float = 0.5) -> List[Dict[str, Any]]:
    """Greedy resolution of overlapping Pfam domain hits per sequence, ranked by i-Evalue then score."""
    by_seq: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for h in hits:
        by_seq[h["query_name"]].append(h)

    resolved: List[Dict[str, Any]] = []
    for seq_id, seq_hits in by_seq.items():
        seq_hits.sort(key=lambda x: (x["i_evalue"], -x["dom_score"]))
        kept: List[Dict[str, Any]] = []
        for cand in seq_hits:
            c_start, c_end = cand["env_from"], cand["env_to"]
            c_len = max(1, c_end - c_start + 1)
            overlapped = False
            for k in kept:
                k_start, k_end = k["env_from"], k["env_to"]
                k_len = max(1, k_end - k_start + 1)
                ov = max(0, min(c_end, k_end) - max(c_start, k_start) + 1)
                if ov / min(c_len, k_len) >= overlap_frac:
                    overlapped = True
                    break
            if not overlapped:
                kept.append(cand)
        kept.sort(key=lambda x: x["env_from"])
        resolved.extend(kept)
    return resolved


def fetch_query_by_id(query_id: str, cfg: Dict[str, Any]) -> Dict[str, Any]:
    """Fetch a query protein from local Arabidopsis cache, NCBI Protein, or UniProt."""
    qid = query_id.strip()

    # 1. Check if it is an Arabidopsis AGI locus ID (AT1G01010)
    if re.fullmatch(r"AT[1-5CM]G\d{5}(?:\.\d+)?", qid, re.IGNORECASE):
        locus = qid.split(".")[0].upper()
        at_dir = expand_path(cfg["caches"]["arabidopsis"]["dir"])
        at_fa = at_dir / cfg["caches"]["arabidopsis"]["proteome_fasta"]
        if at_fa.exists():
            for rec in SeqIO.parse(str(at_fa), "fasta"):
                if rec.id.upper() == locus:
                    return {
                        "query_id": locus,
                        "source": "arabidopsis_cache",
                        "organism": "Arabidopsis thaliana",
                        "description": rec.description,
                        "raw_seq": str(rec.seq),
                    }

    # 2. Check UniProt-style accession (e.g. Q9SK50, P12345, A0A1234567)
    is_uniprot = bool(
        re.fullmatch(r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2}", qid)
    )
    if is_uniprot:
        log_info(f"Fetching query {qid} from UniProt REST API ...")
        r_fa = requests.get(f"{UNIPROT_API}/{qid}.fasta", timeout=30)
        if r_fa.ok and r_fa.text.startswith(">"):
            lines = [ln.strip() for ln in r_fa.text.splitlines() if ln.strip()]
            header = lines[0][1:]
            seq = "".join(lines[1:])
            organism = ""
            m_os = re.search(r"OS=(.+?)\s+OX=", header)
            if m_os:
                organism = m_os.group(1).strip()
            return {
                "query_id": qid,
                "source": "uniprot",
                "organism": organism,
                "description": header,
                "raw_seq": seq,
            }

    # 3. Default: NCBI Protein E-utilities
    log_info(f"Fetching query {qid} from NCBI Protein (E-utilities) ...")
    params = {"db": "protein", "id": qid, "rettype": "fasta", "retmode": "text"}
    r = requests.get(NCBI_EFETCH, params=params, timeout=30)
    if not r.ok or not r.text.strip().startswith(">"):
        raise RuntimeError(f"Failed to retrieve protein '{qid}' from NCBI E-utilities (HTTP {r.status_code}).")
    lines = [ln.strip() for ln in r.text.splitlines() if ln.strip()]
    header = lines[0][1:]
    seq = "".join(lines[1:])
    organism = ""
    m_org = re.search(r"\[([^\[\]]+)\]\s*$", header)
    if m_org:
        organism = m_org.group(1).strip()
    return {
        "query_id": header.split()[0],
        "source": "ncbi_protein",
        "organism": organism,
        "description": header,
        "raw_seq": seq,
    }


def resolve_query(args: argparse.Namespace, cfg: Dict[str, Any]) -> Dict[str, Any]:
    if args.query_fasta:
        qf = Path(args.query_fasta).resolve()
        if not qf.exists():
            raise FileNotFoundError(f"Query FASTA not found: {qf}")
        with open_text_auto(qf) as fh:
            recs = list(SeqIO.parse(fh, "fasta"))
        if not recs:
            raise ValueError(f"No FASTA records found in {qf}")
        rec = recs[0]
        organism = ""
        m_org = re.search(r"\[([^\[\]]+)\]\s*$", rec.description)
        if m_org:
            organism = m_org.group(1).strip()
        info = {
            "query_id": args.query_name or rec.id,
            "source": f"local_fasta:{qf.name}",
            "organism": organism,
            "description": rec.description,
            "raw_seq": str(rec.seq),
        }
    elif args.query_seq:
        raw = args.query_seq.strip()
        if raw.startswith(">"):
            lines = [ln.strip() for ln in raw.splitlines() if ln.strip()]
            hdr = lines[0][1:]
            seq = "".join(lines[1:])
            qid = args.query_name or hdr.split()[0]
        else:
            hdr = args.query_name or "UserQuery"
            seq = raw
            qid = hdr
        info = {
            "query_id": qid,
            "source": "raw_sequence",
            "organism": args.species_name or "",
            "description": hdr,
            "raw_seq": seq,
        }
    elif args.query_id:
        info = fetch_query_by_id(args.query_id, cfg)
        if args.query_name:
            info["query_id"] = args.query_name
    else:
        raise ValueError("Must provide one of --query-id, --query-fasta, or --query-seq.")

    cleaned, internal_stops, nonstandard = clean_protein_seq(info["raw_seq"])
    if len(cleaned) < 20:
        raise ValueError(f"Query protein sequence is too short ({len(cleaned)} aa).")
    stats = compute_protparam(cleaned)
    info.update(
        {
            "cleaned_seq": cleaned,
            "internal_stops": internal_stops,
            "nonstandard_aa_count": nonstandard,
            **stats,
        }
    )
    return info


def scan_query_pfam(query_faa: Path, work_dir: Path, cfg: Dict[str, Any], threads: int) -> List[Dict[str, Any]]:
    pfam_dir = expand_path(cfg["caches"]["pfam"]["dir"])
    pfam_hmm = pfam_dir / cfg["caches"]["pfam"]["hmm_file"]
    if not pfam_hmm.exists():
        raise FileNotFoundError(
            f"Pfam-A.hmm not found at {pfam_hmm}. Run `preflight.py --init-cache` first."
        )
    domtbl = work_dir / "query_pfam.domtblout"
    log_info("Scanning Query protein against local Pfam-A.hmm ...")
    # First try gathering threshold (--cut_ga) for high specificity
    run_cmd(
        [
            "hmmscan",
            "--cpu",
            str(threads),
            "--cut_ga",
            "--domtblout",
            str(domtbl),
            str(pfam_hmm),
            str(query_faa),
        ]
    )
    hits = parse_hmmer_domtblout(domtbl, evalue_cutoff=1.0)
    threshold_mode = "cut_ga"
    if not hits:
        log_info("No --cut_ga Pfam hits found; retrying hmmscan with E-value <= 1e-3 ...")
        run_cmd(
            [
                "hmmscan",
                "--cpu",
                str(threads),
                "-E",
                "1e-3",
                "--domE",
                "1e-3",
                "--domtblout",
                str(domtbl),
                str(pfam_hmm),
                str(query_faa),
            ]
        )
        hits = parse_hmmer_domtblout(domtbl, evalue_cutoff=1e-3)
        threshold_mode = "evalue_1e-3"

    resolved = resolve_non_overlapping_domains(hits)
    for d in resolved:
        d["pfam_id"] = pfam_base_acc(d["target_acc"])
        d["pfam_name"] = d["target_name"]
        d["model_coverage"] = round((d["hmm_to"] - d["hmm_from"] + 1) / max(1, d["tlen"]), 3)
        d["threshold_mode"] = threshold_mode
    return resolved


def parse_gff_attributes(attr_str: str) -> Dict[str, str]:
    attrs: Dict[str, str] = {}
    for item in attr_str.strip().split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k.strip()] = urllib.parse.unquote(v.strip().strip('"'))
        elif " " in item:
            k, v = item.split(" ", 1)
            attrs[k.strip()] = v.strip().strip('"')
    return attrs


def parse_gff_for_mapping_and_structure(
    gff_path: Path, out_structure_tsv: Path
) -> Tuple[Dict[str, str], Dict[str, Dict[str, Any]]]:
    """Parse GFF3/GTF to map transcript/protein IDs -> gene IDs and export exon/CDS/UTR coordinates."""
    log_info(f"Parsing GFF/GTF annotation: {gff_path} ...")
    tx_to_gene: Dict[str, str] = {}
    gene_coords: Dict[str, Dict[str, Any]] = {}
    tx_features: Dict[str, List[Tuple[str, str, int, int, str]]] = defaultdict(list)
    tx_to_prot: Dict[str, Set[str]] = defaultdict(set)

    with open_text_auto(gff_path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, _src, ftype, start_s, end_s, _score, strand, _phase, attr_s = parts
            start, end = int(start_s), int(end_s)
            attrs = parse_gff_attributes(attr_s)
            ftype_l = ftype.lower()

            if ftype_l == "gene":
                gid = attrs.get("Accession") or attrs.get("ID") or attrs.get("gene_id") or attrs.get("Name")
                if gid:
                    gene_coords[gid] = {"chrom": chrom, "start": start, "end": end, "strand": strand}
                if attrs.get("ID") and attrs.get("Accession"):
                    gene_coords[attrs["ID"]] = {"chrom": chrom, "start": start, "end": end, "strand": strand}
            elif ftype_l in ("mrna", "transcript"):
                tid = attrs.get("ID") or attrs.get("transcript_id")
                acc_tid = attrs.get("Accession")
                gid = (
                    attrs.get("Parent_Accession")
                    or attrs.get("Parent")
                    or attrs.get("gene_id")
                    or tid
                )
                if gid and "," in gid:
                    gid = gid.split(",")[0]
                if tid and gid:
                    tx_to_gene[tid] = gid
                    if acc_tid:
                        tx_to_gene[acc_tid] = gid
                    for alt_key in ("protein_id", "Protein_Accession", "Name"):
                        if attrs.get(alt_key):
                            tx_to_gene[attrs[alt_key]] = gid
                            tx_to_prot[tid].add(attrs[alt_key])
                            if acc_tid:
                                tx_to_prot[acc_tid].add(attrs[alt_key])
                    if gid not in gene_coords:
                        gene_coords[gid] = {"chrom": chrom, "start": start, "end": end, "strand": strand}
            elif ftype_l in ("cds", "exon", "five_prime_utr", "three_prime_utr", "utr"):
                parents = attrs.get("Parent") or attrs.get("transcript_id") or ""
                parent_acc = attrs.get("Parent_Accession") or ""
                prot_id = attrs.get("Protein_Accession") or attrs.get("protein_id") or ""
                parent_keys = [x.strip() for x in parents.split(",") if x.strip()]
                if parent_acc and parent_acc not in parent_keys:
                    parent_keys.append(parent_acc)
                for p in parent_keys:
                    tx_features[p].append((ftype, chrom, start, end, strand))
                    if prot_id:
                        tx_to_prot[p].add(prot_id)
                        if p in tx_to_gene:
                            tx_to_gene[prot_id] = tx_to_gene[p]

    # Propagate all transcript features (CDS + UTR + Exon) to linked Protein_Accession IDs
    for p, prot_ids in list(tx_to_prot.items()):
        feats = tx_features.get(p)
        if not feats:
            continue
        for pid in prot_ids:
            if pid not in tx_features:
                tx_features[pid] = list(feats)

    # Write standardized gene structure table for Tree 1 plotting
    out_structure_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_structure_tsv, "w", encoding="utf-8") as out:
        out.write("transcript_id\tgene_id\tchrom\tfeature_type\tstart\tend\tstrand\n")
        for tid, feats in tx_features.items():
            gid = tx_to_gene.get(tid, tid)
            for ftype, chrom, start, end, strand in feats:
                out.write(f"{tid}\t{gid}\t{chrom}\t{ftype}\t{start}\t{end}\t{strand}\n")

    log_info(f"Parsed {len(tx_to_gene)} transcript/protein->gene mappings and {len(tx_features)} feature sets.")
    return tx_to_gene, gene_coords


def discover_sibling_gff(proteome_path: Path) -> Optional[Path]:
    """Auto-discover a sibling GFF3/GFF/GTF annotation file next to the target proteome FASTA."""
    parent = proteome_path.parent
    stem_prefix = proteome_path.name.split(".")[0]
    # Prefer exact prefix match first (e.g., GWHAOSJ00000000.gff for GWHAOSJ00000000.Protein.faa)
    for ext in (".gff3", ".gff3.gz", ".gff", ".gff.gz", ".gtf", ".gtf.gz"):
        cand = parent / f"{stem_prefix}{ext}"
        if cand.exists() and cand.is_file():
            return cand
    # Fallback: single unambiguous GFF3/GFF file in the same directory
    for pat in ("*.gff3", "*.gff3.gz", "*.gff", "*.gff.gz"):
        matches = sorted(parent.glob(pat))
        if len(matches) == 1:
            return matches[0]
    return None


def prepare_target_proteome(
    args: argparse.Namespace,
    cfg: Dict[str, Any],
    inputs_dir: Path,
    threads: int,
) -> Dict[str, Any]:
    gff_path = Path(args.target_gff).resolve() if args.target_gff else None
    gff_auto_discovered = False
    if gff_path is None and args.target_proteome and not args.no_auto_gff:
        cand_gff = discover_sibling_gff(Path(args.target_proteome).resolve())
        if cand_gff:
            gff_path = cand_gff
            gff_auto_discovered = True
            log_info(f"Auto-discovered sibling GFF/GTF annotation for Exon-Intron structure: {gff_path}")
    tx_to_gene: Dict[str, str] = {}
    gene_coords: Dict[str, Dict[str, Any]] = {}
    structure_tsv = inputs_dir / "target_gene_structure.tsv"

    if gff_path:
        if not gff_path.exists():
            raise FileNotFoundError(f"GFF/GTF not found: {gff_path}")
        tx_to_gene, gene_coords = parse_gff_for_mapping_and_structure(gff_path, structure_tsv)

    rep_faa = inputs_dir / "target_proteome_representative.faa"
    isoform_tsv = inputs_dir / "target_isoform_map.tsv"

    if args.target_proteome:
        input_mode = "protein_fasta_with_gff" if gff_path else "protein_fasta_only"
        raw_proteome = Path(args.target_proteome).resolve()
        if not raw_proteome.exists():
            raise FileNotFoundError(f"Target proteome FASTA not found: {raw_proteome}")
        source_faa = raw_proteome
    elif args.target_genome and gff_path:
        input_mode = "genome_fasta_with_gff"
        genome_fa = Path(args.target_genome).resolve()
        if not genome_fa.exists():
            raise FileNotFoundError(f"Target genome FASTA not found: {genome_fa}")
        translated_faa = inputs_dir / "translated_from_gffread.faa"
        log_info("Extracting proteome from Genome FASTA + GFF/GTF via gffread -y ...")
        run_cmd(["gffread", "-y", str(translated_faa), "-g", str(genome_fa), str(gff_path)])
        source_faa = translated_faa
    elif args.target_genome:
        genome_fa = Path(args.target_genome).resolve()
        if not genome_fa.exists():
            raise FileNotFoundError(f"Target genome FASTA not found: {genome_fa}")
        log_info("Genome DNA-only mode detected; proteome extraction via TBLASTN+miniprot will run in Stage 2.")
        return {
            "input_mode": "genome_dna_only",
            "target_genome": str(genome_fa),
            "target_gff": None,
            "has_gene_structure": False,
            "raw_protein_count": 0,
            "representative_protein_count": 0,
            "collapsed_isoforms": 0,
            "representative_fasta": str(rep_faa),
        }
    else:
        raise ValueError("Must provide --target-proteome or --target-genome.")

    # Parse, clean, and collapse splice isoforms to 1 longest protein per gene locus
    log_info(f"Reading and deduplicating target proteome: {source_faa} ...")
    raw_count = 0
    discarded_short = 0
    best_by_gene: Dict[str, Tuple[int, str, str, str]] = {}
    # gene_id -> (length, orig_id, description, cleaned_seq)
    dedup_enabled = cfg["identification"].get("isoform_dedup", True) and not args.no_isoform_dedup

    with open_text_auto(source_faa) as fh:
        for rec in SeqIO.parse(fh, "fasta"):
            raw_count += 1
            cleaned, internal_stops, _ = clean_protein_seq(str(rec.seq))
            # Skip tiny fragments or obvious pseudogenes if translated from genome
            if len(cleaned) < 20:
                discarded_short += 1
                continue
            if input_mode == "genome_fasta_with_gff" and internal_stops > 0:
                continue

            orig_id = rec.id
            if dedup_enabled:
                # 1. Try GFF mapping
                gene_id = tx_to_gene.get(orig_id)
                if not gene_id:
                    stripped = re.sub(r"^(?:transcript:|mRNA:|CDS:)", "", orig_id)
                    gene_id = tx_to_gene.get(stripped)
                # 2. Try explicit gene tag in FASTA header (NGDC/GWH Gene=..., Ensembl gene:..., Phytozome locus=...)
                if not gene_id:
                    m_hdr_gene = re.search(
                        r"(?:\bGene=|\bgene:|\blocus=|\blocus_tag=|\bOriGeneID=)([^\s;|\t]+)",
                        rec.description,
                    )
                    if m_hdr_gene:
                        gene_id = m_hdr_gene.group(1).strip()
                # 3. Heuristic isoform suffix fallback
                if not gene_id:
                    gene_id = infer_gene_locus_from_id(orig_id)
            else:
                gene_id = orig_id

            prev = best_by_gene.get(gene_id)
            if prev is None or len(cleaned) > prev[0]:
                best_by_gene[gene_id] = (len(cleaned), orig_id, rec.description, cleaned)

    rep_records = []
    with open(isoform_tsv, "w", encoding="utf-8") as map_fh:
        map_fh.write("gene_id\trepresentative_transcript_id\tlength_aa\tchrom\tstart\tend\tstrand\n")
        for gid in sorted(best_by_gene.keys()):
            length, orig_id, desc, seq_str = best_by_gene[gid]
            coords = gene_coords.get(gid, {})
            # Preserve orig_id as record ID if unique, else gene_id
            rep_records.append(make_seq_record(orig_id, seq_str, f"gene={gid} {desc}".strip()))
            map_fh.write(
                f"{gid}\t{orig_id}\t{length}\t{coords.get('chrom','')}\t"
                f"{coords.get('start','')}\t{coords.get('end','')}\t{coords.get('strand','')}\n"
            )

    # Deduplicate any accidental identical record IDs
    seen_ids = set()
    unique_records = []
    for rec in rep_records:
        if rec.id not in seen_ids:
            seen_ids.add(rec.id)
            unique_records.append(rec)

    write_fasta(unique_records, rep_faa)

    # Optional CD-HIT 99% check ONLY when no GFF3 and no heuristic isoforms were collapsed despite suspicious duplicates
    cdhit_collapsed = 0
    if dedup_enabled and not gff_path and len(unique_records) == raw_count and raw_count > 1000:
        # Check exact sequence duplicates quickly in Python first
        seq_hash_count = len({str(r.seq) for r in unique_records})
        dup_ratio = 1.0 - (seq_hash_count / max(1, len(unique_records)))
        if dup_ratio > 0.05:
            log_info(
                f"Detected {dup_ratio*100:.1f}% exact duplicate sequences without GFF3; running CD-HIT (-c 0.99 -aS 0.98) ..."
            )
            cdhit_out = inputs_dir / "target_proteome_cdhit.faa"
            run_cmd(
                [
                    "cd-hit",
                    "-i",
                    str(rep_faa),
                    "-o",
                    str(cdhit_out),
                    "-c",
                    str(cfg["identification"].get("cdhit_identity", 0.99)),
                    "-aS",
                    "0.98",
                    "-T",
                    str(threads),
                    "-M",
                    "4000",
                ]
            )
            before_n = len(unique_records)
            after_recs = list(SeqIO.parse(str(cdhit_out), "fasta"))
            cdhit_collapsed = before_n - len(after_recs)
            cdhit_out.replace(rep_faa)
            unique_records = after_recs

    return {
        "input_mode": input_mode,
        "source_proteome": str(source_faa),
        "target_gff": str(gff_path) if gff_path else None,
        "has_gene_structure": bool(gff_path and structure_tsv.exists() and structure_tsv.stat().st_size > 100),
        "raw_protein_count": raw_count,
        "discarded_short_count": discarded_short,
        "representative_protein_count": len(unique_records),
        "collapsed_isoforms": max(0, raw_count - discarded_short - len(unique_records)),
        "cdhit_collapsed": cdhit_collapsed,
        "representative_fasta": str(rep_faa),
        "isoform_map": str(isoform_tsv),
        "gene_structure_tsv": str(structure_tsv) if gff_path else None,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Stage 1: Prepare Query and target species proteome")
    parser.add_argument("--config", default=None, help="Path to config.yaml")
    parser.add_argument("--run-dir", required=True, help="Output project run directory")
    parser.add_argument("--query-id", default=None, help="NCBI Protein Accession, UniProt ID, or TAIR AGI ID")
    parser.add_argument("--query-fasta", default=None, help="Local Query protein FASTA path")
    parser.add_argument("--query-seq", default=None, help="Raw Query amino acid sequence")
    parser.add_argument("--query-name", default=None, help="Custom display name for Query protein")
    parser.add_argument("--target-proteome", default=None, help="Target species protein FASTA (primary)")
    parser.add_argument("--target-genome", default=None, help="Target species genome DNA FASTA (optional)")
    parser.add_argument("--target-gff", default=None, help="Target species GFF3/GTF annotation (optional)")
    parser.add_argument("--species-name", default="Target_species", help="Target species scientific or common name")
    parser.add_argument("--species-prefix", default="", help="Optional short species prefix (e.g., Os, Sl, Gh)")
    parser.add_argument("--no-isoform-dedup", action="store_true", help="Disable splice-isoform deduplication")
    parser.add_argument("--no-auto-gff", action="store_true", help="Disable sibling GFF/GTF auto-discovery")
    parser.add_argument("--threads", type=int, default=None, help="CPU threads")
    args = parser.parse_args()

    cfg = load_config(args.config)
    threads = args.threads or cfg["environment"].get("default_threads", 8)
    run_dir = Path(args.run_dir).resolve()
    inputs_dir = run_dir / "01_inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)

    # 1. Resolve Query & scan Pfam domains
    query_info = resolve_query(args, cfg)
    query_faa = inputs_dir / "query.faa"
    write_fasta([make_seq_record(query_info["query_id"], query_info["cleaned_seq"], query_info["description"])], query_faa)

    query_domains = scan_query_pfam(query_faa, inputs_dir, cfg, threads)
    domain_counts = Counter(d["pfam_id"] for d in query_domains)
    domain_names = {d["pfam_id"]: d["pfam_name"] for d in query_domains}

    # Save query domains TSV
    qdom_tsv = inputs_dir / "query_domains.tsv"
    with open(qdom_tsv, "w", encoding="utf-8") as fh:
        fh.write("pfam_id\tpfam_name\tali_from\tali_to\tenv_from\tenv_to\ti_evalue\tmodel_coverage\tdescription\n")
        for d in query_domains:
            fh.write(
                f"{d['pfam_id']}\t{d['pfam_name']}\t{d['ali_from']}\t{d['ali_to']}\t"
                f"{d['env_from']}\t{d['env_to']}\t{d['i_evalue']:.2e}\t{d['model_coverage']}\t{d['description']}\n"
            )

    query_info["domains"] = query_domains
    query_info["defining_pfam_ids"] = list(domain_counts.keys())
    query_info["defining_domain_counts"] = dict(domain_counts)
    query_info["defining_domain_names"] = domain_names
    query_info["species_name"] = args.species_name
    query_info["species_prefix"] = args.species_prefix

    # 2. Prepare target proteome
    target_info = prepare_target_proteome(args, cfg, inputs_dir, threads)

    gate1 = {
        "run_dir": str(run_dir),
        "query": {k: v for k, v in query_info.items() if k != "raw_seq"},
        "target": target_info,
        "recommended_params": {
            "mode": cfg["identification"]["mode"] if query_domains else "blast-only",
            "required_domains": list(domain_counts.keys()),
            "domain_counts": dict(domain_counts),
            "blast_evalue": cfg["identification"]["blast_evalue"],
            "hmm_evalue": cfg["identification"]["hmm_evalue"],
            "min_domain_coverage": cfg["identification"]["min_domain_coverage"],
        },
        "warnings": [],
    }
    if not query_domains:
        gate1["warnings"].append(
            "No Pfam-A conserved domains were detected on the Query protein. "
            "Stage 2 will fall back to BLASTP-based multi-query search unless custom HMM/domain IDs are supplied."
        )
    if query_info.get("internal_stops", 0) > 0:
        gate1["warnings"].append(
            f"Query sequence contained {query_info['internal_stops']} internal stop symbol(s) (*), which were stripped."
        )

    write_json(query_info, inputs_dir / "query_info.json")
    write_json(gate1, inputs_dir / "gate1_summary.json")

    # Print Gate 1 human-readable confirmation block
    print("\n================ GATE 1: INPUT & DOMAIN SUMMARY ================")
    print(f"Run Directory      : {run_dir}")
    print(f"Query ID           : {query_info['query_id']} (source: {query_info['source']})")
    print(
        f"Query Length / MW  : {query_info['length_aa']} aa | "
        f"{query_info['mw_kda']} kDa | pI {query_info['pi']} | GRAVY {query_info['gravy']}"
    )
    if query_domains:
        dom_str = ", ".join(
            f"{pid} ({domain_names[pid]} x{cnt})" for pid, cnt in domain_counts.items()
        )
        print(f"Detected Pfam(s)   : {dom_str}")
        for d in query_domains:
            print(
                f"   - {d['pfam_id']} [{d['pfam_name']}]: {d['env_from']}-{d['env_to']} aa "
                f"(i-Evalue={d['i_evalue']:.2e}, model_cov={d['model_coverage']*100:.1f}%)"
            )
    else:
        print("Detected Pfam(s)   : NONE (will use BLAST-only mode)")
    print(f"Target Species     : {args.species_name}")
    print(f"Target Input Mode  : {target_info['input_mode']}")
    print(
        f"Target Proteome    : {target_info['raw_protein_count']} raw -> "
        f"{target_info['representative_protein_count']} representative proteins "
        f"({target_info['collapsed_isoforms']} isoforms collapsed)"
    )
    print(f"GFF3 Gene Structure: {'AVAILABLE' if target_info['has_gene_structure'] else 'Not provided'}")
    print(
        f"Proposed Stage 2   : mode={gate1['recommended_params']['mode']} | "
        f"BLAST E<={gate1['recommended_params']['blast_evalue']} | "
        f"min_domain_cov>={gate1['recommended_params']['min_domain_coverage']}"
    )
    if gate1["warnings"]:
        for w in gate1["warnings"]:
            print(f"[WARNING] {w}")
    print("================================================================\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
