#!/usr/bin/env python3
"""Select a single species-specific control-region candidate for block MAFFT.

Priority when MITOS2 parent OriH is predicted:
  1 longest gene-free interval completely containing OriH
  2 GenBank D-loop completely containing OriH
  3 expanded GenBank CR (through Tier 2 review) completely containing OriH
  4 if none contain OriH: no OriH-supported candidate; optional provisional
    fallback longest, D-loop, CR (recorded explicitly in QC).
When OriH is NOT predicted / GFF unavailable, use same 1>2>3 annotation
priority without claiming OriH validation.

All intervals are circular, 1-based inclusive in unrotated species FASTA.
GenBank accession/FASTA sequence identity is not independently verified.
"""
import collections
from pathlib import Path

from chrM_block_align import fasta, norm
from compare_pairwise_cr_to_longest_intervals import read_longest, read_mitos2_paths, read_orih_positions
from compare_genbank_cr_to_longest_orih import deduplicate, evaluate_regions, evaluate_longest
from control_region_orih_region_level import parse_dloop, parse_misc


def circular_interval(start, end, length):
    """Convert 1-based inclusive range (end 0 denotes length) to (start, end), inclusive."""
    start = int(start)
    end = int(end)
    if end == 0:
        end = length
    if not (1 <= start <= length and 1 <= end <= length):
        return None
    return (start, end)


def interval_bp(interval, length):
    a, b = interval
    return b - a + 1 if b >= a else length - a + 1 + b


def normalize_region(region, length):
    """Only single contiguous genomic control-region loci are used for extraction.

    Split D-loops spanning genome origin can have two physical source segments,
    and are merged if they form one contiguous circular interval. Truly
    discontinuous loci are excluded from this CR-block pipeline.
    """
    parts = [circular_interval(a,b,length) for a,b in region["intervals"]]
    if not parts or any(p is None for p in parts):
        return None
    if len(parts) == 1:
        return parts[0]
    # Reconstitute contiguous pieces crossing origin. Order of input parts
    # cannot be assumed; accept only two parts that abut opposite boundaries.
    if len(parts) == 2:
        toward_end = [p for p in parts if p[1] == length]
        from_start = [p for p in parts if p[0] == 1]
        if len(toward_end) == 1 and len(from_start) == 1:
            return (toward_end[0][0], from_start[0][1])
    return None


def choose_region(gap, dloop, cr, ori, genome_length, allow_unmatched=True,
                  max_region_bp=5000):
    """Return (choice, audit) without merging separate CR annotations."""
    candidates = []
    if gap and str(gap.get("candidate_defined")) == "1":
        interval = circular_interval(gap["gap_start_1based"],
                                     gap["gap_end_1based"], genome_length)
        if interval is not None and interval_bp(interval,genome_length)<=max_region_bp:
            candidates.append(("longest_gene_free", interval, "", "longest"))
    for method, regions in (("genbank_dloop", dloop), ("genbank_cr", cr)):
        accessions = {r.get("acc","") for r in regions if r.get("acc")}
        if len(accessions) > 1:
            continue
        for r in regions:
            interval = normalize_region(r, genome_length)
            if interval is not None and interval_bp(interval,genome_length)<=max_region_bp:
                candidates.append((method, interval, r.get("acc",""), r.get("vocabulary_tier","")))
    unique = []
    visited = set()
    for method, interval, acc, tier in candidates:
        signature = (method, interval, acc)
        if signature not in visited:
            visited.add(signature)
            unique.append((method, interval, acc, tier))
    candidates = unique
    def covered(interval):
        if not ori:
            return None
        a,b=interval
        covered_positions = set(range(a, b+1)) if b>=a else (
            set(range(a,genome_length+1)) | set(range(1,b+1)))
        return ori <= covered_positions

    chosen = None
    for method, interval, acc, tier in candidates:
        if ori and covered(interval):
            chosen = (method, interval, acc, tier, "orih_full")
            break
    if chosen is None and candidates and (not ori or allow_unmatched):
        method, interval, acc, tier = candidates[0]
        chosen = (method, interval, acc, tier,
                  "no_orih_prediction" if not ori else "orih_not_contained")
    audit = dict(
        n_longest=sum(c[0]=="longest_gene_free" for c in candidates),
        n_dloop=sum(c[0]=="genbank_dloop" for c in candidates),
        n_cr=sum(c[0]=="genbank_cr" for c in candidates),
        n_orih_supported=sum(covered(c[1]) is True for c in candidates),
    )
    return chosen, audit


def build_cr_regions(rank, fasta_path, longest, dloop_by_species, cr_by_species,
                     mitos_gffs, allow_unmatched=True, max_region_bp=5000):
    """Build choice map by exact species+length and one-row-per-species QC."""
    chosen = {}
    qc = []
    ori_cache = {}
    for name, sequence in fasta(fasta_path):
        species = norm(name)
        if species == "homosapiens":
            continue
        length = len(sequence)
        gap = longest.get((rank, species))
        gff = mitos_gffs.get(species)
        ori = None
        status = "missing_gff"
        if gff:
            path = Path(gff)
            if not path.is_file():
                status = "gff_not_found"
            else:
                cache_key=(str(path.resolve()),length)
                if cache_key not in ori_cache:
                    try:
                        intervals, positions = read_orih_positions(path,length)
                        ori_cache[cache_key] = (
                            "predicted" if intervals else "no_OriH",positions)
                    except (OSError, ValueError) as e:
                        ori_cache[cache_key] = ("invalid_gff:"+str(e),None)
                status, ori = ori_cache[cache_key]
        if status != "predicted":
            ori = None
        if gap and int(gap.get("sequence_length") or 0) != length:
            gap = None
        select, audit = choose_region(
            gap, dloop_by_species.get(species,[]), cr_by_species.get(species,[]),
            ori,length,allow_unmatched,max_region_bp=max_region_bp)
        if select:
            method, interval, accession, tier, support = select
            chosen[species] = interval
        else:
            method=accession=tier=support=""
            interval=None
        qc.append(dict(rank=rank,species=name,organism_key=species,
                       genome_length=length,ori_status=status,
                       ori_bp=len(ori) if ori is not None else "",
                       choice_method=method,choice_start=interval[0] if interval else "",
                       choice_end=interval[1] if interval else "",
                       choice_bp=interval_bp(interval,length) if interval else "",
                       genbank_accession=accession,genbank_tier=tier,
                       support=support,
                       coordinate_qc="unverified_assembly_reference",
                       **audit))
    return chosen, qc


def load_inputs(longest_tsv,dloop_csv,misc_csv,mitos_summary):
    longest = read_longest(longest_tsv)
    raw_dloop,invalid=parse_dloop(dloop_csv)
    dloop=deduplicate(raw_dloop)
    cr=deduplicate(raw_dloop+parse_misc(misc_csv))
    paths=read_mitos2_paths(mitos_summary)
    return longest,dloop,cr,paths,invalid
