#!/usr/bin/env python3
"""Prioritize tRNAscan > GenBank > MITOS2 for tRNAs; GenBank > MITOS2 for CDS/rRNA.

Input annotation CSV requires: acc, Organism, Gene, start, end, strand.
Alias table: the 38-column genefiltfinal5_2026_09_24.csv (columns are
canonical gene identities; cells are alternate GenBank names).

Gene-only runs the existing baseline stitcher; pad50/pad100 run the
existing padded stitcher. Both receive the same merged annotation source,
with prioritized source-specific fallback. Ambiguous loci at the preferred
source are flagged and withheld rather than silently substituted.
Human GenBank coordinates always take priority.
"""
import argparse,csv,collections,logging,re
from pathlib import Path
from types import SimpleNamespace
import chrM_block_align as base
import chrM_block_align_padded as padded
from human_genbank import load_human_genbank
import resolve_gene_order_annotations as go

LOG=logging.getLogger("genbank_trnascan_mitos_fallback")
COLMAP={"nd1":"ND1","nd2":"ND2","nd3":"ND3","nd4":"ND4","nd4l":"ND4L",
        "nd5":"ND5","nd6":"ND6","cox1":"CO1","cox2":"CO2","cox3":"CO3",
        "cyb":"CYB","atp6":"ATP6","atp8":"ATP8","rnr1":"RNR1","rnr2":"RNR2"}
for _aa in "A R N D C Q E G H I L K M F P S T W Y V".split():
    COLMAP["MT_T"+_aa]="TRN"+_aa
for _s in ("L1","L2","S1","S2"):COLMAP["MT_T"+_s]="TRN"+_s

def normalize_name(value):
    return re.sub(r"[^a-z0-9]","",str(value).casefold())

def load_aliases(path):
    with open(path,newline="",encoding="utf-8-sig") as inp:
        rows=csv.DictReader(inp)
        alias=collections.defaultdict(set)
        for col,canonical in COLMAP.items():
            alias[normalize_name(col)].add(canonical)
            alias[normalize_name(canonical)].add(canonical)
        for row in rows:
            for col,canonical in COLMAP.items():
                raw=(row.get(col) or "").strip()
                if raw:alias[normalize_name(raw)].add(canonical)
    return {k:frozenset(v) for k,v in alias.items()}

def load_genbank_csv(path, aliases, reference):
    """Load complete and split locus annotations, resolving ONE gene per locus.

    part_complete: complete, part 1/2, part 2/2, etc. Split pieces are
    grouped by accession/organism/gene/locus tag (not merely gene name).
    Segment intervals are 0-based half-open and ordered in file part order,
    which follows the reference-forward circular sequence. This also
    supports non-contiguous three-part loci without capturing intergenic DNA.
    """
    by_species=collections.defaultdict(list);unmapped=[];invalid=[];resolution=[]
    grouped=collections.defaultdict(list)
    part_re=re.compile(r"^part\s+(\d+)/(\d+)$",re.I)
    with open(path,newline="",encoding="utf-8-sig") as inp:
        reader=csv.DictReader(inp)
        fields=set(reader.fieldnames or [])
        if not {"start","end","strand"}.issubset(fields):
            raise ValueError("GenBank annotations require start,end,strand")
        if not ({"Organism","organism","species"} & fields):
            raise ValueError("GenBank annotations require organism column")
        for idx,row in enumerate(reader,2):
            species=row.get("Organism") or row.get("organism") or row.get("species") or ""
            key=base.norm(species)
            if not key:invalid.append((idx,"missing species"));continue
            hits=go.candidates(row,aliases)
            if not hits:
                unmapped.append((idx,species,row.get("Gene","")));continue
            try:
                start,end=int(row["start"]),int(row["end"])
            except (ValueError,TypeError):
                invalid.append((idx,"invalid coordinates"));continue
            strand=(row.get("strand") or "").strip()
            if strand not in ("+","-") or not (1<=start<=end):
                invalid.append((idx,"invalid strand or interval"));continue
            part=(row.get("part_complete") or "complete").strip().lower()
            if part=="complete":
                number,total=1,1
                # Preserve independent same-named complete loci as separate
                # candidate features for pick_features() ambiguity checks.
                gid=("complete",idx)
            else:
                m=part_re.fullmatch(part)
                if not m:
                    invalid.append((idx,"invalid part_complete"));continue
                number,total=map(int,m.groups())
                if not (1<=number<=total and total>1):
                    invalid.append((idx,"invalid segment index"));continue
                locus=(row.get("G_locus_tag") or "").strip()
                if not locus or locus=="???":
                    # Some valid split features lack locus IDs. Prefer the
                    # explicit source label but retain the accessions.
                    locus=row.get("Gene") or row.get("alt_name") or ""
                gid=("split",locus)
            groupkey=(key,row.get("acc",""),gid)
            grouped[groupkey].append((hits,start,end,strand,idx,species,number,total,row))
    entries_by_species=collections.defaultdict(list)
    for (species_key,acc,gid),pieces in grouped.items():
        pieces.sort(key=lambda x:x[6])
        total=pieces[0][7]
        if (len(pieces)!=total or
            [p[6] for p in pieces]!=list(range(1,total+1)) or
            len({p[7] for p in pieces})!=1 or
            len({p[3] for p in pieces})!=1 or
            len({frozenset(p[0]) for p in pieces})!=1):
            invalid.extend((p[4],"incomplete_or_conflicting_split_locus") for p in pieces)
            continue
        if total>1:
            lengths=[p[2]-p[1]+1 for p in pieces]
            stated={p[8].get("full_len","") for p in pieces if p[8].get("full_len")}
            if len(stated)>1 or (stated and int(next(iter(stated)))!=sum(lengths)):
                invalid.extend((p[4],"split_full_len_mismatch") for p in pieces)
                continue
        first=pieces[0]
        # Keep source genomic segments separately for extraction.
        segments=tuple((p[1]-1,p[2]) for p in pieces) if total>1 else ()
        # Padded processing uses a single anchor for gene ordering; split
        # sequence extraction must use segments, not this virtual end.
        a=first[1]-1
        b=a+sum(p[2]-p[1]+1 for p in pieces)
        entries_by_species[species_key].append((
            first[0],a,b,first[3],acc,first[4],first[5],segments
        ))
    for species_key,entries in entries_by_species.items():
        accessions={e[4] for e in entries if e[4]}
        if len(accessions)>1:
            invalid.extend((e[5],"multiple_accessions") for e in entries)
            continue
        entries.sort(key=lambda e:e[1])
        choices=[(e[0],e[3],e[5]) for e in entries]
        resolved,details=go.resolve(choices,reference)
        for detail in details:
            e=entries[detail["index"]]
            resolution.append((species_key,e[6],e[5],detail["candidates"],
                               detail["status"],detail["assigned"],
                               detail.get("supported",""),
                               detail.get("n_best_assignments","")))
        for e,gene in zip(entries,resolved):
            if gene is not None:
                # Old consumer accepts 6 fields; segment metadata is a
                # seventh optional item only for the new parser.
                by_species[species_key].append(
                    (gene,e[1]+1,e[2],e[3],e[4],e[5],e[7]))
    return by_species,unmapped,invalid,resolution

def canonical_mitos_trna(raw):
    """MITOS2 standard trnX / trnL1 / trnS2 labels, optionally with anticodon."""
    name=str(raw or "").strip()
    name=re.sub(r"^(gene_|transcript_|mt[_-])","",name,flags=re.I)
    name=name.split("(")[0]
    name=re.sub(r"_[0-9]+$","",name)
    name=re.sub(r"[^a-zA-Z0-9]","",name).upper()
    m=re.fullmatch(r"TRN([ARNDCQEGHILKMFPSTWYV])([12]?)",name)
    if not m:return None
    aa,suffix=m.groups()
    if aa in ("L","S") and not suffix:
        return None  # cannot reliably assign the two Leu/Ser isotypes
    if aa not in ("L","S") and suffix:
        return None
    gene="TRN"+aa+suffix
    return gene if gene in base.TRNA else None

def read_mitos_trnas(path,length):
    """Read MITOS2 tRNA gene features, ignoring transcript/exon duplicates."""
    features=[]
    with open(path,encoding="utf-8",errors="replace") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):continue
            parts=line.rstrip("\n").split("\t")
            if len(parts)<9 or parts[2].lower() not in ("gene","trna"):continue
            attrs=dict(x.split("=",1) for x in parts[8].split(";") if "=" in x)
            gene=None
            for col in ("Name","gene_id","ID"):
                gene=canonical_mitos_trna(attrs.get(col,""))
                if gene:break
            if not gene:continue
            try:
                a,b=int(parts[3])-1,int(parts[4])
            except ValueError:continue
            if not (0<=a<length and a<b and b-a<=length and parts[6] in ("+","-")):
                continue
            features.append(base.Feature(gene,a,b,parts[6]))
    return features

def build_feature_sets(rank,fa,gb,trnas,mitos_paths,strict=False):
    """tRNA: tRNAscan > GenBank > MITOS2; CDS/rRNA: GenBank > MITOS2.

    An ambiguous preferred-source call is withheld for QC, not replaced.
    """
    merged={};audit=[];ambiguous=[]
    for name,seq in base.fasta(fa):
        key=base.norm(name);L=len(seq)
        if key=="homosapiens":continue
        gb_features=[]
        for gene,start,end,strand,accession,idx,segments in gb.get(key,[]):
            if gene not in base.EXPECTED:continue
            a=start-1
            # end is a virtual length anchor for split genes. Validate
            # each physical segment independently against the species FASTA.
            if segments:
                if any(not (0<=x<y<=L) for x,y in segments):
                    audit.append((rank,name,gene,"genbank","invalid_segments",accession,idx))
                    continue
                b=a+sum(y-x for x,y in segments)
            else:
                b=end if end>=start else end+L
            if not (0<=a<L and a<b and b-a<=L):
                audit.append((rank,name,gene,"genbank","invalid_interval",accession,idx))
                continue
            gb_features.append(base.Feature(gene,a,b,strand,segments))
        chosen_gb,amb_gb=base.pick_features(gb_features,L)
        chosen_trnas,amb_trnas=base.pick_features(trnas.get(key,[]),L)
        chosen_trnas={g:f for g,f in chosen_trnas.items() if g in base.TRNA}
        mitos_gff=mitos_paths.get(key)
        mitos_features=[]
        if mitos_gff and Path(mitos_gff).is_file():
            # Existing base.read_gff covers MITOS2 CDS/rRNA but NOT tRNAs.
            mitos_features=base.read_gff(mitos_gff,L)+read_mitos_trnas(mitos_gff,L)
        chosen_mitos,amb_mitos=base.pick_features(mitos_features,L)
        chosen={}
        sources={}
        for gene in sorted(base.EXPECTED):
            if gene in base.TRNA:
                priorities=(("trnascan",chosen_trnas,amb_trnas),
                            ("genbank_fallback",chosen_gb,amb_gb),
                            ("mitos2_fallback",chosen_mitos,amb_mitos))
            else:
                priorities=(("genbank",chosen_gb,amb_gb),
                            ("mitos2_fallback",chosen_mitos,amb_mitos))
            status="missing"
            for src,valid,ambiguous_src in priorities:
                if gene in ambiguous_src:
                    status="ambiguous_"+src
                    break
                if gene in valid:
                    chosen[gene]=valid[gene]
                    sources[gene]=src
                    status=src
                    break
            audit.append((rank,name,gene,status,
                          "selected" if gene in chosen else "excluded","",""))
        for gene,n in amb_gb.items():
            ambiguous.append((rank,name,gene,n,"genbank"))
        for gene,n in amb_trnas.items():
            if gene in base.TRNA:
                ambiguous.append((rank,name,gene,n,"trnascan"))
        for gene,n in amb_mitos.items():
            ambiguous.append((rank,name,gene,n,"mitos2"))
        merged[key]=chosen
    n_gb=sum(row[3] in ("genbank","genbank_fallback") and row[4]=="selected" for row in audit)
    counts=collections.Counter(row[3] for row in audit if row[4]=="selected")
    LOG.info("%s: %d GenBank features; tRNAscan primary %d; GenBank tRNA fallback %d; MITOS2 fallback %d",
             rank,n_gb,counts["trnascan"],counts["genbank_fallback"],counts["mitos2_fallback"])
    if n_gb==0:raise ValueError(f"No GenBank genes matched {rank}; check annotations")
    if strict and any(r[4]=="excluded" for r in audit):
        raise ValueError("Strict annotation validation failed; see annotation_source_audit.tsv")
    return merged,audit,ambiguous

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--genbank-annotations",default="data/kingdom_genbank_annotations_split_new.csv",
                   help="Export the kingdom_genes_v2 sheet as CSV with Organism/Gene/start/end/strand")
    p.add_argument("--gene-aliases",required=True,
                   help="genefiltfinal5_2026_09_24.csv synonym table")
    p.add_argument("--fasta-dir",default="data/unrot_fasta")
    p.add_argument("--trnascan-csv",default="data/consolidated_trnascan-2.csv")
    p.add_argument("--mitos2-summary",default="data/mitos2_species_summary.tsv")
    p.add_argument("--human-fasta",default="data/Humans_mtdna.fasta")
    p.add_argument("--human-genbank",default="data/sequence.gb")
    p.add_argument("--output-dir",default="block_results_genbank_trnascan_mitos_fallback_split_v3")
    p.add_argument("--ranks",nargs="+",default=["class"])
    p.add_argument("--approaches",nargs="+",choices=["gene_only","pad50","pad100"],
                   default=["gene_only","pad50","pad100"])
    p.add_argument("--resume-incomplete",action="store_true",help="Reuse validated existing MAFFT caches in an incomplete rank; never overwrite completed stitched output")
    p.add_argument("--enable-control-region",action="store_true",help="Add independent human-anchored CR block to padded stitching")
    p.add_argument("--cr-one-shot",action="store_true",help="Align all control-region species in one MAFFT call, not incremental batches")
    p.add_argument("--longest-tsv",default="longest_all_gene_desert_qc/longest_gene_free_interval_by_species.tsv")
    p.add_argument("--misc",default="data/genbank_misc_ftr.csv")
    p.add_argument("--cr-max-bp",type=int,default=5000)
    p.add_argument("--cr-require-orih",action="store_true",help="Reject all candidate regions lacking complete MITOS2 OriH containment, if predicted")
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--mafft",default="mafft")
    p.add_argument("--max-flank-bp",type=int,default=2500)
    p.add_argument("--flank-batch-size",type=int,default=100)
    a=p.parse_args()
    logging.basicConfig(level=logging.INFO,format="%(asctime)s %(levelname)s %(message)s")
    outroot=Path(a.output_dir).resolve()
    if outroot in {Path(x).resolve() for x in ("block_results_v6","block_results_padded_v1",
            "block_results_genbank_trnascan_v1","block_results_genbank_mitos_v1",
            "block_results_genbank_trnascan_mitos_fallback_v1")}:
        p.error("Do not use existing output folders")
    if a.enable_control_region and "gene_only" in a.approaches:
        p.error("Dedicated CR block currently supports pad50/pad100 only")
    if a.enable_control_region and a.cr_max_bp <= 0:
        p.error("--cr-max-bp must be positive")
    if a.enable_control_region:
        from control_region_block_selection import load_inputs, build_cr_regions
        cr_longest,cr_dloop,cr_annot,cr_mitos,cr_invalid=load_inputs(
            a.longest_tsv,a.genbank_annotations,a.misc,a.mitos2_summary)
    aliases=load_aliases(a.gene_aliases)
    human=list(base.fasta(a.human_fasta))[0][1]
    reference_features=load_human_genbank(a.human_genbank,human,base.Feature,base.EXPECTED)
    reference=[(g,reference_features[g].strand) for g in sorted(reference_features,key=lambda g:reference_features[g].start)]
    gb,unmapped,invalid,resolution=load_genbank_csv(a.genbank_annotations,aliases,reference)
    if not gb:raise ValueError("No recognized GenBank annotation rows. Check aliases and Organism names.")
    split_rows=[]
    for organism,items in gb.items():
        for gene,start,end,strand,acc,row,segments in items:
            if segments:
                split_rows.append((
                    organism,gene,acc,strand,len(segments),
                    ";".join(f"{a+1}-{b}" for a,b in segments),
                    sum(b-a for a,b in segments),row
                ))
    outroot.mkdir(parents=True,exist_ok=True)
    base.write_tsv(outroot/"split_loci_qc.tsv",split_rows,[
        "species","gene","accession","strand","n_segments",
        "segments_1based_inclusive","total_gene_bp","first_source_row"
    ])
    LOG.info("Split GenBank features retained after gene-name resolution: %d",len(split_rows))
    trnas=base.read_trnas(a.trnascan_csv)
    with open(a.mitos2_summary,newline="",encoding="utf-8-sig") as fh:
        mitos={base.norm(r["species"]):r["result_gff"] for r in csv.DictReader(fh,delimiter="\t")
               if r.get("species") and r.get("result_gff")}
    orig_base_read=base.read_gff
    orig_padded_read=padded.read_gff
    orig_base_trnas=base.read_trnas
    orig_padded_trnas=padded.read_trnas
    for rank in a.ranks:
        fa=Path(a.fasta_dir)/(rank+"_chrm.faa")
        if not fa.exists():raise FileNotFoundError(fa)
        selected,audit,ambiguous=build_feature_sets(rank,fa,gb,trnas,mitos)
        cr_selected=None
        if a.enable_control_region:
            cr_selected,cr_qc=build_cr_regions(
                rank,fa,cr_longest,cr_dloop,cr_annot,cr_mitos,
                allow_unmatched=not a.cr_require_orih,
                max_region_bp=a.cr_max_bp)
        audit_dir=outroot/"annotation_qc"/rank;audit_dir.mkdir(parents=True,exist_ok=True)
        if a.enable_control_region:
            base.write_tsv(audit_dir/"control_region_candidates.tsv",cr_qc,
                           list(cr_qc[0]) if cr_qc else ["rank","species"])
        base.write_tsv(audit_dir/"annotation_source_audit.tsv",audit,
                       ["rank","species","gene","source","status","accession","row"])
        base.write_tsv(audit_dir/"ambiguous_gene_annotations.tsv",ambiguous,
                       ["rank","species","gene","n_loci","source"])
        base.write_tsv(audit_dir/"unmapped_gene_names.tsv",unmapped,
                       ["row","species","raw_gene"])
        base.write_tsv(audit_dir/"invalid_rows.tsv",invalid,["row","reason"])
        base.write_tsv(audit_dir/"gene_order_resolutions.tsv",resolution,
                       ["organism_key","species","row","candidates","status","assigned","supported","n_best_assignments"])
        # The existing run() code checks that each nonhuman species has a
        # 'GFF' path. Use the actual FASTA as an existing path and substitute
        # the merged in-memory feature map at read_gff(). The original modules
        # and their on-disk files remain unchanged.
        # Put a species key in a lightweight proxy path and intercept its
        # content; selected annotations are already prepared above.
        proxy_dir=audit_dir/"feature_proxies";proxy_dir.mkdir(exist_ok=True)
        proxy_paths={}
        for species in selected:
            file=proxy_dir/(species+".features")
            file.touch(exist_ok=True)
            proxy_paths[species]=str(file)
        def read_selected(path,length):
            key=Path(path).stem
            return list(selected[key].values())
        base.read_gff=read_selected
        padded.read_gff=read_selected
        empty=collections.defaultdict(list)
        base.read_trnas=lambda path:empty
        padded.read_trnas=lambda path:empty
        for approach in a.approaches:
            target=outroot/approach/rank
            if target.exists() and any(target.iterdir()):
                stitched=target/(rank+"_stitched_aln.fasta")
                if not a.resume_incomplete or stitched.exists():
                    raise FileExistsError(f"Refusing to overwrite existing results: {target}; use --resume-incomplete only when no stitched alignment exists")
                LOG.info("Resuming incomplete %s/%s using validated MAFFT caches",approach,rank)
            args=SimpleNamespace(output_dir=str(outroot/approach),
                 human_fasta=a.human_fasta,human_genbank=a.human_genbank,
                 threads=a.threads,mafft=a.mafft,
                 max_flank_sequences=300,max_flank_bp=a.max_flank_bp,
                 flank_batch_size=a.flank_batch_size,keep_intermediate=True,
                 padding=50 if approach=="pad50" else 100,
                 cr_regions=cr_selected,cr_max_bp=a.cr_max_bp,cr_one_shot=a.cr_one_shot)
            if approach=="gene_only":
                base.run(rank,fa,proxy_paths,empty,args)
            else:
                padded.run(rank,fa,proxy_paths,empty,args)
        base.read_gff=orig_base_read;padded.read_gff=orig_padded_read
        base.read_trnas=orig_base_trnas;padded.read_trnas=orig_padded_trnas

if __name__=="__main__":main()
