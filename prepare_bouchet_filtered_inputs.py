#!/usr/bin/env python3
"""Prepare Bouchet inputs without modifying original FASTAs or MITOS2 TSV."""
import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

RANKS = ("kingdom", "phylum", "subphylum", "superclass", "class",
         "superorder", "order", "suborder", "infraorder", "parvorder")

def norm(s):
    return re.sub(r"[^a-z0-9]", "", s.casefold())

def exclusion_lists(path):
    mapping = defaultdict(dict)
    rank = None
    header = re.compile(r"^([a-z]+)\s+\((\d+) species\)$")
    expected = {}
    for lineno, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("Species with") or line.startswith("Each listed"):
            continue
        match = header.fullmatch(line)
        if match:
            rank = match.group(1)
            if rank not in RANKS:
                raise ValueError(f"Unknown rank on line {lineno}: {rank}")
            expected[rank] = int(match.group(2))
            continue
        parts = line.split("\t")
        if rank is None or len(parts) != 2 or not parts[1].isdigit():
            raise ValueError(f"Unexpected exclusion line {lineno}: {line}")
        species, count = parts[0].strip(), int(parts[1])
        if count <= 5:
            raise ValueError(f"Expected >5 ambiguous bases: {line}")
        key = norm(species)
        if key in mapping[rank]:
            raise ValueError(f"Duplicate species in {rank}: {species}")
        mapping[rank][key] = (species, count)
    if set(expected) != set(RANKS):
        raise ValueError(f"Missing ranks: {set(RANKS)-set(expected)}")
    for rank in RANKS:
        if len(mapping[rank]) != expected[rank]:
            raise ValueError(f"Incorrect count for {rank}: {len(mapping[rank])} vs {expected[rank]}")
    return mapping

def read_fasta(path):
    header = None
    chunks = []
    with path.open() as inp:
        for line in inp:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].strip()
                chunks = []
            elif header is not None:
                chunks.append(line.strip())
        if header is not None:
            yield header, "".join(chunks)

def write_fasta(path, records):
    with path.open("w") as out:
        for name, seq in records:
            out.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i:i+80] + "\n")

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--exclusions", default="data/ambiguous_bases_by_rank.txt")
    p.add_argument("--input-dir", default="data/unrot_fasta")
    p.add_argument("--output-dir", default="data/unrot_fasta_bouchet_filtered")
    p.add_argument("--mitos2-summary", default="data/mitos2_species_summary.tsv")
    p.add_argument("--mitos2-root", required=True, help="Absolute Bouchet mitos2_anand directory")
    p.add_argument("--mapped-summary", default="data/mitos2_species_summary_bouchet.tsv")
    p.add_argument("--report", default="data/bouchet_filtered_species_report.tsv")
    args = p.parse_args()
    exclusions = exclusion_lists(Path(args.exclusions))
    source, dest = Path(args.input_dir), Path(args.output_dir)
    if dest.resolve() == source.resolve():
        p.error("Output FASTA directory must differ from input")
    if dest.exists() and any(dest.iterdir()):
        p.error("Filtered FASTA output directory already contains files; avoid mixing different runs")
    staged = {}
    report = []
    for rank in RANKS:
        infile = source / f"{rank}_chrm.faa"
        if not infile.is_file():
            raise FileNotFoundError(infile)
        rows = list(read_fasta(infile))
        names = [norm(name) for name, _ in rows]
        if len(names) != len(set(names)):
            raise ValueError(f"Duplicate normalized FASTA IDs in {rank}")
        if "homosapiens" not in names:
            raise ValueError(f"Human reference missing in {rank}")
        ban = exclusions[rank]
        unmatched = set(ban) - set(names)
        if unmatched:
            raise ValueError(f"{rank}: {len(unmatched)} listed exclusions not present in FASTA: " +
                             ", ".join(sorted(ban[x][0] for x in unmatched)[:10]))
        if "homosapiens" in ban:
            raise ValueError("Cannot exclude Homo sapiens reference")
        kept = [(n,s) for n,s in rows if norm(n) not in ban]
        staged[rank] = kept
        report.append((rank,len(rows),len(ban),len(kept)))
        print(f"{rank}: original={len(rows)}, excluded={len(ban)}, remaining={len(kept)}")

    root = Path(args.mitos2_root).resolve() / "mitos2_results"
    with Path(args.mitos2_summary).open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = reader.fieldnames
        mitos_rows = list(reader)
    if not fields or "result_gff" not in fields:
        raise ValueError("MITOS2 TSV needs result_gff column")
    missing = []
    for row in mitos_rows:
        old = (row.get("result_gff") or "").strip()
        if not old:
            continue
        marker = "mitos2_results/"
        if marker not in old:
            if Path(old).is_file():
                continue
            missing.append(old)
            continue
        new = root / old.split(marker,1)[1]
        if not new.is_file():
            missing.append(str(new))
        else:
            row["result_gff"] = str(new)
    if missing:
        raise FileNotFoundError(f"{len(missing)} unresolved MITOS2 GFF paths, examples: {missing[:8]}")
    dest.mkdir(parents=True,exist_ok=False)
    for rank, rows in staged.items():
        write_fasta(dest / f"{rank}_chrm.faa", rows)
    mapped = Path(args.mapped_summary)
    mapped.parent.mkdir(parents=True, exist_ok=True)
    with mapped.open("w", newline="") as fh:
        writer=csv.DictWriter(fh,fieldnames=fields,delimiter="\t")
        writer.writeheader()
        writer.writerows(mitos_rows)
    with Path(args.report).open("w",newline="") as fh:
        writer=csv.writer(fh,delimiter="\t")
        writer.writerow(["rank","original","excluded","remaining"])
        writer.writerows(report)
    print(f"Saved filtered input: {dest}; MITOS2 summary: {mapped}")

if __name__ == "__main__":
    main()
