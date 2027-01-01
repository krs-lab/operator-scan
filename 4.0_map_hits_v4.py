"""
Map motif hits from a TSV file to nearby genes from a GFF3 annotation file.

Usage:  python3 4_map_hits.py -real MOTIF_OR_TSV hits.tsv annotation.gff > mapped_hits.tsv
        python3 4_map_hits.py -scr MOTIF_OR_TSV hits.tsv annotation.gff > mapped_hits.tsv
"""

import argparse
import csv
import os
import sys
from Bio.Seq import Seq

MAX_UPSTREAM_DISTANCE = 300
MAX_DOWNSTREAM_DISTANCE = 9
SEQ_COLUMNS = ("scrambled", "motif", "sequence")
COMP = str.maketrans("ACGT", "TGCA")

# ---------------------------------------------------------------
# 1. SETTINGS AND INPUT PATHS
# ---------------------------------------------------------------
HELP_TEXT = """Map motif hits to nearby genes from a GFF3 annotation file.

Arguments:
    hits.tsv        tab-separated motif hits (output of the scan script) with
                    the columns: species, record, start, end, mismatches,
                    sequence, motif_id
                    (a hits file without motif_id is accepted if exactly one
                    motif is given; all hits are then assigned to it)
    annotation.gff  GFF3 gene annotation (only "gene" features are used;
                    locus_tag and Name/gene attributes are read)

Motifs (at least one of -real / -scr is required):
    -real MOTIF     real motif: a motif string or a TSV file
    -scr MOTIF      scrambled motif(s): a motif string or a TSV file
    Same format as the scan script. A TSV needs a header with a sequence
    column named scrambled, motif or sequence, and optionally an id column.
    Motif ids must match the motif_id column of the hits file. Hits whose
    motif_id is not among the motifs given are skipped (so a hits file with
    real and scrambled hits can be mapped in two runs, -real then -scr).
    Every motif must be an inverted repeat around a run of N (left half-site =
    reverse complement of right half-site).

Output (tab-separated, printed to stdout, so redirect it to a file):
    species, record, start, end, mm, sequence, gene, name, gene_strand,
    dist, proximal_half_mm, call, motif_id

    call = upstream              hit is within -300 to +10 bp of a gene start
                                 (300 bp upstream to 10 bp into the gene;
                                 dist is negative when the hit is inside the gene)
                                 (gene, name, gene_strand, dist and
                                 proximal_half_mm are filled in)
    call = inside <locus_tag>    hit overlaps that gene
    call = no gene within 300bp  no gene start found within 300 bp upstream

    proximal_half_mm = mismatches of the gene-proximal half-site against the
                       right half-site of that hit's own motif
                       (GTTGACG for CGTCAACNNNNNGTTGACG)

A summary (hits read, mapped, skipped, record IDs matched against the GFF)
is printed to stderr.

Example:
    python3 4_map_hits.py -real CGTCAACNNNNNGTTGACG hits.tsv annotation.gff > mapped_hits.tsv
    python3 4_map_hits.py -scr scrambled_motifs.tsv hits.tsv annotation.gff > mapped_scr.tsv"""

parser = argparse.ArgumentParser(
    usage="python3 4_map_hits.py [-real MOTIF] [-scr MOTIF] hits.tsv annotation.gff > mapped_hits.tsv",
    description=HELP_TEXT, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("hits", help="motif hits TSV")
parser.add_argument("gff", help="GFF3 annotation")
parser.add_argument("-real", help="real motif: string or TSV")
parser.add_argument("-scr", help="scrambled motif(s): string or TSV")
args = parser.parse_args()

if not args.real and not args.scr:
    sys.exit("Error: give at least one of -real or -scr")

hits_file = args.hits
gff_file = args.gff


# ---------------------------------------------------------------
# 1b. READ MOTIFS AND WORK OUT EACH MOTIF'S EXPECTED HALF-SITE
# ---------------------------------------------------------------
def check_motif(motif, source):
    motif = motif.strip().upper()
    bad = sorted(set(motif) - set("ACGTN"))
    if not motif or bad or set(motif) == {"N"}:
        sys.exit(f"ERROR: bad motif '{motif}' from {source} "
                 f"(use A, C, G, T, N and at least one non-N base)")
    return motif


def load_motifs(arg, prefix):
    """Return a list of (motif_id, motif) from a string or a TSV file."""
    if not os.path.isfile(arg):
        name = "real" if prefix == "real" else "scr"
        return [(name, check_motif(arg, f"-{prefix}"))]

    motifs = []
    with open(arg, encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        seq_col = next((c for c in SEQ_COLUMNS if c in (reader.fieldnames or [])), None)
        if seq_col is None:
            sys.exit(f"ERROR: {arg} needs a column named one of: {', '.join(SEQ_COLUMNS)}")
        has_id = "id" in reader.fieldnames
        for n, row in enumerate(reader, 1):
            motif_id = row["id"] if has_id else f"{prefix}_{n:03d}"
            motifs.append((motif_id, check_motif(row[seq_col], arg)))
    if not motifs:
        sys.exit(f"ERROR: no motifs found in {arg}")
    return motifs


def right_half_site(motif_id, motif):
    """Right half-site of an inverted-repeat motif (the part after the N run)."""
    first, last = motif.find("N"), motif.rfind("N")
    left, right = (motif[:first], motif[last + 1:]) if first > 0 else ("", "")
    middle = motif[len(left):len(motif) - len(right)]
    if (not left or not right or "N" in left + right or set(middle) != {"N"}
            or left.translate(COMP)[::-1] != right):
        sys.exit(f"ERROR: motif {motif_id} ({motif}) is not an inverted repeat around "
                 f"a run of N, so its proximal half-site cannot be worked out")
    return right


motifs = []
if args.real:
    motifs += load_motifs(args.real, "real")
if args.scr:
    motifs += load_motifs(args.scr, "scr")
motif_ids = [m[0] for m in motifs]
if len(set(motif_ids)) != len(motif_ids):
    sys.exit("ERROR: motif ids are not unique (check ids in -real and -scr)")

half_sites = {motif_id: right_half_site(motif_id, motif) for motif_id, motif in motifs}

# ---------------------------------------------------------------
# 2. PARSE GENE RECORDS FROM THE GFF FILE
# ---------------------------------------------------------------
genes = []
records_with_genes = set()

with open(gff_file, "r", encoding="utf-8") as gff_handle:
    for line in gff_handle:
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue

        feature_type = fields[2]
        if feature_type != "gene":
            continue

        record_id = fields[0]
        gene_start = int(fields[3])
        gene_end = int(fields[4])
        strand = fields[6]
        attributes_text = fields[8]

        attributes = {}
        for item in attributes_text.split(";"):
            if "=" in item:
                key, value = item.split("=", 1)
                attributes[key] = value

        locus_tag = attributes.get("locus_tag", "")
        if "Name" in attributes:
            gene_name = attributes["Name"]
        else:
            gene_name = attributes.get("gene", "")

        gene_entry = {
            "record": record_id,
            "start": gene_start,
            "end": gene_end,
            "strand": strand,
            "locus_tag": locus_tag,
            "name": gene_name,
        }
        genes.append(gene_entry)
        records_with_genes.add(record_id)

# ---------------------------------------------------------------
# 2b. READ THE HITS AND CHECK RECORD IDS AGAINST THE GFF
# ---------------------------------------------------------------
with open(hits_file, "r", encoding="utf-8", newline="") as hits_handle:
    reader = csv.DictReader(hits_handle, delimiter="\t")
    has_motif_id = "motif_id" in (reader.fieldnames or [])
    hit_rows = list(reader)

if not has_motif_id:
    if len(motifs) != 1:
        sys.exit("ERROR: hits file has no motif_id column, so exactly one motif is "
                 "needed (e.g. -real MOTIF)")
    for row in hit_rows:
        row["motif_id"] = motifs[0][0]

rows_to_map = [r for r in hit_rows if r["motif_id"] in half_sites]
n_skipped_motif = len(hit_rows) - len(rows_to_map)

hit_records = sorted({r["record"] for r in rows_to_map})
unmatched_records = [rec for rec in hit_records if rec not in records_with_genes]
n_unmatched_hits = sum(1 for r in rows_to_map if r["record"] not in records_with_genes)

print(f"hits read: {len(hit_rows)}; skipped (motif_id not in -real/-scr): {n_skipped_motif}; "
      f"to map: {len(rows_to_map)}", file=sys.stderr)
print(f"record IDs in hits: {', '.join(hit_records) or 'none'}", file=sys.stderr)
print(f"record IDs in GFF:  {', '.join(sorted(records_with_genes)) or 'none'}", file=sys.stderr)
if unmatched_records:
    print(f"WARNING: hit records not found in the GFF: {', '.join(unmatched_records)} "
          f"({n_unmatched_hits} hits dropped)", file=sys.stderr)
if not rows_to_map:
    sys.exit("ERROR: no hits to map (check that motif_id values in the hits file match "
             "the motif ids given with -real/-scr)")
if len(unmatched_records) == len(hit_records):
    sys.exit("ERROR: none of the hit record IDs match the GFF first column")

# ---------------------------------------------------------------
# 3. MAP EACH MOTIF HIT TO NEARBY GENES
# ---------------------------------------------------------------
header = [
    "species",
    "record",
    "start",
    "end",
    "mm",
    "sequence",
    "gene",
    "name",
    "gene_strand",
    "dist",
    "proximal_half_mm",
    "call",
    "motif_id",
]
print("\t".join(header))

for row in rows_to_map:
    record_id = row["record"]
    if record_id not in records_with_genes:
        continue

    hit_start = int(row["start"])
    hit_end = int(row["end"])
    sequence = row["sequence"]
    species = row["species"]
    mismatches = row["mismatches"]
    motif_id = row["motif_id"]
    expected_half = half_sites[motif_id]
    half_length = len(expected_half)

    best_upstream = None
    overlapping_locus_tag = None

    for gene in genes:
        if gene["record"] != record_id:
            continue

        gene_start = gene["start"]
        gene_end = gene["end"]
        strand = gene["strand"]
        locus_tag = gene["locus_tag"]
        gene_name = gene["name"]

        # Distance from the hit edge nearest the gene start, along the gene's strand
        # (positive = upstream of the gene start, negative = into the gene).
        if strand == "+":
            distance = gene_start - hit_end
        elif strand == "-":
            distance = hit_start - gene_end
        else:
            distance = None

        # Window: 300 bp upstream to 10 bp into the gene.
        if distance is not None and -MAX_DOWNSTREAM_DISTANCE <= distance <= MAX_UPSTREAM_DISTANCE:
            if best_upstream is None or abs(distance) < abs(best_upstream["distance"]):
                best_upstream = {
                    "distance": distance,
                    "locus_tag": locus_tag,
                    "name": gene_name,
                    "strand": strand,
                }
            continue

        # Check if the hit overlaps the gene coordinates.
        overlaps_gene = (hit_start <= gene_end) and (hit_end >= gene_start)
        if overlaps_gene:
            overlapping_locus_tag = locus_tag
            continue

    if best_upstream is not None:
        distance = best_upstream["distance"]
        locus_tag = best_upstream["locus_tag"]
        gene_name = best_upstream["name"]
        strand = best_upstream["strand"]

        if strand == "+":
            proximal_half = sequence[-half_length:]
        else:
            leading_half = Seq(sequence[:half_length])
            proximal_half = str(leading_half.reverse_complement())

        half_mismatches = 0
        for base_observed, base_expected in zip(proximal_half, expected_half):
            if base_observed != base_expected:
                half_mismatches += 1

        call = "upstream"
        output_row = [
            species,
            record_id,
            str(hit_start),
            str(hit_end),
            str(mismatches),
            sequence,
            locus_tag,
            gene_name,
            strand,
            str(distance),
            str(half_mismatches),
            call,
            motif_id,
        ]
        print("\t".join(output_row))
    else:
        if overlapping_locus_tag is not None:
            call = f"inside {overlapping_locus_tag}"
        else:
            call = "no gene within 300bp"

        output_row = [
            species,
            record_id,
            str(hit_start),
            str(hit_end),
            str(mismatches),
            sequence,
            "",
            "",
            "",
            "",
            "",
            call,
            motif_id,
        ]
        print("\t".join(output_row))
