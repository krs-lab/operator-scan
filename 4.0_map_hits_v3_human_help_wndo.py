"""
Map motif hits from a TSV file to nearby genes from a GFF3 annotation file.

Usage:  python3 4_map_hits.py hits.tsv annotation.gff > mapped_hits.tsv
"""

import csv
import sys
from Bio.Seq import Seq

# ---------------------------------------------------------------
# 1. SETTINGS AND INPUT PATHS
# ---------------------------------------------------------------
def print_help():
    print("""Usage:
    python3 4_map_hits.py <hits.tsv> <annotation.gff> > mapped_hits.tsv

Map motif hits to nearby genes from a GFF3 annotation file.

Arguments:
    hits.tsv        tab-separated motif hits with the columns:
                    species, record, start, end, mismatches, sequence
    annotation.gff  GFF3 gene annotation (only "gene" features are used;
                    locus_tag and Name/gene attributes are read)

Output (tab-separated, printed to stdout, so redirect it to a file):
    species, record, start, end, mm, sequence, gene, name, gene_strand,
    dist, proximal_half_mm, call

    call = upstream              hit is within -300 to +10 bp of a gene start
                                 (300 bp upstream to 10 bp into the gene;
                                 dist is negative when the hit is inside the gene)
                                 (gene, name, gene_strand, dist and
                                 proximal_half_mm are filled in)
    call = inside <locus_tag>    hit overlaps that gene
    call = no gene within 300bp  no gene start found within 300 bp upstream

    proximal_half_mm = mismatches of the gene-proximal 7-base half-site
                       against GTTGACG

Example:
    python3 4_map_hits.py hits.tsv annotation.gff > mapped_hits.tsv

Options:
    -h, --help      show this help message and exit""")


if len(sys.argv) == 2 and sys.argv[1] in ("-h", "--help"):
    print_help()
    sys.exit(0)
if len(sys.argv) != 3:
    print("Error: expected 2 arguments.\n", file=sys.stderr)
    print_help()
    sys.exit(1)

hits_file = sys.argv[1]
gff_file = sys.argv[2]

MAX_UPSTREAM_DISTANCE = 300
MAX_DOWNSTREAM_DISTANCE = 10
PROXIMAL_HALF_MOTIF = "GTTGACG"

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
]
print("\t".join(header))

with open(hits_file, "r", encoding="utf-8", newline="") as hits_handle:
    reader = csv.DictReader(hits_handle, delimiter="\t")

    for row in reader:
        record_id = row["record"]
        if record_id not in records_with_genes:
            continue

        hit_start = int(row["start"])
        hit_end = int(row["end"])
        sequence = row["sequence"]
        species = row["species"]
        mismatches = row["mismatches"]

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
                proximal_half = sequence[-7:]
            else:
                leading_half = Seq(sequence[:7])
                proximal_half = str(leading_half.reverse_complement())

            half_mismatches = 0
            for base_observed, base_expected in zip(proximal_half, PROXIMAL_HALF_MOTIF):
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
            ]
            print("\t".join(output_row))