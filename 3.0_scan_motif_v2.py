"""
Scan genomes for one or more operator motifs, allowing up to 2 mismatches.

Motifs come from -real and/or -scr. Each can be a motif string or a TSV file.
Every hit is labelled with the id of the motif it came from (motif_id column).

Usage:
  python3 3_0_scan_motif_v2.py genomes_folder/ -real CGTCAACNNNNNGTTGACG > hits.tsv
  python3 3_0_scan_motif_v2.py genomes_folder/ -real CGTCAACNNNNNGTTGACG \
          -scr scrambled_motifs.tsv -mode numpy > hits.tsv

TSV input: tab-separated with a header. Sequence column is the first one found
named scrambled, motif or sequence. An optional 'id' column gives the motif
names (the scrambler's scrambled_motifs.tsv works as is). Without an id column,
motifs are named real_001.. / scr_001.. by row.
A motif string is named 'real' (-real) or 'scr' (-scr).

-mode python   loop over windows (original logic)
-mode numpy    vectorised comparison, same hits and same output order
"""
import argparse
import csv
import glob
import os
import sys
import time
from Bio import SeqIO

MAX_MISMATCHES = 2
SEQ_COLUMNS = ("scrambled", "motif", "sequence")


# ---------------------------------------------------------------
# 1. READ MOTIFS (string or TSV)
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


# ---------------------------------------------------------------
# 2. SCAN FUNCTIONS (both return a list of (window_start, mismatches))
# ---------------------------------------------------------------
def scan_python(genome, checked_positions, motif_length):
    found = []
    for window_start in range(len(genome) - motif_length + 1):
        mismatches = 0
        for offset, expected_base in checked_positions:
            if genome[window_start + offset] != expected_base:
                mismatches += 1
                if mismatches > MAX_MISMATCHES:
                    break
        if mismatches <= MAX_MISMATCHES:
            found.append((window_start, mismatches))
    return found


def scan_numpy(genome_array, checked_positions, motif_length):
    n_windows = len(genome_array) - motif_length + 1
    if n_windows <= 0:
        return []
    mismatches = np.zeros(n_windows, dtype=np.int8)
    for offset, expected_base in checked_positions:
        mismatches += genome_array[offset:offset + n_windows] != ord(expected_base)
    starts = np.nonzero(mismatches <= MAX_MISMATCHES)[0]
    return [(int(s), int(mismatches[s])) for s in starts]


# ---------------------------------------------------------------
# 3. MAIN
# ---------------------------------------------------------------
parser = argparse.ArgumentParser(
    description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("folder", help="folder with .fna / .fasta / .fa genomes")
parser.add_argument("-real", help="real motif: string or TSV")
parser.add_argument("-scr", help="scrambled motif(s): string or TSV")
parser.add_argument("-mode", choices=["python", "numpy"], default="python",
                    help="scan method (default python)")
args = parser.parse_args()

if not args.real and not args.scr:
    sys.exit("ERROR: give at least one of -real or -scr")
if args.mode == "numpy":
    import numpy as np

motifs = []
if args.real:
    motifs += load_motifs(args.real, "real")
if args.scr:
    motifs += load_motifs(args.scr, "scr")
ids = [m[0] for m in motifs]
if len(set(ids)) != len(ids):
    sys.exit("ERROR: motif ids are not unique (check ids in -real and -scr)")

# per motif: (id, motif, checked positions, length). N positions are never checked.
prepared = []
for motif_id, motif in motifs:
    checked = [(i, b) for i, b in enumerate(motif) if b != "N"]
    prepared.append((motif_id, motif, checked, len(motif)))

genome_files = []
for extension in ("fna", "fasta", "fa"):
    genome_files.extend(glob.glob(os.path.join(args.folder, f"*.{extension}")))
genome_files = sorted(genome_files)

print("species\tfile\trecord\tstart\tend\tmismatches\tsequence\tmotif_id")

total_hits = 0
scan_seconds = 0.0
for path in genome_files:
    file_name = os.path.basename(path)

    for record in SeqIO.parse(path, "fasta"):
        # Example: ">NC_000962.3 Mycobacterium tuberculosis H37Rv, complete genome"
        species = record.description.split(" ", 1)[1].split(",")[0]
        genome = str(record.seq).upper()
        genome_array = np.frombuffer(genome.encode(), dtype=np.uint8) if args.mode == "numpy" else None

        for motif_id, motif, checked, motif_length in prepared:
            t0 = time.perf_counter()
            if args.mode == "numpy":
                found = scan_numpy(genome_array, checked, motif_length)
            else:
                found = scan_python(genome, checked, motif_length)
            scan_seconds += time.perf_counter() - t0

            for window_start, mismatches in found:
                print(species, file_name, record.id,
                      window_start + 1, window_start + motif_length, mismatches,
                      genome[window_start:window_start + motif_length], motif_id,
                      sep="\t")
            total_hits += len(found)

print(f"mode={args.mode} motifs={len(prepared)} hits={total_hits} "
      f"scan_time={scan_seconds:.2f}s", file=sys.stderr)
