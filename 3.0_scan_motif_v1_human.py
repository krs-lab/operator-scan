"""
Scan genomes for an operator motif, allowing up to 2 mismatches.

Usage:  python3 3_scan_motif.py genomes_folder/ > hits.tsv
"""
import glob
import os
import sys
from Bio import SeqIO

# ---------------------------------------------------------------
# 1. SETTINGS
# ---------------------------------------------------------------
MOTIF = "CGTCAACNNNNNGTTGACG"   # N = any base (wildcard, never checked)
MAX_MISMATCHES = 2
MOTIF_LENGTH = len(MOTIF)       # 19

# Collect only positions that must match a specific nucleotide.
# Leaving out N bases means they can never trigger a mismatch.
checked_positions = []
for position, expected_base in enumerate(MOTIF):
    if expected_base != "N":
        checked_positions.append((position, expected_base))

# ---------------------------------------------------------------
# 2. FIND THE GENOME FILES
# ---------------------------------------------------------------
folder = sys.argv[1]
genome_files = []
for extension in ("fna", "fasta", "fa"):
    pattern_glob = os.path.join(folder, f"*.{extension}")
    genome_files.extend(glob.glob(pattern_glob))
genome_files = sorted(genome_files)

# ---------------------------------------------------------------
# 3. HELPER: count mismatches for one window of the genome
# ---------------------------------------------------------------
def count_mismatches(genome, window_start, max_allowed):
    """Return mismatch count for window, stopping early if over max_allowed."""
    mismatches = 0
    for offset, expected_base in checked_positions:
        if genome[window_start + offset] != expected_base:
            mismatches += 1
            if mismatches > max_allowed:
                break
    return mismatches

# ---------------------------------------------------------------
# 4. SCAN EVERY GENOME
# ---------------------------------------------------------------
print("species\tfile\trecord\tstart\tend\tmismatches\tsequence")

for path in genome_files:
    file_name = os.path.basename(path)

    for record in SeqIO.parse(path, "fasta"):
        # Example: ">NC_000962.3 Mycobacterium tuberculosis H37Rv, complete genome"
        species = record.description.split(" ", 1)[1].split(",")[0]
        genome = str(record.seq).upper()
        last_window_start = len(genome) - MOTIF_LENGTH

        for window_start in range(last_window_start + 1):
            mismatches = count_mismatches(genome, window_start, MAX_MISMATCHES)

            if mismatches <= MAX_MISMATCHES:
                start_1based = window_start + 1
                end_1based = window_start + MOTIF_LENGTH
                site_sequence = genome[window_start : window_start + MOTIF_LENGTH]
                print(
                    species,
                    file_name,
                    record.id,
                    start_1based,
                    end_1based,
                    mismatches,
                    site_sequence,
                    sep="\t",
                )
