#!/usr/bin/env python3
"""Make scrambled versions of an operator motif for use as a control.

The motif may contain A, C, G, T and N. N positions are never shuffled.

Modes:
  mirror  motif is an inverted repeat (left half = reverse complement of right
          half). Only the left half is shuffled and the right half is rebuilt
          as its reverse complement, so every control keeps the same structure.
  free    all non-N bases are shuffled among the non-N positions, no mirroring.
  auto    mirror if the motif is an inverted repeat, otherwise free (default).
"""
import argparse
import random
import sys
from collections import Counter
from math import factorial, prod

EXAMPLES = """
examples:
  python3 scramble_motif.py CGTCAACNNNNNGTTGACG
  python3 scramble_motif.py CGTCAACNNNNNGTTGACG -mode free -max 5000 -o free.tsv
  python3 scramble_motif.py CGTCAACNNNNNGTTGACG -count-only

output:
  TSV with three columns, one control motif per line:
    id          stable name (scr_001, scr_002, ...), numbered in sorted motif order
    scrambled   the control motif
    mm_to_real  number of positions that differ from the real motif
  The real motif and its reverse complement are never included.
"""

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


def mismatches(a, b):
    """Number of positions that differ between two motifs of equal length."""
    return sum(x != y for x, y in zip(a, b))


def n_perms(letters):
    c = Counter(letters)
    return factorial(len(letters)) // prod(factorial(v) for v in c.values())


def all_perms(counts, n):
    """Yield every distinct arrangement of a multiset, no duplicates."""
    if n == 0:
        yield ""
        return
    for b in sorted(counts):
        if counts[b]:
            counts[b] -= 1
            for rest in all_perms(counts, n - 1):
                yield b + rest
            counts[b] += 1


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, epilog=EXAMPLES,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("motif", help="motif sequence, e.g. CGTCAACNNNNNGTTGACG")
    p.add_argument("-mode", choices=["auto", "mirror", "free"], default="auto",
                   help="how to scramble (default auto)")
    p.add_argument("-max", type=int, default=10000, metavar="N", dest="max_n",
                   help="max controls to write; random sample if more exist (default 10000)")
    p.add_argument("-seed", type=int, default=1, help="random seed for sampling (default 1)")
    p.add_argument("-o", default="scrambled_motifs.tsv", metavar="FILE",
                   help="output TSV (default scrambled_motifs.tsv)")
    p.add_argument("-count-only", action="store_true",
                   help="only report how many versions are possible, write no file")
    return p.parse_args()


def main():
    a = parse_args()
    motif = a.motif.upper()
    bad = sorted(set(motif) - set("ACGTN"))
    if bad:
        sys.exit(f"ERROR: unsupported character(s): {', '.join(bad)} (use A, C, G, T, N)")
    if set(motif) == {"N"}:
        sys.exit("ERROR: motif has no A/C/G/T bases to scramble")

    # split into left half, central N run, right half (mirror mode needs this)
    first, last = motif.find("N"), motif.rfind("N")
    left = motif[:first] if first > 0 else ""
    right = motif[last + 1:] if 0 <= last < len(motif) - 1 else ""
    middle = motif[len(left):len(motif) - len(right)]
    is_ir = bool(left) and "N" not in left + right and set(middle) <= {"N"} \
        and revcomp(left) == right

    mode = a.mode
    if mode == "auto":
        mode = "mirror" if is_ir else "free"
    if mode == "mirror" and not is_ir:
        sys.exit("ERROR: motif is not an inverted repeat (half-sites are not reverse "
                 "complements around a central N run); use -mode free")

    if mode == "mirror":
        letters = list(left)

        def build(arr):
            return arr + middle + revcomp(arr)
    else:
        positions = [i for i, b in enumerate(motif) if b != "N"]
        letters = [motif[i] for i in positions]

        def build(arr):
            out = list(motif)
            for i, b in zip(positions, arr):
                out[i] = b
            return "".join(out)

    total = n_perms(letters)
    exclude = {motif, revcomp(motif.replace("N", "N"))} if mode == "free" else {motif}
    exclude = {motif}
    exclude.add(revcomp(motif))  # N is unchanged by revcomp (maketrans leaves it)
    controls_possible = total - len(exclude & {build("".join(letters))})

    print(f"motif:               {motif}")
    print(f"mode:                {mode}" + (" (inverted repeat detected)" if is_ir else ""))
    print(f"bases shuffled:      {len(letters)} ({''.join(sorted(letters))})")
    print(f"distinct versions:   {total} (including the real motif)")
    print(f"possible controls:   {controls_possible} (real motif excluded)")
    print(f"smallest p-value:    {1 / total:.2g} (1 / {total})")
    if a.count_only:
        return

    counts = Counter(letters)
    if total <= a.max_n * 2 or total <= 200000:
        picks = [m for m in (build(x) for x in all_perms(counts, len(letters)))
                 if m not in exclude]
        if len(picks) > a.max_n:
            picks = random.Random(a.seed).sample(picks, a.max_n)
            print(f"sampled {a.max_n} of {len(picks) + 0} controls (seed {a.seed})")
    else:
        rng, seen, tries = random.Random(a.seed), set(), 0
        while len(seen) < a.max_n and tries < a.max_n * 50:
            arr = letters[:]
            rng.shuffle(arr)
            m = build("".join(arr) if mode == "mirror" else arr)
            if m not in exclude:
                seen.add(m)
            tries += 1
        picks = sorted(seen)
        print(f"too many to list; random sample of {len(picks)} controls (seed {a.seed})")

    with open(a.o, "w") as fh:
        fh.write("id\tscrambled\tmm_to_real\n")
        fh.writelines(f"scr_{i:03d}\t{m}\t{mismatches(m, motif)}\n"
                      for i, m in enumerate(sorted(picks), 1))
    print(f"wrote {len(picks)} controls to {a.o}")


if __name__ == "__main__":
    main()
