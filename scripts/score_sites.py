"""
score_sites.py
Grades one motif-finding run against its answer key and appends a row to results.csv.

Usage:
  python score_sites.py <truth.csv> <output file> <meme|fimo> <run label>

  meme  -> reads the sites of the top motif (MEME-1) from MEME's meme.txt
  fimo  -> reads hits from FIMO's fimo.tsv, keeping only p <= 0.0001

A reported site is CORRECT if its sequence really carries the planted motif,
that planted site has not already been counted, and the reported site overlaps
the planted 12 bases by at least 6 bases. Every other reported site is FALSE.
Planted sites that no correct site covers are MISSED.
"""
import csv
import os
import re
import sys

MOTIF_LEN = 12
MIN_OVERLAP = 6
FIMO_P = 1e-4
RESULTS = "results.csv"


def load_truth(path):
    truth = {}
    with open(path) as f:
        for row in csv.DictReader(f):
            truth[row["seq_id"]] = int(row["start"]) if row["has_motif"] == "yes" else None
    return truth


def read_meme(path, motif_number=1):
    """Sites (seq, start, end) of MEME-<n> from meme.txt (all positions 1-based)."""
    text = open(path).read()
    header = re.search(rf"Motif \S+ MEME-{motif_number} sites sorted by position p-value", text)
    if not header:
        sys.exit(f"No 'MEME-{motif_number} sites sorted by position p-value' block in {path}")
    width = int(re.search(rf"MOTIF \S+ MEME-{motif_number}\s+width =\s+(\d+)", text).group(1))
    block = text[header.end():].split("\n")
    sites, started = [], False
    for line in block[1:]:
        if line.startswith("-----") and started:
            break                                 # end of the site list
        tok = line.split()
        if len(tok) < 3 or line.startswith("Sequence name") or line.startswith("-"):
            continue                              # header and divider lines
        i = 2 if tok[1] in "+-" else 1          # strand column only when both strands searched
        if tok[i].isdigit():
            started = True
            start = int(tok[i])
            sites.append((tok[0], start, start + width - 1))
    return sites


def read_fimo(path):
    """Hits from fimo.tsv with p <= 0.0001, overlapping hits in one sequence merged (best p kept)."""
    hits = []
    with open(path) as f:
        rows = [l for l in f if l.strip() and not l.startswith("#")]
    for row in csv.DictReader(rows, delimiter="\t"):
        p = float(row["p-value"])
        if p <= FIMO_P:
            hits.append((row["sequence_name"], int(row["start"]), int(row["stop"]), p))
    hits.sort(key=lambda h: h[3])                 # best first
    kept = []
    for seq, s, e, p in hits:                     # one hit per spot: the motif's palindromic core
        if not any(k[0] == seq and s <= k[2] and k[1] <= e for k in kept):   # can hit both strands
            kept.append((seq, s, e, p))
    return [(seq, s, e) for seq, s, e, p in kept]


def overlap(a_start, a_end, b_start, b_end):
    return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)


def score(truth, sites):
    planted = sum(v is not None for v in truth.values())
    counted, correct, false = set(), 0, 0
    for seq, s, e in sites:
        p = truth.get(seq)
        if (p is not None and seq not in counted
                and overlap(s, e, p, p + MOTIF_LEN - 1) >= MIN_OVERLAP):
            correct += 1
            counted.add(seq)
        else:
            false += 1
    missed = planted - correct
    precision = correct / (correct + false) if correct + false else 0.0
    recall = correct / planted if planted else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return dict(planted=planted, reported=len(sites), correct=correct, false=false,
                missed=missed, precision=round(precision, 3), recall=round(recall, 3),
                f1=round(f1, 3))


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    truth_path, out_path, kind, label = sys.argv[1:]
    truth = load_truth(truth_path)
    sites = read_meme(out_path) if kind == "meme" else read_fimo(out_path)
    row = {"run": label, **score(truth, sites)}
    new = not os.path.exists(RESULTS)
    with open(RESULTS, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(row))
        if new:
            w.writeheader()
        w.writerow(row)
    print(row)


if __name__ == "__main__":
    main()
