"""
generate_datasets.py
Builds six synthetic DNA datasets with a planted motif and a known answer key.

  exact / fuzzy (each planted base has a 20% chance of being swapped)
  x  100% / 50% / 20% of sequences carrying the motif

Each dataset: 100 sequences x 100 bases, uniform random background.
Outputs go to ./data/:
  <name>.fasta        sequences for MEME / STREME / FIMO
  <name>_truth.csv    answer key: seq_id, has_motif, start (1-based), site
  planted_motifs.meme the true motif in MEME format (Tomtom target)

Run:  python generate_datasets.py
A fixed seed (42) makes the output identical on every run.
"""
import csv
import os
import random

MOTIF = "TGACGTCATCGA"
BASES = "ACGT"
N_SEQS = 100
SEQ_LEN = 100
SEED = 42
FUZZ_LEVELS = {"exact": 0.0, "fuzzy": 0.20}
FREQUENCIES = [100, 50, 20]
OUT = "data"


def mutate(motif, p, rng):
    out = []
    for base in motif:
        if rng.random() < p:
            out.append(rng.choice([b for b in BASES if b != base]))
        else:
            out.append(base)
    return "".join(out)


def make_dataset(fuzz, pct, rng):
    chosen = set(rng.sample(range(N_SEQS), N_SEQS * pct // 100))
    seqs, truth = [], []
    for i in range(N_SEQS):
        sid = f"seq{i + 1:03d}"
        seq = [rng.choice(BASES) for _ in range(SEQ_LEN)]
        if i in chosen:
            site = mutate(MOTIF, fuzz, rng)
            start = rng.randrange(SEQ_LEN - len(MOTIF) + 1)  # 0-based
            seq[start:start + len(MOTIF)] = site
            truth.append([sid, "yes", start + 1, site])       # 1-based, like MEME/FIMO
        else:
            truth.append([sid, "no", "", ""])
        seqs.append((sid, "".join(seq)))
    return seqs, truth


def write_meme_motif(path):
    lines = ["MEME version 5", "", "ALPHABET= ACGT", "", "strands: + -", "",
             "Background letter frequencies",
             "A 0.25 C 0.25 G 0.25 T 0.25", "",
             f"MOTIF {MOTIF} planted", "",
             f"letter-probability matrix: alength= 4 w= {len(MOTIF)} nsites= 100 E= 0"]
    for base in MOTIF:
        lines.append("  " + "  ".join("1.000000" if b == base else "0.000000" for b in BASES))
    open(path, "w").write("\n".join(lines) + "\n")


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = random.Random(SEED)
    for fuzz_name, fuzz in FUZZ_LEVELS.items():
        for pct in FREQUENCIES:
            name = f"{fuzz_name}_{pct}pct"
            seqs, truth = make_dataset(fuzz, pct, rng)
            with open(f"{OUT}/{name}.fasta", "w") as f:
                for sid, s in seqs:
                    f.write(f">{sid}\n{s}\n")
            with open(f"{OUT}/{name}_truth.csv", "w", newline="") as f:
                w = csv.writer(f)
                w.writerow(["seq_id", "has_motif", "start", "site"])
                w.writerows(truth)
            print(f"{name}: {sum(t[1] == 'yes' for t in truth)} planted sites")
    write_meme_motif(f"{OUT}/planted_motifs.meme")


if __name__ == "__main__":
    main()
