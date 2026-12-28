#!/usr/bin/env python3
"""
codon_diversify.py — reverse-translate a protein into DNA that avoids repeats.

Standard codon optimizers pick the single best codon for each amino acid. When a
protein contains tandem repeats (VP64, SunTag, poly-Q, collagen motifs), that
produces identical DNA for every copy, and synthesis vendors reject it.

This tool does the opposite where it matters: it deliberately spends codon
diversity to break DNA-level repeats, while staying inside a usable codon-usage
and GC envelope.

Usage
-----
  Simplest: paste your protein into SEQUENCE below and press Run. No arguments
  needed — this works in Replit, Thonny, IDLE, Colab or any plain editor.

  Or from a terminal:
  python3 codon_diversify.py --seq MGEKIT...          # protein on the command line
  python3 codon_diversify.py --fasta protein.fa       # or from a FASTA file
  python3 codon_diversify.py --seq ... --k 20 --iters 60000 --report

Options worth knowing
---------------------
  --k            repeat window in bp that the vendor is likely scanning (default 20)
  --min-freq     refuse codons rarer than this in the host (default 0.10)
  --gc-lo/--gc-hi global GC bounds (default 0.40 / 0.60)
  --avoid        comma-separated sites to keep out, e.g. GAATTC,GGATCC
  --seed         reproducible output
"""

import argparse
import math
import random
import re
import sys
from collections import Counter

# ============================================================================
# PASTE YOUR PROTEIN(S) HERE, then just run the file. Line breaks and spaces
# are fine. Use ">name" lines to process several at once; without any ">" line
# the whole block is treated as a single protein. Used when you run with no
# command-line arguments.
# ============================================================================
SEQUENCE = """
>Fragment A   NLS-LacI(2-315)-gp41-1 IntN
MPKKKRKVGSSGSSKPVTLYDVAEYAGVSYQTVSRVVNQASHVSAKTREKVEAAMAELNYIPNRVAQQLAGKQSLLIGVATS
SLALHAPSQIVAAIKSRADQLGASVVVSMVERSGVEACKAAVHNLLAQRVSGLIINYPLDDQDAIAVEAACTNVPALFLDVS
DQTPINSIIFSHEDGTRLGVEHLVALGHQQIALLAGPLSSVSARLRLAGWHKYLTRNQIQPIAEREGDWSAMSGFQQTMQML
NEGIVPTAMLVANDQMALGAMRAITESGLRVGADISVVGYDDTEDSSCYIPPLTTIKQDFRLLGQTSVDRLLQLSQGQAVKG
CLDLKTQVQTPQGMKEISNIQVGDLVLSNTGYNEVLNVFPKSKKKSYKITLEDGKEIICSEEHLFPTQTGEMNISGGLKEGM
CLYVKE

>Fragment B   gp41-1 IntC-LacI(316-360) N316S-NLS-VP64-VP64
MGEKITSLVTKSDGVYELAECDIDSEDLIVMLVHVHNSQLLPVSLVKRKTTLAPNTQTASPRALADSLMQLARQVSRLESGQ
GSSGSSPKKKRKVGSSGSSDALDDFDLDMLGSDALDDFDLDMLGSDALDDFDLDMLGSDALDDFDLDMLGGGGSGGSGGGSG
GSDALDDFDLDMLGSDALDDFDLDMLGSDALDDFDLDMLGSDALDDFDLDML
"""

ADD_STOP_CODON = True    # append a stop codon to each sequence
ADD_HOMOLOGY_ARMS = False  # True to flank the output for In-Fusion assembly

FIVE_ARM = "ccaagctttcgccacc"      # NcoI-HR, sits just upstream of the ATG
THREE_ARM = "ctagcttgactgactgagat"  # NheI-HR, sits just downstream of the stop

# ----------------------------------------------------------------------------
# Homo sapiens codon usage (fraction within each amino-acid family).
# Swap this table out for another host if needed.
# ----------------------------------------------------------------------------
CODON_USAGE = {
    "A": {"GCT": .27, "GCC": .40, "GCA": .23, "GCG": .11},
    "R": {"CGT": .08, "CGC": .19, "CGA": .11, "CGG": .21, "AGA": .20, "AGG": .20},
    "N": {"AAT": .47, "AAC": .53},
    "D": {"GAT": .46, "GAC": .54},
    "C": {"TGT": .45, "TGC": .55},
    "Q": {"CAA": .25, "CAG": .75},
    "E": {"GAA": .42, "GAG": .58},
    "G": {"GGT": .16, "GGC": .34, "GGA": .25, "GGG": .25},
    "H": {"CAT": .41, "CAC": .59},
    "I": {"ATT": .36, "ATC": .48, "ATA": .16},
    "L": {"TTA": .07, "TTG": .13, "CTT": .13, "CTC": .20, "CTA": .07, "CTG": .41},
    "K": {"AAA": .42, "AAG": .58},
    "M": {"ATG": 1.0},
    "F": {"TTT": .45, "TTC": .55},
    "P": {"CCT": .28, "CCC": .33, "CCA": .27, "CCG": .11},
    "S": {"TCT": .18, "TCC": .22, "TCA": .15, "TCG": .06, "AGT": .15, "AGC": .24},
    "T": {"ACT": .24, "ACC": .36, "ACA": .28, "ACG": .12},
    "W": {"TGG": 1.0},
    "Y": {"TAT": .43, "TAC": .57},
    "V": {"GTT": .18, "GTC": .24, "GTA": .11, "GTG": .47},
    "*": {"TAA": .28, "TAG": .20, "TGA": .52},
}

# Repeat windows scored, and how much each matters. Longer exact repeats are
# what vendors flag hardest, so they carry more weight.
K_WEIGHTS = {15: 1.0, 20: 3.0, 25: 6.0}


# ----------------------------------------------------------------------------
# Scoring
# ----------------------------------------------------------------------------
def repeat_penalty(dna: str, k_weights=K_WEIGHTS) -> float:
    """Count duplicated k-mers at several window sizes. Lower is better."""
    total = 0.0
    for k, w in k_weights.items():
        if len(dna) < k:
            continue
        counts = Counter(dna[i:i + k] for i in range(len(dna) - k + 1))
        total += w * sum(c - 1 for c in counts.values() if c > 1)
    return total


def longest_repeat(dna: str, cap: int = 60) -> int:
    """Length of the longest substring that appears more than once."""
    lo, hi, best = 1, min(cap, len(dna) // 2), 0
    while lo <= hi:
        mid = (lo + hi) // 2
        seen = set()
        found = False
        for i in range(len(dna) - mid + 1):
            sub = dna[i:i + mid]
            if sub in seen:
                found = True
                break
            seen.add(sub)
        if found:
            best, lo = mid, mid + 1
        else:
            hi = mid - 1
    return best


def gc_penalty(dna: str, lo: float, hi: float, window: int = 50) -> float:
    """Penalise global and local GC excursions."""
    def gc(s):
        return (s.count("G") + s.count("C")) / len(s) if s else 0.0

    pen = 0.0
    g = gc(dna)
    if g < lo:
        pen += 300 * (lo - g)
    elif g > hi:
        pen += 300 * (g - hi)

    for i in range(0, max(1, len(dna) - window + 1), 10):
        w = gc(dna[i:i + window])
        if w < lo - 0.10:
            pen += 12 * (lo - 0.10 - w)
        elif w > hi + 0.10:
            pen += 12 * (w - hi - 0.10)
    return pen


def homopolymer_penalty(dna: str, max_run: int = 5) -> float:
    pen = 0.0
    for m in re.finditer(r"(A+|T+|G+|C+)", dna):
        run = len(m.group())
        if run > max_run:
            pen += 4.0 * (run - max_run)
    return pen


def site_penalty(dna: str, sites) -> float:
    return 25.0 * sum(dna.count(s) for s in sites)


def usage_penalty(codons, aa_seq) -> float:
    """Mild cost for drifting away from preferred codons, so the optimiser only
    spends rarity where it actually buys repeat-breaking."""
    pen = 0.0
    for aa, cod in zip(aa_seq, codons):
        table = CODON_USAGE[aa]
        best = max(table.values())
        pen += (best - table[cod]) * 2.0
    return pen


def total_score(codons, aa_seq, cfg) -> float:
    dna = "".join(codons)
    return (
        repeat_penalty(dna)
        + gc_penalty(dna, cfg.gc_lo, cfg.gc_hi)
        + homopolymer_penalty(dna)
        + site_penalty(dna, cfg.avoid)
        + usage_penalty(codons, aa_seq)
    )


# ----------------------------------------------------------------------------
# Encoding
# ----------------------------------------------------------------------------
def allowed_codons(aa: str, min_freq: float):
    table = CODON_USAGE[aa]
    ok = {c: f for c, f in table.items() if f >= min_freq}
    return ok if ok else dict(table)  # never strand an amino acid


def naive_encode(aa_seq: str):
    """What a plain optimiser does: always the most frequent codon."""
    return [max(CODON_USAGE[aa].items(), key=lambda kv: kv[1])[0] for aa in aa_seq]


def seeded_encode(aa_seq: str, cfg, rng):
    """Usage-weighted random start, which already breaks most exact repeats."""
    out = []
    for aa in aa_seq:
        ok = allowed_codons(aa, cfg.min_freq)
        out.append(rng.choices(list(ok), weights=list(ok.values()))[0])
    return out


def anneal(aa_seq: str, cfg, rng):
    """Simulated annealing over codon choices."""
    cur = seeded_encode(aa_seq, cfg, rng)
    cur_s = total_score(cur, aa_seq, cfg)
    best, best_s = list(cur), cur_s

    choices = [allowed_codons(aa, cfg.min_freq) for aa in aa_seq]
    movable = [i for i, c in enumerate(choices) if len(c) > 1]
    if not movable:
        return best, best_s

    t0, t1 = 4.0, 0.02
    for step in range(cfg.iters):
        temp = t0 * (t1 / t0) ** (step / max(1, cfg.iters - 1))
        i = rng.choice(movable)
        old = cur[i]
        alt = [c for c in choices[i] if c != old]
        cur[i] = rng.choice(alt)
        new_s = total_score(cur, aa_seq, cfg)
        delta = new_s - cur_s
        if delta <= 0 or rng.random() < math.exp(-delta / max(temp, 1e-9)):
            cur_s = new_s
            if cur_s < best_s:
                best, best_s = list(cur), cur_s
        else:
            cur[i] = old
    return best, best_s


# ----------------------------------------------------------------------------
# Reporting
# ----------------------------------------------------------------------------
def gc_frac(dna):
    return (dna.count("G") + dna.count("C")) / len(dna)


def rare_count(codons, aa_seq, floor=0.12):
    return sum(1 for aa, c in zip(aa_seq, codons) if CODON_USAGE[aa][c] < floor)


def dup_kmers(dna, k):
    counts = Counter(dna[i:i + k] for i in range(len(dna) - k + 1))
    return sum(c - 1 for c in counts.values() if c > 1)


def describe(label, dna, codons, aa_seq, k):
    print(f"{label:<22} {len(dna):>5} bp   "
          f"GC {gc_frac(dna)*100:5.1f}%   "
          f"longest repeat {longest_repeat(dna):>3} bp   "
          f"dup {k}-mers {dup_kmers(dna, k):>4}   "
          f"rare codons {rare_count(codons, aa_seq):>3}")


def wrap(s, n=60):
    return "\n".join(s[i:i + n] for i in range(0, len(s), n))


def parse_records(text):
    """Split FASTA-ish text into [(name, protein), ...].

    Text with no '>' line is treated as a single unnamed protein, so the
    simple one-sequence case keeps working.
    """
    text = text.strip()
    if not text:
        return []
    if not text.startswith(">"):
        return [("sequence", re.sub(r"\s+", "", text).upper())]

    out, name, buf = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                out.append((name, "".join(buf).upper()))
            name, buf = line[1:].strip() or f"seq{len(out) + 1}", []
        elif line:
            buf.append(re.sub(r"\s+", "", line))
    if name is not None:
        out.append((name, "".join(buf).upper()))
    return [(n, s) for n, s in out if s]


# ----------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    src = p.add_mutually_exclusive_group(required=False)
    src.add_argument("--seq", help="protein sequence (one-letter)")
    src.add_argument("--fasta", help="FASTA file containing one protein")
    p.add_argument("--k", type=int, default=20, help="repeat window to report (bp)")
    p.add_argument("--iters", type=int, default=40000, help="annealing steps")
    p.add_argument("--min-freq", type=float, default=0.10,
                   help="reject codons rarer than this")
    p.add_argument("--gc-lo", type=float, default=0.40)
    p.add_argument("--gc-hi", type=float, default=0.60)
    p.add_argument("--avoid", default="", help="comma-separated sites to exclude")
    p.add_argument("--stop", action="store_true", help="append a stop codon")
    p.add_argument("--arms", action="store_true",
                   help="flank output with the In-Fusion homology arms")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--report", action="store_true", help="show before/after stats")
    # parse_known_args, not parse_args: Jupyter and Colab inject their own
    # arguments (-f <kernel.json>) into sys.argv, which would otherwise abort.
    cfg, _unknown = p.parse_known_args()

    cfg.avoid = [s.strip().upper() for s in cfg.avoid.split(",") if s.strip()]

    if cfg.fasta:
        records = parse_records(open(cfg.fasta).read())
    elif cfg.seq:
        records = parse_records(cfg.seq)
    else:
        # Run with no arguments: fall back to the SEQUENCE block at the top,
        # so this works in editors that cannot pass command-line arguments.
        records = parse_records(SEQUENCE)
        cfg.report = True
        cfg.stop = cfg.stop or ADD_STOP_CODON
        cfg.arms = cfg.arms or ADD_HOMOLOGY_ARMS
        if not records:
            sys.exit("error: paste a protein into SEQUENCE at the top of this "
                     "file, or pass --seq / --fasta")

    inv = {c: a for a, t in CODON_USAGE.items() for c in t}

    for n, (name, aa) in enumerate(records):
        if cfg.stop and not aa.endswith("*"):
            aa += "*"

        bad = sorted(set(aa) - set(CODON_USAGE))
        if bad:
            sys.exit(f"error: '{name}' has unrecognised residues {bad}")

        rng = random.Random(cfg.seed + n)  # distinct per record, still reproducible
        naive = naive_encode(aa)
        best, _ = anneal(aa, cfg, rng)
        naive_dna, best_dna = "".join(naive), "".join(best)

        # safety: the protein must be unchanged
        back = "".join(inv[best_dna[i:i + 3]] for i in range(0, len(best_dna), 3))
        assert back == aa, f"translation mismatch in '{name}' — refusing to emit"

        out = FIVE_ARM + best_dna + THREE_ARM if cfg.arms else best_dna

        if cfg.report:
            print(f"=== {name} ===")
            print(f"protein: {len(aa)} aa")
            describe("standard optimiser", naive_dna, naive, aa, cfg.k)
            describe("diversified", best_dna, best, aa, cfg.k)
            if cfg.arms:
                print(f"{'with homology arms':<22} {len(out):>5} bp")
            print()

        print(f">{name}")
        print(wrap(out))
        if n != len(records) - 1:
            print()


if __name__ == "__main__":
    main()
