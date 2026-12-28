# codon_diversify

Rewrites DNA to eliminate repeats while preserving the protein it encodes.

Synthesis vendors reject repetitive DNA because it misassembles. Standard codon optimizers make this worse: they pick the single "best" codon for each amino acid, so every copy of a repeated protein motif comes out identical. This tool inverts the objective — repeat elimination is primary, codon usage is a weak regularizer — and minimizes by simulated annealing over synonymous codons. Output is back-translation verified.

On the sequence it was built for (two tandem copies of a 50-aa activation domain):

| | before | after |
|---|---|---|
| longest exact repeat | 60 bp | 14 bp |
| duplicated 20-mers | 242 | 0 |
| GC content | 68.7% | 59.9% |
| vendor complexity score | flagged complex | **Standard** |

The result here is the vendor's complexity score; the sequence was not ordered.

## Usage

Paste a protein into the `SEQUENCE` block and run it. Or:

```
python3 codon_diversify.py --seq MGEKIT...
python3 codon_diversify.py --fasta protein.fa --report
```

Standard library only.

Built for a split transcription factor project (Stanford BIOE 44), where tandem repeats in one construct half had made it too complex to synthesize.
