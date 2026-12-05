# Multi-Species Insulin Gene Sequence Comparison

A Python pipeline that reads insulin gene sequences for five species
(*Homo sapiens*, *Pan troglodytes*, *Canis lupus familiaris*, *Bos taurus*,
*Mus musculus*) from a multi-record FASTA file, compares them automatically,
and draws a dark-themed dashboard of charts.

Built as the capstone of the Biotechshalaa Python & Data Science internship (Jul 2026).

## What it does

- Parses multi-record FASTA with Biopython `SeqIO` into a Pandas DataFrame
- Calculates length, A/T/G/C counts and GC content for each sequence
- Generates complement, reverse complement, RNA and frame-1 translated sequences (see notes)
- Compares species with NumPy and Pandas and ranks them by GC content and length
- Visualises results with Matplotlib: radial GC chart, species fingerprint radar, DNA barcode,
  GC ridgeline (sliding window), length vs GC butterfly chart, and a 3-mer similarity heatmap
- Exports a summary CSV and a full-sequence CSV, and prints a final text report

## Results

| Species                | Length (bp) | GC content (%) |
|------------------------|-------------|----------------|
| Homo sapiens           | 1,431       | 64.64          |
| Pan troglodytes        | 1,773       | 63.96          |
| Canis lupus familiaris | 887         | 69.00          |
| Bos taurus             | 1,162       | 71.60          |
| Mus musculus           | 719         | 55.63          |

- Sequence length ranged from 719 bp (mouse) to 1,773 bp (chimpanzee), averaging about 1,194 bp
- GC content ranged from 55.6% (mouse) to 71.6% (cow), with a mean of 65.0%; mouse is the low outlier
- In the 3-mer similarity heatmap, human and chimpanzee are the most similar pair (0.994),
  and mouse is the most distant from the others

![GC content and species fingerprint](figures/Image_1_GC_and_Fingerprint.png)
![DNA barcode and GC ridgeline](figures/Image_2_Barcode_and_Ridgeline.png)
![Length vs GC and similarity](figures/Image_3_Size_and_Similarity.png)

## Repository layout

```
insulin-sequence-comparison/
├── README.md
├── requirements.txt
├── data/        # insulin_sequences.fasta
├── src/
│   └── insulin_comparison.py
├── results/     # sequence_analysis.csv, sequence_analysis_full.csv
└── figures/     # dashboard images (PNG)
```

## Usage

```bash
pip install -r requirements.txt
python src/insulin_comparison.py data/insulin_sequences.fasta
```

Run it from the repository root. If you omit the filename it uses `data/insulin_sequences.fasta`.

## Notes and limitations

- The input sequences are **genomic** (they include UTRs and an intron), not coding sequences.
  The `Translation_Frame1` column in `results/sequence_analysis_full.csv` is a plain frame-1
  translation that demonstrates the Biopython step. It is **not** the real insulin protein,
  because the coding region is split across exons, so protein length is not analysed here.
- The similarity heatmap compares 3-mer (codon-sized word) composition using cosine similarity.
  It is an alignment-free measure, not a phylogenetic analysis.
- GC content and base counts use only A, T, G and C; ambiguous bases (e.g. N) are not counted.

## Possible next steps

- Fetch the CDS / protein records from NCBI (Biopython `Entrez`) and compare real protein lengths
- Align the sequences (pairwise or multiple alignment) and build a distance tree

## Tech stack

Python, Biopython, Pandas, NumPy, Matplotlib

## Author

Aditi Patil: MSc Biotechnology (Bioinformatics & Data Science), MIT-WPU, Pune
