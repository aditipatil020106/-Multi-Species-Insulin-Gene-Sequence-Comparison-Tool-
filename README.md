# Multi-Species Insulin Gene Sequence Comparison

A Python pipeline that reads insulin gene sequences for five species
(*Homo sapiens*, *Pan troglodytes*, *Canis lupus familiaris*, *Bos taurus*,
*Mus musculus*) from a multi-record FASTA file and compares them automatically.

Built as the capstone of the Biotechshalaa Python & Data Science internship (Jul 2026).

## What it does

- Parses multi-record FASTA with Biopython `SeqIO` into a Pandas DataFrame
- Calculates length, A/T/G/C counts and GC content for each sequence
- Generates complement, reverse complement, RNA and frame-1 translated sequences (see notes)
- Compares species with NumPy and Pandas, ranks them by GC content and length
- Visualises results with Matplotlib (length, GC content, nucleotide composition)
- Exports a summary CSV and a full-sequence CSV
- Prints a final text report

## Results

| Species    | Length (bp) | GC content (%) |
|------------|-------------|----------------|
| Human      | 1,431       | 64.64          |
| Chimpanzee | 1,773       | 63.96          |
| Dog        | 887         | 69.00          |
| Cow        | 1,162       | 71.60          |
| Mouse      | 719         | 55.63          |

- Sequence length ranged from 719 bp (mouse) to 1,773 bp (chimpanzee), averaging about 1,194 bp
- GC content ranged from 55.6% (mouse) to 71.6% (cow); mouse is the clear low outlier

![Species vs GC content](figures/chart_2_species_vs_gc_content.png)
![Species vs sequence length](figures/chart_1_species_vs_length.png)

## Repository layout

```
insulin-sequence-comparison/
├── README.md
├── requirements.txt
├── data/        # insulin_sequences.fasta
├── src/
│   └── insulin_comparison.py
├── results/     # sequence_analysis.csv, sequence_analysis_full.csv
└── figures/     # charts (PNG)
```

## Usage

```bash
pip install -r requirements.txt
python src/insulin_comparison.py data/insulin_sequences.fasta
```

Run it from the repository root. If you omit the filename, the script will ask for it.

## Notes and limitations

- The input sequences are **genomic** (they include UTRs and an intron), not coding sequences.
  The `Translation_Frame1` column in `results/sequence_analysis_full.csv` is a plain frame-1
  translation that demonstrates the Biopython step; it is **not** the real insulin protein,
  because the coding region is split across exons. For true protein lengths, use the
  coding sequence (CDS) or protein records for each species.
- GC content and base counts use only A, T, G and C; ambiguous bases (e.g. N) are not counted.
- This is a descriptive comparison of sequence composition, not a phylogenetic or alignment-based analysis.

## Possible next steps

- Fetch the CDS / protein records from NCBI (Biopython `Entrez`) and compare real protein lengths
- Align the sequences (e.g. with a pairwise or multiple alignment) and build a distance tree

## Tech stack

Python, Biopython, Pandas, NumPy, Matplotlib

## Author

Aditi Patil: MSc Biotechnology (Bioinformatics & Data Science), MIT-WPU, Pune
