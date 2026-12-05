"""
Multi-Species Insulin Gene Sequence Comparison
----------------------------------------------
Reads a multi-record FASTA file, calculates sequence statistics,
compares the sequences, draws charts and exports CSV files.

Usage:
    python src/insulin_comparison.py data/insulin_sequences.fasta
    python src/insulin_comparison.py            (will ask for the filename)
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

DEFAULT_FASTA = "data/insulin_sequences.fasta"
RESULTS_DIR = Path("results")
FIGURES_DIR = Path("figures")
RESULTS_DIR.mkdir(exist_ok=True)
FIGURES_DIR.mkdir(exist_ok=True)

# Step 1 - Read the FASTA file (filename from command line, or ask for it)
parser = argparse.ArgumentParser(description="Compare insulin gene sequences from a FASTA file")
parser.add_argument("fasta", nargs="?", help="path to the FASTA file")
args = parser.parse_args()

filename = args.fasta or input(f"Enter FASTA filename [{DEFAULT_FASTA}]: ") or DEFAULT_FASTA
with open(filename) as handle:
    records = list(SeqIO.parse(handle, "fasta"))
if not records:
    raise SystemExit(f"No FASTA records found in {filename}")
print("Loaded", len(records), "sequences")

all_records = []

for record in records:
    print(record.id)

    # Step 2 - Extract sequence information
    seq_id = record.id
    description = record.description
    dna_sequence = str(record.seq)

    # Step 3 - Calculate sequence statistics
    seq = dna_sequence.upper()
    length = len(seq)
    count_a = seq.count("A")
    count_t = seq.count("T")
    count_g = seq.count("G")
    count_c = seq.count("C")

    if length > 0:
        gc_content = ((count_g + count_c) / length) * 100
    else:
        gc_content = 0

    # Step 4 - Perform Biopython operations
    dna = Seq(seq)
    complement_seq = dna.complement()
    reverse_complement_seq = dna.reverse_complement()
    rna_seq = dna.transcribe()

    # Frame-1 translation (trimmed to whole codons). NOTE: these are genomic
    # sequences (UTRs + an intron), so this demonstrates the Biopython step but
    # is NOT the real insulin protein. See the README for details.
    translation_seq = Seq(seq[: len(seq) - len(seq) % 3]).translate()

    record_info = {
        "Species": seq_id,
        "Description": description,
        "Sequence": dna_sequence,
        "Length": length,
        "A": count_a,
        "T": count_t,
        "G": count_g,
        "C": count_c,
        "GC_Content%": round(gc_content, 2),
        "Complement": str(complement_seq),
        "Reverse_Complement": str(reverse_complement_seq),
        "RNA": str(rna_seq),
        "Translation_Frame1": str(translation_seq),
    }
    all_records.append(record_info)

df = pd.DataFrame(all_records)

# Step 5 - Create a comparison table
print()
print("Comparison Table (summary):")
print(df[["Species", "Length", "A", "T", "G", "C", "GC_Content%"]].to_string())
print()

# Step 6 - Compare all sequences
longest = df.loc[df["Length"].idxmax()]
shortest = df.loc[df["Length"].idxmin()]
highest_gc = df.loc[df["GC_Content%"].idxmax()]
lowest_gc = df.loc[df["GC_Content%"].idxmin()]
avg_length = np.mean(df["Length"])

# Bonus - sort by GC content and by length (highest to lowest)
sorted_gc = sorted(zip(df["GC_Content%"], df["Species"]), reverse=True)
sorted_length = sorted(zip(df["Length"], df["Species"]), reverse=True)

print("Sorted by GC content (highest to lowest):")
for gc, species in sorted_gc:
    print(species, gc, "%")

print("Sorted by length (longest to shortest):")
for length, species in sorted_length:
    print(species, length, "bp")

# Bonus - top 3 by GC content
print("Top 3 GC content:")
for gc, species in sorted_gc[:3]:
    print(species, gc, "%")


# Step 7 - Data visualization
def bar_chart(values, title, ylabel, color, filename):
    plt.figure(figsize=(8, 5))
    plt.bar(df["Species"], values, color=color)
    plt.title(title)
    plt.xlabel("Species")
    plt.ylabel(ylabel)
    plt.xticks(rotation=30, ha="right")
    plt.tight_layout()
    plt.savefig(FIGURES_DIR / filename, dpi=150)
    plt.close()


# Graph 1: Species vs sequence length
bar_chart(df["Length"], "Species vs Sequence Length", "Sequence Length (bp)",
          "red", "chart_1_species_vs_length.png")

# Graph 2: Species vs GC content
bar_chart(df["GC_Content%"], "Species vs GC Content", "GC Content (%)",
          "blue", "chart_2_species_vs_gc_content.png")

# Graph 3: Overall nucleotide composition (counts pooled across all species)
plt.figure(figsize=(6, 6))
plt.pie(
    [df["A"].sum(), df["T"].sum(), df["G"].sum(), df["C"].sum()],
    labels=["A", "T", "G", "C"],
    autopct="%1.1f%%",
)
plt.title("Overall Nucleotide Composition (All Species Pooled)")
plt.tight_layout()
plt.savefig(FIGURES_DIR / "chart_3_overall_nucleotide_composition.png", dpi=150)
plt.close()

# Step 8 - Export results
summary_cols = ["Species", "Length", "A", "T", "G", "C", "GC_Content%"]
df[summary_cols].to_csv(RESULTS_DIR / "sequence_analysis.csv", index=False)
df.to_csv(RESULTS_DIR / "sequence_analysis_full.csv", index=False)
print("Exported: results/sequence_analysis.csv (summary) and "
      "results/sequence_analysis_full.csv (with full sequences)")

# Step 9 - Final report
print("============= DNA ANALYSIS REPORT =============")
print("Total Sequences         :", len(df))
print("Longest Sequence        :", longest["Species"], "(", longest["Length"], "bp)")
print("Shortest Sequence       :", shortest["Species"], "(", shortest["Length"], "bp)")
print("Highest GC Content      :", highest_gc["Species"], "(", highest_gc["GC_Content%"], "%)")
print("Lowest GC Content       :", lowest_gc["Species"], "(", lowest_gc["GC_Content%"], "%)")
print("Average Sequence Length :", round(avg_length, 2), "bp")
print("Top 3 GC Content        :")
for gc, species in sorted_gc[:3]:
    print("   ", species, "-", gc, "%")
print("=================================================")
