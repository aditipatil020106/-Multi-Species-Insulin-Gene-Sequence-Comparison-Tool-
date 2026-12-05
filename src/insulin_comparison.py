"""
DNA Sequence Analysis - Dark Dashboard Edition
----------------------------------------------
Reads a multi-FASTA file, calculates sequence statistics, runs Biopython
operations, prints a report, exports CSVs and draws a sleek dark dashboard
plus individual high-resolution charts.

Usage (from the repository root):
    python src/insulin_comparison.py data/insulin_sequences.fasta
"""

import argparse
import os
import warnings
import itertools

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, to_rgb
from Bio import SeqIO
from Bio.Seq import Seq
from Bio import BiopythonWarning

warnings.simplefilter("ignore", BiopythonWarning)

# ---------------------------------------------------------------
# THEME
# ---------------------------------------------------------------
BG = "#0d1117"          # figure background
PANEL = "#161b22"       # axes background
GRID = "#30363d"
TEXT = "#e6edf3"
MUTED = "#8b949e"

# Neon palette
CYAN = "#00e5ff"
PINK = "#ff2e93"
LIME = "#b6ff3b"
ORANGE = "#ff9f1c"
PURPLE = "#a855f7"
SPECIES_COLORS = [CYAN, PINK, LIME, ORANGE, PURPLE, "#38bdf8", "#f43f5e", "#facc15"]
NUC_COLORS = {"A": PINK, "T": ORANGE, "G": LIME, "C": CYAN}

plt.rcParams.update({
    "figure.facecolor": BG,
    "axes.facecolor": PANEL,
    "axes.edgecolor": GRID,
    "axes.labelcolor": MUTED,
    "axes.titlecolor": TEXT,
    "axes.titleweight": "bold",
    "axes.titlesize": 13,
    "axes.titlepad": 12,
    "axes.grid": True,
    "axes.axisbelow": True,
    "grid.color": GRID,
    "grid.alpha": 0.4,
    "grid.linestyle": "--",
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "text.color": TEXT,
    "font.family": "DejaVu Sans",
    "savefig.facecolor": BG,
    "savefig.dpi": 200,
})


def style_axes(ax):
    """Remove the top/right borders for a cleaner look."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(GRID)
    ax.spines["bottom"].set_color(GRID)


def glow_line(ax, x, y, color, lw=2.5, marker="o"):
    """Draw a line with a soft neon glow."""
    for width, alpha in [(10, 0.05), (7, 0.08), (4, 0.15)]:
        ax.plot(x, y, color=color, linewidth=width, alpha=alpha, solid_capstyle="round")
    ax.plot(x, y, color=color, linewidth=lw, marker=marker, markersize=8,
            markerfacecolor=BG, markeredgecolor=color, markeredgewidth=2)


def gc_sliding_window(seq, window=100, step=10):
    """GC % in a moving window along the sequence."""
    positions = []
    values = []
    i = 0
    while i + window <= len(seq):
        chunk = seq[i:i + window]
        gc = (chunk.count("G") + chunk.count("C")) / window * 100
        positions.append(i + window / 2)
        values.append(gc)
        i = i + step
    return positions, values


# Scientific names (matched against the FASTA record id)
SCIENTIFIC_NAMES = {
    "human": "Homo sapiens",
    "chimpanzee": "Pan troglodytes",
    "dog": "Canis lupus familiaris",
    "cow": "Bos taurus",
    "mouse": "Mus musculus",
}


def scientific(name):
    key = name.strip().lower()
    if key in SCIENTIFIC_NAMES:
        return SCIENTIFIC_NAMES[key]
    for common in SCIENTIFIC_NAMES:
        if common in key:
            return SCIENTIFIC_NAMES[common]
    return name


# ---------------------------------------------------------------
# STEP 1 - READ THE FASTA FILE
# ---------------------------------------------------------------
DEFAULT_FASTA = "data/insulin_sequences.fasta"
parser = argparse.ArgumentParser(description="DNA sequence analysis dashboard")
parser.add_argument("fasta", nargs="?", default=DEFAULT_FASTA,
                    help="path to a multi-FASTA file (default: %(default)s)")
filename = parser.parse_args().fasta

if not os.path.isfile(filename):
    print("File not found:", filename)
    raise SystemExit

records = list(SeqIO.parse(filename, "fasta"))
print("Loaded", len(records), "sequences")

if len(records) == 0:
    print("No FASTA records found in the file.")
    raise SystemExit

# ---------------------------------------------------------------
# STEPS 2-4 - EXTRACT INFO, STATISTICS, BIOPYTHON OPERATIONS
# ---------------------------------------------------------------
all_records = []

for record in records:
    seq_id = record.id
    description = record.description
    seq = str(record.seq).upper()
    length = len(seq)

    count_a = seq.count("A")
    count_t = seq.count("T")
    count_g = seq.count("G")
    count_c = seq.count("C")

    if length > 0:
        gc_content = (count_g + count_c) / length * 100
    else:
        gc_content = 0

    dna = Seq(seq)
    complement_seq = dna.complement()
    reverse_complement_seq = dna.reverse_complement()
    rna_seq = dna.transcribe()

    # Frame-1 translation, trimmed to whole codons. These are genomic sequences
    # (UTRs + an intron), so this is NOT the real insulin protein (see README).
    trimmed = Seq(seq[:length - (length % 3)])
    protein_seq = trimmed.translate()

    all_records.append({
        "Species": scientific(seq_id),
        "Common_Name": seq_id,
        "Description": description,
        "Sequence": seq,
        "Length": length,
        "A": count_a,
        "T": count_t,
        "G": count_g,
        "C": count_c,
        "GC_Content%": round(gc_content, 2),
        "Complement": str(complement_seq),
        "Reverse_Complement": str(reverse_complement_seq),
        "RNA": str(rna_seq),
        "Translation_Frame1": str(protein_seq),
    })

df = pd.DataFrame(all_records)

# ---------------------------------------------------------------
# STEP 5 - COMPARISON TABLE
# ---------------------------------------------------------------
summary_cols = ["Species", "Length", "A", "T", "G", "C", "GC_Content%"]
print()
print("Comparison Table (summary):")
print(df[summary_cols].to_string(index=False))
print()

# ---------------------------------------------------------------
# STEP 6 - COMPARE ALL SEQUENCES
# ---------------------------------------------------------------
longest = df.loc[df["Length"].idxmax()]
shortest = df.loc[df["Length"].idxmin()]
highest_gc = df.loc[df["GC_Content%"].idxmax()]
lowest_gc = df.loc[df["GC_Content%"].idxmin()]
avg_length = np.mean(df["Length"])
avg_gc = np.mean(df["GC_Content%"])

# Bonus - sorting (pandas does it in one line)
by_gc = df.sort_values("GC_Content%", ascending=False).reset_index(drop=True)
by_length = df.sort_values("Length", ascending=False).reset_index(drop=True)

print("Sorted by GC content (highest to lowest):")
for i in range(len(by_gc)):
    print("  ", by_gc["Species"][i], by_gc["GC_Content%"][i], "%")

print("Sorted by length (longest to shortest):")
for i in range(len(by_length)):
    print("  ", by_length["Species"][i], by_length["Length"][i], "bp")

print("Top 3 GC content:")
for i in range(min(3, len(by_gc))):
    print("  ", by_gc["Species"][i], by_gc["GC_Content%"][i], "%")

# ---------------------------------------------------------------
# STEP 7 - DATA VISUALISATION  (two charts per image)
# ---------------------------------------------------------------
FIGURES_DIR = "figures"
RESULTS_DIR = "results"
os.makedirs(FIGURES_DIR, exist_ok=True)
os.makedirs(RESULTS_DIR, exist_ok=True)

species = df["Species"].tolist()
n = len(species)
colors = [SPECIES_COLORS[i % len(SPECIES_COLORS)] for i in range(n)]


def mix(c1, c2, t):
    """Blend two colours. t=0 gives c1, t=1 gives c2."""
    a = np.array(to_rgb(c1))
    b = np.array(to_rgb(c2))
    return tuple(a * (1 - t) + b * t)


def two_line(name):
    """'Canis lupus familiaris' -> 'Canis\\nlupus familiaris'"""
    parts = name.split(" ", 1)
    if len(parts) == 2:
        return parts[0] + "\n" + parts[1]
    return name


def kmer_vector(seq, k=3):
    """Count every possible k-mer (64 of them for k=3) in a sequence."""
    kmers = ["".join(p) for p in itertools.product("ATGC", repeat=k)]
    counts = dict((km, 0) for km in kmers)
    i = 0
    while i + k <= len(seq):
        piece = seq[i:i + k]
        if piece in counts:
            counts[piece] = counts[piece] + 1
        i = i + 1
    return np.array([counts[km] for km in kmers], dtype=float)


def smooth(values, window=5):
    return pd.Series(values).rolling(window, center=True, min_periods=1).mean().values


def gradient_hbar(ax, x0, x1, y, h, color):
    """Horizontal bar that fades from dark to bright toward its tip."""
    rect = Rectangle((min(x0, x1), y - h / 2), abs(x1 - x0), h,
                     transform=ax.transData, facecolor="none", edgecolor="none")
    ax.add_patch(rect)
    cmap = LinearSegmentedColormap.from_list("g", [mix(color, PANEL, 0.82), color])
    im = ax.imshow(np.linspace(0, 1, 256).reshape(1, -1), cmap=cmap,
                   extent=(x0, x1, y - h / 2, y + h / 2), aspect="auto", zorder=2)
    im.set_clip_path(rect)
    ax.plot([x1, x1], [y - h / 2, y + h / 2], color=color, linewidth=4,
            solid_capstyle="butt", zorder=3)


def gradient_fill(ax, x, y_base, y_top, color, z):
    """Area under a curve that glows at the top and fades toward the baseline."""
    poly = ax.fill_between(x, y_base, y_top, facecolor="none", edgecolor="none",
                           zorder=z)
    cmap = LinearSegmentedColormap.from_list("v", [mix(color, PANEL, 0.9), color])
    im = ax.imshow(np.linspace(1, 0, 256).reshape(-1, 1), cmap=cmap, vmin=0,
                   vmax=1, aspect="auto", zorder=z,
                   extent=(min(x), max(x), y_base, max(y_top)))
    im.set_clip_path(poly.get_paths()[0], ax.transData)


def side_labels(ax, ys, subtexts, dy_name, dy_sub):
    """Italic scientific name + small grey line to the left of each row."""
    tr = ax.get_yaxis_transform()
    for i in range(n):
        ax.text(-0.02, ys[i] + dy_name, species[i], transform=tr, ha="right",
                va="center", color=colors[i], fontsize=11, fontweight="bold",
                style="italic")
        if subtexts[i] != "":
            ax.text(-0.02, ys[i] + dy_sub, subtexts[i], transform=tr, ha="right",
                    va="center", color=MUTED, fontsize=9)


def italic_legend(leg):
    for t in leg.get_texts():
        t.set_style("italic")


def polar_style(ax, offset=np.pi / 2):
    ax.set_theta_offset(offset)
    ax.set_theta_direction(-1)
    ax.set_facecolor(PANEL)
    ax.grid(color=GRID, alpha=0.7, linestyle="-", linewidth=0.8)
    ax.spines["polar"].set_color(GRID)


# ---- 1a. Radial GC bars ----
def chart_radial(ax):
    ang = np.linspace(0, 2 * np.pi, n, endpoint=False)
    gc = df["GC_Content%"].values
    width = 2 * np.pi / n * 0.7
    ax.bar(ang, gc, width=width + 0.14, color=colors, alpha=0.10, linewidth=0)
    ax.bar(ang, gc, width=width, color=colors, alpha=0.95,
           edgecolor=BG, linewidth=1.5)
    ring = np.linspace(0, 2 * np.pi, 300)
    ax.plot(ring, [avg_gc] * 300, color=TEXT, linestyle="--", linewidth=1.2,
            alpha=0.75)
    # rotate so the top of the circle is a gap, never a label
    polar_style(ax, np.pi / 2 - np.pi / n)
    ax.set_ylim(-30, 100)
    ax.set_yticks([25, 50, 75, 100])
    ax.set_yticklabels(["25%", "50%", "75%", "100%"], color=MUTED, fontsize=8)
    ax.set_rlabel_position(-180.0 / n)
    ax.set_xticks([])
    for i in range(n):
        ax.annotate(species[i], xy=(ang[i], 108), xytext=(0, 9),
                    textcoords="offset points", ha="center", va="center",
                    color=colors[i], fontsize=11, fontweight="bold",
                    style="italic", annotation_clip=False)
        ax.annotate(str(round(gc[i], 1)) + "%", xy=(ang[i], 108), xytext=(0, -6),
                    textcoords="offset points", ha="center", va="center",
                    color=TEXT, fontsize=11, fontweight="bold",
                    annotation_clip=False)
    ax.text(0, -30, str(round(avg_gc, 1)) + "%\nmean GC", ha="center",
            va="center", color=TEXT, fontsize=12, fontweight="bold")
    ax.set_title("GC Content", pad=34)


# ---- 1b. Radar "fingerprint" ----
def chart_radar(ax):
    cats = ["Length", "GC %", "A %", "T %", "G %", "C %"]
    k = len(cats)
    ang = np.linspace(0, 2 * np.pi, k, endpoint=False)
    ang_c = np.concatenate([ang, ang[:1]])
    cols = [df["Length"], df["GC_Content%"],
            df["A"] / df["Length"] * 100, df["T"] / df["Length"] * 100,
            df["G"] / df["Length"] * 100, df["C"] / df["Length"] * 100]
    mat = np.array([c.values for c in cols]).T
    mat = mat / mat.max(axis=0)
    polar_style(ax)
    for i in range(n):
        vals = np.concatenate([mat[i], mat[i][:1]])
        ax.fill(ang_c, vals, color=colors[i], alpha=0.07)
        ax.plot(ang_c, vals, color=colors[i], linewidth=7, alpha=0.08)
        ax.plot(ang_c, vals, color=colors[i], linewidth=2, label=species[i],
                marker="o", markersize=5)
    ax.set_xticks(ang)
    ax.set_xticklabels(cats, color=TEXT, fontsize=11)
    ax.set_ylim(0, 1.05)
    ax.set_yticks([0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels([])
    leg = ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=3,
                    frameon=False, labelcolor=TEXT, handlelength=1.5)
    italic_legend(leg)
    ax.set_title("Species Fingerprint  (relative to the largest value)", pad=34)


# ---- 2a. DNA barcode (true length scale) ----
def chart_barcode(ax):
    code = {"A": 0, "T": 1, "G": 2, "C": 3}
    cmap = ListedColormap([NUC_COLORS["A"], NUC_COLORS["T"], NUC_COLORS["G"],
                           NUC_COLORS["C"], GRID])
    max_len = df["Length"].max()
    ys = []
    for i in range(n):
        row = np.array([code.get(ch, 4) for ch in df["Sequence"][i]])
        y0 = n - 1 - i
        ax.imshow(row.reshape(1, -1), cmap=cmap, vmin=-0.5, vmax=4.5,
                  aspect="auto", interpolation="nearest",
                  extent=(0, len(row), y0 - 0.36, y0 + 0.36))
        ax.text(len(row) + max_len * 0.02, y0 + 0.1, str(df["Length"][i]) + " bp",
                ha="left", va="center", color=TEXT, fontsize=10,
                fontweight="bold")
        ax.text(len(row) + max_len * 0.02, y0 - 0.16,
                str(df["GC_Content%"][i]) + "% GC", ha="left", va="center",
                color=colors[i], fontsize=9)
        ys.append(y0)
    ax.set_xlim(0, max_len * 1.2)
    ax.set_ylim(-0.55, n - 0.45)
    ax.set_yticks([])
    ax.set_xticks(list(range(0, int(max_len) + 1, 500)))
    ax.grid(False)
    ax.set_xlabel("Position (bp)")
    side_labels(ax, ys, ["" for i in range(n)], 0, 0)
    handles = [Patch(color=NUC_COLORS[k], label=k) for k in ["A", "T", "G", "C"]]
    ax.legend(handles=handles, ncol=4, loc="upper center",
              bbox_to_anchor=(0.5, -0.12), frameon=False, labelcolor=TEXT,
              handlelength=1, handleheight=1)
    ax.set_title("DNA Barcode  (every base, true length scale)")
    for sp in ["top", "right", "left"]:
        ax.spines[sp].set_visible(False)


# ---- 2b. GC ridgeline (rows line up with the barcode, no overlaps) ----
def chart_ridge(ax):
    curves = []
    for i in range(n):
        pos, vals = gc_sliding_window(df["Sequence"][i], 100, 10)
        total = float(df["Length"][i])
        pct = [0.0] + [p / total * 100 for p in pos] + [100.0]
        vals = list(vals)
        vals = [vals[0]] + vals + [vals[-1]]
        curves.append((np.array(pct), smooth(vals, 7)))
    lo = min([c[1].min() for c in curves]) - 2
    hi = max([c[1].max() for c in curves]) + 2
    amp = 0.74
    for i in range(n):
        pct, vals = curves[i]
        base = n - 1 - i - 0.36
        top = base + (vals - lo) / (hi - lo) * amp
        z = 2
        ax.plot([0, 100], [base, base], color=GRID, linewidth=0.8, zorder=1)
        gradient_fill(ax, pct, base, top, colors[i], z)
        ax.plot(pct, top, color=colors[i], linewidth=2.6, alpha=0.25, zorder=z + 0.1)
        ax.plot(pct, top, color=colors[i], linewidth=1.8, zorder=z + 0.2)
        mean_h = base + (df["GC_Content%"][i] - lo) / (hi - lo) * amp
        ax.plot([0, 100], [mean_h, mean_h], color=colors[i], linewidth=1,
                linestyle=":", alpha=0.7, zorder=z + 0.1)
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.55, n - 0.45)
    ax.set_yticks([])
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xticklabels(["start", "25%", "50%", "75%", "end"])
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("Relative position along the sequence")
    ax.set_title("GC Ridgeline  (dotted line = mean GC)")
    for sp in ["top", "right", "left"]:
        ax.spines[sp].set_visible(False)


# ---- 3a. Butterfly: sequence length vs GC content ----
def chart_butterfly(ax):
    gap = 0.82
    bar_max = 1.55
    max_len = df["Length"].max()
    max_gc = df["GC_Content%"].max()
    for i in range(n):
        y = n - 1 - i
        left = df["Length"][i] / max_len * bar_max
        right = df["GC_Content%"][i] / max_gc * bar_max
        gradient_hbar(ax, -gap, -gap - left, y, 0.5, colors[i])
        gradient_hbar(ax, gap, gap + right, y, 0.5, colors[i])
        ax.text(-gap - left - 0.07, y, str(df["Length"][i]) + " bp", ha="right",
                va="center", color=TEXT, fontsize=10, fontweight="bold")
        ax.text(gap + right + 0.07, y, str(df["GC_Content%"][i]) + " % GC",
                ha="left", va="center", color=TEXT, fontsize=10, fontweight="bold")
        ax.text(0, y, two_line(species[i]), ha="center", va="center",
                color=colors[i], fontsize=10.5, fontweight="bold", style="italic",
                linespacing=1.1)
    ax.text(-gap - bar_max / 2, n - 0.4, "SEQUENCE LENGTH", ha="center",
            color=MUTED, fontsize=10, fontweight="bold")
    ax.text(gap + bar_max / 2, n - 0.4, "GC CONTENT", ha="center",
            color=MUTED, fontsize=10, fontweight="bold")
    span = 3.3
    ax.set_xlim(-span, span)
    ax.set_ylim(-0.55, n - 0.1)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for sp in ["top", "right", "left", "bottom"]:
        ax.spines[sp].set_visible(False)
    ax.set_title("Sequence Length vs GC Content")


# ---- 3b. 3-mer similarity heatmap ----
def chart_similarity(ax):
    vecs = [kmer_vector(df["Sequence"][i], 3) for i in range(n)]
    sim = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            sim[i][j] = np.dot(vecs[i], vecs[j]) / (np.linalg.norm(vecs[i]) *
                                                    np.linalg.norm(vecs[j]))
    off = [sim[i][j] for i in range(n) for j in range(n) if i != j]
    vmin = min(off) - 0.02 if len(off) > 0 else 0.0
    cmap = LinearSegmentedColormap.from_list(
        "neon", ["#1b1035", PURPLE, PINK, ORANGE, "#fff1a8"])
    ax.grid(False)
    ax.imshow(sim, cmap=cmap, vmin=vmin, vmax=1.0, aspect="auto")
    labels = [two_line(sp) for sp in species]
    ax.set_xticks(range(n))
    ax.set_xticklabels(labels, fontsize=10, fontstyle="italic", color=TEXT)
    ax.set_yticks(range(n))
    ax.set_yticklabels(labels, fontsize=10, fontstyle="italic", color=TEXT)
    ax.tick_params(length=0)
    for i in range(n):
        for j in range(n):
            val = sim[i][j]
            light = (val - vmin) / (1.0 - vmin) > 0.6
            ax.text(j, i, str(round(val, 3)), ha="center", va="center",
                    color=BG if light else TEXT, fontsize=11, fontweight="bold")
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title("DNA Similarity  (3-mer cosine score)")


def save_pair(file_name, title, subtitle, left_func, right_func,
              left_proj=None, right_proj=None, left=0.06, wspace=0.2, bottom=0.13, top=0.77):
    """Draw two charts side by side on one dark image and save it."""
    fig = plt.figure(figsize=(15, 8))
    fig.subplots_adjust(left=left, right=0.975, top=top, bottom=bottom,
                        wspace=wspace)
    ax1 = fig.add_subplot(1, 2, 1, projection=left_proj)
    ax2 = fig.add_subplot(1, 2, 2, projection=right_proj)
    fig.text(0.05, 0.945, title, fontsize=24, fontweight="bold", color=TEXT)
    fig.text(0.05, 0.9, subtitle, fontsize=12, color=MUTED)
    fig.add_artist(plt.Line2D([0.05, 0.975], [0.875, 0.875], color=GRID,
                              linewidth=1, transform=fig.transFigure))
    left_func(ax1)
    right_func(ax2)
    fig.savefig(os.path.join(FIGURES_DIR, file_name))
    plt.close(fig)
    return fig


info = (str(len(df)) + " sequences   |   avg length " + str(round(avg_length)) +
        " bp   |   avg GC " + str(round(avg_gc, 1)) + "%")

save_pair("Image_1_GC_and_Fingerprint.png", "GC CONTENT & SPECIES FINGERPRINT",
          info, chart_radial, chart_radar, "polar", "polar", left=0.04, wspace=0.12,
          bottom=0.12, top=0.75)
save_pair("Image_2_Barcode_and_Ridgeline.png", "DNA BARCODE & GC LANDSCAPE",
          info, chart_barcode, chart_ridge, left=0.15, wspace=0.1,
          bottom=0.16, top=0.78)
save_pair("Image_3_Size_and_Similarity.png", "SIZE & SIMILARITY",
          info, chart_butterfly, chart_similarity, left=0.04, wspace=0.24,
          bottom=0.08, top=0.79)

print("Saved 3 images (2 charts each) in the 'figures' folder")

# ---------------------------------------------------------------
# STEP 8 - EXPORT RESULTS
# ---------------------------------------------------------------
df[summary_cols].to_csv(os.path.join(RESULTS_DIR, "sequence_analysis.csv"), index=False)
df.to_csv(os.path.join(RESULTS_DIR, "sequence_analysis_full.csv"), index=False)
print("Exported: results/sequence_analysis.csv (summary) and results/sequence_analysis_full.csv (with full sequences)")

# ---------------------------------------------------------------
# STEP 9 - FINAL REPORT
# ---------------------------------------------------------------
print()
print("============= DNA ANALYSIS REPORT =============")
print("Total Sequences         :", len(df))
print("Longest Sequence        :", longest["Species"], "(", longest["Length"], "bp)")
print("Shortest Sequence       :", shortest["Species"], "(", shortest["Length"], "bp)")
print("Highest GC Content      :", highest_gc["Species"], "(", highest_gc["GC_Content%"], "%)")
print("Lowest GC Content       :", lowest_gc["Species"], "(", lowest_gc["GC_Content%"], "%)")
print("Average Sequence Length :", round(avg_length, 2), "bp")
print("Average GC Content      :", round(avg_gc, 2), "%")
print("Top 3 GC Content        :")
for i in range(min(3, len(by_gc))):
    print("   ", by_gc["Species"][i], "-", by_gc["GC_Content%"][i], "%")
print("=================================================")
