"""
ISS vs Earth Genome Dashboard Builder
Reads all supplementary tables and generates an interactive HTML story dashboard.
"""
import pandas as pd
import numpy as np
import json
import re
import plotly.graph_objects as go
import plotly.express as px
from plotly.subplots import make_subplots
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import pdist
from scipy.stats import gaussian_kde


def cluster_order(mat):
    """Return (row_idx, col_idx) giving hierarchical clustering leaf order.
    Handles degenerate cases (single row/col, all-zero rows/cols)."""
    def safe_leaves(data):
        if data.shape[0] < 2:
            return list(range(data.shape[0]))
        # Drop all-zero rows before clustering to avoid zero-distance collapse
        nonzero = np.any(data != 0, axis=1)
        if nonzero.sum() < 2:
            return list(range(data.shape[0]))
        try:
            Z = linkage(data, method="average", metric="euclidean")
            return leaves_list(Z).tolist()
        except Exception:
            return list(range(data.shape[0]))

    row_order = safe_leaves(mat.values)
    col_order = safe_leaves(mat.values.T)
    return row_order, col_order

DATA_DIR = "../ScienceDirect_files_13Apr2026_18-21-53.343"

# ── colour palette ──────────────────────────────────────────────────────────
ISS_COLOR   = "#2196F3"   # vivid blue
EARTH_COLOR = "#FF7043"   # warm orange
SPECIES_COLORS = px.colors.qualitative.Set3

def label_genome(name):
    """Return 'ISS' or 'Earth' based on genome name.
    Earth genomes contain a GCA_ accession anywhere in the name
    (e.g. 'A. pittii GCA_038441175.1' or bare 'GCA_038441175.1').
    """
    return "Earth" if "GCA_" in str(name) else "ISS"


def sp_label(name):
    """Extract abbreviated species name from a genome label."""
    m = re.match(r'^([A-Z]\.\s+\w+|[A-Z]\w+\s+\w+)', str(name).strip())
    return m.group(1) if m else name


# ══════════════════════════════════════════════════════════════════════════════
# 1.  LOAD DATA
# ══════════════════════════════════════════════════════════════════════════════
print("Loading data …")

# S1a – ISS metadata
s1a = pd.read_excel(f"{DATA_DIR}/1-s2.0-S1687157X25000800-mmc2.xlsx",
                    sheet_name="Table S1a", header=1)

# S1b – ANI pairs
s1b = pd.read_excel(f"{DATA_DIR}/1-s2.0-S1687157X25000800-mmc2.xlsx",
                    sheet_name="Table S1b", header=1)

# S2a – Assembly quality
s2a = pd.read_excel(f"{DATA_DIR}/1-s2.0-S1687157X25000800-mmc3.xlsx",
                    sheet_name="Table S2a", header=1)

# S2b – BUSCO completeness
s2b = pd.read_excel(f"{DATA_DIR}/1-s2.0-S1687157X25000800-mmc3.xlsx",
                    sheet_name="Table S2b", header=1)

# S3 – Gene annotation
s3 = pd.read_excel(f"{DATA_DIR}/1-s2.0-S1687157X25000800-mmc4.xlsx",
                   sheet_name="Table S3", header=1)

# S4 – COG functional annotation  (3-row header)
s4_raw = pd.read_excel(f"{DATA_DIR}/1-s2.0-S1687157X25000800-mmc5.xlsx",
                       sheet_name="Table S4", header=[1, 2, 3])
# Flatten multi-index: keep category + letter as "Cat | Letter"
s4_raw.columns = [
    col[0] if col[0] == "Genome" else f"{col[1]} ({col[2]})"
    for col in s4_raw.columns
]
s4_raw = s4_raw.rename(columns={"Unnamed: 0_level_1 (Unnamed: 0_level_2)": "Genome"})
s4_raw = s4_raw.dropna(subset=["Genome"]).copy()
s4_raw["Origin"] = s4_raw["Genome"].apply(label_genome)

# S5 a–k  – ISS-specific genes per species
iss_specific_sheets = {
    "A. pittii":       "Table S5a",
    "E. bugandensis":  "Table S5b",
    "E. cancerogenus": "Table S5c",
    "E. ludwigii":     "Table S5d",
    "E. coli":         "Table S5e",
    "K. aerogenes":    "Table S5f",
    "K. pneumoniae":   "Table S5g",
    "P. conspicua":    "Table S5h",
    "K. piersonii":    "Table S5i",
    "S. haemolyticus": "Table S5j",
    "S. hominis":      "Table S5k",
}
iss_specific = {}
for sp, sheet in iss_specific_sheets.items():
    df = pd.read_excel(f"{DATA_DIR}/1-s2.0-S1687157X25000800-mmc6.xlsx",
                       sheet_name=sheet, header=1)
    df = df.dropna(subset=["COG ID"]).copy()
    iss_specific[sp] = df

# S6 – ARG matrix
s6 = pd.read_excel(f"{DATA_DIR}/1-s2.0-S1687157X25000800-mmc7.xlsx",
                   sheet_name="Table S6", header=1)
s6 = s6.dropna(subset=["Genomes"]).copy()
s6["Origin"] = s6["Genomes"].apply(label_genome)

# S7 – VF matrix
s7 = pd.read_excel(f"{DATA_DIR}/1-s2.0-S1687157X25000800-mmc8.xlsx",
                   sheet_name="Table S7", header=1)
s7 = s7.dropna(subset=["Genomes"]).copy()
s7["Origin"] = s7["Genomes"].apply(label_genome)

# Add origin labels to assembly tables
for df in (s2a, s2b, s3):
    df["Origin"] = df["Genome"].apply(label_genome)

print("Data loaded.")

# ── Clean ISS location metadata ───────────────────────────────────────────────
def clean_location(raw):
    r = str(raw).strip().replace('\xa0', ' ').replace('Â', '').strip()
    if r in ('-', 'nan', ''):
        return 'Unknown (Lab strain)'
    if 'Mineral Grit' in r or 'adhesive paper' in r:
        return 'ISS Surface Grit'
    if 'Waste and Hygiene' in r or 'WHC' in r:
        return 'Waste & Hygiene (WHC)'
    if 'ARED' in r or 'Exercise' in r or 'Resistive' in r:
        return 'Exercise Area (ARED)'
    if 'crew quarters' in r.lower():
        return 'Crew Quarters'
    if 'Dining' in r:
        return 'Dining Table'
    if 'Lab' in r and 'Overhead' in r:
        return 'Science Lab'
    if 'cupola' in r.lower():
        return 'Node 3 (Cupola)'
    if 'Node 3' in r:
        return 'Node 3 (near WHC)'
    if 'Node 1' in r:
        return 'Node 1'
    if 'Permanent Multipurpose' in r or 'PMM' in r:
        return 'PMM'
    return r[:50]

def clean_flight(raw):
    r = str(raw)
    if 'Flight 1' in r: return 'Flight 1'
    if 'Flight 2' in r: return 'Flight 2'
    if 'Gentamicin' in r: return 'Lab (no flight)'
    return 'Unknown'

# ISS functional area grouping (for x-axis ordering)
AREA_ORDER = [
    'Waste & Hygiene (WHC)',
    'Node 3 (near WHC)',
    'Node 3 (Cupola)',
    'Node 1',
    'PMM',
    'Science Lab',
    'Dining Table',
    'Crew Quarters',
    'Exercise Area (ARED)',
    'ISS Surface Grit',
    'Unknown (Lab strain)',
]
AREA_ZONE = {
    'Waste & Hygiene (WHC)':  'Hygiene',
    'Node 3 (near WHC)':       'Hygiene',
    'Node 3 (Cupola)':         'Science/Work',
    'Node 1':                  'Science/Work',
    'PMM':                     'Habitation',
    'Science Lab':             'Science/Work',
    'Dining Table':            'Habitation',
    'Crew Quarters':           'Habitation',
    'Exercise Area (ARED)':    'Exercise',
    'ISS Surface Grit':        'Environmental',
    'Unknown (Lab strain)':    'External',
}

s1a['Location']   = s1a['Sample Location'].apply(clean_location)
s1a['Flight']     = s1a['Other Conditions'].apply(clean_flight)
s1a['ISS Strain'] = s1a['Sample Name'].astype(str).str.strip()


# ══════════════════════════════════════════════════════════════════════════════
# 2.  BUILD PLOTLY FIGURES
# ══════════════════════════════════════════════════════════════════════════════

# ── Helper: infer species from genome name ───────────────────────────────────
# Build lookup: ISS sample → species from S1b
iss_to_species = dict(zip(s1b["ISS Sample (Query Genome)"], s1b["Species"]))
earth_to_species = dict(zip(s1b["Earth Counterpart (Reference Genome)"], s1b["Species"]))

def get_species(gname):
    g = gname.strip()
    if g in earth_to_species:
        return earth_to_species[g]
    # ISS samples carry species in their name prefix (e.g. "A. pittii IIF1SW-P1")
    m = re.match(r"^([A-Z]\.\s+\w+|[A-Z]\w+\s+\w+)", g)
    if m:
        return m.group(1)
    return g

s2a["Species"] = s2a["Genome"].apply(get_species)
s2b["Species"] = s2b["Genome"].apply(get_species)
s3["Species"]  = s3["Genome"].apply(get_species)
s4_raw["Species"] = s4_raw["Genome"].apply(get_species)
s6["Species"]  = s6["Genomes"].apply(get_species)
s7["Species"]  = s7["Genomes"].apply(get_species)

all_species = sorted(s2a["Species"].unique())
sp_color_map = {sp: SPECIES_COLORS[i % len(SPECIES_COLORS)] for i, sp in enumerate(all_species)}


# ── FIG 1  :  Study overview – genome size vs GC%, coloured by ISS/Earth ────
def fig_overview():
    df = s2a[["Genome", "Total length", "GC (%)", "Origin", "Species"]].copy()
    df["Origin_color"] = df["Origin"].map({"ISS": ISS_COLOR, "Earth": EARTH_COLOR})
    df["Genome_short"] = df["Genome"].apply(lambda x: x if len(x) < 25 else x[:22] + "…")

    fig = px.scatter(
        df, x="GC (%)", y="Total length",
        color="Origin",
        symbol="Origin",
        hover_name="Genome",
        hover_data={"Species": True, "GC (%)": ":.2f", "Total length": ":,"},
        color_discrete_map={"ISS": ISS_COLOR, "Earth": EARTH_COLOR},
        labels={"Total length": "Genome Size (bp)", "GC (%)": "GC Content (%)"},
        title="Genome Size vs GC Content — ISS vs Earth",
        height=520,
    )
    fig.update_traces(marker=dict(size=12, line=dict(width=1, color="white")))
    fig.update_layout(legend_title_text="Origin", template="plotly_white",
                      font=dict(family="Inter, sans-serif"))
    return fig


# ── FIG 2  :  ANI heatmap / dot plot per species ────────────────────────────
def fig_ani():
    df = s1b[["ISS Sample (Query Genome)", "Species", "ANI Score"]].copy()
    df = df.sort_values("ANI Score")
    fig = px.bar(
        df, y="ISS Sample (Query Genome)", x="ANI Score",
        color="Species",
        orientation="h",
        hover_data={"ANI Score": ":.4f"},
        labels={"ISS Sample (Query Genome)": "ISS Genome",
                "ANI Score": "Average Nucleotide Identity (%)"},
        title="ANI Scores — ISS vs Closest Earth Counterpart",
        height=540,
        color_discrete_sequence=SPECIES_COLORS,
    )
    fig.add_vline(x=95, line_dash="dash", line_color="gray",
                  annotation_text="Species threshold (95%)",
                  annotation_position="top right")
    fig.update_layout(template="plotly_white", font=dict(family="Inter, sans-serif"),
                      legend_title_text="Species")
    return fig


# ── FIG 3  :  Assembly quality — N50 & contig count  ────────────────────────
def fig_assembly():
    df = s2a[["Genome", "N50", "# contigs", "Total length", "Origin", "Species"]].copy()

    fig = make_subplots(rows=1, cols=2,
                        subplot_titles=("N50 (bp) — assembly contiguity",
                                        "Number of Contigs"))
    for origin, color in [("ISS", ISS_COLOR), ("Earth", EARTH_COLOR)]:
        sub = df[df["Origin"] == origin]
        fig.add_trace(go.Box(
            y=sub["N50"], name=origin,
            marker_color=color, boxpoints="all", jitter=0.4,
            pointpos=0, showlegend=True,
            hovertext=sub["Genome"],
        ), row=1, col=1)
        fig.add_trace(go.Box(
            y=sub["# contigs"], name=origin,
            marker_color=color, boxpoints="all", jitter=0.4,
            pointpos=0, showlegend=False,
            hovertext=sub["Genome"],
        ), row=1, col=2)

    fig.update_layout(title_text="Genome Assembly Contiguity",
                      template="plotly_white",
                      font=dict(family="Inter, sans-serif"),
                      height=480,
                      boxmode="group")
    return fig


# ── FIG 4  :  BUSCO completeness ─────────────────────────────────────────────
def fig_busco():
    df = s2b[["Genome", "C (%)", "S (%)", "D (%)", "F (%)", "M (%)",
              "Origin", "Species"]].copy()
    df = df.rename(columns={
        "C (%)": "Complete", "S (%)": "Single-copy",
        "D (%)": "Duplicated", "F (%)": "Fragmented", "M (%)": "Missing"
    })
    df_melt = df.melt(id_vars=["Genome", "Origin", "Species"],
                      value_vars=["Complete", "Fragmented", "Missing"],
                      var_name="Category", value_name="Pct")

    fig = px.strip(
        df_melt, x="Category", y="Pct", color="Origin",
        hover_name="Genome",
        color_discrete_map={"ISS": ISS_COLOR, "Earth": EARTH_COLOR},
        stripmode="overlay",
        labels={"Pct": "Percentage (%)", "Category": "BUSCO Category"},
        title="BUSCO Genome Completeness",
        height=460,
    )
    fig.update_traces(marker=dict(size=9, opacity=0.7))
    fig.update_layout(template="plotly_white",
                      font=dict(family="Inter, sans-serif"))
    return fig


# ── FIG 5  :  Gene annotation counts ─────────────────────────────────────────
def fig_genes():
    df = s3[["Genome", "CDS", "tRNA", "rRNA", "Origin", "Species"]].copy()

    fig = make_subplots(rows=1, cols=3,
                        subplot_titles=("CDS Count", "tRNA Count", "rRNA Count"))
    for i, col in enumerate(["CDS", "tRNA", "rRNA"], start=1):
        for origin, color in [("ISS", ISS_COLOR), ("Earth", EARTH_COLOR)]:
            sub = df[df["Origin"] == origin]
            fig.add_trace(go.Box(
                y=sub[col], name=origin,
                marker_color=color, boxpoints="all", jitter=0.4,
                pointpos=0, showlegend=(i == 1),
                hovertext=sub["Genome"],
            ), row=1, col=i)

    fig.update_layout(title_text="Gene Content Comparison",
                      template="plotly_white",
                      font=dict(family="Inter, sans-serif"),
                      height=460, boxmode="group")
    return fig


# ── FIG 6  :  COG functional annotation radar / grouped bar ──────────────────
COG_LETTER_TO_CAT = {
    "D": "Cell cycle/division", "N": "Cell motility",
    "M": "Cell wall/membrane", "V": "Defense mechanisms",
    "U": "Trafficking/secretion", "X": "Mobilome",
    "O": "Post-transl. modification", "T": "Signal transduction",
    "L": "Replication/repair", "K": "Transcription",
    "J": "Translation", "E": "Amino acid transport",
    "G": "Carbohydrate transport", "H": "Coenzyme metabolism",
    "C": "Energy production", "P": "Inorganic ion transport",
    "I": "Lipid metabolism", "F": "Nucleotide transport",
    "Q": "Secondary metabolites", "S": "Function unknown",
    "R": "General function",
}

def fig_cog():
    # Extract letter columns
    cog_cols = [c for c in s4_raw.columns if re.search(r"\(([A-Z])\)$", c)]

    # Build a cleaner dataframe: genome, origin, species, letter, count
    records = []
    for _, row in s4_raw.iterrows():
        for c in cog_cols:
            letter = re.search(r"\(([A-Z])\)$", c).group(1)
            try:
                val = float(row[c])
            except (TypeError, ValueError):
                val = 0
            records.append({
                "Genome": row["Genome"],
                "Origin": row["Origin"],
                "Species": row["Species"],
                "Letter": letter,
                "Category": COG_LETTER_TO_CAT.get(letter, letter),
                "Count": val,
            })
    cog_df = pd.DataFrame(records)

    # Mean per origin per category
    mean_df = (cog_df.groupby(["Origin", "Category"])["Count"]
               .mean().reset_index())

    fig = px.bar(
        mean_df, x="Category", y="Count", color="Origin",
        barmode="group",
        color_discrete_map={"ISS": ISS_COLOR, "Earth": EARTH_COLOR},
        labels={"Count": "Mean Gene Count", "Category": "COG Category"},
        title="Functional Annotation (COG) — Mean Gene Count per Category",
        height=520,
    )
    fig.update_xaxes(tickangle=40)
    fig.update_layout(template="plotly_white",
                      font=dict(family="Inter, sans-serif"),
                      legend_title_text="Origin")
    return fig


# ── FIG 6b  :  COG radar chart ────────────────────────────────────────────────
def fig_cog_radar():
    cog_cols = [c for c in s4_raw.columns if re.search(r"\(([A-Z])\)$", c)]
    records = []
    for _, row in s4_raw.iterrows():
        for c in cog_cols:
            letter = re.search(r"\(([A-Z])\)$", c).group(1)
            try:
                val = float(row[c])
            except (TypeError, ValueError):
                val = 0
            records.append({"Origin": row["Origin"], "Letter": letter,
                             "Category": COG_LETTER_TO_CAT.get(letter, letter), "Count": val})
    cog_df = pd.DataFrame(records)
    mean_df = cog_df.groupby(["Origin", "Category"])["Count"].mean().reset_index()

    cats = sorted(mean_df["Category"].unique())
    fig = go.Figure()
    for origin, color in [("ISS", ISS_COLOR), ("Earth", EARTH_COLOR)]:
        sub = mean_df[mean_df["Origin"] == origin].set_index("Category")
        vals = [sub.loc[c, "Count"] if c in sub.index else 0 for c in cats]
        vals += [vals[0]]
        fig.add_trace(go.Scatterpolar(
            r=vals, theta=cats + [cats[0]],
            fill="toself", name=origin,
            line_color=color, fillcolor=color,
            opacity=0.4,
        ))
    fig.update_layout(
        polar=dict(radialaxis=dict(visible=True)),
        title="COG Functional Profile — Radar Chart",
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        height=520,
        legend_title_text="Origin",
    )
    return fig


# ── FIG 7  :  ISS-specific genes per species (bar) ───────────────────────────
def fig_iss_specific():
    rows = []
    for sp, df in iss_specific.items():
        cat_counts = df["COG Letter"].value_counts()
        for letter, count in cat_counts.items():
            rows.append({"Species": sp, "Letter": letter,
                         "Category": COG_LETTER_TO_CAT.get(letter, letter),
                         "Count": count})
    df_all = pd.DataFrame(rows)
    sp_totals = df_all.groupby("Species")["Count"].sum().sort_values(ascending=True)

    fig = px.bar(
        df_all,
        y="Species", x="Count", color="Category",
        orientation="h",
        category_orders={"Species": sp_totals.index.tolist()},
        labels={"Count": "ISS-Specific Gene Count", "Category": "COG Category"},
        title="ISS-Specific Genes by Species and Functional Category",
        height=540,
        color_discrete_sequence=px.colors.qualitative.Alphabet,
    )
    fig.update_layout(template="plotly_white",
                      font=dict(family="Inter, sans-serif"),
                      legend_title_text="COG Category")
    return fig


# ── FIG 8  :  ARG total counts + heatmap ─────────────────────────────────────
def fig_arg():
    df = s6[["Genomes", "Count", "Origin", "Species"]].copy()
    df = df.sort_values("Count", ascending=True)

    arg_cols = [c for c in s6.columns if c not in ("Genomes", "Count", "Origin", "Species")]
    arg_present = [c for c in arg_cols if s6[c].sum() > 0]
    iss_sum   = s6[s6["Origin"] == "ISS"][arg_present].sum()
    earth_sum = s6[s6["Origin"] == "Earth"][arg_present].sum()
    iss_only_n   = ((iss_sum > 0) & (earth_sum == 0)).sum()
    earth_only_n = ((earth_sum > 0) & (iss_sum == 0)).sum()
    shared_n     = ((iss_sum > 0) & (earth_sum > 0)).sum()

    iss_pool_n   = iss_only_n + shared_n
    earth_pool_n = earth_only_n + shared_n
    total_pool   = iss_only_n + earth_only_n + shared_n

    fig = make_subplots(
        rows=2, cols=3,
        row_heights=[0.62, 0.38],
        specs=[[{"colspan": 3}, None, None], [{}, {}, {}]],
        subplot_titles=(
            "Total ARG Count per Genome",
            "Distribution of ARG Counts (ISS vs Earth)",
            "ARG Gene Pool Sizes (ISS vs Earth)",
            "ARG Gene Pool: Exclusive vs Shared",
        ),
        vertical_spacing=0.12,
        horizontal_spacing=0.08,
    )

    # Row 1: per-genome bar chart
    for origin, color in [("Earth", EARTH_COLOR), ("ISS", ISS_COLOR)]:
        sub = df[df["Origin"] == origin]
        fig.add_trace(go.Bar(
            y=sub["Genomes"], x=sub["Count"],
            name=origin, orientation="h", marker_color=color,
            hovertemplate="<b>%{y}</b><br>ARG count: %{x}<extra></extra>",
        ), row=1, col=1)

    # Row 2 col 1: KDE density curves
    _arg_all = df["Count"].values
    _x_kde = np.linspace(_arg_all.min() - 1, _arg_all.max() + 1, 300)
    for origin, color in [("Earth", EARTH_COLOR), ("ISS", ISS_COLOR)]:
        sub = df[df["Origin"] == origin]["Count"].values
        if len(sub) > 1:
            kde = gaussian_kde(sub, bw_method="scott")
            _y_kde = kde(_x_kde)
        else:
            _y_kde = np.zeros_like(_x_kde)
        fig.add_trace(go.Scatter(
            x=np.concatenate([_x_kde, _x_kde[::-1]]),
            y=np.concatenate([_y_kde, np.zeros_like(_y_kde)]),
            fill="toself", mode="lines",
            line=dict(color=color, width=2),
            fillcolor=color, opacity=0.55,
            name=origin, showlegend=False,
            hoverinfo="skip",
        ), row=2, col=1)
        fig.add_trace(go.Scatter(
            x=_x_kde, y=_y_kde, mode="lines",
            line=dict(color=color, width=2),
            name=origin, showlegend=False,
            hovertemplate=f"{origin}: %{{x:.1f}} ARGs, density %{{y:.4f}}<extra></extra>",
        ), row=2, col=1)

    # Row 2 col 2: gene pool sizes — stacked bars matching the text numbers
    for label, exclusive, shared, color in [
        ("ISS",   iss_only_n,   shared_n, ISS_COLOR),
        ("Earth", earth_only_n, shared_n, EARTH_COLOR),
    ]:
        fig.add_trace(go.Bar(
            x=[label], y=[exclusive],
            name=f"{label}-exclusive", marker_color=color,
            showlegend=False,
            text=[str(exclusive)], textposition="inside",
            hovertemplate=f"{label}-exclusive: %{{y}} genes<extra></extra>",
        ), row=2, col=2)
        fig.add_trace(go.Bar(
            x=[label], y=[shared],
            name="Shared", marker_color="#9C27B0",
            showlegend=False,
            text=[str(shared)], textposition="inside",
            hovertemplate=f"Shared: %{{y}} genes<extra></extra>",
        ), row=2, col=2)

    # Row 2 col 3: Venn partition — exclusive + shared breakdown
    fig.add_trace(go.Bar(
        x=["ISS-exclusive", "Earth-exclusive", "Shared"],
        y=[iss_only_n, earth_only_n, shared_n],
        marker_color=[ISS_COLOR, EARTH_COLOR, "#9C27B0"],
        showlegend=False,
        text=[f"{v}<br>({v/max(total_pool,1)*100:.0f}%)"
              for v in [iss_only_n, earth_only_n, shared_n]],
        textposition="outside",
        hovertemplate="%{x}: %{y} genes<extra></extra>",
    ), row=2, col=3)

    fig.update_layout(
        title_text="Antibiotic Resistance Gene (ARG) — Count & Distribution",
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        height=820, barmode="stack",
        legend_title_text="Origin",
    )
    fig.update_xaxes(title_text="ARG Count", row=2, col=1)
    fig.update_yaxes(title_text="Density", row=2, col=1)
    fig.update_yaxes(title_text="# Unique ARG Types", row=2, col=2)
    fig.update_yaxes(title_text="# ARG Genes", row=2, col=3)
    return fig


def fig_arg_heatmap():
    arg_cols = [c for c in s6.columns if c not in ("Genomes", "Count", "Origin", "Species")]
    # Keep only ARGs present in ≥1 genome
    arg_present = [c for c in arg_cols if s6[c].sum() > 0]
    # Limit to top-50 by prevalence for readability
    top_args = s6[arg_present].sum().nlargest(50).index.tolist()

    mat = s6.set_index("Genomes")[top_args].astype(float)
    # Sort rows: ISS first
    order = s6.sort_values(["Origin", "Genomes"])["Genomes"].tolist()
    mat = mat.loc[order]
    # Add a separator line index
    n_iss = (s6["Origin"] == "ISS").sum()

    fig = go.Figure(go.Heatmap(
        z=mat.values,
        x=mat.columns.tolist(),
        y=mat.index.tolist(),
        colorscale=[[0, "#f5f5f5"], [1, "#1565C0"]],
        showscale=True,
        colorbar=dict(title="Present"),
        hovertemplate="%{y}<br>%{x}<br>Present: %{z}<extra></extra>",
    ))
    fig.update_layout(
        title="Top-50 ARG Presence/Absence Heatmap (ISS top, Earth bottom)",
        xaxis=dict(tickangle=45, tickfont=dict(size=9)),
        yaxis=dict(tickfont=dict(size=9)),
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        height=640,
    )
    return fig


# ── FIG 9  :  VF total counts + heatmap ──────────────────────────────────────
def fig_vf():
    df = s7[["Genomes", "Count", "Origin", "Species"]].copy()
    df = df.sort_values("Count", ascending=True)

    vf_cols = [c for c in s7.columns if c not in ("Genomes", "Count", "Origin", "Species")]
    vf_present = [c for c in vf_cols if s7[c].sum() > 0]
    iss_sum   = s7[s7["Origin"] == "ISS"][vf_present].sum()
    earth_sum = s7[s7["Origin"] == "Earth"][vf_present].sum()
    iss_only_n   = ((iss_sum > 0) & (earth_sum == 0)).sum()
    earth_only_n = ((earth_sum > 0) & (iss_sum == 0)).sum()
    shared_n     = ((iss_sum > 0) & (earth_sum > 0)).sum()
    total_pool   = iss_only_n + earth_only_n + shared_n

    iss_pool_n   = iss_only_n + shared_n
    earth_pool_n = earth_only_n + shared_n

    fig = make_subplots(
        rows=2, cols=3,
        row_heights=[0.62, 0.38],
        specs=[[{"colspan": 3}, None, None], [{}, {}, {}]],
        subplot_titles=(
            "Total VF Count per Genome",
            "Distribution of VF Counts (ISS vs Earth)",
            "VF Gene Pool Sizes (ISS vs Earth)",
            "VF Gene Pool: Exclusive vs Shared",
        ),
        vertical_spacing=0.12,
        horizontal_spacing=0.08,
    )

    # Row 1: per-genome bar chart — sorted by species so pairs are adjacent
    df_r1 = df.copy()
    df_r1["Species"] = df_r1["Genomes"].apply(sp_label)
    df_r1["_orig_order"] = (df_r1["Origin"] == "ISS").astype(int)
    df_r1 = df_r1.sort_values(["Species", "_orig_order"]).reset_index(drop=True)
    bar_colors = [ISS_COLOR if o == "ISS" else EARTH_COLOR for o in df_r1["Origin"]]
    fig.add_trace(go.Bar(
        y=df_r1["Genomes"], x=df_r1["Count"],
        orientation="h",
        marker_color=bar_colors,
        showlegend=False,
        hovertemplate="<b>%{y}</b><br>VF count: %{x}<extra></extra>",
    ), row=1, col=1)
    # Legend proxies
    for origin, color in [("Earth", EARTH_COLOR), ("ISS", ISS_COLOR)]:
        fig.add_trace(go.Bar(
            x=[None], y=[None], orientation="h",
            marker_color=color, name=origin, showlegend=True,
        ), row=1, col=1)

    # Row 2 col 1: KDE density curves
    _vf_all = df["Count"].values
    _x_kde = np.linspace(_vf_all.min() - 1, _vf_all.max() + 1, 300)
    for origin, color in [("Earth", EARTH_COLOR), ("ISS", ISS_COLOR)]:
        sub = df[df["Origin"] == origin]["Count"].values
        if len(sub) > 1:
            kde = gaussian_kde(sub, bw_method="scott")
            _y_kde = kde(_x_kde)
        else:
            _y_kde = np.zeros_like(_x_kde)
        fig.add_trace(go.Scatter(
            x=np.concatenate([_x_kde, _x_kde[::-1]]),
            y=np.concatenate([_y_kde, np.zeros_like(_y_kde)]),
            fill="toself", mode="lines",
            line=dict(color=color, width=2),
            fillcolor=color, opacity=0.55,
            name=origin, showlegend=False,
            hoverinfo="skip",
        ), row=2, col=1)
        fig.add_trace(go.Scatter(
            x=_x_kde, y=_y_kde, mode="lines",
            line=dict(color=color, width=2),
            name=origin, showlegend=False,
            hovertemplate=f"{origin}: %{{x:.1f}} VFs, density %{{y:.4f}}<extra></extra>",
        ), row=2, col=1)

    # Row 2 col 2: gene pool sizes — stacked bars matching the text numbers
    for label, exclusive, shared, color in [
        ("ISS",   iss_only_n,   shared_n, ISS_COLOR),
        ("Earth", earth_only_n, shared_n, EARTH_COLOR),
    ]:
        fig.add_trace(go.Bar(
            x=[label], y=[exclusive],
            name=f"{label}-exclusive", marker_color=color,
            showlegend=False,
            text=[str(exclusive)], textposition="inside",
            hovertemplate=f"{label}-exclusive: %{{y}} genes<extra></extra>",
        ), row=2, col=2)
        fig.add_trace(go.Bar(
            x=[label], y=[shared],
            name="Shared", marker_color="#9C27B0",
            showlegend=False,
            text=[str(shared)], textposition="inside",
            hovertemplate=f"Shared: %{{y}} genes<extra></extra>",
        ), row=2, col=2)

    # Row 2 col 3: Venn partition — exclusive + shared breakdown
    fig.add_trace(go.Bar(
        x=["ISS-exclusive", "Earth-exclusive", "Shared"],
        y=[iss_only_n, earth_only_n, shared_n],
        marker_color=[ISS_COLOR, EARTH_COLOR, "#9C27B0"],
        showlegend=False,
        text=[f"{v}<br>({v/max(total_pool,1)*100:.0f}%)"
              for v in [iss_only_n, earth_only_n, shared_n]],
        textposition="outside",
        hovertemplate="%{x}: %{y} genes<extra></extra>",
    ), row=2, col=3)

    fig.update_layout(
        title_text="Virulence Factor (VF) — Count & Distribution",
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        height=820, barmode="stack",
        legend_title_text="Origin",
    )
    fig.update_xaxes(title_text="VF Count", row=2, col=1)
    fig.update_yaxes(title_text="Density", row=2, col=1)
    fig.update_yaxes(title_text="# Unique VF Types", row=2, col=2)
    fig.update_yaxes(title_text="# VF Genes", row=2, col=3)
    return fig


def fig_vf_heatmap():
    vf_cols = [c for c in s7.columns if c not in ("Genomes", "Count", "Origin", "Species")]
    vf_present = [c for c in vf_cols if s7[c].sum() > 0]
    top_vfs = s7[vf_present].sum().nlargest(60).index.tolist()

    mat = s7.set_index("Genomes")[top_vfs].astype(float)
    order = s7.sort_values(["Origin", "Genomes"])["Genomes"].tolist()
    mat = mat.loc[order]

    fig = go.Figure(go.Heatmap(
        z=mat.values,
        x=mat.columns.tolist(),
        y=mat.index.tolist(),
        colorscale=[[0, "#fff9c4"], [1, "#B71C1C"]],
        showscale=True,
        colorbar=dict(title="Present"),
        hovertemplate="%{y}<br>%{x}<br>Present: %{z}<extra></extra>",
    ))
    fig.update_layout(
        title="Top-60 Virulence Factor Presence/Absence Heatmap (ISS top, Earth bottom)",
        xaxis=dict(tickangle=45, tickfont=dict(size=9)),
        yaxis=dict(tickfont=dict(size=9)),
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        height=660,
    )
    return fig


# ── FIG 10 : ARG vs VF scatter per genome ─────────────────────────────────────
def fig_arg_vf_scatter():
    arg_counts = s6[["Genomes", "Count", "Origin", "Species"]].rename(
        columns={"Count": "ARG_count"})
    vf_counts  = s7[["Genomes", "Count", "Origin", "Species"]].rename(
        columns={"Count": "VF_count"})
    merged = arg_counts.merge(vf_counts, on=["Genomes", "Origin", "Species"])

    # Assign consistent colors per species (one color = one genome pair/species)
    species_list = sorted(merged["Species"].unique())
    palette = (px.colors.qualitative.Bold + px.colors.qualitative.Pastel +
               px.colors.qualitative.Set1)
    sp_colors = {sp: palette[i % len(palette)] for i, sp in enumerate(species_list)}

    # Shape: ISS = diamond, Earth = circle
    symbol_map = {"ISS": "diamond", "Earth": "circle"}

    fig = go.Figure()
    for sp in species_list:
        for origin in ["Earth", "ISS"]:
            sub = merged[(merged["Species"] == sp) & (merged["Origin"] == origin)]
            if len(sub) == 0:
                continue
            fig.add_trace(go.Scatter(
                x=sub["ARG_count"], y=sub["VF_count"],
                mode="markers",
                name=f"{sp}",
                legendgroup=sp,
                showlegend=(origin == "Earth"),   # one legend entry per species
                marker=dict(
                    size=13,
                    color=sp_colors[sp],
                    symbol=symbol_map[origin],
                    line=dict(width=1.5, color="white"),
                    opacity=0.9 if origin == "ISS" else 0.55,
                ),
                customdata=sub[["Genomes", "Origin"]].values,
                hovertemplate=(
                    "<b>%{customdata[0]}</b><br>"
                    "Origin: %{customdata[1]}<br>"
                    "ARG: %{x} · VF: %{y}<extra></extra>"
                ),
            ))

    # Annotation: shape legend
    fig.add_annotation(
        x=0.01, y=0.99, xref="paper", yref="paper",
        text="◆ = ISS  ●  = Earth<br>Color = species pair",
        showarrow=False, align="left",
        font=dict(size=10, color="#6e7681"),
        bgcolor="rgba(22,27,34,0.7)",
        bordercolor="#30363d", borderwidth=1,
    )

    fig.update_layout(
        title="ARG Count vs VF Count — Earth/ISS Pairs<br>"
              "<sup>◆ = ISS · ● = Earth · Color = species/genome pair</sup>",
        xaxis=dict(title="Antibiotic Resistance Genes"),
        yaxis=dict(title="Virulence Factors"),
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        height=520,
        legend_title_text="Species",
    )
    return fig


# ══════════════════════════════════════════════════════════════════════════════
# 3.  SERIALISE ALL FIGURES TO JSON
# ══════════════════════════════════════════════════════════════════════════════
# ══════════════════════════════════════════════════════════════════════════════
# 2b.  PAIRWISE GAIN / LOSS ANALYSIS
# ══════════════════════════════════════════════════════════════════════════════

# ── Gene function reference dictionaries ─────────────────────────────────────
GENE_FUNCTIONS = {
    # ── ARGs ──────────────────────────────────────────────────────────────────
    "AAC(3)-IId":   "Aminoglycoside acetyltransferase type (3)-IId. Acetylates gentamicin, tobramycin, and dibekacin at the 3-amino group. Confers high-level aminoglycoside resistance.",
    "AAC(6')-IIa":  "Aminoglycoside acetyltransferase type (6')-IIa. Broad-spectrum; inactivates tobramycin, amikacin, and gentamicin.",
    "AAC(6')-Ib10": "AAC(6') variant 10. Narrower spectrum; primarily affects tobramycin.",
    "AAC(6')-Ib9":  "AAC(6') variant 9. Amikacin and tobramycin acetylation.",
    "ACT-117":      "AmpC class C beta-lactamase from Enterobacter. Inducible cephalosporinase; hydrolyzes penicillins and all cephalosporin generations. Expression up-regulated by beta-lactam exposure.",
    "ACT-146":      "AmpC beta-lactamase variant 146 from Enterobacter. Hydrolyzes broad-spectrum cephalosporins; not inhibited by clavulanate.",
    "ACT-172":      "AmpC beta-lactamase variant 172. Cephalosporin resistance; associated with ISS Enterobacter isolates.",
    "ACT-76":       "AmpC beta-lactamase variant 76. Cephalosporin resistance in Enterobacter.",
    "ANT(3'')-IIa": "Aminoglycoside nucleotidyltransferase. Confers resistance to streptomycin and spectinomycin by adenylylation.",
    "ANT(4')-Ia":   "Aminoglycoside nucleotidyltransferase. Inactivates tobramycin, amikacin, and kanamycin.",
    "ANT(9)-Ia":    "Aminoglycoside nucleotidyltransferase. Confers spectinomycin resistance. Gained in multiple ISS S. aureus strains.",
    "APH(3')-VIa":  "Aminoglycoside phosphotransferase. Phosphorylates and inactivates kanamycin and neomycin.",
    "AcrE":         "AcrEF-TolC efflux pump inner membrane component. Efflux of fluoroquinolones, beta-lactams, and bile salts. Contributes to intrinsic multidrug resistance in E. coli.",
    "AcrF":         "AcrEF-TolC efflux pump membrane fusion protein. RND family. Broad-spectrum multidrug efflux.",
    "AcrS":         "Transcriptional repressor of acrEF operon. Its loss can up-regulate AcrEF efflux pump expression.",
    "BRP(MBL)":     "Metallo-beta-lactamase (MBL). Zinc-dependent hydrolysis of carbapenems — the last-resort antibiotics for many Gram-negative infections.",
    "CTX-M-15":     "Extended-spectrum beta-lactamase (ESBL). Most globally prevalent ESBL; hydrolyzes 3rd-generation cephalosporins (cefotaxime, ceftriaxone) and aztreonam. Pandemic resistance gene disseminated by E. coli ST131.",
    "CTX-M-27":     "ESBL in the CTX-M-9 group. Closely related to CTX-M-14; emerging clinical relevance globally.",
    "ErmA":         "Ribosomal RNA methyltransferase. Methylates 23S rRNA adenine-2058; confers MLSB resistance (macrolides, lincosamides, streptogramin B). Carried on transposon Tn554 in S. aureus.",
    "Escherichia_coli_ampC_beta-lactamase": "Chromosomal AmpC cephalosporinase of E. coli (ampC). Inducible by beta-lactams; confers resistance to cephalosporins and beta-lactamase inhibitors.",
    "Escherichia_coli_mdfA": "MdfA multidrug efflux transporter. MFS family. Exports fluoroquinolones, chloramphenicol, and various antiseptics.",
    "IMI-4":        "Class A carbapenem-hydrolyzing beta-lactamase (related to NmcA/IMI). Hydrolyzes imipenem and other carbapenems. Chromosomally encoded in some Enterobacteriaceae.",
    "IMP-1":        "IMP-1 metallo-beta-lactamase. Zinc-dependent carbapenemase; inactivates all carbapenems plus penicillins/cephalosporins. Integron-encoded; transferable by horizontal gene transfer.",
    "IMP-4":        "IMP-4 metallo-beta-lactamase. Carbapenem resistance; found in class 1 integrons in Enterobacteriaceae and Acinetobacter.",
    "Klebsiella_pneumoniae_KpnH": "KpnEF efflux pump outer membrane component. Contributes to reduced susceptibility to antibiotics and biocides in K. pneumoniae.",
    "LAP-2":        "LAP-2 beta-lactamase. Hydrolyzes penicillins and narrow-spectrum cephalosporins.",
    "Mrx":          "Multidrug resistance protein Mrx. MFS-family efflux; associated with methicillin-resistant S. aureus (MRSA) isolates.",
    "NDM-5":        "New Delhi Metallo-beta-lactamase variant 5. Carbapenem-hydrolyzing MBL; hydrolyzes nearly all beta-lactam antibiotics including carbapenems and cephalosporins. WHO Priority 1 critical pathogen resistance mechanism.",
    "NmcR":         "Transcriptional regulator of NmcA carbapenemase. Regulatory protein; its presence indicates the NmcA carbapenemase system.",
    "OKP-B-2":      "ESBL of the OKP family from Klebsiella oxytoca. Extended-spectrum cephalosporin resistance.",
    "OKP-B-40":     "OKP-B-40 ESBL. Klebsiella oxytoca complex-specific ESBL; resistance to cephalosporins and aztreonam.",
    "OKP-B-41":     "OKP-B-41 ESBL. Variant with slightly different hydrolysis spectrum from OKP-B-40.",
    "OKP-B-45":     "OKP-B-45 ESBL. Klebsiella oxytoca group ESBL variant.",
    "OXA-1":        "Class D beta-lactamase. Penicillin and narrow cephalosporin hydrolysis. Often co-transmitted with CTX-M ESBLs on plasmids.",
    "OXA-181":      "OXA-48-group carbapenemase. Hydrolyzes carbapenems (primarily imipenem/ertapenem). Plasmid-encoded; disseminating globally.",
    "OXA-204":      "OXA-type carbapenemase. Related to OXA-48 group; carbapenem resistance.",
    "OXA-58":       "OXA-58 carbapenemase. Acinetobacter-specific class D beta-lactamase; imipenem hydrolysis; found on small plasmids in A. baumannii.",
    "PC1":          "PC1 penicillinase (BlaZ). S. aureus-encoded beta-lactamase; hydrolyzes penicillins (ampicillin, oxacillin); renders standard penicillin therapy ineffective.",
    "PC1_beta-lactamase_(blaZ)": "BlaZ penicillinase. Identical function to PC1. Plasmid-transferable; most clinical S. aureus isolates carry blaZ.",
    "PmrF":         "Lipid A 4-amino-4-deoxy-L-arabinose transferase PmrF. Modifies LPS to reduce net negative charge; confers reduced susceptibility to cationic antimicrobial peptides and polymyxin B.",
    "QnrS1":        "Quinolone resistance protein QnrS1. Pentapeptide repeat protein that protects DNA gyrase and topoisomerase IV from fluoroquinolone inhibition. Reduces susceptibility to ciprofloxacin.",
    "SFO-1":        "SFO-1 ESBL from Enterobacter. Extended-spectrum activity against cephalosporins.",
    "TEM-1":        "TEM-1 beta-lactamase. Most common plasmid-encoded beta-lactamase worldwide. Hydrolyzes penicillins and narrow-spectrum cephalosporins; susceptible to clavulanate inhibition.",
    "TolC":         "Outer membrane protein TolC. Essential component of AcrAB-TolC and EmrAB-TolC efflux systems. Exports diverse antibiotics, dyes, and bile salts.",
    "YojI":         "Microcin J25 efflux transporter. ABC-type exporter; also contributes to multidrug efflux.",
    "aadA5":        "Aminoglycoside 3''-adenylyltransferase AadA5. Confers resistance to streptomycin and spectinomycin. Common in class 1 integrons.",
    "aadT":         "Aminoglycoside adenylyltransferase AadT. Confers streptomycin/spectinomycin resistance.",
    "acrD":         "AcrD inner membrane transporter. RND family; exports aminoglycosides and beta-lactams. Complements AcrB in multidrug efflux.",
    "arr-3":        "ADP-ribosylating rifamycin resistance enzyme Arr-3. Inactivates rifamycins by ribosylation; confers complete rifampicin resistance.",
    "catB3":        "Chloramphenicol acetyltransferase type B3. Acetylates and inactivates chloramphenicol and thiamphenicol.",
    "dfrA14":       "Dihydrofolate reductase DfrA14. Resistant to trimethoprim inhibition; confers trimethoprim resistance. Often found in integrons with sul resistance genes.",
    "dfrA26":       "Dihydrofolate reductase DfrA26. Trimethoprim resistance; integron-associated.",
    "emrB":         "EmrAB-TolC efflux pump inner membrane component. Exports nalidixic acid, thioridazine, and other toxins.",
    "emrK":         "EmrKY-TolC efflux pump membrane component. Related to EmrAB; fluoroquinolone and antiseptic efflux in E. coli.",
    "emrY":         "EmrKY-TolC efflux pump ATPase component. Pairs with EmrK for multidrug efflux.",
    "eptA":         "Phosphoethanolamine transferase EptA. Adds phosphoethanolamine to lipid A, reducing negative charge; decreases colistin/polymyxin binding. Contributes to colistin tolerance.",
    "evgS":         "EvgS sensor histidine kinase. Activates multidrug efflux genes (emrKY, mdtEF). Regulatory gene; its acquisition can up-regulate efflux cascade.",
    "floR":         "Florfenicol/chloramphenicol efflux protein FloR. MFS transporter; confers resistance to chloramphenicol and florfenicol.",
    "fusB":         "Fusidic acid resistance protein B. Protects elongation factor EF-G from fusidic acid inhibition by ribosome rescue mechanism. S. aureus-specific.",
    "fusC":         "Fusidic acid resistance protein C. Same mechanism as FusB; found in some S. aureus lineages.",
    "kdpD":         "Sensor kinase KdpD of the KdpDE two-component system. Regulates kdpABC potassium transport and contributes to virulence gene regulation; indirectly affects antibiotic tolerance under osmotic stress.",
    "leuO":         "Transcriptional regulator LeuO (LysR family). Activates expression of mdtABCD efflux operon; overexpression confers multidrug resistance.",
    "mdtA":         "MdtABCD efflux pump outer membrane component. RND superfamily; exports bile salts, novobiocin, and deoxycholate.",
    "mdtB":         "MdtABCD efflux pump inner membrane subunit B. Works with MdtC for multidrug efflux.",
    "mdtC":         "MdtABCD efflux pump inner membrane subunit C. Required for resistance to deoxycholate and novobiocin.",
    "mdtE":         "MdtEF-TolC efflux pump membrane fusion protein. Activated by indole; exports indole, nalidixic acid.",
    "mdtF":         "MdtEF-TolC efflux pump inner membrane component. Exports fluoroquinolones and indole.",
    "mdtG":         "MdtG efflux pump. MFS family; fosfomycin efflux in E. coli.",
    "mdtN":         "MdtNOP efflux pump component. Purine-related compound efflux.",
    "mdtO":         "MdtNOP efflux pump component. Works with MdtN and MdtP.",
    "mdtP":         "MdtNOP efflux pump ATPase. Completes the MdtNOP tripartite efflux system.",
    "mecA":         "Penicillin-binding protein 2a (PBP2a). Encoded by mecA on the staphylococcal cassette chromosome mec (SCCmec). Low affinity for all beta-lactams; the defining gene of MRSA. Confers resistance to methicillin, oxacillin, and all beta-lactam antibiotics.",
    "mphA":         "Macrolide phosphotransferase MphA. Phosphorylates and inactivates macrolides including erythromycin, azithromycin, clarithromycin.",
    "mphC":         "Macrolide phosphotransferase MphC. S. aureus macrolide resistance. Erythromycin inactivation.",
    "mphE":         "Macrolide phosphotransferase MphE. Broad-spectrum macrolide resistance; often found with msrE.",
    "msrA":         "ABC-F ribosome protection protein MsrA. Rescues ribosomes from macrolide inhibition; confers erythromycin and streptogramin B resistance.",
    "msrE":         "ABC-F ribosome protection protein MsrE. Works with MphE; macrolide and streptogramin B resistance.",
    "oqxA":         "OqxAB efflux pump periplasmic adaptor. Membrane fusion protein of the OqxAB-TolC system. Confers resistance to fluoroquinolones, chloramphenicol, trimethoprim, and tigecycline. Found on transferable plasmids in Klebsiella.",
    "oqxB":         "OqxAB efflux pump inner membrane transporter. Core component of OqxAB-TolC. Multidrug efflux including quinolones, biocides, and disinfectants.",
    "qacA":         "QacA multidrug efflux pump. MFS family; S. aureus resistance to quaternary ammonium compounds (QACs), antiseptics, and disinfectants. Clinically important as ISS surfaces are regularly disinfected with QAC-based products.",
    "qacEdelta1":   "Truncated QacE efflux protein. Confers reduced resistance to QAC disinfectants and ethidium bromide. Commonly found in class 1 integrons alongside resistance genes.",
    "sul1":         "Dihydropteroate synthase Sul1. Sulfonamide resistance; not inhibited by sulfonamide drugs. Found on class 1 integrons.",
    "sul2":         "Dihydropteroate synthase Sul2. Sulfonamide resistance; carried on plasmids; often co-transmitted with other resistance genes.",
    "tet(D)":       "Tetracycline efflux protein TetD. Class D tet gene; exports tetracycline to reduce intracellular concentration.",
    "vgaALC":       "VgaA(LC) ribosome protection protein. ABC-F family; displaces lincosamides and streptogramin A from ribosome peptidyl transferase center. Confers resistance to clindamycin and pristinamycin.",
    # ── VFs ───────────────────────────────────────────────────────────────────
    "ybtA":  "AraC-family transcriptional activator of the yersiniabactin (ybt) siderophore locus. Master regulator of the High Pathogenicity Island (HPI). Activates irp1/irp2 and fyuA expression in iron-limited conditions.",
    "ybtE":  "Salicyl-AMP ligase. Activates salicylate for loading onto the HMWP2 (Irp2) NRPS assembly line. First dedicated catalytic step in yersiniabactin biosynthesis.",
    "ybtP":  "ABC transporter permease component. Imports ferric-yersiniabactin complexes across the inner membrane into the cytoplasm for iron release.",
    "ybtQ":  "ABC transporter ATPase component. Energizes the YbtPQ iron-yersiniabactin import system.",
    "ybtS":  "Salicylate synthase. Converts chorismate to salicylate via isochorismate intermediates. Provides the salicylate 'starter unit' for yersiniabactin assembly.",
    "ybtT":  "Thioesterase proofreading enzyme. Removes incorrectly loaded intermediates from the NRPS assembly line during yersiniabactin biosynthesis.",
    "ybtU":  "Reductase domain. Reduces a thiazoline ring to thiazolidine during yersiniabactin assembly — essential for iron-chelating geometry.",
    "ybtX":  "Inner membrane protein. Involved in yersiniabactin export and secretion from the cytoplasm.",
    "irp1":  "HMWP1 (High Molecular Weight Protein 1). Large NRPS/PKS enzyme (~350 kDa). Synthesizes the thiazoline-methylthiazoline-thiazolidine moieties of yersiniabactin. Core biosynthetic enzyme of the HPI.",
    "irp2":  "HMWP2 (High Molecular Weight Protein 2). NRPS enzyme. Activates salicylate and cysteine; synthesizes the first thiazoline ring of yersiniabactin. Works with Irp1 to complete the assembly line.",
    "fyuA/psn": "Ferric yersiniabactin uptake receptor / pesticin receptor. Outer membrane protein. Binds and imports Fe3+-yersiniabactin complexes. Also the receptor for bacteriocin pesticin. Gateway for iron acquisition via yersiniabactin.",
    "lukS-PV": "Panton-Valentine Leukocidin S-component (LukS-PV). Pore-forming toxin; binds C5aR and C5L2 on neutrophils and macrophages. Pairs with LukF-PV to form octameric pores that lyse immune cells. Associated with community-acquired MRSA, necrotizing pneumonia, and recurrent furunculosis.",
    "sak":   "Staphylokinase. Plasminogen activator; converts plasminogen to plasmin. Plasmin degrades fibrin clots (promotes dissemination) and cleaves IgG/C3b coats from bacterial surfaces (immune evasion). Essentially strips opsonins off S. aureus in the presence of neutrophils.",
    "scn":   "Staphylococcal Complement Inhibitor (SCIN). Binds and stabilizes C3 convertases in an inactive conformation. Blocks opsonization and phagocytosis by preventing C3b deposition on bacterial surfaces.",
    "eap/map": "Extracellular Adherence Protein (Eap/Map). Multi-functional immune evasion protein. Binds ICAM-1, fibronectin, fibrinogen, and MHC-II. Blocks neutrophil recruitment to infection sites and inhibits T-cell activation.",
    "sdrE":  "Serine-aspartate repeat protein E (SdrE). Surface-displayed MSCRAMM adhesin. Binds complement factor H to the bacterial surface, preventing C3b deposition and complement-mediated killing.",
    "sdrC":  "Serine-aspartate repeat protein C (SdrC). Adhesin; binds desquamated epithelial cells. Promotes S. aureus nasal colonization.",
    "sdrD":  "Serine-aspartate repeat protein D (SdrD). Fibrinogen-binding adhesin; promotes adhesion to keratinocytes.",
    "clfA":  "Clumping Factor A. MSCRAMM; binds fibrinogen gamma-chain with high affinity. Triggers platelet aggregation; key pathogen for infective endocarditis. Also inhibits phagocytosis.",
    "clfB":  "Clumping Factor B. Binds fibrinogen alpha-chain and loricrin. Promotes nasal colonization and skin adherence.",
    "fnbA":  "Fibronectin-binding protein A (FnBPA). MSCRAMM; binds fibronectin, fibrinogen, and elastin. Mediates S. aureus invasion of non-professional phagocytes (endothelial cells, keratinocytes).",
    "fnbB":  "Fibronectin-binding protein B (FnBPB). Functions similarly to FnBPA. Promotes biofilm formation and internalization into host cells.",
    "spa":   "Staphylococcal Protein A. Binds IgG Fc region, preventing opsonization. Also activates B-cell apoptosis and triggers MAPK signaling. Potent immune evasion; contributes to persistence in bloodstream infections.",
    "hld":   "Delta-hemolysin (Hld). Surfactant-like pore-forming toxin. Lyses erythrocytes, leukocytes, and other cells. Part of the RNAIII regulatory RNA transcript. Synergizes with PVL.",
    "eta":   "Exfoliative Toxin A (ETA). Serine protease that cleaves desmoglein-1 in the epidermis. Causes superficial skin blistering (staphylococcal scalded skin syndrome, SSSS). Heat-stable.",
    "etb":   "Exfoliative Toxin B (ETB). Same mechanism as ETA (desmoglein-1 cleavage). Plasmid-encoded. Associated with SSSS in neonates and burn patients.",
    "seb":   "Staphylococcal Enterotoxin B (SEB). Superantigen; non-specifically activates 5–30% of all T-cells by cross-linking MHC-II and TCR Vbeta. Causes massive cytokine release (toxic shock, food poisoning). CDC Category B bioterrorism agent.",
    "sec":   "Staphylococcal Enterotoxin C (SEC). Superantigen. Causes food poisoning and non-menstrual toxic shock syndrome.",
    "sell":  "Staphylococcal Enterotoxin-like L (SelL / SElL). Superantigen; activates T-cells; associated with bloodstream infections.",
    "set22": "Staphylococcal exotoxin-like protein SET22. Superantigen-related; immune activation.",
    "set25": "Staphylococcal exotoxin-like protein SET25. Putative superantigen; immune modulation.",
    "chp":   "Chemotaxis Inhibitory Protein (CHIPS). Binds formyl peptide receptor (FPR) and C5aR. Blocks neutrophil and monocyte chemotaxis toward S. aureus infection sites.",
    "adsA":  "Adenosine synthase A. Dephosphorylates AMP to adenosine at the bacterial surface. Adenosine suppresses neutrophil degranulation and promotes S. aureus survival in abscesses.",
    "isdB":  "Iron-regulated surface determinant B (IsdB). Heme receptor; extracts heme from hemoglobin. Primary receptor for S. aureus heme-iron scavenging system.",
    "isdC":  "Iron-regulated surface determinant C. Heme relay protein; passes heme from IsdB/IsdH to IsdDEF transporter.",
    "isdD":  "Iron-regulated surface determinant D. ABC transporter component; imports heme into cytoplasm.",
    "isdF":  "Iron-regulated surface determinant F. ABC transporter ATPase; energizes heme import.",
    "isdG":  "Iron-regulated surface determinant G. Heme oxygenase; degrades heme to release iron in the cytoplasm.",
    "cap8C": "Capsule biosynthesis protein for serotype 8 capsular polysaccharide. Cap8 capsule prevents opsonophagocytosis by masking surface antigens.",
    "cap8J": "Capsule biosynthesis enzyme for type 8 cap. Works with Cap8C in capsular polysaccharide assembly.",
    "capA":  "Capsular polysaccharide biosynthesis protein A. Required for capsule production in S. aureus.",
    "capN":  "Capsular biosynthesis protein N. Involved in capsule chain-length regulation.",
    "harA":  "Hemolysin regulator A. Regulates expression of alpha-hemolysin and other toxins in S. aureus.",
    "esxB":  "ESAT-6-like protein EsxB (WXG100 superfamily). Part of ESX-3 / Type VII secretion system. Secreted in a 1:1 complex with EsxA; role in iron and zinc acquisition and modulation of innate immunity.",
    "esxC":  "ESX-3 secretion substrate EsxC. Secreted effector; role in metal ion acquisition (iron/zinc) under nutrient-limiting conditions like the ISS.",
    "esxD":  "ESX-3 secretion substrate EsxD. Pairs with EsxC; same system. ESX-3 is essential for S. aureus growth under metal-limited conditions.",
    "esaB":  "ESX secretion-associated protein B. Regulatory component of the ESS/ESX Type VII secretion pathway.",
    "esaE":  "ESX secretion-associated protein E. Accessory factor for ESS secretion system assembly.",
    "esaG":  "ESX secretion-associated protein G. Component of the ESX Type VII secretion system in S. aureus.",
    "essA":  "ESX secretion system component A. Core membrane component of the ESS pathway.",
    "espL1": "ESX-1 pathway effector L1. Secreted by Type VII; contributes to manipulation of host cell signaling.",
    "espL4": "ESX pathway effector L4. Type VII secretion substrate.",
    "espR1": "ESX pathway regulator/effector R1. Substrate of ESX secretion; exact function unclear but linked to immune modulation.",
    "espX1": "ESX pathway effector X1. Secreted by ESX system; role in host interaction.",
    "espX4": "ESX pathway effector X4. Type VII secretion substrate.",
    "espX5": "ESX pathway effector X5. Type VII secretion substrate.",
    "sspB":  "Staphopain B (SspB). Cysteine protease (V8 protease family). Degrades elastin, fibronectin, and fibrinogen. Promotes S. aureus tissue invasion and dissemination.",
    "fdeC":  "Fibronectin/fibrinogen-binding protein FdeC. Adhesin in Escherichia coli; promotes adherence to fibronectin-coated surfaces and biofilm formation.",
    "entB":  "Enterobactin biosynthesis isochorismatase EntB. Catalyzes conversion of isochorismate to 2,3-dihydroxybenzoate (DHB), the building block of enterobactin. Enterobactin is the highest-affinity iron chelator known.",
    "entC":  "Isochorismate synthase EntC. Converts chorismate to isochorismate. First dedicated step of enterobactin biosynthesis.",
    "entD":  "Phosphopantetheinyl transferase EntD. Activates the EntB aryl carrier protein domain; essential for enterobactin NRPS assembly.",
    "entE":  "2,3-Dihydroxybenzoate-AMP ligase EntE. Activates DHB for loading onto EntB. Key catalytic step in enterobactin assembly.",
    "entF":  "NRPS enzyme EntF. Activates serine and assembles the trilactone backbone of enterobactin. Completes the core enterobactin structure.",
    "entS":  "Enterobactin efflux protein EntS. MFS-family exporter; secretes apo-enterobactin from the cytoplasm.",
    "fepA":  "Ferric enterobactin outer membrane receptor FepA. TonB-dependent receptor; binds and imports Fe3+-enterobactin complexes across the outer membrane.",
    "fepB":  "Ferric enterobactin periplasmic binding protein FepB. Shuttles Fe3+-enterobactin from outer membrane to inner membrane transporter.",
    "fepC":  "Ferric enterobactin ABC transporter ATPase FepC. Energizes enterobactin-iron import across the inner membrane.",
    "fepD":  "Ferric enterobactin ABC transporter permease FepD. Inner membrane component; works with FepG.",
    "fepE":  "Enterobactin export protein FepE. Outer membrane factor for enterobactin export.",
    "fepG":  "Ferric enterobactin ABC transporter permease FepG. Inner membrane component; pairs with FepD for iron-siderophore uptake.",
    "fes":   "Enterobactin esterase Fes. Hydrolyzes the enterobactin trilactone inside the cell to release iron. Completes the iron acquisition cycle.",
    "iroB":  "Salmochelin glucosyltransferase IroB. Adds glucose to enterobactin to form salmochelin (glucosylated enterobactin). Salmochelin evades the innate immune siderophore trap Lipocalin-2.",
    "iroC":  "Salmochelin export/import protein IroC. ABC transporter; exports salmochelin and imports ferric-salmochelin.",
    "iroD":  "Salmochelin esterase IroD. Linearizes ferric-salmochelin for iron release; works with Fes.",
    "iroE":  "Salmochelin esterase IroE. Periplasmic hydrolase; partially hydrolyzes ferric-salmochelin to allow import.",
    "iroN":  "Salmochelin outer membrane receptor IroN. TonB-dependent receptor; imports ferric-salmochelin. Key for immune evasion of Lipocalin-2-mediated siderophore sequestration.",
    "iucA":  "Aerobactin synthase IucA. Catalyzes aerobactin biosynthesis. Aerobactin is a second siderophore system providing redundancy in iron acquisition during infection.",
    "kpsC":  "Capsular polysaccharide export inner membrane protein KpsC. Group 2 capsule transport; involved in K-antigen capsule biosynthesis in E. coli and Klebsiella.",
    "kpsD":  "Capsular polysaccharide export outer membrane protein KpsD. Required for group 2 K-antigen capsule surface expression.",
    "kpsE":  "Capsular polysaccharide export protein KpsE. Inner membrane component of group 2 capsule export machinery.",
    "kpsF":  "KpsF enzyme. Involved in 3-deoxy-D-manno-octulosonic acid (KDO) biosynthesis for capsule assembly.",
    "kpsM":  "Capsular polysaccharide ABC transporter KpsM. Inner membrane translocator for capsular polysaccharide export.",
    "kpsS":  "KpsS enzyme. Required for capsule biosynthesis initiation in E. coli K-antigens.",
    "kpsU":  "CMP-KDO synthetase KpsU. Required for capsule and LPS KDO biosynthesis.",
    "acrA":  "AcrAB-TolC efflux pump periplasmic adaptor. As a VF, promotes bile salt and fatty acid tolerance; facilitates gut colonization and systemic dissemination by enabling survival in bile-rich environments.",
    "allB":  "Allantoin catabolism enzyme (dihydroorotase-related). Degrades allantoin as a nitrogen source. Enables E. coli to use allantoin (abundant in inflamed tissue) for growth, giving competitive advantage during infection.",
    "aslA":  "Arylsulfatase A (AslA). Cleaves sulfate esters. Contributes to E. coli survival in the gut and urinary tract by modifying host sulfated compounds.",
    "fha":   "Filamentous hemagglutinin adhesin (Fha). Large surface adhesin. Mediates attachment to ciliated epithelial cells and other host surfaces. Originally characterized in Bordetella; homologs promote adhesion in Klebsiella.",
    "fimA":  "Fimbrial structural subunit A. Major structural component (pilin) of Type 1 fimbriae. Required for fimbriae assembly.",
    "fimB":  "Recombinase FimB. Regulates Type 1 fimbrial phase variation by inverting the fim switch element.",
    "fimC":  "Fimbrial chaperone FimC. Periplasmic chaperone required for FimH and other subunit folding and pilus assembly.",
    "fimD":  "Fimbrial usher FimD. Outer membrane pore; assembles and extrudes Type 1 fimbriae.",
    "fimE":  "Recombinase FimE. Controls fim switch orientation; biases toward fimbriae-off state.",
    "fimF":  "Fimbrial adaptor subunit FimF. Anchors FimH adhesin at the fimbrial tip.",
    "fimH":  "Fimbrial adhesin FimH. Tip adhesin of Type 1 fimbriae. Binds D-mannose residues on uroepithelial cells (urothelial UPIa/Ib). Key virulence determinant for urinary tract infections (UTIs).",
    "fimI":  "Fimbrial subunit FimI. Structural pilus component.",
    "draB":  "Dr hemagglutinin minor subunit DraB. Assembly factor for Dr/afa fimbriae.",
    "draC":  "Dr fimbrial adhesin chaperone DraC. Periplasmic chaperone for DraE adhesin.",
    "draD":  "Dr fimbrial usher DraD. Outer membrane usher; assembles Dr fimbriae. Dr fimbriae bind DAF (CD55) on uroepithelial cells; important for recurrent UTI.",
    "fliG":  "Flagellar motor switch protein FliG. Component of the flagellar C-ring (motor switch). Required for flagellar rotation and motility. Motility promotes tissue invasion, biofilm dispersal, and dissemination.",
    "ibeB":  "Invasion of brain endothelium protein B (IbeB). Promotes E. coli invasion of brain microvascular endothelial cells; associated with neonatal meningitis K1 strains.",
    "phoP":  "PhoP response regulator (PhoP/PhoQ two-component system). Global virulence regulator. Activates Mg2+ uptake, LPS modification (reduces colistin susceptibility), and expression of virulence factors in response to host conditions.",
    "pilQ":  "Pilus Q outer membrane secretin PilQ. Required for type IV pilus surface assembly. Type IV pili mediate motility (twitching), biofilm formation, adhesion, and DNA uptake.",
    "hcp/tssD":  "Hemolysin co-regulated protein Hcp (TssD). Inner tube protein of the Type VI Secretion System (T6SS). Hcp is both a structural component and a secreted effector carrier. Used to inject toxins into competing bacteria and eukaryotic cells.",
    "hcp1/tssD1": "Hcp1 variant of the T6SS tube protein. Second Hcp locus in some strains.",
    "tssA":  "T6SS baseplate component TssA. Initiates T6SS assembly; part of the membrane-associated baseplate complex.",
    "tssB":  "T6SS sheath protein TssB. Forms the extended contractile sheath of the T6SS. Polymerizes into a spring-like structure that propels the inner tube/needle.",
    "tssC":  "T6SS sheath protein TssC. Pairs with TssB to form the contractile sheath.",
    "tssF":  "T6SS baseplate protein TssF. Structural component of the T6SS baseplate where the sheath polymerization begins.",
    "tssG":  "T6SS baseplate protein TssG. Works with TssF in baseplate assembly.",
    "tssJ":  "T6SS membrane complex protein TssJ. Lipoprotein; part of the outer membrane-associated T6SS complex.",
    "tssK":  "T6SS membrane complex protein TssK. Links the membrane complex to the baseplate.",
    "tssL":  "T6SS membrane complex protein TssL. Inner membrane component of the T6SS anchor complex.",
    "tssM":  "T6SS membrane complex ATPase TssM. Inner membrane component; anchors T6SS to the cell envelope.",
    "vipA/tssB": "VipA / TssB. Contractile sheath protein of the Type VI Secretion System. Rapid contraction of the polymerized sheath drives the Hcp tube and effector toxins through the outer membrane into target cells.",
    "vipB/tssC": "VipB / TssC. Pairs with VipA/TssB to form the T6SS contractile sheath.",
    "clpV/tssH": "ClpV / TssH. AAA+ ATPase. Disassembles and recycles contracted T6SS sheaths for re-use. Required for multiple rounds of T6SS firing.",
    "vgrG/tssI": "VgrG / TssI. T6SS spike complex protein. Punctures target cell membranes; can carry effector domains fused to the C-terminus for direct cytoplasmic delivery.",
    "rhs/PAAR":  "Rhs effector with PAAR domain. T6SS tip complex; sharpens the VgrG spike. Rhs domain carries toxic effector activity (DNase, RNase, or deaminase depending on variant).",
    "cgsD":  "Cellulose/glucan synthesis protein D. Involved in biofilm matrix production.",
    "cgsE":  "Cyclic glucan synthesis enzyme E. Part of the cyclic beta-glucan biosynthesis pathway; promotes biofilm.",
    "cgsF":  "Cyclic glucan synthesis protein F. Biofilm-associated.",
    "cgsG":  "Cyclic glucan synthesis protein G. Biofilm matrix component biosynthesis.",
    "csgB":  "Curli nucleator protein CsgB. Nucleates polymerization of CsgA curlin fibers at the cell surface. Curli promote biofilm formation and immune-activating amyloid responses.",
    "csgC":  "Curli assembly periplasmic chaperone CsgC. Prevents premature CsgA aggregation in the periplasm.",
    "csgG":  "Curli secretion channel CsgG. Outer membrane pore through which curlin subunits are exported.",
    "east1": "Heat-stable enterotoxin EAST1 (Enteroaggregative ST). Activates guanylyl cyclase C (same receptor as STa toxin). Causes diarrhea by elevating cGMP and reducing sodium absorption. Found in enteroaggregative and enterohaemorrhagic E. coli.",
    "ebp":   "Endocarditis and biofilm-associated pilus (Ebp) component. Promotes urinary tract colonization and biofilm on catheter surfaces.",
    "galF":  "Glucose-1-phosphate uridylyltransferase GalF. LPS core and O-antigen biosynthesis. Determines O-antigen structure, which affects serum resistance and phage susceptibility.",
    "gmd":   "GDP-mannose 4,6-dehydratase Gmd. Colanic acid and O-antigen biosynthesis. Colanic acid capsule promotes biofilm formation and resistance to environmental stress.",
    "rfbK1": "Phosphomannomutase RfbK1. O-antigen biosynthesis; mannose incorporation into lipopolysaccharide.",
    "wcaJ":  "Undecaprenyl-phosphate glucose-1-phosphate transferase WcaJ. Initiates colanic acid (M-antigen) and group 1 capsule biosynthesis. Colanic acid promotes biofilm and protection from desiccation.",
    "yagV/ecpE": "E. coli Common Pilus (ECP) minor subunit EcpE. Part of the ECP fimbrial tip complex.",
    "yagW/ecpD": "ECP fimbrial usher EcpD. Outer membrane usher for ECP pili.",
    "yagX/ecpC": "ECP periplasmic chaperone EcpC. Folds and delivers ECP subunits to the usher.",
    "yagY/ecpB": "ECP structural subunit EcpB. Structural pilin of ECP fimbriae.",
    "yagZ/ecpA": "ECP major fimbrial subunit EcpA. Forms the ECP pilus shaft. ECP fimbriae promote biofilm formation on abiotic surfaces — including spacecraft hardware.",
    "ykgK/ecpR": "ECP transcriptional regulator EcpR. Controls ECP pili expression; responds to environmental conditions including temperature and osmolarity.",
    "KP1_RS17280": "K. pneumoniae pathogenicity island locus (ICEKp-associated). Provisional annotation — likely encodes a virulence-associated protein in the ICEKp integrative conjugative element.",
    "KP1_RS17295": "K. pneumoniae PAI locus. ICEKp-associated. Putative virulence function based on genomic context.",
    "KP1_RS17300": "K. pneumoniae PAI locus. ICEKp-associated. Provisional function.",
    "KP1_RS17305": "K. pneumoniae PAI locus. ICEKp-associated. Provisional function.",
    "KP1_RS17315": "K. pneumoniae PAI locus. ICEKp-associated. Provisional function.",
    "KP1_RS17320": "K. pneumoniae PAI locus. ICEKp-associated. Provisional function.",
    "KP1_RS17325": "K. pneumoniae PAI locus. ICEKp-associated. Provisional function.",
    "KP1_RS17330": "K. pneumoniae PAI locus. ICEKp-associated. Provisional function.",
    "KP1_RS17335": "K. pneumoniae PAI locus. ICEKp-associated. Provisional function.",
    "KP1_RS17340": "K. pneumoniae PAI locus. ICEKp-associated. Provisional function.",
    "KP1_RS28055": "K. pneumoniae PAI locus. ICEKp-associated. Provisional function.",
    "KP1_RS29180": "K. pneumoniae PAI locus. ICEKp-associated. Provisional function.",
}


# ── ARG / VF resistance-class annotation ─────────────────────────────────────
def classify_arg(name):
    n = name.lower()
    if re.search(r'ndm|kpc|oxa-48|oxa48|imi-|imp-|vim-|brp\(mbl\)', n):
        return ("Carbapenem", 10)
    if re.search(r'^mec|meca', n):
        return ("Methicillin/MRSA", 9)
    if re.search(r'^van', n):
        return ("Vancomycin", 9)
    if re.search(r'^mcr', n):
        return ("Colistin", 8)
    if re.search(r'ctx-m|blaz|bla[a-z]|cmy|dha|fox|mox|adc-|act-|pc1|ampC|esbl', n):
        return ("Beta-lactam (ESBL/AmpC)", 8)
    if re.search(r'^qnr|oqxa|oqxb|nora|norb|norc', n):
        return ("Fluoroquinolone", 7)
    if re.search(r'^aac|^ant|^aph|arma', n):
        return ("Aminoglycoside", 6)
    if re.search(r'^erm|^mef|^msr', n):
        return ("Macrolide/MLSB", 5)
    if re.search(r'^tet', n):
        return ("Tetracycline", 5)
    if re.search(r'^fos', n):
        return ("Fosfomycin", 4)
    if re.search(r'acra|acrb|acrd|acre|acrf|acrs|mdfa|mdtc|mdtq|lmrs|mepa|mepr|sdra|sdrm|emrr|omp', n):
        return ("Efflux/Porin", 4)
    if re.search(r'crp|h-ns|arnt|rama|mara|msba|cpxa|baca|eptb|lpcd|arls|arlr', n):
        return ("Regulatory/LPS", 3)
    return ("Other", 2)

def classify_vf(name):
    n = name.lower()
    # Siderophores – iron acquisition
    if re.search(r'^ybt|irp1|irp2|fyua|psn|ent[a-z]|bas[a-z]|fep[a-z]|fes|fiu|iuc[a-z]|iuta', n):
        return ("Siderophore/Iron", 10)
    # Toxins
    if re.search(r'hly|tox|eta|etb|tsst|pvl|luk|hlg|aur', n):
        return ("Toxin/Protease", 9)
    # Immune evasion
    if re.search(r'adsa|cna|spa|sbi|cap|kps|wzi|wca|wza|wzb|wzc', n):
        return ("Immune evasion/Capsule", 8)
    # Type III/IV/VI secretion
    if re.search(r't3ss|t4ss|t6ss|vip[a-z]|tss[a-z]|vas[a-z]|hcp', n):
        return ("Secretion system", 8)
    # Adhesins / fimbriae
    if re.search(r'fim[a-z]|pap[a-z]|sfa[a-z]|afa[a-z]|mrk[a-z]|fha[a-z]|bim', n):
        return ("Adhesin/Fimbriae", 7)
    # Biofilm
    if re.search(r'icaa|icab|icac|icad|bap|bif|pga', n):
        return ("Biofilm", 6)
    # Quorum sensing
    if re.search(r'abai|abar|luxr|quor|agr[a-z]', n):
        return ("Quorum sensing", 5)
    # Nitrogen/metabolism VFs
    if re.search(r'^all[a-z]|^asl', n):
        return ("Allantoin/Metabolism", 4)
    # Efflux as VF
    if re.search(r'acra|acrb|adef|adeg|adeh', n):
        return ("Efflux", 3)
    # Acinetobacter PAI locus tags
    if re.search(r'acicu_rs', n):
        return ("A.baumanii PAI locus", 6)
    if re.search(r'kp1_rs', n):
        return ("K.pneumoniae PAI locus", 6)
    return ("Other", 2)


def find_genome_row(matrix_df, genome_id):
    """Return the row (Series) whose Genomes column contains genome_id."""
    escaped = re.escape(str(genome_id).strip())
    mask = matrix_df["Genomes"].str.contains(escaped, regex=True, na=False)
    hits = matrix_df[mask]
    if len(hits) >= 1:
        return hits.iloc[0]
    return None


def build_pair_deltas(matrix_df, gene_cols):
    """
    For each ISS/Earth pair in s1b, compute ISS − Earth per gene.
    Returns a DataFrame: rows = pairs, cols = genes, values ∈ {-1, 0, +1}.
    Also returns a list of pair-label strings.
    """
    rows, labels, species_list = [], [], []
    for _, pair in s1b.iterrows():
        iss_id   = str(pair["ISS Sample (Query Genome)"]).strip()
        earth_id = str(pair["Earth Counterpart (Reference Genome)"]).strip()
        sp       = str(pair["Species"]).strip()

        iss_row   = find_genome_row(matrix_df, iss_id)
        earth_row = find_genome_row(matrix_df, earth_id)
        if iss_row is None or earth_row is None:
            continue

        delta = (iss_row[gene_cols].fillna(0).astype(float).values -
                 earth_row[gene_cols].fillna(0).astype(float).values)
        rows.append(delta)
        labels.append(f"{sp} | {iss_id}")
        species_list.append(sp)

    delta_df = pd.DataFrame(rows, columns=gene_cols, index=labels)
    return delta_df, species_list


# ARG gene metadata
arg_gene_cols = [c for c in s6.columns if c not in ("Genomes", "Count", "Origin", "Species")]
arg_class_map = {g: classify_arg(g) for g in arg_gene_cols}
arg_classes   = {g: v[0] for g, v in arg_class_map.items()}
arg_severity  = {g: v[1] for g, v in arg_class_map.items()}

# VF gene metadata
vf_gene_cols  = [c for c in s7.columns if c not in ("Genomes", "Count", "Origin", "Species")]
vf_class_map  = {g: classify_vf(g) for g in vf_gene_cols}
vf_classes    = {g: v[0] for g, v in vf_class_map.items()}
vf_severity   = {g: v[1] for g, v in vf_class_map.items()}

# Build delta matrices
print("Building pair delta matrices …")
arg_delta, arg_sp_list = build_pair_deltas(s6, arg_gene_cols)
vf_delta,  vf_sp_list  = build_pair_deltas(s7, vf_gene_cols)

# Summary stats per gene
def gene_summary(delta_df, classes, severity):
    n = len(delta_df)
    recs = []
    for gene in delta_df.columns:
        col = delta_df[gene]
        gains  = (col > 0).sum()
        losses = (col < 0).sum()
        shared = (col == 0).sum()
        enrichment = (gains - losses) / max(n, 1)
        # cross-species breadth: unique species that show a gain
        breadth_idx = delta_df.index[col > 0]
        n_sp = len(set(s.split(" | ")[0] for s in breadth_idx))
        recs.append({
            "gene": gene,
            "gains": gains, "losses": losses, "shared": shared,
            "enrichment": enrichment,
            "breadth": n_sp,
            "class": classes.get(gene, "Other"),
            "severity": severity.get(gene, 2),
        })
    df = pd.DataFrame(recs)
    df["impact_score"] = (df["severity"] * df["enrichment"].clip(lower=0) *
                          (1 + df["breadth"] / max(df["breadth"].max(), 1)))
    df["loss_score"]   = (df["severity"] * (-df["enrichment"]).clip(lower=0) *
                          (1 + df["breadth"] / max(df["breadth"].max(), 1)))
    return df.sort_values("impact_score", ascending=False)

arg_summary = gene_summary(arg_delta, arg_classes, arg_severity)
vf_summary  = gene_summary(vf_delta,  vf_classes,  vf_severity)

# Filter delta matrices to only genes that change in ≥1 pair
arg_variable = arg_delta.columns[(arg_delta != 0).any()].tolist()
vf_variable  = vf_delta.columns[(vf_delta != 0).any()].tolist()


# ── FIG A: ARG delta heatmap ─────────────────────────────────────────────────
# Genes on Y-axis (rows), pairs on X-axis (columns) — more room for gene labels
def fig_arg_delta():
    cols = arg_variable
    mat  = arg_delta[cols]          # rows=pairs, cols=genes
    ri, ci = cluster_order(mat)
    mat = mat.iloc[ri, ci]          # both axes clustered

    # Transpose for display: genes as rows (Y), pairs as columns (X)
    z  = mat.T.values
    x_labels = [lbl.split(" | ")[1] + "<br><sup>" + lbl.split(" | ")[0] + "</sup>"
                for lbl in mat.index]
    y_labels = [f"{g}  [{arg_classes.get(g,'')}]" for g in mat.columns]

    hover = [[f"<b>{mat.columns[gi]}</b><br>Class: {arg_classes.get(mat.columns[gi],'?')}"
              f"<br>Pair: {mat.index[pi]}<br>Δ: {z[gi,pi]:+.0f}"
              for pi in range(len(mat.index))]
             for gi in range(len(mat.columns))]

    fig = go.Figure(go.Heatmap(
        z=z, x=x_labels, y=y_labels,
        colorscale=[[0.0, "#FF7043"], [0.5, "#21262d"], [1.0, "#2196F3"]],
        zmid=0, zmin=-1, zmax=1,
        colorbar=dict(title="Δ (ISS−Earth)", tickvals=[-1, 0, 1],
                      ticktext=["Lost", "None", "Gained"], len=0.5),
        customdata=hover,
        hovertemplate="%{customdata}<extra></extra>",
    ))
    n_genes = len(mat.columns)
    fig.update_layout(
        title="ARG Gain / Loss per ISS–Earth Pair<br>"
              "<sup>Blue = gained in ISS · Orange = lost · Both axes hierarchically clustered</sup>",
        xaxis=dict(tickangle=40, tickfont=dict(size=9), side="bottom"),
        yaxis=dict(tickfont=dict(size=8), automargin=True),
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        height=max(600, n_genes * 11),
        margin=dict(l=260, b=120),
    )
    return fig


# ── FIG B: VF delta heatmap ───────────────────────────────────────────────────
# Genes on Y-axis, pairs on X-axis — avoids overlapping x-tick labels
def fig_vf_delta():
    cols = vf_variable
    mat  = vf_delta[cols]
    ri, ci = cluster_order(mat)
    mat = mat.iloc[ri, ci]

    z  = mat.T.values
    x_labels = [lbl.split(" | ")[1] + "<br><sup>" + lbl.split(" | ")[0] + "</sup>"
                for lbl in mat.index]
    y_labels = [f"{g}  [{vf_classes.get(g,'')}]" for g in mat.columns]

    hover = [[f"<b>{mat.columns[gi]}</b><br>Class: {vf_classes.get(mat.columns[gi],'?')}"
              f"<br>Pair: {mat.index[pi]}<br>Δ: {z[gi,pi]:+.0f}"
              for pi in range(len(mat.index))]
             for gi in range(len(mat.columns))]

    fig = go.Figure(go.Heatmap(
        z=z, x=x_labels, y=y_labels,
        colorscale=[[0.0, "#FF7043"], [0.5, "#21262d"], [1.0, "#2196F3"]],
        zmid=0, zmin=-1, zmax=1,
        colorbar=dict(title="Δ (ISS−Earth)", tickvals=[-1, 0, 1],
                      ticktext=["Lost", "None", "Gained"], len=0.4),
        customdata=hover,
        hovertemplate="%{customdata}<extra></extra>",
    ))
    fig.update_layout(
        title="VF Gain / Loss per ISS–Earth Pair<br>"
              "<sup>Blue = gained in ISS · Orange = lost · Both axes hierarchically clustered</sup>",
        xaxis=dict(tickangle=40, tickfont=dict(size=8), side="bottom"),
        yaxis=dict(tickfont=dict(size=6), automargin=True),
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        height=750,
        margin=dict(l=220, b=110),
    )
    return fig


# ── FIG C: ARG gain/loss ranking (diverging bar, all genes, fixed height) ─────
def fig_arg_ranking():
    df = arg_summary[arg_summary["gene"].isin(arg_variable)].copy()
    df = df[df["enrichment"] != 0].copy()
    # Descending: most gained at top. For h-bar, sort descending then reverse y-axis.
    df = df.sort_values("enrichment", ascending=False)

    classes = df["class"].unique().tolist()
    class_pal = dict(zip(classes, px.colors.qualitative.Bold[:len(classes)]))
    n = len(df)

    fig = go.Figure()
    for cls in classes:
        sub = df[df["class"] == cls]
        fig.add_trace(go.Bar(
            y=sub["gene"], x=sub["enrichment"],
            name=cls, orientation="h",
            marker_color=class_pal[cls],
            customdata=sub[["gains", "losses", "breadth", "severity"]].values,
            hovertemplate=(
                "<b>%{y}</b><br>Class: " + cls + "<br>"
                "ISS enrichment: %{x:.2f}<br>"
                "Gained in %{customdata[0]} pairs · Lost in %{customdata[1]} pairs<br>"
                "Breadth: %{customdata[2]} species · Severity: %{customdata[3]}<extra></extra>"
            ),
        ))

    fig.add_vline(x=0, line_width=1.5, line_color="#6e7681")
    fig.update_layout(
        title="ARG Enrichment in ISS — All Changing Genes<br>"
              "<sup>Descending order: most gained at top · color = resistance class</sup>",
        xaxis=dict(title="ISS Enrichment  ← lost  |  gained →",
                   zeroline=True, zerolinecolor="#6e7681"),
        yaxis=dict(tickfont=dict(size=7), automargin=True,
                   autorange="reversed"),   # most gained at top
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        barmode="relative",
        bargap=0.05,
        height=max(600, n * 11),
        legend_title_text="Resistance Class",
        margin=dict(l=200),
    )
    return fig


# ── FIG D: VF gain/loss ranking ───────────────────────────────────────────────
def fig_vf_ranking():
    df = vf_summary[vf_summary["gene"].isin(vf_variable)].copy()
    df = df[df["enrichment"] != 0].copy()
    df = df.sort_values("enrichment", ascending=False)

    classes = df["class"].unique().tolist()
    class_pal = dict(zip(classes, px.colors.qualitative.Prism[:len(classes)]))
    n = len(df)

    fig = go.Figure()
    for cls in classes:
        sub = df[df["class"] == cls]
        fig.add_trace(go.Bar(
            y=sub["gene"], x=sub["enrichment"],
            name=cls, orientation="h",
            marker_color=class_pal[cls],
            customdata=sub[["gains", "losses", "breadth", "severity"]].values,
            hovertemplate=(
                "<b>%{y}</b><br>Class: " + cls + "<br>"
                "ISS enrichment: %{x:.2f}<br>"
                "Gained in %{customdata[0]} pairs · Lost in %{customdata[1]} pairs<br>"
                "Breadth: %{customdata[2]} species · Severity: %{customdata[3]}<extra></extra>"
            ),
        ))

    fig.add_vline(x=0, line_width=1.5, line_color="#6e7681")
    fig.update_layout(
        title="VF Enrichment in ISS — All Changing Genes<br>"
              "<sup>Descending order: most gained at top · color = virulence class</sup>",
        xaxis=dict(title="ISS Enrichment  ← lost  |  gained →",
                   zeroline=True, zerolinecolor="#6e7681"),
        yaxis=dict(tickfont=dict(size=7), automargin=True,
                   autorange="reversed"),
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        barmode="relative",
        bargap=0.05,
        height=max(700, n * 10),
        legend_title_text="VF Class",
        margin=dict(l=200),
    )
    return fig


# ── FIG E: ARG Space Watchlist (impact scatter) ───────────────────────────────
def fig_arg_watchlist():
    df = arg_summary[arg_summary["gene"].isin(arg_variable)].copy()
    df = df[df["enrichment"] != 0]

    # Highlight genes gained in ISS
    df["direction"] = df["enrichment"].apply(
        lambda x: "Gained in ISS" if x > 0 else "Lost in ISS")

    # Label top candidates by impact score
    top_gained = df[df["enrichment"] > 0].nlargest(12, "impact_score")
    top_lost   = df[df["enrichment"] < 0].nlargest(6, "loss_score")
    label_genes = set(top_gained["gene"]) | set(top_lost["gene"])

    fig = px.scatter(
        df,
        x="severity",
        y="enrichment",
        size="breadth",
        color="class",
        symbol="direction",
        hover_name="gene",
        hover_data={"gains": True, "losses": True, "breadth": True,
                    "impact_score": ":.3f", "class": True,
                    "severity": False, "enrichment": ":.2f", "direction": False},
        labels={
            "severity": "Resistance Class Severity (1–10)",
            "enrichment": "ISS Enrichment  (← lost | gained →)",
            "breadth": "Species breadth",
        },
        color_discrete_sequence=px.colors.qualitative.Bold,
        title="ARG Space Watchlist — Impact Score Landscape<br><sup>Bubble size = # species showing the change</sup>",
        height=560,
        size_max=30,
    )

    # Annotate top candidates
    for _, row in df[df["gene"].isin(label_genes)].iterrows():
        fig.add_annotation(
            x=row["severity"], y=row["enrichment"],
            text=f"<b>{row['gene']}</b>",
            showarrow=True, arrowhead=2, arrowsize=0.8,
            ax=25, ay=-25, font=dict(size=9, color="#f0f6fc"),
            bgcolor="#0d1117", bordercolor="#30363d", borderwidth=1,
        )

    fig.add_hline(y=0, line_dash="dash", line_color="#6e7681")
    fig.update_layout(template="plotly_white",
                      font=dict(family="Inter, sans-serif"),
                      legend_title_text="Class / Direction")
    return fig


# ── FIG F: VF Space Watchlist ─────────────────────────────────────────────────
def fig_vf_watchlist():
    df = vf_summary[vf_summary["gene"].isin(vf_variable)].copy()
    df = df[df["enrichment"] != 0]
    df["direction"] = df["enrichment"].apply(
        lambda x: "Gained in ISS" if x > 0 else "Lost in ISS")

    top_gained = df[df["enrichment"] > 0].nlargest(12, "impact_score")
    top_lost   = df[df["enrichment"] < 0].nlargest(6, "loss_score")
    label_genes = set(top_gained["gene"]) | set(top_lost["gene"])

    fig = px.scatter(
        df,
        x="severity",
        y="enrichment",
        size="breadth",
        color="class",
        symbol="direction",
        hover_name="gene",
        hover_data={"gains": True, "losses": True, "breadth": True,
                    "impact_score": ":.3f", "class": True,
                    "severity": False, "enrichment": ":.2f", "direction": False},
        labels={
            "severity": "Virulence Class Severity (1–10)",
            "enrichment": "ISS Enrichment  (← lost | gained →)",
            "breadth": "Species breadth",
        },
        color_discrete_sequence=px.colors.qualitative.Prism,
        title="VF Space Watchlist — Impact Score Landscape<br><sup>Bubble size = # species showing the change · ybt cluster highlighted</sup>",
        height=560,
        size_max=30,
    )

    for _, row in df[df["gene"].isin(label_genes)].iterrows():
        fig.add_annotation(
            x=row["severity"], y=row["enrichment"],
            text=f"<b>{row['gene']}</b>",
            showarrow=True, arrowhead=2, arrowsize=0.8,
            ax=25, ay=-25, font=dict(size=9, color="#f0f6fc"),
            bgcolor="#0d1117", bordercolor="#30363d", borderwidth=1,
        )

    fig.add_hline(y=0, line_dash="dash", line_color="#6e7681")
    fig.update_layout(template="plotly_white",
                      font=dict(family="Inter, sans-serif"),
                      legend_title_text="Class / Direction")
    return fig


# ── Per-strain risk computation ───────────────────────────────────────────────
def compute_strain_table():
    records = []
    for _, pair in s1b.iterrows():
        iss_id   = str(pair["ISS Sample (Query Genome)"]).strip()
        earth_id = str(pair["Earth Counterpart (Reference Genome)"]).strip()
        sp       = str(pair["Species"]).strip()
        ani      = float(pair["ANI Score"])
        pair_lbl = f"{sp} | {iss_id}"

        # ARG delta
        if pair_lbl in arg_delta.index:
            ar = arg_delta.loc[pair_lbl]
            arg_gained = int((ar > 0).sum())
            arg_lost   = int((ar < 0).sum())
            arg_net    = int(ar.sum())
            arg_risk   = float(sum(arg_severity.get(g, 2) * max(0, v) for g, v in ar.items()))
            top_arg    = sorted([(g, arg_severity.get(g, 2)) for g, v in ar.items() if v > 0],
                                key=lambda x: -x[1])[:3]
        else:
            arg_gained = arg_lost = arg_net = 0
            arg_risk = 0.0; top_arg = []

        # VF delta
        if pair_lbl in vf_delta.index:
            vr = vf_delta.loc[pair_lbl]
            vf_gained = int((vr > 0).sum())
            vf_lost   = int((vr < 0).sum())
            vf_net    = int(vr.sum())
            vf_risk   = float(sum(vf_severity.get(g, 2) * max(0, v) for g, v in vr.items()))
            top_vf    = sorted([(g, vf_severity.get(g, 2)) for g, v in vr.items() if v > 0],
                               key=lambda x: -x[1])[:3]
        else:
            vf_gained = vf_lost = vf_net = 0
            vf_risk = 0.0; top_vf = []

        composite = arg_risk + vf_risk
        total_change = arg_gained + arg_lost + vf_gained + vf_lost
        notable = ", ".join(g for g, _ in (top_vf + top_arg)[:4]) or "—"

        records.append({
            "ISS Strain":      iss_id,
            "Species":         sp,
            "ANI (%)":         round(ani, 2),
            "ARG Gained":      arg_gained,
            "ARG Lost":        arg_lost,
            "Net ARG Δ":       arg_net,
            "VF Gained":       vf_gained,
            "VF Lost":         vf_lost,
            "Net VF Δ":        vf_net,
            "Total Changes":   total_change,
            "Risk Score":      round(composite, 1),
            "Notable Gains":   notable,
        })

    df = pd.DataFrame(records).sort_values("Risk Score", ascending=False)
    q75 = df["Risk Score"].quantile(0.70)
    q40 = df["Risk Score"].quantile(0.35)
    df["Risk Tier"] = df["Risk Score"].apply(
        lambda s: "HIGH" if s >= q75 else ("MEDIUM" if s >= q40 else "LOW"))
    return df

strain_table = compute_strain_table()


# ── FIG G: Risk table ─────────────────────────────────────────────────────────
def fig_risk_table():
    df = strain_table.copy()

    tier_color = {"HIGH": "#B71C1C", "MEDIUM": "#E65100", "LOW": "#1B5E20"}
    tier_bg    = {"HIGH": "#3d0a0a", "MEDIUM": "#3d1f00", "LOW": "#0a1f0a"}

    fill_colors = []
    for col in df.columns:
        col_fills = []
        for _, row in df.iterrows():
            bg = tier_bg.get(row["Risk Tier"], "#161b22")
            col_fills.append(bg)
        fill_colors.append(col_fills)

    tier_display = df["Risk Tier"].map(
        {"HIGH": "🔴 HIGH", "MEDIUM": "🟡 MEDIUM", "LOW": "🟢 LOW"})

    display_df = df.drop(columns=["Risk Tier"]).copy()
    display_df.insert(len(display_df.columns), "Risk Tier", tier_display)

    fig = go.Figure(go.Table(
        columnwidth=[120, 140, 70, 80, 80, 80, 80, 80, 80, 90, 90, 220, 90],
        header=dict(
            values=[f"<b>{c}</b>" for c in display_df.columns],
            fill_color="#0f3460",
            font=dict(color="white", size=11),
            align="center",
            height=32,
        ),
        cells=dict(
            values=[display_df[c].tolist() for c in display_df.columns],
            fill_color=fill_colors + [fill_colors[0]],
            font=dict(color="#c9d1d9", size=10),
            align=["left", "left", "center", "center", "center",
                   "center", "center", "center", "center", "center",
                   "center", "left", "center"],
            height=26,
        ),
    ))
    fig.update_layout(
        title="ISS Strain Risk Assessment — All 22 Strains Ranked by Composite Risk Score",
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        height=680,
        margin=dict(t=60, b=20, l=10, r=10),
    )
    return fig


# ── FIG H: Evolved vs Dangerous scatter ───────────────────────────────────────
def fig_evolved_dangerous():
    df = strain_table.copy()
    df["label"] = df["ISS Strain"] + "<br><i>" + df["Species"] + "</i>"

    tier_color = {"HIGH": "#EF5350", "MEDIUM": "#FFA726", "LOW": "#66BB6A"}
    df["color"] = df["Risk Tier"].map(tier_color)

    fig = go.Figure()
    for tier, color in tier_color.items():
        sub = df[df["Risk Tier"] == tier]
        fig.add_trace(go.Scatter(
            x=sub["Total Changes"],
            y=sub["Risk Score"],
            mode="markers+text",
            name={"HIGH": "🔴 High Risk", "MEDIUM": "🟡 Medium Risk",
                  "LOW": "🟢 Low Risk"}[tier],
            marker=dict(size=14, color=color,
                        line=dict(width=1.5, color="white")),
            text=sub["ISS Strain"],
            textposition="top center",
            textfont=dict(size=8),
            customdata=sub[["Species", "ARG Gained", "ARG Lost",
                             "VF Gained", "VF Lost", "Notable Gains",
                             "ANI (%)"]].values,
            hovertemplate=(
                "<b>%{text}</b><br><i>%{customdata[0]}</i><br>"
                "ANI: %{customdata[6]}%<br>"
                "ARG gained/lost: %{customdata[1]} / %{customdata[2]}<br>"
                "VF gained/lost: %{customdata[3]} / %{customdata[4]}<br>"
                "Notable gains: %{customdata[5]}<br>"
                "Risk score: %{y:.1f}<br>Total changes: %{x}<extra></extra>"
            ),
        ))

    # Quadrant lines at medians
    med_x = df["Total Changes"].median()
    med_y = df["Risk Score"].median()
    fig.add_vline(x=med_x, line_dash="dot", line_color="#6e7681", opacity=0.5)
    fig.add_hline(y=med_y, line_dash="dot", line_color="#6e7681", opacity=0.5)

    # Quadrant labels
    xmax = df["Total Changes"].max() * 1.1
    ymax = df["Risk Score"].max() * 1.1
    for (xa, ya, txt) in [
        (xmax * 0.97, ymax * 0.97, "Evolved & Dangerous"),
        (xmax * 0.97, ymax * 0.03, "Evolved, Lower Risk"),
        (xmax * 0.03, ymax * 0.97, "Dangerous, Less Changed"),
        (xmax * 0.03, ymax * 0.03, "Conserved"),
    ]:
        fig.add_annotation(x=xa, y=ya, text=f"<i>{txt}</i>",
                           showarrow=False, font=dict(size=9, color="#6e7681"),
                           xanchor="right" if xa > xmax / 2 else "left")

    fig.update_layout(
        title="ISS Strains: Genomic Divergence vs Clinical Risk<br>"
              "<sup>X = total ARG+VF changes vs Earth · Y = severity-weighted gain score</sup>",
        xaxis=dict(title="Total Genomic Changes (ARG + VF gains + losses)"),
        yaxis=dict(title="Composite Risk Score (severity × gained genes)"),
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        height=560,
        legend_title_text="Risk Tier",
    )
    return fig


# ── Helper: make a Plotly table from a DataFrame ─────────────────────────────
def make_plotly_table(df, title="", col_widths=None, height=500):
    col_widths = col_widths or [120] * len(df.columns)
    return go.Figure(go.Table(
        columnwidth=col_widths,
        header=dict(
            values=[f"<b>{c}</b>" for c in df.columns],
            fill_color="#0f3460",
            font=dict(color="white", size=10),
            align="center", height=28,
        ),
        cells=dict(
            values=[df[c].tolist() for c in df.columns],
            fill_color="#161b22",
            font=dict(color="#c9d1d9", size=9),
            align="left", height=22,
            line_color="#30363d",
        ),
    )).update_layout(
        title=title, template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        height=height, margin=dict(t=40, b=10, l=5, r=5),
    )


# ── Companion table: ARG ranking data ────────────────────────────────────────
def fig_arg_ranking_table():
    df = arg_summary[arg_summary["gene"].isin(arg_variable)].copy()
    df = df[df["enrichment"] != 0].sort_values("enrichment", ascending=False)
    df["enrichment"] = df["enrichment"].round(2)
    df["impact_score"] = df["impact_score"].round(2)
    out = df[["gene", "class", "severity", "enrichment",
              "gains", "losses", "breadth"]].copy()
    out.columns = ["Gene", "Class", "Sev.", "ISS Enrich.",
                   "Pairs Gained", "Pairs Lost", "Species"]
    out["Function"] = out["Gene"].map(lambda g: (GENE_FUNCTIONS.get(g, "—")[:55] + "…")
                                       if len(GENE_FUNCTIONS.get(g, "")) > 55 else GENE_FUNCTIONS.get(g, "—"))
    return make_plotly_table(out[["Gene", "Class", "Sev.", "ISS Enrich.",
                                   "Pairs Gained", "Pairs Lost", "Function"]],
                             title="ARG Summary — All Variable Genes",
                             col_widths=[100, 130, 40, 80, 90, 80, 250],
                             height=max(400, len(out) * 24 + 60))


# ── Companion table: VF ranking data ─────────────────────────────────────────
def fig_vf_ranking_table():
    df = vf_summary[vf_summary["gene"].isin(vf_variable)].copy()
    df = df[df["enrichment"] != 0].sort_values("enrichment", ascending=False)
    df["enrichment"] = df["enrichment"].round(2)
    out = df[["gene", "class", "severity", "enrichment",
              "gains", "losses", "breadth"]].copy()
    out.columns = ["Gene", "Class", "Sev.", "ISS Enrich.",
                   "Pairs Gained", "Pairs Lost", "Species"]
    out["Function"] = out["Gene"].map(lambda g: (GENE_FUNCTIONS.get(g, "—")[:55] + "…")
                                       if len(GENE_FUNCTIONS.get(g, "")) > 55 else GENE_FUNCTIONS.get(g, "—"))
    return make_plotly_table(out[["Gene", "Class", "Sev.", "ISS Enrich.",
                                   "Pairs Gained", "Pairs Lost", "Function"]],
                             title="VF Summary — All Variable Genes",
                             col_widths=[120, 150, 40, 80, 90, 80, 250],
                             height=max(400, len(out) * 24 + 60))


# ── Companion table: ARG watchlist top candidates ────────────────────────────
def fig_arg_watchlist_table():
    df = arg_summary[arg_summary["gene"].isin(arg_variable)].copy()
    gained = df[df["enrichment"] > 0].nlargest(15, "impact_score")
    lost   = df[df["enrichment"] < 0].nlargest(8,  "loss_score")
    out = pd.concat([gained, lost]).drop_duplicates("gene")
    out = out.sort_values("impact_score", ascending=False)
    out["Direction"] = out["enrichment"].apply(lambda x: "↑ Gained" if x > 0 else "↓ Lost")
    out["Function"]  = out["gene"].map(lambda g: GENE_FUNCTIONS.get(g, "Unknown function"))
    tbl = out[["gene", "class", "severity", "gains", "losses",
               "breadth", "Direction", "Function"]].copy()
    tbl.columns = ["Gene", "Class", "Severity", "Pairs+", "Pairs−",
                   "Species", "Direction", "Function"]
    return make_plotly_table(tbl, title="Top ARG Candidates",
                             col_widths=[110, 150, 60, 55, 55, 60, 70, 350],
                             height=max(420, len(tbl) * 26 + 60))


# ── Companion table: VF watchlist top candidates ─────────────────────────────
def fig_vf_watchlist_table():
    df = vf_summary[vf_summary["gene"].isin(vf_variable)].copy()
    gained = df[df["enrichment"] > 0].nlargest(15, "impact_score")
    lost   = df[df["enrichment"] < 0].nlargest(8,  "loss_score")
    out = pd.concat([gained, lost]).drop_duplicates("gene")
    out = out.sort_values("impact_score", ascending=False)
    out["Direction"] = out["enrichment"].apply(lambda x: "↑ Gained" if x > 0 else "↓ Lost")
    out["Function"]  = out["gene"].map(lambda g: GENE_FUNCTIONS.get(g, "Unknown function"))
    tbl = out[["gene", "class", "severity", "gains", "losses",
               "breadth", "Direction", "Function"]].copy()
    tbl.columns = ["Gene", "Class", "Severity", "Pairs+", "Pairs−",
                   "Species", "Direction", "Function"]
    return make_plotly_table(tbl, title="Top VF Candidates",
                             col_widths=[120, 160, 60, 55, 55, 60, 70, 350],
                             height=max(420, len(tbl) * 26 + 60))


# ── Gene Reference table: all variable genes, all functions ──────────────────
def fig_gene_reference():
    # Combine ARGs and VFs into one reference
    arg_rows = arg_summary[arg_summary["gene"].isin(arg_variable)].copy()
    arg_rows["Type"] = "ARG"
    vf_rows  = vf_summary[vf_summary["gene"].isin(vf_variable)].copy()
    vf_rows["Type"] = "VF"
    combined = pd.concat([arg_rows, vf_rows])
    combined = combined.sort_values(["severity", "enrichment"], ascending=[False, False])
    combined["Direction"] = combined["enrichment"].apply(
        lambda x: "↑ Gained in ISS" if x > 0 else ("↓ Lost in ISS" if x < 0 else "Unchanged"))
    combined["Function"] = combined["gene"].map(
        lambda g: GENE_FUNCTIONS.get(g, "Function not yet annotated — see NCBI/UniProt"))
    combined["enrichment"] = combined["enrichment"].round(2)

    tbl = combined[["gene", "Type", "class", "severity",
                    "Direction", "gains", "losses", "Function"]].copy()
    tbl.columns = ["Gene", "Type", "Class", "Severity",
                   "ISS Direction", "Pairs Gained", "Pairs Lost", "Function"]

    fill_colors = []
    type_bg = {"ARG": "#1a1a2e", "VF": "#1a2e1a"}
    for col in tbl.columns:
        fill_colors.append([type_bg.get(row, "#161b22") for row in tbl["Type"]])

    fig = go.Figure(go.Table(
        columnwidth=[130, 45, 150, 55, 120, 80, 80, 450],
        header=dict(
            values=[f"<b>{c}</b>" for c in tbl.columns],
            fill_color="#0f3460",
            font=dict(color="white", size=10),
            align="center", height=30,
        ),
        cells=dict(
            values=[tbl[c].tolist() for c in tbl.columns],
            fill_color=fill_colors,
            font=dict(color="#c9d1d9", size=9),
            align=["left", "center", "left", "center",
                   "center", "center", "center", "left"],
            height=24, line_color="#30363d",
        ),
    ))
    fig.update_layout(
        title="Complete Gene Function Reference — All Variable ARGs and VFs<br>"
              "<sup>Blue rows = ARGs · Green rows = VFs · Sorted by severity then ISS enrichment</sup>",
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        height=max(700, len(tbl) * 26 + 80),
        margin=dict(t=60, b=10, l=5, r=5),
    )
    return fig


# ── FIG I: Location × Risk score ─────────────────────────────────────────────
def fig_location_risk():
    # Merge strain_table with location metadata
    loc_df = s1a[['ISS Strain', 'Location', 'Flight']].copy()
    merged = strain_table.merge(loc_df, on='ISS Strain', how='left')
    merged['Location']  = merged['Location'].fillna('Unknown (Lab strain)')
    merged['Flight']    = merged['Flight'].fillna('Unknown')
    merged['Zone']      = merged['Location'].map(AREA_ZONE).fillna('Other')

    # Sort x-axis by AREA_ORDER
    merged['loc_order'] = merged['Location'].map(
        {loc: i for i, loc in enumerate(AREA_ORDER)}).fillna(99)
    merged = merged.sort_values('loc_order')

    # Zone color bands (for background shapes)
    zone_colors = {
        'Hygiene':       'rgba(255,112,67,0.08)',
        'Science/Work':  'rgba(33,150,243,0.08)',
        'Habitation':    'rgba(102,187,106,0.08)',
        'Exercise':      'rgba(171,71,188,0.08)',
        'Environmental': 'rgba(255,214,0,0.08)',
        'External':      'rgba(120,120,120,0.08)',
    }

    species_list = sorted(merged['Species'].unique())
    palette = px.colors.qualitative.Bold + px.colors.qualitative.Pastel
    sp_colors = {sp: palette[i % len(palette)] for i, sp in enumerate(species_list)}
    tier_symbols = {'HIGH': 'diamond', 'MEDIUM': 'circle', 'LOW': 'square'}

    fig = go.Figure()

    # Add one trace per species
    for sp in species_list:
        sub = merged[merged['Species'] == sp]
        fig.add_trace(go.Scatter(
            x=sub['Location'],
            y=sub['Risk Score'],
            mode='markers+text',
            name=sp,
            marker=dict(
                size=sub['Total Changes'].clip(lower=4).apply(lambda x: min(4 + x*0.5, 28)),
                color=sp_colors[sp],
                line=dict(width=1.5, color='white'),
                symbol=sub['Risk Tier'].map(tier_symbols),
            ),
            text=sub['ISS Strain'],
            textposition='top center',
            textfont=dict(size=8, color='#c9d1d9'),
            customdata=sub[['ISS Strain', 'Species', 'Flight', 'Zone',
                             'ARG Gained', 'ARG Lost', 'VF Gained', 'VF Lost',
                             'Total Changes', 'Risk Tier', 'Notable Gains']].values,
            hovertemplate=(
                '<b>%{customdata[0]}</b> — <i>%{customdata[1]}</i><br>'
                'Location: %{x}<br>Zone: %{customdata[3]}<br>'
                'Flight: %{customdata[2]}<br>'
                'Risk Score: %{y:.1f}  [%{customdata[9]}]<br>'
                'ARG gained/lost: %{customdata[4]} / %{customdata[5]}<br>'
                'VF gained/lost: %{customdata[6]} / %{customdata[7]}<br>'
                'Total changes: %{customdata[8]}<br>'
                'Notable gains: %{customdata[10]}<extra></extra>'
            ),
        ))

    # Mean risk per location — overlay line
    mean_risk = merged.groupby('Location')['Risk Score'].mean().reset_index()
    mean_risk['loc_order'] = mean_risk['Location'].map(
        {loc: i for i, loc in enumerate(AREA_ORDER)}).fillna(99)
    mean_risk = mean_risk.sort_values('loc_order')
    fig.add_trace(go.Scatter(
        x=mean_risk['Location'],
        y=mean_risk['Risk Score'],
        mode='lines',
        name='Mean risk',
        line=dict(color='rgba(255,255,255,0.3)', width=1.5, dash='dot'),
        hovertemplate='Mean risk at %{x}: %{y:.1f}<extra></extra>',
    ))

    # Zone background bands via shapes
    locs_in_order = [l for l in AREA_ORDER if l in merged['Location'].values]
    zone_bands = {}
    for loc in locs_in_order:
        z = AREA_ZONE.get(loc, 'Other')
        if z not in zone_bands:
            zone_bands[z] = {'start': loc, 'end': loc}
        else:
            zone_bands[z]['end'] = loc

    fig.update_layout(
        title='ISS Strain Risk Score by Sample Location<br>'
              '<sup>Bubble size = total genomic changes · shape = risk tier (◆ HIGH · ● MEDIUM · ■ LOW) · dotted line = mean risk per location</sup>',
        xaxis=dict(
            title='Sample Location (ordered by ISS functional zone)',
            categoryorder='array',
            categoryarray=[l for l in AREA_ORDER if l in merged['Location'].values],
            tickangle=30,
            tickfont=dict(size=10),
        ),
        yaxis=dict(title='Composite Risk Score', rangemode='tozero'),
        template='plotly_white',
        font=dict(family='Inter, sans-serif'),
        height=580,
        legend_title_text='Species',
        hovermode='closest',
    )

    # Add zone annotations at the top
    zone_label_x = {}
    for loc in locs_in_order:
        z = AREA_ZONE.get(loc, 'Other')
        if z not in zone_label_x:
            zone_label_x[z] = []
        zone_label_x[z].append(loc)

    zone_annot_colors = {
        'Hygiene': '#FF7043', 'Science/Work': '#2196F3',
        'Habitation': '#66BB6A', 'Exercise': '#AB47BC',
        'Environmental': '#FDD835', 'External': '#9E9E9E',
    }
    for zone, locs in zone_label_x.items():
        mid = locs[len(locs) // 2]
        fig.add_annotation(
            x=mid, y=1.07, xref='x', yref='paper',
            text=f'<b>{zone}</b>',
            showarrow=False,
            font=dict(size=9, color=zone_annot_colors.get(zone, '#aaa')),
            bgcolor='rgba(0,0,0,0)',
        )

    return fig


# ── Companion location-risk table ─────────────────────────────────────────────
def fig_location_table():
    loc_df = s1a[['ISS Strain', 'Location', 'Flight']].copy()
    merged = strain_table.merge(loc_df, on='ISS Strain', how='left')
    merged['Location'] = merged['Location'].fillna('Unknown')
    merged['Flight']   = merged['Flight'].fillna('Unknown')
    merged['Zone']     = merged['Location'].map(AREA_ZONE).fillna('Other')
    merged['loc_order'] = merged['Location'].map(
        {loc: i for i, loc in enumerate(AREA_ORDER)}).fillna(99)
    merged = merged.sort_values(['loc_order', 'Risk Score'], ascending=[True, False])

    display = merged[['ISS Strain', 'Species', 'Location', 'Zone', 'Flight',
                       'Risk Score', 'Risk Tier', 'ARG Gained', 'VF Gained',
                       'Total Changes', 'Notable Gains']].copy()

    tier_bg = {'HIGH': '#3d0a0a', 'MEDIUM': '#3d1f00', 'LOW': '#0a1f0a'}
    fill_colors = []
    for col in display.columns:
        fill_colors.append([tier_bg.get(row, '#161b22')
                            for row in display['Risk Tier']])

    display['Risk Tier'] = display['Risk Tier'].map(
        {'HIGH': '🔴 HIGH', 'MEDIUM': '🟡 MEDIUM', 'LOW': '🟢 LOW'})

    fig = go.Figure(go.Table(
        columnwidth=[110, 140, 160, 100, 70, 75, 80, 80, 80, 90, 200],
        header=dict(
            values=[f'<b>{c}</b>' for c in display.columns],
            fill_color='#0f3460',
            font=dict(color='white', size=10),
            align='center', height=28,
        ),
        cells=dict(
            values=[display[c].tolist() for c in display.columns],
            fill_color=fill_colors + [fill_colors[0]],
            font=dict(color='#c9d1d9', size=9),
            align=['left', 'left', 'left', 'left', 'center',
                   'center', 'center', 'center', 'center', 'center', 'left'],
            height=24, line_color='#30363d',
        ),
    ))
    fig.update_layout(
        title='Risk by Location — Sorted by Zone then Risk Score',
        template='plotly_white',
        font=dict(family='Inter, sans-serif'),
        height=max(400, len(display) * 26 + 80),
        margin=dict(t=50, b=10, l=5, r=5),
    )
    return fig


# ── FIG: Section 3.4 summary — ARG dumbbell plot ─────────────────────────────
def fig_defensefinder_stub():
    """Placeholder slide — shown until DefenseFinder results are available."""
    fig = go.Figure()
    fig.add_annotation(
        x=0.5, y=0.65, xref="paper", yref="paper",
        text="<b>DefenseFinder Analysis</b><br><br>"
             "Run <code>analysis_pipeline/02_run_defensefinder.sh</code><br>"
             "then rebuild the dashboard to populate this figure.",
        showarrow=False, align="center",
        font=dict(size=16, color="#79c0ff", family="monospace"),
        bgcolor="#0d1117", bordercolor="#30363d", borderwidth=2,
    )
    # Show what we know will go here
    steps = [
        "1 · Download Earth + ISS genomes (01_download_genomes.sh)",
        "2 · Annotate with Prokka (in 02_run_defensefinder.sh)",
        "3 · Run DefenseFinder on all 44 genomes",
        "4 · Merge results → all_defense_systems.tsv",
        "5 · Rebuild dashboard → heatmap + delta will appear here",
    ]
    fig.add_annotation(
        x=0.5, y=0.35, xref="paper", yref="paper",
        text="<br>".join(steps),
        showarrow=False, align="left",
        font=dict(size=12, color="#8b949e"),
    )
    fig.update_layout(
        title="Defense System Analysis — Pending Genome Download",
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        height=500,
        xaxis=dict(visible=False), yaxis=dict(visible=False),
        plot_bgcolor="#0d1117", paper_bgcolor="#161b22",
    )
    return fig


def fig_pangenome_stub():
    """Placeholder slide — shown until Panaroo pangenome is run."""
    # Show a schematic of what a pangenome accumulation curve looks like
    import numpy as np
    n = np.arange(1, 23)
    # Schematic curves (illustrative, not real data)
    core_sim   = 3000 * np.exp(-0.18 * (n - 1)) + 1500
    access_sim = 800  * (1 - np.exp(-0.25 * n))
    total_sim  = core_sim + access_sim + 200 * np.log1p(n)

    fig = go.Figure()
    fig.add_trace(go.Scatter(x=n, y=total_sim, mode="lines+markers",
        name="Total pangenome", line=dict(color="#ffa657", dash="dot", width=2),
        marker=dict(size=6)))
    fig.add_trace(go.Scatter(x=n, y=core_sim, mode="lines+markers",
        name="Core genome", line=dict(color="#2196F3", width=2),
        marker=dict(size=6)))
    fig.add_trace(go.Scatter(x=n, y=access_sim, mode="lines+markers",
        name="Accessory genome", line=dict(color="#9C27B0", width=2),
        marker=dict(size=6)))

    fig.add_annotation(
        x=11, y=max(total_sim) * 0.9, xref="x", yref="y",
        text="<b>Illustrative schematic</b><br>Run 03_run_pangenome.sh<br>for real data",
        showarrow=True, arrowhead=2, ax=60, ay=-40,
        font=dict(size=11, color="#ffa657"),
        bgcolor="rgba(22,27,34,0.85)", bordercolor="#30363d", borderwidth=1,
    )

    fig.update_layout(
        title="Earth Pangenome — Schematic (Real data pending Panaroo run)<br>"
              "<sup>Run analysis_pipeline/03_run_pangenome.sh to generate real accumulation curves</sup>",
        xaxis=dict(title="Number of Earth Genomes Added"),
        yaxis=dict(title="Gene Cluster Count"),
        template="plotly_white",
        font=dict(family="Inter, sans-serif"),
        height=500,
        legend_title_text="Gene Category",
    )
    return fig


def fig_section34():
    """
    Dumbbell plot summarising the paper's Section 3.4 findings:
    - Earth vs ISS total ARG counts per species
    - ISS-specific ARGs named in the text annotated as callouts
    - K. aerogenes conserved resistome highlighted
    - S. aureus ISS-enrichment highlighted
    """
    arg_cols_all = [c for c in s6.columns if c not in ('Genomes', 'Count')]

    s6_copy = s6.copy()
    s6_copy['Species'] = s6_copy['Genomes'].apply(sp_label)
    s6_copy['Origin']  = s6_copy['Genomes'].apply(label_genome)

    # Mean ARG count per species × origin (and individual values for scatter)
    means = (s6_copy.groupby(['Species', 'Origin'])['Count']
             .mean().reset_index().rename(columns={'Count': 'Mean'}))
    earth = means[means['Origin'] == 'Earth'].set_index('Species')['Mean']
    iss   = means[means['Origin'] == 'ISS'].set_index('Species')['Mean']

    all_sp = sorted(set(earth.index) | set(iss.index),
                    key=lambda s: (earth.get(s, 0) - iss.get(s, 0)),
                    reverse=True)  # biggest Earth>ISS loss at top

    # ISS-specific genes from Section 3.4 text
    iss_genes_text = {
        'S. aureus':       'PC1, ANT(9)-Ia, ErmA',
        'E. cancerogenus': 'ACT-146, TolC, oqxA, oqxB',
        'P. conspicua':    'KpnH',
        'K. piersonii':    'emrB',
    }
    conservation_note = {'K. aerogenes': 'Identical composition\n(conserved resistome)'}
    dominance_note    = {
        'K. pneumoniae': 'Earth substantially higher',
        'A. pittii':     'Earth substantially higher',
        'E. coli':       'Earth substantially higher',
    }

    fig = go.Figure()

    # ── connecting lines ──────────────────────────────────────────────────────
    for sp in all_sp:
        e_val = earth.get(sp, None)
        i_val = iss.get(sp, None)
        if e_val is None or i_val is None:
            continue
        delta = i_val - e_val
        line_color = ('#2196F3' if delta > 0.5
                      else '#FF7043' if delta < -0.5
                      else '#9e9e9e')
        fig.add_shape(type='line',
                      x0=e_val, x1=i_val, y0=sp, y1=sp,
                      line=dict(color=line_color, width=2.5))

    # ── individual strain dots (small, behind means) ──────────────────────────
    for origin, color, symbol in [('Earth', '#FF7043', 'circle'),
                                   ('ISS',   '#2196F3', 'circle')]:
        sub = s6_copy[s6_copy['Origin'] == origin]
        fig.add_trace(go.Scatter(
            x=sub['Count'], y=sub['Genomes'].apply(sp_label),
            mode='markers',
            marker=dict(size=6, color=color, opacity=0.35,
                        line=dict(width=0)),
            name=f'{origin} (individual)',
            showlegend=False,
            hovertemplate=f'%{{y}}<br>{origin}: %{{x}} ARGs<extra></extra>',
        ))

    # ── mean markers ─────────────────────────────────────────────────────────
    for sp in all_sp:
        e_val = earth.get(sp, None)
        i_val = iss.get(sp, None)
        if e_val is not None:
            fig.add_trace(go.Scatter(
                x=[e_val], y=[sp],
                mode='markers',
                marker=dict(size=16, color='#FF7043',
                            line=dict(width=2, color='white')),
                name='Earth mean' if sp == all_sp[0] else 'Earth mean_dup',
                showlegend=(sp == all_sp[0]),
                legendgroup='earth',
                hovertemplate=f'<b>{sp}</b><br>Earth mean: {e_val:.1f} ARGs<extra></extra>',
            ))
        if i_val is not None:
            fig.add_trace(go.Scatter(
                x=[i_val], y=[sp],
                mode='markers',
                marker=dict(size=16, color='#2196F3',
                            line=dict(width=2, color='white')),
                name='ISS mean' if sp == all_sp[0] else 'ISS mean_dup',
                showlegend=(sp == all_sp[0]),
                legendgroup='iss',
                hovertemplate=f'<b>{sp}</b><br>ISS mean: {i_val:.1f} ARGs<extra></extra>',
            ))

    # ── callout annotations ───────────────────────────────────────────────────
    x_max = max(means['Mean'].max(), 1)
    for sp, genes in iss_genes_text.items():
        i_val = iss.get(sp)
        if i_val is None:
            continue
        fig.add_annotation(
            x=i_val, y=sp,
            text=f'  ← <b>ISS gained:</b> {genes}',
            showarrow=False,
            xanchor='left',
            font=dict(size=9, color='#79c0ff'),
            bgcolor='rgba(13,17,23,0.75)',
        )

    for sp, note in conservation_note.items():
        i_val = iss.get(sp)
        if i_val is None:
            continue
        fig.add_annotation(
            x=i_val, y=sp,
            text=f'  ← {note}',
            showarrow=False, xanchor='left',
            font=dict(size=9, color='#9e9e9e'),
            bgcolor='rgba(13,17,23,0.75)',
        )

    for sp, note in dominance_note.items():
        e_val = earth.get(sp)
        if e_val is None:
            continue
        fig.add_annotation(
            x=e_val, y=sp,
            text=f'{note}  ',
            showarrow=False, xanchor='right',
            font=dict(size=9, color='#ffa657'),
            bgcolor='rgba(13,17,23,0.75)',
        )

    # S. aureus annotation (ISS higher)
    sau_e = earth.get('S. aureus')
    sau_i = iss.get('S. aureus')
    if sau_e and sau_i:
        fig.add_annotation(
            x=sau_i, y='S. aureus',
            text='  ← ISS slightly higher',
            showarrow=False, xanchor='left',
            font=dict(size=9, color='#79c0ff'),
            bgcolor='rgba(13,17,23,0.75)',
        )

    # ── zero-delta reference line ─────────────────────────────────────────────
    fig.add_vline(x=0, line_dash='dot', line_color='#444', line_width=1)

    fig.update_layout(
        title=(
            'Section 3.4 — ARG Distribution: Earth vs ISS per Species<br>'
            '<sup>Species sorted top-to-bottom by greatest Earth→ISS ARG loss · '
            'Large dots = species mean · small dots = individual strains · '
            'line color: orange = Earth richer, blue = ISS richer, grey = equal</sup>'
        ),
        xaxis=dict(title='Total ARG Count', rangemode='tozero',
                   range=[-2, x_max * 2.0]),
        yaxis=dict(title='', tickfont=dict(size=11),
                   categoryorder='array',
                   categoryarray=list(reversed(all_sp))),
        template='plotly_white',
        font=dict(family='Inter, sans-serif'),
        height=580,
        legend=dict(
            orientation='h', yanchor='bottom', y=1.01,
            xanchor='left', x=0,
        ),
        margin=dict(l=160, r=20, t=90, b=60),
    )
    return fig


print("Rendering figures …")
figures = {
    "overview":    fig_overview(),
    "ani":         fig_ani(),
    "assembly":    fig_assembly(),
    "busco":       fig_busco(),
    "genes":       fig_genes(),
    "cog_bar":     fig_cog(),
    "cog_radar":   fig_cog_radar(),
    "iss_genes":   fig_iss_specific(),
    "arg":         fig_arg(),
    "arg_heatmap": fig_arg_heatmap(),
    "vf":          fig_vf(),
    "vf_heatmap":  fig_vf_heatmap(),
    "arg_vf":        fig_arg_vf_scatter(),
    "arg_delta":     fig_arg_delta(),
    "vf_delta":      fig_vf_delta(),
    "arg_ranking":   fig_arg_ranking(),
    "vf_ranking":    fig_vf_ranking(),
    "arg_watchlist": fig_arg_watchlist(),
    "vf_watchlist":       fig_vf_watchlist(),
    "risk_table":          fig_risk_table(),
    "evolved_dangerous":   fig_evolved_dangerous(),
    "arg_ranking_table":   fig_arg_ranking_table(),
    "vf_ranking_table":    fig_vf_ranking_table(),
    "arg_watchlist_table": fig_arg_watchlist_table(),
    "vf_watchlist_table":  fig_vf_watchlist_table(),
    "gene_reference":      fig_gene_reference(),
    "location_risk":       fig_location_risk(),
    "location_table":      fig_location_table(),
    "section34":           fig_section34(),
    "defensefinder":       fig_defensefinder_stub(),
    "pangenome":           fig_pangenome_stub(),
}
fig_json = {k: v.to_json() for k, v in figures.items()}
print("Figures rendered.")


# ══════════════════════════════════════════════════════════════════════════════
# 4.  BUILD HTML DASHBOARD
# ══════════════════════════════════════════════════════════════════════════════
SLIDES = [
    {
        "id": "overview",
        "title": "🚀 The Study: ISS vs Earth Bacterial Genomes",
        "subtitle": "Comparing microbial genomes collected from the International Space Station with their closest Earth relatives",
        "narrative": """
            This study sequenced <strong>22 bacterial strains</strong> isolated from the ISS environment
            across 11 species — including <em>Klebsiella</em>, <em>Enterobacter</em>,
            <em>Staphylococcus</em>, and <em>Acinetobacter</em>.<br><br>
            Each ISS genome was matched to its closest Earth counterpart using
            Average Nucleotide Identity (ANI) screening, enabling direct pair-wise comparisons
            of genome structure, function, and pathogenic potential.<br><br>
            <strong>Key question:</strong> Have these microbes adapted — genomically — to the extreme
            conditions of spaceflight?
        """,
        "fig_key": "overview",
    },
    {
        "id": "ani",
        "title": "🔗 How Similar Are They? Average Nucleotide Identity",
        "subtitle": "ANI measures whole-genome similarity between ISS strains and Earth counterparts",
        "narrative": """
            ANI above <strong>95%</strong> is the conventional threshold for same-species classification.
            All ISS–Earth pairs in this study pass that threshold, confirming they represent
            the <em>same species</em> — just isolated in very different environments.<br><br>
            However, pairs like <em>E. cancerogenus</em> (~87%) and <em>P. conspicua</em> (~91%)
            show lower identity, reflecting that their closest available Earth reference
            is more phylogenetically distant.<br><br>
            Even small ANI differences can be biologically meaningful when interrogating
            accessory genome content, resistance, and virulence.
        """,
        "fig_key": "ani",
    },
    {
        "id": "assembly",
        "title": "🧬 Genome Assembly Quality",
        "subtitle": "Comparing assembly contiguity between ISS and Earth genomes",
        "narrative": """
            <strong>N50</strong> measures assembly contiguity — higher = fewer, longer contigs.
            ISS genomes show notably <em>higher N50 values</em> on average, indicating
            more complete, chromosome-level assemblies driven by long-read sequencing.<br><br>
            Several ISS genomes were assembled into a <strong>single contig</strong>
            (complete chromosome), while their Earth counterparts may be fragmented across
            dozens of contigs from short-read sequencing.<br><br>
            This assembly quality difference is important to keep in mind when interpreting
            downstream gene content analyses.
        """,
        "fig_key": "assembly",
    },
    {
        "id": "busco",
        "title": "✅ Genome Completeness (BUSCO)",
        "subtitle": "BUSCO scores assess how complete each genome assembly is relative to conserved core genes",
        "narrative": """
            Nearly all ISS and Earth genomes achieve <strong>&gt;99% BUSCO completeness</strong>,
            confirming the high quality of these assemblies for downstream analyses.<br><br>
            The very low fragmented and missing BUSCO percentages across both groups mean
            that any differences in gene content we observe downstream are likely
            <em>biologically real</em>, not assembly artefacts.
        """,
        "fig_key": "busco",
    },
    {
        "id": "genes",
        "title": "📊 Gene Content Overview",
        "subtitle": "Comparing coding sequences, tRNA, and rRNA counts between ISS and Earth",
        "narrative": """
            ISS genomes carry slightly <em>fewer coding sequences (CDS)</em> on average
            compared to their Earth counterparts — consistent with possible genome streamlining
            in the space environment.<br><br>
            <strong>tRNA</strong> and <strong>rRNA</strong> counts are broadly similar,
            reflecting conserved core translational machinery.<br><br>
            Gene loss or gain is a key mechanism of microbial adaptation — the next slides
            dive deeper into <em>which functional categories</em> are expanded or contracted.
        """,
        "fig_key": "genes",
    },
    {
        "id": "cog_bar",
        "title": "⚙️ Functional Gene Categories (COG)",
        "subtitle": "Clusters of Orthologous Groups reveal which biological functions differ between ISS and Earth genomes",
        "narrative": """
            The COG functional annotation reveals differences across a wide range of
            biological processes. Notably:<br><br>
            • <strong>Mobilome (X)</strong> — prophages and transposons — is elevated in
            some Earth genomes, suggesting more recent horizontal gene transfer.<br>
            • <strong>Defense mechanisms (V)</strong> and <strong>Signal transduction (T)</strong>
            show species-level variation that may reflect environmental adaptation.<br>
            • <strong>Carbohydrate and energy metabolism</strong> differences may reflect
            altered nutrient availability on the ISS.<br><br>
            The radar chart on the next slide gives a full-profile view.
        """,
        "fig_key": "cog_bar",
    },
    {
        "id": "cog_radar",
        "title": "🕸️ Full COG Functional Profile — Radar View",
        "subtitle": "Overlay of mean COG gene counts across all 21 functional categories",
        "narrative": """
            The radar chart shows the <em>mean gene count across all 21 COG functional
            categories</em> for ISS (blue) vs Earth (orange) genomes.<br><br>
            The profiles are broadly similar — these are the same species, after all —
            but subtle differences emerge in categories like <strong>Translation (J)</strong>,
            <strong>Cell wall/membrane (M)</strong>, and <strong>Replication/repair (L)</strong>.<br><br>
            These differences become more interpretable in the context of ISS-specific
            genes shown next.
        """,
        "fig_key": "cog_radar",
    },
    {
        "id": "iss_genes",
        "title": "🌌 ISS-Specific Genes",
        "subtitle": "Genes present in ISS genomes but absent from their closest Earth counterparts",
        "narrative": """
            Across 11 species, ISS genomes carry <strong>hundreds of genes</strong> with
            no equivalent in their matched Earth counterparts.<br><br>
            Standout categories include:<br>
            • <strong>Mobilome (X)</strong> — mobile genetic elements unique to ISS strains<br>
            • <strong>Defense mechanisms (V)</strong> — potentially ISS-acquired resistance strategies<br>
            • <strong>General/unknown function (R, S)</strong> — hypothetical proteins awaiting
            characterisation that may encode novel adaptation mechanisms<br><br>
            <em>E. cancerogenus</em> and <em>P. conspicua</em> carry the largest ISS-specific
            gene sets, suggesting the greatest genomic divergence from Earth relatives.
        """,
        "fig_key": "iss_genes",
    },
    {
        "id": "arg",
        "title": "💊 Antibiotic Resistance Genes (ARGs)",
        "subtitle": "Total ARG burden per genome — a key biosafety metric for space habitats",
        "narrative": """
            Antibiotic resistance is a critical concern on the ISS, where the crew has
            limited access to medical care and the closed environment can amplify the spread
            of resistant organisms.<br><br>
            Some ISS genomes carry <strong>more ARGs than their Earth counterparts</strong>,
            while others carry fewer — the pattern is species-specific.<br><br>
            The heatmap on the next slide shows which specific resistance genes are
            present/absent across all genomes.
        """,
        "fig_key": "arg",
    },
    {
        "id": "arg_heatmap",
        "title": "🔬 ARG Presence/Absence Heatmap",
        "subtitle": "Top-50 most prevalent antibiotic resistance genes across ISS and Earth genomes",
        "narrative": """
            This heatmap reveals the <em>specific resistome landscape</em> of each genome.
            ISS genomes appear at the top (blue labels), Earth at the bottom.<br><br>
            Several resistance gene clusters are <strong>shared between ISS and Earth</strong>
            strains of the same species, suggesting they were present before spaceflight.<br><br>
            However, some ISS genomes show <em>unique ARG combinations</em> absent from their
            Earth counterparts — potentially acquired via horizontal gene transfer on the ISS.
        """,
        "fig_key": "arg_heatmap",
    },
    {
        "id": "vf",
        "title": "🦠 Virulence Factors (VFs)",
        "subtitle": "Total VF burden — assessing pathogenic potential of ISS microbes",
        "narrative": """
            Virulence factors (VFs) are genomic features that contribute to a microbe's
            ability to cause disease — adhesins, toxins, iron acquisition systems, etc.<br><br>
            Overall, VF counts are <strong>similar between ISS and Earth strains</strong>
            of the same species, suggesting that ISS isolation has not dramatically
            increased pathogenic potential.<br><br>
            However, <em>K. pneumoniae</em> and <em>E. bugandensis</em> ISS strains warrant
            particular attention given their VF loads and clinical relevance.
        """,
        "fig_key": "vf",
    },
    {
        "id": "vf_heatmap",
        "title": "🔬 VF Presence/Absence Heatmap",
        "subtitle": "Top-60 most prevalent virulence factors across ISS and Earth genomes",
        "narrative": """
            The VF heatmap reveals strong species-level clustering — most virulence factor
            variation is between species, not between ISS and Earth isolates of the same species.<br><br>
            This supports the conclusion that virulence potential in these ISS microbes
            is largely <strong>inherited from their species ancestry</strong>, not
            newly acquired during spaceflight.<br><br>
            The few VFs that <em>differ within species pairs</em> are the most interesting
            targets for follow-up investigation.
        """,
        "fig_key": "vf_heatmap",
    },
    {
        "id": "arg_vf",
        "title": "📌 Resistance vs Virulence — The Risk Landscape",
        "subtitle": "Each dot is one genome — color = species pair, shape = origin (◆ ISS · ● Earth)",
        "narrative": """
            Plotting ARG count against VF count places each genome in a two-dimensional
            <em>"risk landscape"</em>.<br><br>
            <strong>Color = species</strong> (same color = Earth/ISS counterparts of the same species)<br>
            <strong>◆ = ISS strain · ● = Earth strain</strong><br><br>
            Look for <em>diamonds shifted away from their matching circles</em> — these are
            ISS strains that have diverged from their Earth counterpart in ARG or VF content.<br><br>
            Genomes in the <strong>top-right quadrant</strong> (high ARG + high VF) represent
            the greatest potential concern for crew health.<br><br>
            <em>K. pneumoniae</em> and <em>K. aerogenes</em> ISS isolates cluster toward
            higher combined ARG/VF scores, consistent with their status as
            ESKAPE-adjacent opportunistic pathogens.
        """,
        "fig_key": "arg_vf",
    },

    # ── NEW ANALYSIS SLIDES ───────────────────────────────────────────────────
    {
        "id": "arg_delta",
        "title": "🔀 What Exactly Changed? ARG Gain & Loss Per Pair",
        "subtitle": "Each row is one ISS/Earth pair — blue = gained in ISS, orange = lost in ISS · both axes hierarchically clustered",
        "narrative": """
            This heatmap answers the question the paper's heatmaps couldn't:
            <em>which specific resistance genes changed in which pairs?</em><br><br>
            Only genes that vary in at least one pair are shown.
            Both rows (pairs) and columns (genes) are ordered by
            <strong>hierarchical clustering</strong> (average linkage, Euclidean distance),
            so pairs with similar gain/loss profiles group together,
            and co-gained or co-lost genes cluster side by side.<br><br>
            Key patterns to look for:<br>
            • <strong>Vertical blue blocks</strong> = co-occurring ARG acquisitions<br>
            • <strong>Isolated blue cells</strong> = species-specific acquisition<br>
            • <strong>Orange cells</strong> = genes lost specifically in ISS<br><br>
            Hover any cell for the gene name, resistance class, and pair identity.
        """,
        "fig_key": "arg_delta",
    },
    {
        "id": "vf_delta",
        "title": "🔀 What Exactly Changed? VF Gain & Loss Per Pair",
        "subtitle": "Each row is one ISS/Earth pair — blue = gained in ISS, orange = lost in ISS · both axes hierarchically clustered",
        "narrative": """
            The most informative view of virulence factor evolution:
            only genes that <em>differ between at least one ISS/Earth pair</em> are shown.
            Both axes are <strong>hierarchically clustered</strong> (average linkage),
            so functionally related genes that are co-gained group together.<br><br>
            The <strong>yersiniabactin locus</strong> (ybtA, ybtE, ybtP, ybtQ, ybtS, ybtT, ybtU, ybtX,
            irp1, irp2, fyuA) lights up blue for <em>K. pneumoniae</em> — this entire siderophore
            cluster was gained in the ISS isolate and absent from its Earth counterpart.<br><br>
            Yersiniabactin enables iron scavenging in iron-limited environments like the ISS,
            and is associated with enhanced virulence and persistence.<br><br>
            Hover any cell for gene name, functional class, and pair identity.
        """,
        "fig_key": "vf_delta",
    },
    {
        "id": "arg_ranking",
        "title": "📊 ARG Ranking: ISS Enrichment by Resistance Class",
        "subtitle": "Diverging bars show which ARGs are consistently gained vs lost in ISS — coloured by resistance class",
        "narrative": """
            ISS enrichment = (pairs gained − pairs lost) ÷ total pairs.
            A score of +1.0 means a gene was <strong>gained in every single ISS genome</strong>
            vs its Earth counterpart; −1.0 means consistently lost.<br><br>
            Clinically important observations:<br>
            • <strong>IMP-1 / IMP-4</strong> (carbapenemase) — if enriched, represents
            acquisition of last-resort resistance in the ISS microbiome<br>
            • <strong>CTX-M-15</strong> (ESBL) — pandemic resistance gene, enrichment
            suggests selective pressure favoring extended-spectrum beta-lactamases<br>
            • <strong>oqxA/B</strong> (fluoroquinolone efflux) — multidrug resistance pump<br><br>
            Hover any bar for detailed counts and species breadth.
        """,
        "fig_key": "arg_ranking",
        "table_key": "arg_ranking_table",
    },
    {
        "id": "vf_ranking",
        "title": "📊 VF Ranking: ISS Enrichment by Virulence Class",
        "subtitle": "Which virulence factors are consistently gained or lost in ISS genomes?",
        "narrative": """
            The yersiniabactin siderophore cluster dominates the top of the gained-in-ISS list
            for good reason: iron availability is a major stressor in the ISS environment,
            and acquiring a high-affinity iron chelation system provides a significant
            fitness advantage.<br><br>
            <strong>ybtA, ybtE, ybtP–ybtX, irp1, irp2, fyuA/psn</strong> — all encoding
            yersiniabactin biosynthesis, transport, and regulation — are gained together
            in <em>K. pneumoniae</em>, suggesting acquisition of the entire
            <strong>High Pathogenicity Island (HPI)</strong>.<br><br>
            The HPI is associated with enhanced invasiveness in clinical
            Klebsiella infections and is transmitted by horizontal gene transfer.
        """,
        "fig_key": "vf_ranking",
        "table_key": "vf_ranking_table",
    },
    {
        "id": "arg_watchlist",
        "title": "🎯 ARG Space Watchlist — Impact Score",
        "subtitle": "Prioritizing resistance genes by clinical severity × ISS enrichment × cross-species breadth",
        "narrative": """
            The <strong>Space Watchlist Score</strong> combines three dimensions:<br>
            • <strong>X-axis</strong> — clinical severity of the resistance class
            (carbapenem = 10, ESBL = 8, fluoroquinolone = 7, aminoglycoside = 6 …)<br>
            • <strong>Y-axis</strong> — ISS enrichment (how consistently gained in ISS)<br>
            • <strong>Bubble size</strong> — cross-species breadth (genes found
            in multiple species are harder to contain)<br><br>
            <em>Top-right, large bubbles are the highest-priority targets.</em><br><br>
            Genes above the dashed line are enriched in ISS; below are depleted.
            Labeled genes are the top candidates by composite score.
        """,
        "fig_key": "arg_watchlist",
        "table_key": "arg_watchlist_table",
    },
    {
        "id": "vf_watchlist",
        "title": "🎯 VF Space Watchlist — Impact Score",
        "subtitle": "Prioritizing virulence factors by pathogenic class × ISS enrichment × cross-species breadth",
        "narrative": """
            The ybt/HPI cluster sits clearly in the <strong>top-right quadrant</strong>:
            high virulence class severity (siderophore/iron acquisition = 10)
            combined with strong ISS enrichment in <em>K. pneumoniae</em>.<br><br>
            Other high-priority candidates include any <strong>toxin</strong> or
            <strong>immune evasion</strong> genes consistently enriched in ISS,
            and any VF gained across multiple species (large bubbles).<br><br>
            <strong>Summary of key findings:</strong><br>
            • ISS <em>K. pneumoniae</em> acquired the entire yersiniabactin HPI<br>
            • ISS <em>K. pneumoniae</em> lost the Type VI secretion gene <em>vipA/tssB</em><br>
            • Carbapenemase and ESBL genes are present in specific ISS lineages<br>
            • Cross-species ARG sharing suggests horizontal gene transfer on the ISS<br><br>
            These genes — not all 144 ARGs or 334 VFs — are the ones that matter.
        """,
        "fig_key": "vf_watchlist",
        "table_key": "vf_watchlist_table",
    },
    {
        "id": "gene_reference",
        "title": "📖 Gene Function Reference",
        "subtitle": "Every variable ARG and VF — name, class, severity, ISS direction, and annotated function",
        "narrative": """
            A complete reference for every gene that changed between at least one
            ISS/Earth pair.<br><br>
            <strong>Blue rows = ARGs</strong> · <strong>Green rows = VFs</strong><br>
            Sorted by severity (highest first), then ISS enrichment.<br><br>
            <strong>Severity note:</strong> scores (1–10) reflect resistance/virulence
            class based on antibiotic last-resort status or known pathogenic impact —
            not a validated database score. Genes without recognizable names are
            scored 2 (default).<br><br>
            Use the Plotly search/filter or hover rows for full function descriptions.
            This table can be used as a quick-reference alongside the watchlist plots.
        """,
        "fig_key": "gene_reference",
    },
    {
        "id": "risk_table",
        "title": "📋 ISS Strain Risk Assessment Table",
        "subtitle": "All 22 ISS strains ranked by composite risk score — sorted high to low",
        "narrative": """
            Every ISS strain ranked by a <strong>composite risk score</strong>
            = sum of (resistance/virulence class severity × number of genes gained).<br><br>
            <strong>Columns:</strong><br>
            • ARG/VF Gained/Lost = raw counts vs Earth pair<br>
            • Net Δ = overall direction of change<br>
            • Total Changes = genomic divergence from Earth<br>
            • Risk Score = severity-weighted gain burden<br>
            • Notable Gains = highest-priority acquired genes<br><br>
            Row color:<br>
            🔴 <strong>High</strong> — significant high-severity acquisitions<br>
            🟡 <strong>Medium</strong> — moderate gains<br>
            🟢 <strong>Low</strong> — minimal or net-loss profile<br><br>
            Hover column headers to sort interactively.
        """,
        "fig_key": "risk_table",
    },
    {
        "id": "evolved_dangerous",
        "title": "🧭 Which Strains Are Most Evolved vs Most Dangerous?",
        "subtitle": "Genomic divergence from Earth (X) vs severity-weighted risk of gained genes (Y)",
        "narrative": """
            <strong>Top-right</strong> (high divergence + high risk) = strains that have
            both changed the most <em>and</em> acquired the most dangerous genes.<br><br>
            <strong>Key findings:</strong><br><br>
            • <em>K. pneumoniae</em> F3-2P(2*) — moderate total change but
            <strong>very high risk score</strong> due to acquiring the entire
            yersiniabactin HPI (10× severity siderophore system) alongside
            significant ARG loss. <em>Most dangerous.</em><br><br>
            • <em>E. coli</em> 2.4A_Space_75 — by far the <strong>most genomically
            diverged</strong> (100 changes, all losses: −22 ARG, −78 VF).
            Classic genome streamlining under ISS conditions. Evolved, but low
            risk from new acquisitions.<br><br>
            • <em>K. quasipneumoniae</em> IF3SW-P1 — gained 20 VFs and 4 ARGs.
            High total change <em>and</em> high risk. <em>Most evolved
            and dangerous.</em><br><br>
            • <em>S. aureus</em> strains — moderate but consistent gains in immune
            evasion (PVL, staphylokinase, complement inhibitor) across
            multiple strains.
        """,
        "fig_key": "evolved_dangerous",
    },
    {
        "id": "location_risk",
        "title": "📍 Where on the ISS Were These Strains Found?",
        "subtitle": "Sample location vs risk score — are high-risk strains concentrated in specific ISS zones?",
        "narrative": """
            Each bubble is one ISS strain. Locations are ordered
            left-to-right by functional zone:<br><br>
            🟠 <strong>Hygiene</strong> — WHC, Node 3 near WHC<br>
            🔵 <strong>Science/Work</strong> — Node 1, Node 3 Cupola, Lab<br>
            🟢 <strong>Habitation</strong> — PMM, Dining Table, Crew Quarters<br>
            🟣 <strong>Exercise</strong> — ARED<br>
            🟡 <strong>Environmental</strong> — ISS Surface Grit<br><br>
            <strong>Bubble size</strong> = total genomic changes vs Earth pair.<br>
            <strong>Shape</strong> = risk tier (◆ HIGH · ● MED · ■ LOW).<br>
            Dotted line = mean risk per location.<br><br>
            Hover any bubble for the full strain profile.
            The companion table shows all strains sorted by zone then risk.
        """,
        "fig_key": "location_risk",
        "table_key": "location_table",
    },
    {
        "id": "defensefinder",
        "title": "🛡️ Defense System Evolution (DefenseFinder) — In Progress",
        "subtitle": "CRISPR-Cas, restriction-modification, Thoeris, Zorya, and other bacterial immune systems across ISS and Earth genomes",
        "narrative": """
            <strong>DefenseFinder</strong> identifies bacterial immune systems that defend
            against phage and mobile genetic element invasion.<br><br>
            <strong>Why this matters for ISS:</strong><br>
            The ISS microbiome contains 92 mobilome (phage/transposon) genes specific to
            ISS strains — evidence of active mobile element dynamics on the station.
            Whether ISS bacteria have acquired new phage defense systems in response
            to ISS-endemic phages, or lost defense systems allowing more HGT,
            determines how "open" ISS genomes are to foreign DNA.<br><br>
            <strong>Systems to watch:</strong><br>
            • <em>CRISPR-Cas</em> — acquired immunity; new spacers = recent phage exposure<br>
            • <em>Restriction-Modification (RM)</em> — innate phage resistance<br>
            • <em>Thoeris, Zorya, AVAST</em> — recently discovered defense families<br>
            • <em>Druantia, Lamassu</em> — abortive infection systems<br><br>
            <strong>To generate this figure:</strong><br>
            Run <code>bash analysis_pipeline/02_run_defensefinder.sh</code>
            then rebuild the dashboard.
        """,
        "fig_key": "defensefinder",
    },
    {
        "id": "pangenome",
        "title": "🧬 Earth Reference Pangenome — In Progress",
        "subtitle": "Panaroo pangenome of 22 Earth counterpart genomes — defining the core, accessory, and unique gene repertoire",
        "narrative": """
            A <strong>pangenome</strong> reveals the full genomic diversity of a species
            collection: the <em>core genome</em> (genes in all strains),
            <em>accessory genome</em> (variable genes), and <em>cloud/unique genes</em>
            (rare or strain-specific).<br><br>
            <strong>Why this contextualizes ISS gene gains:</strong><br>
            When a VF or ARG is "gained" in an ISS strain, a critical question is: was
            that gene already in the Earth accessory genome (easy HGT from related Earth
            strains) or completely absent from Earth references (novel acquisition)?<br>
            The pangenome provides that reference frame.<br><br>
            <strong>Example question:</strong> The yersiniabactin HPI gained by ISS
            <em>K. pneumoniae</em> F3-2P — is it in the accessory genome of other
            Earth <em>K. pneumoniae</em> strains, or is it truly novel to the ISS?
            If the latter, its acquisition in the ISS environment is far more
            remarkable.<br><br>
            <strong>To generate this figure:</strong><br>
            Run <code>bash analysis_pipeline/03_run_pangenome.sh</code>
            then rebuild the dashboard.
        """,
        "fig_key": "pangenome",
    },
    {
        "id": "section34",
        "title": "📄 ARG Counts: Earth vs ISS by Species",
        "subtitle": "Section 3.4 — Most species carried fewer antibiotic resistance genes in space; S. aureus and select strains bucked the trend",
        "narrative": """
            The paper's Section 3.4 compares total ARG counts between each
            ISS strain and its closest Earth relative.<br><br>
            <strong>Orange = Earth mean · Blue = ISS mean.</strong>
            Line color shows the direction of change: orange = Earth richer,
            blue = ISS richer, grey = equal.<br><br>
            <strong>Key findings:</strong><br>
            • <em>K. pneumoniae</em>: 43 → 26 (lost ~40 %)<br>
            • <em>E. coli</em>: 42 → 20 (lost ~52 %)<br>
            • <em>A. pittii</em>: 27 → 15 (lost ~44 %)<br>
            • <em>K. aerogenes</em>: identical count <em>and</em> composition (25 = 25)<br>
            • <em>S. aureus</em>: ISS slightly higher (13.8 vs 12.8); gained
              <strong>PC1, ANT(9)-Ia, ErmA</strong><br>
            • <em>E. cancerogenus</em> ISS: gained ACT-146, TolC, oqxA, oqxB<br>
            • <em>P. conspicua</em> ISS: gained KpnH<br>
            • <em>K. piersonii</em> ISS: gained emrB<br><br>
            Small dots = individual strain values for multi-strain species.
            Hover for exact counts.
        """,
        "fig_key": "section34",
    },
]

# ── Reorder slides ────────────────────────────────────────────────────────────
# section34 → after arg_delta;  gene_reference + risk_table → last two
_sm = {s["id"]: s for s in SLIDES}
_move_ids = {"section34", "gene_reference", "risk_table",
             "defensefinder", "pangenome"}
_reordered = []
for _s in SLIDES:
    if _s["id"] in _move_ids:
        continue
    _reordered.append(_s)
    if _s["id"] == "arg_delta":
        _reordered.append(_sm["section34"])
    if _s["id"] == "location_risk":
        _reordered.append(_sm["defensefinder"])
        _reordered.append(_sm["pangenome"])
_reordered += [_sm["gene_reference"], _sm["risk_table"]]
SLIDES = _reordered

SLIDE_COUNT = len(SLIDES)

# Build per-slide HTML blocks
slide_blocks = []
for i, slide in enumerate(SLIDES):
    display = "block" if i == 0 else "none"
    tkey = slide.get("table_key")
    if tkey:
        # Three-column layout: narrative | main chart | companion table
        fig_area = f"""
        <div class="fig-area-split">
          <div id="fig-{i}" class="fig-container fig-main-split"></div>
          <div id="tab-{i}" class="fig-container fig-table-split"></div>
        </div>"""
    else:
        fig_area = f'<div id="fig-{i}" class="fig-container"></div>'

    block = f"""
    <div class="slide" id="slide-{i}" style="display:{display}">
      <div class="slide-header">
        <div class="slide-counter">Slide {i+1} of {SLIDE_COUNT}</div>
        <h2 class="slide-title">{slide['title']}</h2>
        <p class="slide-subtitle">{slide['subtitle']}</p>
      </div>
      <div class="slide-body">
        <div class="narrative">{slide['narrative']}</div>
        {fig_area}
      </div>
    </div>
    """
    slide_blocks.append(block)

slide_html = "\n".join(slide_blocks)

# Build JS figure data — include both fig_key and table_key entries (deduplicated)
seen_keys = set()
js_pairs = []
for s in SLIDES:
    for k in [s["fig_key"], s.get("table_key")]:
        if k and k not in seen_keys:
            seen_keys.add(k)
            js_pairs.append((k, fig_json[k]))
fig_js_data = ",\n".join(f"  {json.dumps(k)}: {v}" for k, v in js_pairs)

# TOC items
toc_items = "\n".join(
    f'<li onclick="goToSlide({i})" id="toc-{i}" class="{"active" if i==0 else ""}">'
    f'{i+1}. {slide["title"].split(" ", 1)[-1][:40]}</li>'
    for i, slide in enumerate(SLIDES)
)

HTML = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>ISS vs Earth Genomes — Interactive Dashboard</title>
<script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>
<style>
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  body {{
    font-family: "Inter", "Segoe UI", system-ui, sans-serif;
    background: #0d1117;
    color: #e6edf3;
    height: 100vh;
    display: flex;
    flex-direction: column;
    overflow: hidden;
  }}

  /* ── TOP BAR ── */
  .topbar {{
    background: linear-gradient(90deg, #0f3460 0%, #1a237e 50%, #0f3460 100%);
    padding: 10px 24px;
    display: flex;
    align-items: center;
    gap: 16px;
    border-bottom: 1px solid #30363d;
    flex-shrink: 0;
  }}
  .topbar-logo {{
    font-size: 22px;
    font-weight: 700;
    letter-spacing: 1px;
    color: #79c0ff;
  }}
  .topbar-title {{
    font-size: 15px;
    color: #8b949e;
    font-weight: 400;
  }}
  .progress-bar-wrap {{
    flex: 1;
    height: 4px;
    background: #21262d;
    border-radius: 2px;
    margin-left: 16px;
  }}
  .progress-bar {{
    height: 100%;
    background: linear-gradient(90deg, #2196F3, #64b5f6);
    border-radius: 2px;
    transition: width 0.4s ease;
  }}

  /* ── MAIN LAYOUT ── */
  .main {{
    display: flex;
    flex: 1;
    overflow: hidden;
  }}

  /* ── SIDEBAR TOC ── */
  .sidebar {{
    width: 230px;
    background: #161b22;
    border-right: 1px solid #30363d;
    overflow-y: auto;
    flex-shrink: 0;
    padding: 12px 0;
  }}
  .sidebar h3 {{
    font-size: 11px;
    text-transform: uppercase;
    letter-spacing: 1.5px;
    color: #6e7681;
    padding: 6px 16px 10px;
  }}
  .sidebar ul {{
    list-style: none;
  }}
  .sidebar ul li {{
    padding: 8px 16px;
    font-size: 12px;
    color: #8b949e;
    cursor: pointer;
    border-left: 3px solid transparent;
    line-height: 1.4;
    transition: all 0.2s;
  }}
  .sidebar ul li:hover {{
    background: #21262d;
    color: #c9d1d9;
  }}
  .sidebar ul li.active {{
    border-left-color: #2196F3;
    background: #1f2937;
    color: #79c0ff;
    font-weight: 600;
  }}

  /* ── CONTENT ── */
  .content {{
    flex: 1;
    overflow-y: auto;
    display: flex;
    flex-direction: column;
  }}

  .slide {{
    flex: 1;
    padding: 24px 32px;
    display: flex;
    flex-direction: column;
    gap: 16px;
    min-height: 0;
  }}

  .slide-header {{
    flex-shrink: 0;
  }}
  .slide-counter {{
    font-size: 11px;
    color: #6e7681;
    text-transform: uppercase;
    letter-spacing: 1px;
    margin-bottom: 4px;
  }}
  .slide-title {{
    font-size: 24px;
    font-weight: 700;
    color: #f0f6fc;
    line-height: 1.2;
    margin-bottom: 6px;
  }}
  .slide-subtitle {{
    font-size: 14px;
    color: #8b949e;
  }}

  .slide-body {{
    display: flex;
    gap: 20px;
    flex: 1;
    min-height: 0;
  }}

  .narrative {{
    width: 260px;
    flex-shrink: 0;
    background: #161b22;
    border: 1px solid #30363d;
    border-radius: 8px;
    padding: 16px;
    font-size: 13px;
    line-height: 1.75;
    color: #c9d1d9;
    overflow-y: auto;
  }}
  .narrative strong {{ color: #79c0ff; }}
  .narrative em {{ color: #ffa657; font-style: normal; font-weight: 500; }}

  .fig-container {{
    flex: 1;
    min-width: 0;
    min-height: 500px;
    background: #161b22;
    border: 1px solid #30363d;
    border-radius: 8px;
    overflow: auto;
  }}

  /* ── Split layout: main chart + companion table side by side ── */
  .fig-area-split {{
    flex: 1;
    display: flex;
    flex-direction: row;
    gap: 10px;
    min-width: 0;
    min-height: 0;
  }}
  .fig-main-split {{
    flex: 3;
    min-width: 0;
    min-height: 500px;
    background: #161b22;
    border: 1px solid #30363d;
    border-radius: 8px;
    overflow: auto;
  }}
  .fig-table-split {{
    flex: 2;
    min-width: 0;
    min-height: 500px;
    background: #161b22;
    border: 1px solid #30363d;
    border-radius: 8px;
    overflow: auto;
  }}

  /* ── NAV CONTROLS ── */
  .nav-controls {{
    background: #161b22;
    border-top: 1px solid #30363d;
    padding: 12px 32px;
    display: flex;
    align-items: center;
    gap: 16px;
    flex-shrink: 0;
  }}
  .btn {{
    padding: 8px 22px;
    border: none;
    border-radius: 6px;
    font-size: 14px;
    font-weight: 600;
    cursor: pointer;
    transition: all 0.2s;
  }}
  .btn-primary {{
    background: #2196F3;
    color: white;
  }}
  .btn-primary:hover {{ background: #1976D2; }}
  .btn-secondary {{
    background: #21262d;
    color: #c9d1d9;
    border: 1px solid #30363d;
  }}
  .btn-secondary:hover {{ background: #30363d; }}
  .btn:disabled {{ opacity: 0.3; cursor: default; }}
  .nav-label {{
    font-size: 13px;
    color: #6e7681;
    margin-left: auto;
  }}
</style>
</head>
<body>

<div class="topbar">
  <div class="topbar-logo">🛸 ISS Genomics</div>
  <div class="topbar-title">Earth vs International Space Station — Comparative Bacterial Genome Analysis</div>
  <div class="progress-bar-wrap">
    <div class="progress-bar" id="progress-bar" style="width:{100/SLIDE_COUNT:.1f}%"></div>
  </div>
</div>

<div class="main">
  <nav class="sidebar">
    <h3>Story Sections</h3>
    <ul id="toc">
{toc_items}
    </ul>
  </nav>

  <div class="content" id="content">
{slide_html}
  </div>
</div>

<div class="nav-controls">
  <button class="btn btn-secondary" id="btn-prev" onclick="prevSlide()" disabled>← Previous</button>
  <button class="btn btn-primary"   id="btn-next" onclick="nextSlide()">Next →</button>
  <span class="nav-label" id="nav-label">Slide 1 of {SLIDE_COUNT}</span>
</div>

<script>
const SLIDE_COUNT = {SLIDE_COUNT};
const figData = {{
{fig_js_data}
}};
const slideKeys  = {json.dumps([s["fig_key"] for s in SLIDES])};
const tableKeys  = {json.dumps([s.get("table_key") or "" for s in SLIDES])};
const rendered = {{}};
let current = 0;

function applyDarkTheme(data) {{
  if (data.layout) {{
    data.layout.paper_bgcolor = '#161b22';
    data.layout.plot_bgcolor  = '#161b22';
    data.layout.font = data.layout.font || {{}};
    data.layout.font.color = '#c9d1d9';
    data.layout.autosize = true;
    if (data.layout.xaxis) data.layout.xaxis.gridcolor = '#21262d';
    if (data.layout.yaxis) data.layout.yaxis.gridcolor = '#21262d';
  }}
}}

function renderFig(idx) {{
  const key = slideKeys[idx];
  if (!rendered[key]) {{
    rendered[key] = true;
    const container = document.getElementById('fig-' + idx);
    if (container) {{
      const data = figData[key];
      applyDarkTheme(data);
      Plotly.newPlot(container, data.data, data.layout, {{responsive: true, displayModeBar: true}});
    }}
  }}
  // Render companion table if present
  const tkey = tableKeys[idx];
  if (tkey && !rendered[tkey]) {{
    rendered[tkey] = true;
    const tcontainer = document.getElementById('tab-' + idx);
    if (tcontainer) {{
      const tdata = figData[tkey];
      applyDarkTheme(tdata);
      Plotly.newPlot(tcontainer, tdata.data, tdata.layout, {{responsive: true, displayModeBar: false}});
    }}
  }}
}}

function goToSlide(idx) {{
  document.getElementById('slide-' + current).style.display = 'none';
  document.getElementById('toc-' + current).classList.remove('active');
  current = idx;
  document.getElementById('slide-' + current).style.display = 'flex';
  document.getElementById('toc-' + current).classList.add('active');
  renderFig(current);
  document.getElementById('btn-prev').disabled = (current === 0);
  document.getElementById('btn-next').disabled = (current === SLIDE_COUNT - 1);
  document.getElementById('btn-next').textContent = current === SLIDE_COUNT - 1 ? '✓ Done' : 'Next →';
  document.getElementById('nav-label').textContent = 'Slide ' + (current+1) + ' of ' + SLIDE_COUNT;
  document.getElementById('progress-bar').style.width = ((current+1)/SLIDE_COUNT*100).toFixed(1) + '%';
  // Scroll sidebar item into view
  document.getElementById('toc-' + current).scrollIntoView({{block:'nearest'}});
}}

function nextSlide() {{ if (current < SLIDE_COUNT-1) goToSlide(current+1); }}
function prevSlide() {{ if (current > 0) goToSlide(current-1); }}

// Keyboard navigation
document.addEventListener('keydown', e => {{
  if (e.key === 'ArrowRight' || e.key === 'ArrowDown') nextSlide();
  if (e.key === 'ArrowLeft'  || e.key === 'ArrowUp')   prevSlide();
}});

// Render first slide on load
renderFig(0);
</script>
</body>
</html>
"""

out_path = "figures/dashboard.html"
with open(out_path, "w", encoding="utf-8") as fh:
    fh.write(HTML)

print(f"\nDashboard written → {out_path}")
print(f"  Slides: {SLIDE_COUNT}")
print(f"  Figures: {len(figures)}")

# ── Export standalone figures (one HTML per slide, no companion tables) ───────
import os
slides_dir = "figures/slides"
os.makedirs(slides_dir, exist_ok=True)
for _slide in SLIDES:
    _fkey = _slide["fig_key"]
    if _fkey not in figures:
        continue
    _fname = os.path.join(slides_dir, f"{_slide['id']}.html")
    figures[_fkey].write_html(
        _fname,
        full_html=True,
        include_plotlyjs="cdn",
        config={"responsive": True},
    )
print(f"  Standalone slides → {slides_dir}/ ({len(SLIDES)} files)")
