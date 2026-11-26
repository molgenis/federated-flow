# Federated Cytometry Example

A self-contained, database-free demonstration of federated learning applied to CyTOF (mass cytometry) data. Two institutions share only their SOM codebooks — never raw patient data — align their cluster spaces, and exchange only summary statistics to answer a shared biological question.

**Biological question:** Are there reproducible sex differences in immune cell composition across two independent CyTOF cohorts?

---

## Background

### CyTOF and Cell Populations

CyTOF (Cytometry by Time-Of-Flight) is a single-cell technology that measures 30–50 protein markers simultaneously on hundreds of thousands of individual immune cells per sample. Each cell yields a vector of marker intensities, which are clustered to identify immune populations:

- **CD4 T cells**: CD3+CD4+ — helper T cells, coordinate adaptive immunity
- **CD8 T cells**: CD3+CD8+ — cytotoxic T cells, kill infected/tumor cells
- **B cells**: CD19+ — produce antibodies
- **NK cells**: CD3−CD56+CD16+ — natural killer cells, innate immune defence
- **Monocytes**: CD14+ — innate myeloid cells, phagocytosis and antigen presentation
- **Tregs**: CD4+CD25+FoxP3+ — regulatory T cells, suppress autoimmunity

### The Privacy Problem

Clinical CyTOF datasets contain sensitive patient data. Even after removing names, cell-level expression matrices can be re-identified through rare cell populations or combined clinical covariates. Institutions cannot simply share raw FCS files or expression matrices.

**What institutions cannot share:**
- Raw FCS files
- Cell-level expression matrices
- Individual patient assignments

**What they can share:**
- Cluster centroids (SOM codebooks): 49–100 numbers per marker per institution
- Aggregated summaries: counts per cell type per sex (N per group)
- Panel definitions: which proteins were measured

### The Federated Approach

This example follows the **SOM-mediated federated learning** design:

```
Site A                          Central Server              Site B
------                          --------------              ------
Raw cells (private)                                    Raw cells (private)
  ↓                                                          ↓
Train SOM locally                                    Train SOM locally
  ↓                                                          ↓
Codebook (49 nodes × 8 markers) ──────────────────► Codebook (49 nodes × 8 markers)
                                       ↓
                              Align cluster spaces
                              (MNN batch correction)
                              Assign metaclusters
                                       ↓
Metacluster map ◄──────────────────────────────────────────────
  ↓                                                          ↓
Map cells → metaclusters                          Map cells → metaclusters
Compute N_male, N_female                          Compute N_male, N_female
per metacluster                                   per metacluster
  ↓                                                          ↓
Stats table ─────────────────► Meta-analysis ◄──────────────────
                                       ↓
                              Federated sex-difference
                              results (CSV)
```

The key insight: the central server **never sees individual cells**. It only receives cluster centroids (a compact summary of immunological phenotypes) and aggregated counts.

---

## File-by-File Walkthrough

### `00_generate_data.R` — Synthetic data generation

Creates two synthetic datasets with **known ground truth** sex differences embedded.

**Study A (Hospital A) — "Immunophenotyping cohort"**
- 20 donors (10 male, 10 female), ~40,000 cells each
- Markers: CD3, CD4, CD8, CD19, CD56, CD16, CD45, CD14
- Populations: CD4 T, CD8 T, B cells, NK cells, Monocytes

**Study B (Hospital B) — "Regulatory T cell study"**
- 20 donors (10 male, 10 female), ~35,000 cells each
- Markers: CD3, CD4, CD8, CD25, FoxP3, CD45, HLA-DR, CD38
- Populations: CD4 T, CD8 T, Tregs, Activated T, Plasmablasts

**Shared markers:** CD3, CD4, CD8, CD45 — these form the alignment backbone.

**Built-in sex differences (ground truth):**

| Cell type | Direction | Magnitude | Study |
|-----------|-----------|-----------|-------|
| Tregs | Females higher | ~40% more cells | B |
| NK cells | Males higher | ~25% more cells | A |
| CD4:CD8 ratio | Females higher | subtle | Both |
| Activated T | Males slightly higher | subtle | B |

Outputs: `data/site_A_cells.rds`, `data/site_A_metadata.csv`, `data/site_B_cells.rds`, `data/site_B_metadata.csv`

---

### `01_train_soms.R` — Local SOM training

Each site trains a Self-Organizing Map on its own data. A SOM organises cells onto a 2D grid where neighbouring nodes have similar marker profiles. The codebook (node centroids) captures the immunological landscape of the dataset in compact form.

**What stays local:**
- The full SOM object (includes cell-to-node assignments)
- The raw expression matrix

**What would cross the network:**
- `som$codes[[1]]` — a matrix of shape (n_nodes × n_markers)
- The panel definition (marker names)

Outputs: `data/site_A_som.rds`, `data/site_B_som.rds`

---

### `02_align_clusters.R` — Central server: cluster space alignment

The two codebooks are in different "coordinate systems" because:
1. The sites measured different marker panels
2. Batch effects (different machines, reagent lots, operators)

**Alignment strategy:**
1. Extract the **shared markers** (CD3, CD4, CD8, CD45) from each codebook
2. Apply **MNN batch correction** (`batchelor::mnnCorrect`) — this finds pairs of nearest-neighbour nodes that likely represent the same cell population across sites, then corrects for the offset between them
3. Concatenate corrected codebooks and run **hierarchical clustering** (Ward's method, k=10) to define metaclusters
4. Each SOM node gets a metacluster ID

The central server outputs only the node→metacluster mapping, not any corrected expression values.

Outputs: `results/cluster_alignment.rds`

---

### `03_local_statistics.R` — Per-site summary statistics (stays local)

Each site:
1. Receives the metacluster mapping from the central server
2. Maps every cell (via its SOM node assignment) to a metacluster
3. Counts cells per metacluster per sex
4. Computes mean marker expression per metacluster per sex

**What is shared:** Only aggregated tables — counts and means — per metacluster per sex. No individual cells, no donor-level data.

Outputs: `results/site_A_stats.rds`, `results/site_B_stats.rds`

---

### `04_aggregate_statistics.R` — Central server: meta-analysis

Pools the two stats tables:
- Weighted mean difference (female − male) per metacluster
- 95% confidence intervals via normal approximation
- Benjamini-Hochberg multiple testing correction
- Comparison to embedded ground truth

Outputs: `results/federated_results.csv`, printed summary table

---

### `05_visualize.R` — Figures

1. **UMAP of SOM codes** — before and after MNN correction, coloured by site
2. **Forest plot** — sex effect (female − male) per metacluster, with CIs
3. **Alluvial plot** — how Site A SOM nodes map through metaclusters to Site B nodes
4. **Heatmap** — metacluster phenotypes (marker means), annotated with detected sex effect
5. **Ground truth comparison** — detected vs simulated truth for the four seeded effects

---

## What Data Crosses the "Network"

| Data | Site A | Site B | Central Server | Notes |
|------|--------|--------|----------------|-------|
| Raw cells | ✓ local | ✓ local | ✗ never | ~800K cells per site |
| SOM codebook | computed | computed | ✓ receives | 49 × 8 or 49 × 8 numbers |
| Panel definition | known | known | ✓ receives | marker names only |
| Metacluster map | ✓ receives | ✓ receives | computed | 49 integers |
| Cell counts (sex×cluster) | ✓ local | ✓ local | ✓ receives | 10 × 2 numbers |
| Marker means (sex×cluster) | ✓ local | ✓ local | ✓ receives | 10 × 2 × n_markers |
| Final results | ✓ sees | ✓ sees | computed | 10 rows × 5 cols |

**Total data leaving each site:** ~200 numbers (the codebook) + ~200 aggregate statistics. For comparison, raw cells would be ~6.4 million numbers.

---

## How This Maps to `combineCytofSOM()` in FAIRflow

The `combineCytofSOM()` function in FAIRflow implements the core of step 02 for production use:

```r
# Production usage (requires DB connection):
result <- combineCytofSOM(
  analysisID_1 = "studyA_id",
  analysisID_2 = "studyB_id",
  k = 10,
  method = "joint"   # or "separate" for independent clustering + matching
)
```

This example replaces the DB-fetching parts with local `.rds` files, making it runnable anywhere.

The `method = "separate"` option in `combineCytofSOM()` performs independent clustering of each site's corrected codebook, then matches metaclusters by centroid proximity (greedy or Hungarian assignment). This is more appropriate when the two studies have substantially different panel compositions.

---

## Running the Example

```r
# Option 1: Run everything
source("run_all.R")

# Option 2: Step by step
source("00_generate_data.R")   # ~5 seconds
source("01_train_soms.R")      # ~10 seconds
source("02_align_clusters.R")  # ~3 seconds
source("03_local_statistics.R")
source("04_aggregate_statistics.R")
source("05_visualize.R")       # ~15 seconds (UMAP)
```

## Dependencies

```r
install.packages(c("kohonen", "ggplot2", "dplyr", "uwot", "ggalluvial"))
# Bioconductor:
BiocManager::install(c("batchelor", "SummarizedExperiment"))
```

No FAIRflow package, no database connection, no FCS files required.
