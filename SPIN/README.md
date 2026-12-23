# SPIN: Spatial Neighborhood Analysis

SPIN is an R package for identifying and visualizing spatial neighborhoods
around selected cells in spatial transcriptomics data.

SPIN selects center and target cells based on cell type and optional gene
expression, identifies target cells around each center cell, and summarizes
and visualizes the resulting neighborhoods.

## Installation

```r
install.packages("remotes")
remotes::install_github("Cui-GZLab/SPIN")
library(SPIN)
```

## Input Data

The examples use a Seurat object named `st_obj`. Its metadata should contain
cell type annotations and spatial coordinates.

## 1. Select Center and Target Cells

Use `spin_select_cells()` to select cells by cell type and gene expression.

```r
# Center cells: g1-positive c1 cells
center_ids = spin_select_cells(
  object=st_obj,celltype_col="celltype",celltypes="c1",
  gene="g1",assay="RNA",slot="counts",threshold=0
)

# Target cells: g2-positive c2 cells
target_ids = spin_select_cells(
  object=st_obj,celltype_col="celltype",celltypes="c2",
  gene="g2",assay="RNA",slot="counts",threshold=0
)
```

Replace `c1`, `c2`, `g1`, and `g2` with the cell type labels and gene names
in your dataset. With `threshold=0`, cells with expression values greater
than zero are selected.

Set `gene=NULL` to select cells by cell type only:

For gene-based selection, the specified assay and slot must be accessible.
Seurat v5 objects with multiple counts layers may require additional
preparation before using `GetAssayData()`.

## 2. Repeated Cell Subsampling

Use `spin_sample_proportion()` to examine the proportion of selected cells
across repeated random subsamples.

```r
sample_res = spin_sample_proportion(
  all_ids=colnames(st_obj),selected_ids=center_ids,
  fraction=0.8,n_iter=100,seed=123
)

```

Here, 80% of all cells are sampled without replacement in each iteration.
The `proportion` column records the percentage of center cells in each
subsample.

## 3. Identify Spatial Neighborhoods

Extract spatial coordinates and use `spin_find_niches()` to identify
target cells around each center cell.

```r
# Extract coordinates
position = st_obj@meta.data[,c("x","y"),drop=FALSE]

# Identify neighborhoods
spin_res = spin_find_niches(
  position=position,center_ids=center_ids,target_ids=target_ids,
  x="x",y="y",k=30,min_target=1
)
```

By default, SPIN calculates a shared neighborhood radius from the median
distance to the `k`-th nearest point. The value of `k` includes the cell
itself. `min_target` specifies the minimum number of target neighbors
required for a matched neighborhood.

## 4. Inspect Results

The main output includes:

- `radius`: Neighborhood radius.
- `kth_dist`: Distances used to calculate the automatic radius.
- `neighbors`: Neighbor cell IDs.
- `center_stats`: Statistics for all center cells.
- `niche_stats`: Statistics for matched neighborhoods.
- `membership`: Cell membership in matched neighborhoods.


## 5. Visualize Results

Visualize the first five matched neighborhoods and their target cell counts.

```r
# Cell annotations and selected neighborhoods
cell_anno = setNames(
  as.character(st_obj@meta.data[rownames(position),"celltype"]),
  rownames(position)
)
niche_use = head(spin_res$niche_stats$niche_id,5)

# Spatial neighborhoods
p_spatial = spin_plot_niches(
  position=position,spin_res=spin_res,x="x",y="y",
  annotation=cell_anno,niche_ids=niche_use,
  show_hull=TRUE,show_radius=TRUE
)

# Target cell counts
p_count = spin_plot_niche_counts(
  spin_res=spin_res,metric="target_count",niche_ids=niche_use
)

p_spatial
p_count
```

The hull outlines neighborhood members, and the dashed circle shows the
search radius. For multiple sections, specify the `slice` to display and
select neighborhoods from that section.

