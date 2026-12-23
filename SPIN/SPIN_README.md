# SPIN: Spatial Neighborhood Analysis

This draft identifies target-cell neighbors around specified center cells. It describes spatial proximity; it does not perform a spatial enrichment or interaction significance test.

## Dependencies

```r
install.packages(c("RANN","dbscan","ggplot2"))
# SeuratObject is required only when filtering cells by gene expression.
# install.packages("SeuratObject")
source("SPIN_functions_v2.R")
```

The automatic radius uses exact RANN k-nearest-neighbor search. Fixed-radius neighbors use dbscan::frNN with approx=0; candidate distances are checked again against the original `0 < distance <= radius` rule. No full distance matrix is allocated, though a large radius or dense tissue may still produce many neighbors and use considerable memory.

## Inputs

`position` is a data frame with unique cell IDs as row names, numeric `x` and `y` coordinates, and optionally a slice column. Every cell ID in `center_ids` and `target_ids` must be present in `position`. Use common coordinate units and verify row names against the original data. The nearest-neighbor rule uses Euclidean distance and excludes any zero-distance pair, including distinct cells with identical coordinates.

## Select cells

```r
# All c1 cells, irrespective of gene expression
center_ids = spin_select_cells(st_obj,celltype_col="celltype",celltypes="c1")
# c2 cells with g2 counts > 0
target_ids = spin_select_cells(st_obj,celltype_col="celltype",celltypes="c2",gene="g2")
```

Replace c1, c2 and g2 with real labels. A gene expression threshold is applied strictly (`>`). `GetAssayData(...,slot=...)` requires an accessible assay slot; Seurat v5 assays with multiple counts layers may require joining or choosing a layer before use.

## Find niches

```r
position = st_obj@meta.data[,c("x","y","slice"),drop=FALSE]
spin_res = spin_find_niches(
  position=position,center_ids=center_ids,target_ids=target_ids,
  x="x",y="y",slice_col="slice",k=30,min_target=1
)
spin_res$radii
head(spin_res$center_stats)
head(spin_res$niche_stats)
head(spin_res$membership)
```

Omit `slice_col` for a single slice. With automatic radius, k includes the cell itself and must not exceed the cell count in any slice. The median k-th-point distance is computed separately in each slice, then multiplied by `radius_factor`. To use the same physical radius in all slices, set `radius=50` (units are the coordinates' units); k and radius_factor do not affect a fixed radius. `min_target` specifies the minimum number of target neighbors, not the number of cells including the center. Centers may also belong to target_ids, but a center is not counted as its own neighbor.

`radius` is a numeric scalar for one slice, and a named vector for multiple slices; `radii` is always a named vector. `neighbors` contains neighbors for all cells; `center_stats` contains all centers, while `niche_stats` and `membership` contain matching centers. A cell may belong to multiple niches. Niche IDs are assigned within a run and may change if center order or filtering changes.

## Plot

```r
# Annotation must be a named vector for every cell in position.
cell_anno = setNames(as.character(st_obj@meta.data[rownames(position),"celltype"]),rownames(position))
p = spin_plot_niches(position,spin_res,annotation=cell_anno,slice="S1",
                     niche_ids=NULL,show_hull=TRUE,show_radius=TRUE,point_alpha=0.5)
p_count = spin_plot_niche_counts(spin_res,slice="S1",metric="target_count")
p
p_count
```

For multi-slice results, choose `slice` explicitly in `spin_plot_niches`. `niche_ids` can select specific IDs. Colors, per-category transparency and sizes can be customized with named `colors`, `alpha_values` and `size_values` vectors. Dashed circles represent the search radius; convex hulls connect the outer niche members and are not segmentation boundaries. Hulls are skipped when there are too few non-collinear positions. For single-slice results `slice` may be omitted.

## Validation

```r
source("SPIN_checks.R")
```

The checks compare the optimized single-slice method against a small full distance matrix and exercise zero matches, boundary distances, duplicate coordinates, overlapping niches, multi-slice separation, and plot construction. Also compare against your original notebook on real data and evaluate performance on representative cell counts before publication. Automated checks do not validate biological assumptions or Seurat multi-layer compatibility. The included checks have not been run in the current environment because R was unavailable.

For packaging, place the functions in `R/`, declare `dbscan` and `RANN` in Imports and the conditional plotting/Seurat dependencies appropriately, generate documentation from the roxygen comments, provide example data and tests, and run `R CMD check`. This is a draft function file, not a completed package.
