# SPIN: Spatial Neighborhood Analysis Functions
# Dependencies: RANN, dbscan; ggplot2 for plotting; SeuratObject for gene filtering.
# The row names of position must be unique cell IDs; multiple slices require a slice column.

#' Identify spatial neighborhoods
#' @param position Data frame with cell IDs as row names and numeric coordinates.
#' @param center_ids,target_ids Cell IDs of centers and targets.
#' @param x,y Coordinate column names, using the same units.
#' @param k Number of nearest points including self; used only for automatic radius.
#' @param radius NULL for a per-slice automatic radius, or one common numeric radius.
#' @param radius_factor Multiplier used for automatic radius only.
#' @param slice_col Optional column identifying independent sections.
#' @param min_target Minimum number of target neighbors required for a match.
#' @return A list with radius, radii, kth_dist, neighbors, center_stats, niche_stats,
#'   membership and cell_slice. Neighborhoods can overlap.
#' @details Automatic radius is median kth-point distance times radius_factor,
#'   calculated separately per slice. k includes self, matching RANN::nn2.
#'   Cells at identical coordinates are excluded from neighbors as in the original code.
#'   Exact radius results are filtered by 0 < distance <= radius. Large or dense
#'   neighborhoods can still require substantial memory.
#' @importFrom stats setNames
#' @export
spin_find_niches = function(position,center_ids,target_ids,x="x",y="y",k=30,
                            radius=NULL,radius_factor=1,slice_col=NULL,min_target=1){
  position = as.data.frame(position)
  ids = rownames(position)
  if(nrow(position)<2 || anyDuplicated(ids) || anyNA(ids) || any(!nzchar(ids)))
    stop("position must contain at least two cells with unique, non-missing row names.")
  if(length(x)!=1 || length(y)!=1 || is.na(x) || is.na(y) ||
     !all(c(x,y) %in% names(position)) || x==y)
    stop("Specify two distinct coordinate columns.")
  if(!is.numeric(position[[x]]) || !is.numeric(position[[y]]) ||
     any(!is.finite(position[[x]])) || any(!is.finite(position[[y]])))
    stop("Coordinates must be finite numeric values.")
  center_ids = unique(as.character(center_ids))
  target_ids = unique(as.character(target_ids))
  if(anyNA(center_ids) || anyNA(target_ids) || !all(c(center_ids,target_ids) %in% ids))
    stop("Center and target cell IDs must exist in position.")
  if(length(min_target)!=1 || !is.numeric(min_target) || !is.finite(min_target) ||
     min_target<1 || min_target!=floor(min_target))
    stop("min_target must be a positive integer.")
  if(length(radius_factor)!=1 || !is.numeric(radius_factor) || !is.finite(radius_factor) || radius_factor<=0)
    stop("radius_factor must be a positive finite number.")
  if(!is.null(radius) && (length(radius)!=1 || !is.numeric(radius) || !is.finite(radius) || radius<0))
    stop("radius must be NULL or a single non-negative finite number.")
  if(is.null(slice_col)){
    slices = rep("all",length(ids))
  }else{
    if(length(slice_col)!=1 || is.na(slice_col) || !slice_col %in% names(position))
      stop("slice_col must be the name of a column in position.")
    slices = as.character(position[[slice_col]])
    if(anyNA(slices) || any(!nzchar(slices))) stop("Slice labels must be non-missing and non-empty.")
  }
  names(slices) = ids
  groups = split(seq_along(ids),factor(slices,levels=unique(slices)))
  if(is.null(radius) && (length(k)!=1 || !is.numeric(k) || !is.finite(k) ||
                         k!=floor(k) || k<2 || any(lengths(groups)<k)))
    stop("For automatic radius, k must be an integer from 2 to the smallest slice size, including self.")
  if(!requireNamespace("dbscan",quietly=TRUE)) stop("Install the dbscan package to search radius neighbors.")
  if(is.null(radius) && !requireNamespace("RANN",quietly=TRUE))
    stop("Install the RANN package to calculate the automatic radius.")

  coords = as.matrix(position[,c(x,y),drop=FALSE])
  neighbors = setNames(vector("list",length(ids)),ids)
  kth_dist = if(is.null(radius)) setNames(rep(NA_real_,length(ids)),ids) else NULL
  radii = setNames(numeric(length(groups)),names(groups))
  for(s in names(groups)){
    index = groups[[s]]
    xy = coords[index,,drop=FALSE]
    if(is.null(radius)){
      nn = RANN::nn2(data=xy,k=as.integer(k),eps=0)
      kth_dist[index] = nn$nn.dists[,k]
      r = stats::median(kth_dist[index])*radius_factor
    }else r = radius
    radii[s] = r
    if(r==0 || length(index)==1L){
      neighbors[index] = rep(list(character(0)),length(index))
      next
    }
    # Slightly expand candidate radius, then use exact distances and the original <= rule.
    search_r = r + max(abs(r)*1e-12,.Machine$double.eps)
    if(!is.finite(search_r)) stop("The search radius is too large.")
    found = dbscan::frNN(xy,eps=search_r,sort=FALSE,approx=0)
    for(j in seq_along(index)){
      cand = found$id[[j]]
      if(!length(cand)){
        neighbors[[index[j]]] = character(0)
        next
      }
      delta = sweep(xy[cand,,drop=FALSE],2,xy[j,],"-")
      distances = sqrt(rowSums(delta^2))
      cand = sort(cand[distances>0 & distances<=r])
      neighbors[[index[j]]] = ids[index[cand]]
    }
  }
  if(any(radii==0)) warning("At least one slice has radius zero and therefore no neighbors.")
  target_count = vapply(center_ids,function(id) sum(neighbors[[id]] %in% target_ids),integer(1))
  center_stats = data.frame(
    center_cell=center_ids,target_count=unname(target_count),
    neighbor_count=unname(lengths(neighbors[center_ids])),
    is_match=unname(target_count>=min_target),slice=unname(slices[center_ids]),
    stringsAsFactors=FALSE
  )
  niche_stats = center_stats[center_stats$is_match,,drop=FALSE]
  niche_stats$niche_id = if(nrow(niche_stats)) paste0("Niche",seq_len(nrow(niche_stats))) else character(0)
  niche_stats$total_cells = niche_stats$neighbor_count+1L
  members = lapply(seq_len(nrow(niche_stats)),function(i){
    id = niche_stats$center_cell[i]
    cells = c(id,neighbors[[id]])
    data.frame(niche_id=rep(niche_stats$niche_id[i],length(cells)),
      center_cell=rep(id,length(cells)),cell_id=cells,is_center=cells==id,
      is_target=cells %in% target_ids,slice=rep(niche_stats$slice[i],length(cells)),
      stringsAsFactors=FALSE)
  })
  membership = if(length(members)) do.call(rbind,members) else data.frame(
    niche_id=character(),center_cell=character(),cell_id=character(),
    is_center=logical(),is_target=logical(),slice=character(),stringsAsFactors=FALSE)
  rownames(membership) = NULL
  list(radius=if(length(radii)==1L) unname(radii) else radii,radii=radii,
       kth_dist=kth_dist,neighbors=neighbors,center_stats=center_stats,
       niche_stats=niche_stats,membership=membership,cell_slice=slices)
}

#' Select Seurat cells by cell type and optional gene expression
#' @param object A Seurat object.
#' @param celltype_col,celltypes Metadata column and selected cell type labels.
#' @param gene Gene name, or NULL to select by cell type only.
#' @param assay,slot Assay and expression slot used when gene is supplied.
#' @param threshold Expression must be strictly greater than this value.
#' @return Character vector of cell IDs.
#' @export
spin_select_cells = function(object,celltype_col,celltypes,gene=NULL,assay="RNA",
                             slot="counts",threshold=0){
  meta = object[[]]
  if(length(celltype_col)!=1 || is.na(celltype_col) || !celltype_col %in% colnames(meta))
    stop("Cell type column not found.")
  ids = rownames(meta)[!is.na(meta[[celltype_col]]) & meta[[celltype_col]] %in% celltypes]
  if(is.null(gene)) return(ids)
  if(length(gene)!=1 || is.na(gene) || !nzchar(gene)) stop("Provide one gene name or NULL.")
  if(length(threshold)!=1 || !is.numeric(threshold) || !is.finite(threshold))
    stop("threshold must be a finite number.")
  if(!requireNamespace("SeuratObject",quietly=TRUE)) stop("Install SeuratObject for gene filtering.")
  mat = SeuratObject::GetAssayData(object=object,assay=assay,slot=slot)
  if(!gene %in% rownames(mat)) stop("Gene not found: ",gene)
  ids = intersect(ids,colnames(mat))
  if(!length(ids)) return(character(0))
  values = as.numeric(mat[gene,ids,drop=TRUE])
  ids[!is.na(values) & values>threshold]
}

#' Repeatedly sample cells and summarize selected-cell percentages
#' @param all_ids Unique cell IDs.
#' @param selected_ids IDs to count.
#' @param fraction,n_iter,seed Sampling fraction, iterations and seed.
#' @return A data frame of sampled-cell percentages, not a spatial enrichment test.
#' @export
spin_sample_proportion = function(all_ids,selected_ids,fraction=0.8,n_iter=100,seed=123){
  all_ids = as.character(all_ids)
  if(!length(all_ids) || anyNA(all_ids) || anyDuplicated(all_ids))
    stop("all_ids must be non-empty, unique, and contain no missing values.")
  if(anyNA(selected_ids) || !all(selected_ids %in% all_ids))
    stop("selected_ids must be present in all_ids.")
  if(length(fraction)!=1 || !is.finite(fraction) || fraction<=0 || fraction>1)
    stop("fraction must be in (0,1].")
  if(length(n_iter)!=1 || !is.finite(n_iter) || n_iter<1 || n_iter!=floor(n_iter))
    stop("n_iter must be a positive integer.")
  size = round(length(all_ids)*fraction)
  if(size<1) stop("The sample size is zero.")
  set.seed(seed)
  counts = replicate(n_iter,sum(sample(all_ids,size=size,replace=FALSE) %in% selected_ids))
  data.frame(iteration=seq_len(n_iter),total_sampled=size,
             matching_cells=counts,proportion=100*counts/size)
}

#' Plot one slice with optional niche hulls and search-radius circles
#' @param position The coordinate table used for spin_find_niches.
#' @param spin_res Result from spin_find_niches.
#' @param x,y Coordinate column names; use the same columns as the analysis.
#' @param annotation Named cell annotations; NULL labels every cell as Other cells.
#' @param colors,alpha_values,size_values Named category aesthetics, or NULL.
#' @param flip Swap coordinate axes.
#' @param point_size,point_alpha Default point size and opacity.
#' @param boundary_color,boundary_width Hull appearance.
#' @param slice Slice to plot; required for a multi-slice result.
#' @param niche_ids Niche IDs to display; NULL displays all matching niches in the slice.
#' @param show_hull,show_radius Whether to draw hulls and/or search-radius circles.
#' @return A ggplot object. Hulls describe members, not segmentation boundaries.
#' @export
spin_plot_niches = function(position,spin_res,x="x",y="y",annotation=NULL,colors=NULL,
                            flip=TRUE,point_size=0.6,boundary_color="red",boundary_width=0.4,
                            slice=NULL,niche_ids=NULL,show_hull=TRUE,show_radius=FALSE,
                            point_alpha=1,alpha_values=NULL,size_values=NULL){
  if(!requireNamespace("ggplot2",quietly=TRUE)) stop("Install ggplot2 for plotting.")
  position = as.data.frame(position)
  ids = rownames(position)
  if(anyDuplicated(ids) || anyNA(ids) || any(!nzchar(ids)) ||
     length(x)!=1 || length(y)!=1 || is.na(x) || is.na(y) ||
     !all(c(x,y) %in% names(position)) || x==y)
    stop("position must have unique cell IDs and two distinct coordinate columns.")
  if(!is.numeric(position[[x]]) || !is.numeric(position[[y]]) ||
     any(!is.finite(position[[x]])) || any(!is.finite(position[[y]])))
    stop("Coordinates must be finite numeric values.")
  cell_slice = spin_res$cell_slice
  if(is.null(cell_slice) || is.null(names(cell_slice)) || anyDuplicated(names(cell_slice)) ||
     !setequal(ids,names(cell_slice))) stop("position must contain exactly the cells used in spin_find_niches.")
  cell_slice = cell_slice[ids]
  slices = unique(as.character(cell_slice))
  if(is.null(slice)){
    if(length(slices)>1) stop("Specify slice when the result contains multiple slices.")
    slice = slices[1]
  }
  if(length(slice)!=1 || is.na(slice) || !slice %in% slices) stop("slice not found in spin_res.")
  if(is.null(annotation)) annotation = setNames(rep("Other cells",length(ids)),ids)
  if(is.null(names(annotation)) || anyDuplicated(names(annotation)) || !all(ids %in% names(annotation)))
    stop("annotation must be named and contain every input cell ID exactly once.")
  annotation = as.character(annotation[ids])
  if(anyNA(annotation)) stop("annotation cannot contain missing values.")
  if(length(point_alpha)!=1 || !is.numeric(point_alpha) || !is.finite(point_alpha) || point_alpha<0 || point_alpha>1)
    stop("point_alpha must be in [0,1].")
  membership = spin_res$membership
  stats = spin_res$niche_stats
  if(is.null(membership) || is.null(stats) || !all(c("niche_id","cell_id","slice") %in% names(membership)))
    stop("spin_res must contain valid niche statistics and membership.")
  available = as.character(stats$niche_id[stats$slice==slice])
  if(is.null(niche_ids)) niche_ids = available else{
    niche_ids = unique(as.character(niche_ids))
    if(anyNA(niche_ids) || !all(niche_ids %in% available)) stop("Each requested niche_id must belong to the selected slice.")
  }
  take = as.character(cell_slice)==slice
  plot_df = data.frame(cell_id=ids[take],coord_x=position[[x]][take],
                       coord_y=position[[y]][take],annotation=annotation[take],stringsAsFactors=FALSE)
  for(aesthetic in list(colors=colors,alpha_values=alpha_values,size_values=size_values)){
    if(!is.null(aesthetic) && (is.null(names(aesthetic)) || !all(unique(plot_df$annotation) %in% names(aesthetic))))
      stop("Named aesthetics must cover all annotation categories in the selected slice.")
  }
  if(isTRUE(flip)){
    tmp = plot_df$coord_x
    plot_df$coord_x = plot_df$coord_y
    plot_df$coord_y = tmp
  }
  membership = membership[membership$slice==slice & membership$niche_id %in% niche_ids,,drop=FALSE]
  # Overlapping memberships are preserved when building each hull.
  hulls = if(isTRUE(show_hull)) lapply(split(membership,membership$niche_id),function(m){
    idx = match(unique(m$cell_id),plot_df$cell_id)
    if(anyNA(idx)) stop("A niche member is missing from the selected slice.")
    xy = unique(plot_df[idx,c("coord_x","coord_y"),drop=FALSE])
    if(nrow(xy)<3L) return(NULL)
    h = grDevices::chull(xy$coord_x,xy$coord_y)
    if(length(h)<3L) return(NULL)
    xy = xy[h,,drop=FALSE]
    xy$niche_id = m$niche_id[1]
    xy
  }) else list()
  hulls = Filter(Negate(is.null),hulls)
  p = ggplot2::ggplot(plot_df,ggplot2::aes(x=coord_x,y=coord_y))
  point_mapping = if(!is.null(alpha_values) && !is.null(size_values)){
    ggplot2::aes(color=annotation,alpha=annotation,size=annotation)
  }else if(!is.null(alpha_values)){
    ggplot2::aes(color=annotation,alpha=annotation)
  }else if(!is.null(size_values)){
    ggplot2::aes(color=annotation,size=annotation)
  }else ggplot2::aes(color=annotation)
  point_args = list(mapping=point_mapping)
  if(is.null(alpha_values)) point_args$alpha = point_alpha
  if(is.null(size_values)) point_args$size = point_size
  p = p + do.call(ggplot2::geom_point,point_args) + ggplot2::coord_equal() +
    ggplot2::theme_minimal(base_size=12) +
    ggplot2::theme(panel.grid=ggplot2::element_blank(),
                   panel.border=ggplot2::element_rect(color="black",fill=NA)) +
    ggplot2::labs(title=paste("Spatial distribution of niches:",slice),color="Cell type",
                  x=if(isTRUE(flip)) y else x,y=if(isTRUE(flip)) x else y)
  if(length(hulls)) p = p + ggplot2::geom_polygon(
    data=do.call(rbind,hulls),ggplot2::aes(x=coord_x,y=coord_y,group=niche_id),
    inherit.aes=FALSE,fill=NA,color=boundary_color,linewidth=boundary_width)
  if(isTRUE(show_radius) && length(niche_ids)){
    selected = stats[stats$niche_id %in% niche_ids,,drop=FALSE]
    idx = match(selected$center_cell,plot_df$cell_id)
    if(anyNA(idx)) stop("A niche center is missing from the selected slice.")
    r = unname(spin_res$radii[slice])
    if(length(r)!=1 || is.na(r)) stop("Radius for the selected slice is missing.")
    angle = seq(0,2*pi,length.out=101)
    circles = do.call(rbind,lapply(seq_len(nrow(selected)),function(i){
      data.frame(niche_id=selected$niche_id[i],
        coord_x=plot_df$coord_x[idx[i]]+r*cos(angle),
        coord_y=plot_df$coord_y[idx[i]]+r*sin(angle))
    }))
    p = p + ggplot2::geom_path(data=circles,
      ggplot2::aes(x=coord_x,y=coord_y,group=niche_id),inherit.aes=FALSE,
      color=boundary_color,linetype="dashed",linewidth=boundary_width)
  }
  if(!is.null(colors)) p = p + ggplot2::scale_color_manual(values=colors)
  if(!is.null(alpha_values)) p = p + ggplot2::scale_alpha_manual(values=alpha_values,guide="none")
  if(!is.null(size_values)) p = p + ggplot2::scale_size_manual(values=size_values,guide="none")
  p
}

#' Plot a selected numeric niche statistic as a heatmap
#' @param spin_res Result from spin_find_niches.
#' @param metric Numeric column of niche_stats, e.g. total_cells or target_count.
#' @param fill_option Viridis palette option.
#' @param slice,niche_ids Optional slice and niche filters.
#' @return A ggplot object.
#' @export
spin_plot_niche_counts = function(spin_res,metric="total_cells",fill_option="magma",
                                  slice=NULL,niche_ids=NULL){
  if(!requireNamespace("ggplot2",quietly=TRUE)) stop("Install ggplot2 for plotting.")
  df = spin_res$niche_stats
  if(is.null(df) || !all(c("niche_id","slice",metric) %in% names(df)))
    stop("niche_stats or the requested metric is missing.")
  if(!is.null(slice)){
    if(length(slice)!=1 || is.na(slice) || !slice %in% names(spin_res$radii)) stop("slice not found in spin_res.")
    df = df[df$slice==slice,,drop=FALSE]
  }
  if(!is.null(niche_ids)){
    if(anyNA(niche_ids) || !all(niche_ids %in% df$niche_id)) stop("Requested niche_ids are not available in the selected data.")
    df = df[df$niche_id %in% niche_ids,,drop=FALSE]
  }
  if(!nrow(df)) stop("No matching niches are available to plot.")
  if(!is.numeric(df[[metric]]) || any(!is.finite(df[[metric]])))
    stop("The requested metric must contain finite numeric values.")
  df$plot_value = df[[metric]]
  df$niche_id = factor(df$niche_id,levels=rev(as.character(df$niche_id)))
  ggplot2::ggplot(df,ggplot2::aes(x=1,y=niche_id,fill=plot_value)) +
    ggplot2::geom_tile(color="white") + ggplot2::scale_fill_viridis_c(option=fill_option) +
    ggplot2::theme_minimal(base_size=9) +
    ggplot2::theme(panel.grid=ggplot2::element_blank(),axis.title=ggplot2::element_blank(),
                   axis.text.x=ggplot2::element_blank(),legend.position="bottom") +
    ggplot2::labs(fill=metric)
}
