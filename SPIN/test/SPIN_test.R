# ===================== 1. Install and load SPIN =====================
# remotes::install_github("Cui-GZLab/SPIN")
library(SPIN)
st_example = readRDS("data/SPIN_example_10000cells.rds")

# ===================== 2. Set parameters =====================
center_type = "NPC1"
target_type = "IPC"
k_use = 30
min_target = 1
n_niches_plot = 10

# ===================== 3. Extract coordinates =====================
position = st_example@meta.data[,c("x","y"),drop=FALSE]
print(head(position))
print(dim(position))

# ===================== 4. Select cells =====================
# gene=NULL selects cells by cell type only
center_ids = spin_select_cells(
  object=st_example,celltype_col="celltype",celltypes=center_type,gene=NULL
)
target_ids = spin_select_cells(
  object=st_example,celltype_col="celltype",celltypes=target_type,gene=NULL
)
cat("Center cells:",length(center_ids),"\n")
cat("Target cells:",length(target_ids),"\n")

stopifnot(
  length(center_ids)>0,
  length(target_ids)>0,
  all(center_ids %in% rownames(position)),
  all(target_ids %in% rownames(position))
)

# ===================== 5. Identify neighborhoods =====================
# k includes the center cell; min_target is the minimum target-neighbor count
spin_res = spin_find_niches(
  position=position,center_ids=center_ids,target_ids=target_ids,
  x="x",y="y",k=k_use,min_target=min_target
)
cat("\nNeighborhood radius:",spin_res$radius,"\n")
cat("Center cells:",nrow(spin_res$center_stats),"\n")
cat("Matching niches:",nrow(spin_res$niche_stats),"\n")
print(table(spin_res$center_stats$is_match))

# ===================== 6. Summarize results =====================
neighbor_counts = lengths(spin_res$neighbors)
cat("\nKth-neighbor distance distribution:\n")
print(summary(spin_res$kth_dist))
cat("Median kth-neighbor distance:",median(spin_res$kth_dist,na.rm=TRUE),"\n")
cat("\nNeighbor counts for all cells:\n")
print(summary(neighbor_counts))
cat("Cells with no neighbors:",sum(neighbor_counts==0),"\n")
cat("\nNeighbor counts for center cells:\n")
print(summary(spin_res$center_stats$neighbor_count))
cat("\nTarget-neighbor counts for center cells:\n")
print(summary(spin_res$center_stats$target_count))
print(head(spin_res$center_stats))
print(head(spin_res$niche_stats))
print(head(spin_res$membership))

# ===================== 7. Check results =====================
stopifnot(
  nrow(spin_res$center_stats)==length(center_ids),
  all(spin_res$niche_stats$target_count>=min_target),
  all(spin_res$niche_stats$total_cells==spin_res$niche_stats$neighbor_count+1)
)
cat("\nBasic result checks passed.\n")

# ===================== 8. Sample cells =====================
sample_res = spin_sample_proportion(
  all_ids=rownames(position),selected_ids=center_ids,
  fraction=0.8,n_iter=100,seed=123
)
print(head(sample_res))
print(summary(sample_res$proportion))

p_sample = ggplot2::ggplot(sample_res,ggplot2::aes(x="Center cells",y=proportion)) +
  ggplot2::geom_violin(fill="#91BFDB",color="black",alpha=0.8,trim=FALSE) +
  ggplot2::geom_boxplot(width=0.15,outlier.shape=NA,fill="white",linewidth=0.4) +
  ggplot2::geom_jitter(width=0.08,size=0.8,alpha=0.5,color="#3C5488") +
  ggplot2::theme_classic(base_size=12) +
  ggplot2::theme(
    axis.title.x=ggplot2::element_blank(),
    axis.text=ggplot2::element_text(size=12),
    axis.title.y=ggplot2::element_text(size=13),
    plot.title=ggplot2::element_text(size=14,face="bold",hjust=0.5)
  ) +
  ggplot2::labs(title=paste0(center_type," proportion across subsamples"),
                y="Cell proportion (%)")
print(p_sample)

# ===================== 9. Annotate cells =====================
cell_anno = setNames(rep("Other cells",nrow(position)),rownames(position))
cell_anno[center_ids] = center_type
cell_anno[target_ids] = target_type

cell_cols = c("Other cells"="#D9D9D9","NPC1"="#E64B35","IPC"="#00A087")

# ===================== 10. Plot neighborhoods =====================
niche_use = head(spin_res$niche_stats$niche_id,n_niches_plot)
p_spatial = spin_plot_niches(
  position=position,spin_res=spin_res,x="x",y="y",
  annotation=cell_anno,colors=cell_cols,niche_ids=niche_use,
  show_hull=TRUE,show_radius=TRUE,flip=FALSE,
  point_size=0.6,point_alpha=0.8
)
print(p_spatial)

# ===================== 11. Plot target-neighbor counts =====================
if(length(niche_use)>0){
  p_count = spin_plot_niche_counts(
    spin_res=spin_res,metric="target_count",niche_ids=niche_use
  )
  print(p_count)
}else{
  message("No matching niches were found.")
}
