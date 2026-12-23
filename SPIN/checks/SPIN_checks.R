# Run from the directory containing SPIN_functions_v2.R.
# install.packages(c("RANN","dbscan","ggplot2"))
source("SPIN_functions.R")
stopifnot(requireNamespace("RANN",quietly=TRUE),requireNamespace("dbscan",quietly=TRUE))

# Compare against the previous full distance matrix for a single slice.
set.seed(123)
pos = data.frame(x=runif(60),y=runif(60),row.names=paste0("cell",seq_len(60)))
centers = rownames(pos)[1:12]
targets = rownames(pos)[10:35]
result = spin_find_niches(pos,centers,targets,k=30)
d = as.matrix(stats::dist(pos[,c("x","y")]))
old_k = vapply(seq_len(nrow(pos)),function(i) sort(d[i,-i])[29],numeric(1))
old_r = median(old_k)
old_neighbors = lapply(seq_len(nrow(pos)),function(i) rownames(pos)[d[i,]>0 & d[i,]<=old_r])
names(old_neighbors) = rownames(pos)
stopifnot(isTRUE(all.equal(unname(result$kth_dist),old_k,tolerance=1e-10)))
stopifnot(isTRUE(all.equal(result$radius,old_r,tolerance=1e-10)))
stopifnot(identical(result$neighbors,old_neighbors))
old_count = vapply(centers,function(id) sum(old_neighbors[[id]] %in% targets),integer(1))
stopifnot(identical(result$center_stats$target_count,unname(old_count)))

# Exact radius boundary, duplicated coordinates, empty target and overlapping niches.
p = data.frame(x=c(0,1,1,2),y=c(0,0,0,0),row.names=c("a","b","c","d"))
r = spin_find_niches(p,c("a","d"),c("b","c"),radius=1,min_target=2)
stopifnot(identical(r$neighbors$a,c("b","c")))
stopifnot(!("c" %in% r$neighbors$b),nrow(r$niche_stats)==2)
stopifnot(sum(r$membership$cell_id=="b")==2)
empty = spin_find_niches(p,"a",character(0),radius=1)
stopifnot(!empty$center_stats$is_match,nrow(empty$niche_stats)==0,nrow(empty$membership)==0)
strict = spin_find_niches(p,"a",c("b","c"),radius=1,min_target=3)
stopifnot(!strict$center_stats$is_match)

# Separate slices even when coordinates overlap, including a singleton slice.
p2 = data.frame(x=c(0,1,0,1,0),y=0,slice=c("S1","S1","S2","S2","S3"),
                row.names=c("a1","b1","a2","b2","a3"))
r2 = spin_find_niches(p2,c("a1","a2","a3"),c("b1","b2"),radius=1,slice_col="slice")
stopifnot(identical(r2$neighbors$a1,"b1"),identical(r2$neighbors$a2,"b2"),
          length(r2$neighbors$a3)==0,nrow(r2$niche_stats)==2)
stopifnot(inherits(try(spin_find_niches(p2,"a1","b1",k=2,slice_col="slice"),silent=TRUE),"try-error"))

# Plot building exercises filtering, category aesthetics and radius circles.
if(requireNamespace("ggplot2",quietly=TRUE)){
  anno = setNames(c("A","B","A","B","A"),rownames(p2))
  spatial = spin_plot_niches(p2,r2,slice="S1",niche_ids="Niche1",annotation=anno,
    colors=c(A="red",B="blue"),alpha_values=c(A=1,B=0.3),size_values=c(A=1,B=0.5),show_radius=TRUE)
  heatmap = spin_plot_niche_counts(r2,slice="S1",metric="target_count")
  ggplot2::ggplot_build(spatial)
  ggplot2::ggplot_build(heatmap)
  stopifnot(inherits(try(spin_plot_niches(p2,r2),silent=TRUE),"try-error"))
}
cat("SPIN checks passed.\n")
