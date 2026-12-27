#' Benchmark heatmaps (ComplexHeatmap): rankHeatmap(e) and tHeatmap(e). Both return an (undrawn) Heatmap
#' object, so that e.g.  `draw(rankHeatmap(e, f) %v% tHeatmap(e, f), merge_legend=TRUE)`  works
#' (the columns are in the same order in both).
#'
#' `e`: long data.frame as in results_all_long.csv (set, motifset, dataset, cell, truth, method, rank,
#' t, FDR, expected). Averaged across motifsets: rank = expm1(mean(log1p(rank))), t = mean(t), FDR = max(FDR).
#' `depth_file`: optional footprint_depths.csv (tab-separated; columns tf, depth).
#' `annotate`: whether to add the column annotations (expected sign, footprint depth) and the row
#' annotation (% of datasets where the sign of t agrees with the expected one; NA expectations ignored).
#' Stars = FDR < 0.05. Columns: ordered by set, then by mean log-rank (identical in both functions).

suppressPackageStartupMessages({ library(ComplexHeatmap); library(grid); library(dplyr) })

# average across motifsets, add footprint depth and sign agreement, set the common column order
.bmPrep <- function(e, depth_file=NULL){
  e <- as.data.frame(e)
  if(!"cell" %in% colnames(e)) e$cell <- NA
  if(is.null(e$expected)) e$expected <- NA
  e$expected[e$expected %in% "unclear"] <- NA
  if(any(!is.finite(e$t))){ warning(sum(!is.finite(e$t)), " non-finite t-value(s) set to NA"); e$t[!is.finite(e$t)] <- NA }
  e$set <- factor(e$set, if(is.factor(e$set)) levels(e$set) else unique(e$set))
  e$key <- paste(e$set, e$dataset, e$cell)
  d <- e |> group_by(key, set, dataset, method) |>
    summarise(rank=expm1(mean(log1p(rank))), t=mean(t, na.rm=TRUE), FDR=max(FDR),
              expected=expected[1], truth=truth[1], .groups="drop") |> as.data.frame()
  d$t[is.nan(d$t)] <- NA
  d$agree <- ifelse(is.na(d$expected), NA, (d$t > 0 & d$expected=="increase") | (d$t < 0 & d$expected=="decrease"))
  d$depth <- NA_real_
  if(!is.null(depth_file)){   # mean depth over the TF(s) of the dataset
    fp <- read.delim(depth_file); dep <- setNames(fp$depth, toupper(fp$tf))
    dd <- sapply(tapply(d$truth, d$key, `[`, 1), function(x) mean(dep[toupper(trimws(strsplit(x, ",")[[1]]))], na.rm=TRUE))
    d$depth <- ifelse(is.nan(dd[d$key]), NA, dd[d$key])
  }
  ko <- d |> group_by(set, key) |> summarise(s=mean(log(rank)), .groups="drop") |> arrange(set, s)
  d$key <- factor(d$key, ko$key)
  d$method <- factor(d$method)
  d
}

#' Rank heatmap (log colour scale). Rows: methods sorted by mean+median log-rank (best on top).
rankHeatmap <- function(e, depth_file=NULL, annotate=TRUE,
                        colfn=viridisLite::viridis(5, direction=1), ...){  # altern: turbo
  d <- .bmPrep(e, depth_file)
  M <- log1p(tapply(d$rank, list(d$method, d$key), `[`, 1))
  FDR <- tapply(d$FDR, list(d$method, d$key), `[`, 1)
  o <- order(rowMeans(M, na.rm=TRUE))
  M <- M[o,]; FDR <- FDR[o,]
  
  meta <- d[match(colnames(M), d$key), ]
  ha <- ra <- NULL
  if(annotate){
    ha <- .getHmColAnno(meta)
    ag <- tapply(d$agree, d$method, mean, na.rm=TRUE)[rownames(M)]
    ra <- rowAnnotation(`sign\nagreement`=anno_text(sprintf("%.0f%%", 100*ag), just="left", location=0,
                                                    gp=gpar(fontsize=8), width=unit(1,"cm")), annotation_name_gp=gpar(fontsize=8))
  }
  br <- c(1,10,50,250,1000)
  Heatmap(M, name="rank", col=circlize::colorRamp2(log1p(br), colfn),
          heatmap_legend_param=list(at=log1p(br), labels=br),
          na_col="grey95", cluster_rows=FALSE, cluster_columns=FALSE,
          column_split=meta$set, column_labels=meta$dataset, border=TRUE,
          column_title_gp=gpar(fontsize=9), column_names_gp=gpar(fontsize=6),
          row_names_side="left", row_names_gp=gpar(fontsize=8),
          top_annotation=ha, right_annotation=ra, ...,
          cell_fun=function(j, i, x, y, width, height, fill)
            if(!is.na(FDR[i,j]) && FDR[i,j] < 0.05) grid.text("*", x, y, gp=gpar(fontsize=8)))
}


.getHmColAnno <- function(meta){
  anns <- list(expected=ifelse(is.na(meta$expected), "NA", meta$expected))
  cols <- list(expected=c(increase="#D55E00", decrease="#0072B2", `NA`="grey90"))
  al <- c("expected direction")
  alp <- list(expected=list(at=c("increase","decrease","NA"), title="expected\ndirection"))
  if(!all(is.na(meta$depth))){
    anns$depth <- meta$depth
    cols$depth <- circlize::colorRamp2(range(meta$depth, na.rm=TRUE), c("white","#2E7D32"))
    al <- c(al, "footprint depth")
    alp$depth <- list(title="footprint\ndepth")
  }else{
    al <- al[1]
    alp <- alp[1]
  }
  do.call(HeatmapAnnotation, c(anns, list(col=cols, na_col="grey90", simple_anno_size=unit(4,"mm"),
                                          annotation_name_side="left", annotation_name_gp=gpar(fontsize=8),
                                          annotation_label=al, annotation_legend_param=alp)))
}

#' t-value heatmap (t z-scored within dataset). Rows: methods sorted by decreasing mean+median of the t-values
#' after inverting them when a decrease is expected (and abs() when the expectation is NA).
#' @param orient_fill if TRUE, the colours show these oriented t-values instead of the raw signed ones.
tHeatmap <- function(e, depth_file=NULL, annotate=TRUE, orient_fill=TRUE){
  d <- .bmPrep(e, depth_file)
  #z <- function(x) if(sum(!is.na(x)) < 2 || sd(x, na.rm=TRUE)==0) rep(0, length(x)) else (x-mean(x, na.rm=TRUE))/sd(x, na.rm=TRUE)
  z <- function(x) x/(1+mean(abs(x), na.rm=TRUE))
  d$ot <- ifelse(is.na(d$expected), abs(d$t), ifelse(d$expected=="decrease", -d$t, d$t))   # oriented t
  d <- d |> group_by(key) |> mutate(z=z(t), oz=z(ot)) |> ungroup() |> as.data.frame()
  OZ <- tapply(d$oz, list(d$method, d$key), `[`, 1)
  M <- if(orient_fill) OZ else tapply(d$z, list(d$method, d$key), `[`, 1)
  FDR <- tapply(d$FDR, list(d$method, d$key), `[`, 1)
  o <- order(-(rowMeans(OZ, na.rm=TRUE)))
  M <- M[o,]; FDR <- FDR[o,]
  
  meta <- d[match(colnames(M), d$key), ]
  ha <- ra <- NULL
  if(annotate){
    ha <- .getHmColAnno(meta)
    ag <- tapply(d$agree, d$method, mean, na.rm=TRUE)[rownames(M)]
    ra <- rowAnnotation(`sign\nagreement`=anno_text(sprintf("%.0f%%", 100*ag), just="left", location=0,
                                                    gp=gpar(fontsize=8), width=unit(1,"cm")),
                        annotation_name_gp=gpar(fontsize=8))
  }
  lim <- quantile(abs(M), .99, na.rm=TRUE)
  Heatmap(M, name=if(orient_fill) "oriented t\n(scaled)" else "t-value\n(scaled)",
          col=circlize::colorRamp2(c(-lim, 0, lim), c("#2166ac","white","#b2182b")),
          na_col="grey95", cluster_rows=FALSE, cluster_columns=FALSE,
          column_split=meta$set, column_labels=meta$dataset, border=TRUE,
          column_title_gp=gpar(fontsize=9), column_names_gp=gpar(fontsize=6),
          row_names_side="left", row_names_gp=gpar(fontsize=8),
          top_annotation=ha, right_annotation=ra,
          cell_fun=function(j, i, x, y, width, height, fill)
            if(!is.na(FDR[i,j]) && FDR[i,j] < 0.05) grid.text("*", x, y, gp=gpar(fontsize=8)))
}




#' Pairwise "competition" heatmap: how often does each method beat each other one?
#'
#' One heatmap per `set`, all in the same method order (best overall win proportion first).
#' Cell (row a, column b): printed number = # of benchmarks where `a` ranks strictly better than `b`;
#' colour = the same as a proportion of the benchmarks where both were run.
#' Right-hand barplots: summed win proportion (stacked by set) and overall win proportion
#' (# comparisons won / # comparisons made, pooled over opponents, benchmarks and sets).
#'
#' @param e data.frame with columns set, motifset, dataset, method, rank (optional: cell).
#'   One benchmark ("unit") = one set/motifset/dataset(/cell) combination.
#' @param cap ranks are censored at this value, so that two methods both at or beyond it tie
#'   (ties count as a win for neither).
#' @param min_shared cells (pairs of methods) with fewer shared benchmarks within a set are left blank.
#' @param set_col optional named colour vector (names = sets) for the stacked barplot.
#' @param title_fun function turning set labels into heatmap titles (default: first line of the label,
#'   to keep titles short; the legend uses the full label).
#' @return (invisibly) a list with the matrices W (wins), N (shared benchmarks), P (proportions),
#'   per set, and the overall win proportion.
winHeatmap <- function(e, cap=70, min_shared=5, set_col=NULL, inclSum=FALSE,
                       title_fun=function(x) sub("\n.*", "", x)){
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(grid) })
  stopifnot(all(c("set","motifset","dataset","method","rank") %in% colnames(e)))
  e$set <- factor(e$set)         # keeps level order if already a factor
  e$method <- factor(e$method)
  ms <- levels(e$method)
  sets <- levels(e$set)
  e$unit <- do.call(paste, e[, intersect(c("set","motifset","dataset","cell"), colnames(e)), drop=FALSE])
  e$rank <- pmin(e$rank, cap)    # censor
  
  # wins (W) and number of shared benchmarks (N) for every ordered pair of methods
  pairwise <- function(d){
    R <- tapply(d$rank, list(d$unit, d$method), function(x) x[1])   # benchmarks x methods (NA = not run)
    W <- N <- matrix(NA_real_, length(ms), length(ms), dimnames=list(ms, ms))
    for(a in ms) for(b in ms) if(a != b){
      ok <- !is.na(R[,a]) & !is.na(R[,b])
      N[a,b] <- sum(ok)
      W[a,b] <- sum(R[ok,a] < R[ok,b])
    }
    list(W=W, N=N)
  }
  res <- lapply(setNames(sets, sets), function(s) pairwise(e[e$set==s,,drop=FALSE]))
  
  # overall win proportion, pooled over all sets/opponents (not penalised by missing benchmarks)
  z <- function(m) replace(m, is.na(m), 0)
  Wtot <- Reduce(`+`, lapply(res, function(r) z(r$W)))
  Ntot <- Reduce(`+`, lapply(res, function(r) z(r$N)))
  ow <- rowSums(Wtot) / rowSums(Ntot)
  oo <- ms[order(ow, decreasing=TRUE, na.last=TRUE)]   # common order of rows and columns
  ow <- ow[oo]; ow[is.na(ow)] <- 0
  
  # per-set matrices, reordered; blank out pairs with too few shared benchmarks
  W <- lapply(res, function(r) r$W[oo,oo]); N <- lapply(res, function(r) r$N[oo,oo])
  P <- Map(function(w, n){ p <- w/n; p[is.na(n) | n < min_shared] <- NA; p }, W, N)
  summed <- sapply(P, rowSums, na.rm=TRUE)   # methods x sets
  
  if(is.null(set_col)){
    set_col <- if(length(sets) <= 5) c("#3B7EA1","#E0A030","#6BAA75","#B07AA1","#9C755F")[seq_along(sets)] else hcl.colors(length(sets), "Set 2")
    names(set_col) <- sets
  }
  #colf <- circlize::colorRamp2(c(0, .35, .8), c("#2166ac","white","#b2182b"))
  colf <- viridis::viridis(101)
  
  hlp <- list(title="Proportion of times the\nrow is better than the column",
              legend_direction="horizontal", title_position="lefttop")
  
  # one heatmap per set (lapply gives each its own environment, so cell_fun sees the right matrices)
  hs <- lapply(seq_along(sets), function(k){
    p <- P[[k]]; w <- W[[k]]
    Heatmap(p, name="P(row better)", col=colf, na_col="grey95",
            cluster_rows=FALSE, cluster_columns=FALSE, #width=unit(5.8, "cm"),
            column_title=title_fun(sets[k]), column_title_gp=gpar(fontsize=10),
            column_names_side="bottom", column_names_rot=45, column_names_gp=gpar(fontsize=8),
            show_row_names=(k==1), row_names_side="left", row_names_gp=gpar(fontsize=9),
            show_heatmap_legend=(k==1), heatmap_legend_param=hlp,
            cell_fun=function(j, i, x, y, width, height, fill){
              if(!is.na(p[i,j])) grid.text(w[i,j], x, y, gp=gpar(fontsize=6))
            })
  })
  hl <- Reduce(`+`, hs)
  if(inclSum) ha  <- rowAnnotation(`summed win\nproportion`=anno_barplot(summed, width=unit(1.5,"cm"),
                                                              gp=gpar(fill=set_col, col=NA), border=FALSE, extend=0.05),
                                   annotation_name_gp = gpar(fontsize=9))
  ha2 <- rowAnnotation(`overall win\nproportion`=anno_barplot(ow, width=unit(ifelse(inclSum,1.5,2),"cm"), 
                                                              gp=gpar(fill="#B5533C", col=NA), border=FALSE, extend=0.05),
                       annotation_name_gp = gpar(fontsize=9))
  if(inclSum){hl <- hl + ha
    draw(hl + ha + ha2, ht_gap=unit(4, "mm"),
         heatmap_legend_side="bottom", annotation_legend_side="bottom",
         annotation_legend_list=list(Legend(labels=gsub("\n", " ", sets), legend_gp=gpar(fill=set_col),
                                            title="set", direction="horizontal", nrow=1)))
  }else{
    draw(hl + ha2, ht_gap=unit(4, "mm"),
         heatmap_legend_side="bottom", annotation_legend_side="bottom")
  }
}
