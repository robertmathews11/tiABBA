#' Cluster and Filter Data Using Silhouette Method
#'
#' @param expr A matrix object, row names as observations (i.e. genes) and column names as variables (i.e. time points)
#' @param sil_threshold Threshold score, removing genes which score below this value
#' @param cor_method Which method to use for correlation. Pearson is strongly recommended, but option for Kendall or Spearman is present.
#' @param clus_method Which method to use for hierarchical clustering. Complete method allows for non-Euclidian distances, since we are taking pairwise correlations between objects.
#' @param condition_name The name of your condition, which will be paired with the output.
#' @param cor_expr An optional input of a pre-computed correlation, meant to save time on iterations.
#' @param return_output Input one of "expr", "data", or "metric", or both by default. Will return filtered expression, calculated data, and silhouette metrics, respectively.
#' @param ... Additional parameters to be passed on to [totoInferno::best_k_labels]
#' @inheritDotParams best_k_labels k_min k_max
#'
#' @return A list object containing various data metrics, filter metrics, and returned data.
#'
#' @export

silhouette_filter <- function(

  expr,
  sil_threshold  = 0,
  cor_method     = "pearson",
  clus_method    = "complete",
  condition_name = "condition",
  cor_expr        = NULL,
  return_output  = c("expr", "data", "metric"),

  ...

) {
  if(!"data" %in% return_output & !"metric" %in% return_output & !"expr" %in% return_output){
    stop("Unrecognized return value, please see documentation for options")
  }

  ## -- Step 1: distance and clustering ----
  if(is.null(cor_expr)){
    cor_expr <- cor(t(expr), method = cor_method)
  }else{
    cor_expr <- cor_expr[row.names(expr),row.names(expr)]
  }

  d1 <- as.dist(1 - cor_expr)
  hc1 <- hclust(d1, method = clus_method)

  ## -- Step 2: First cluster assignment (intended for silhouette curve) ----

  # The initial silhouette grouping genes inappropriately is a major source of error
  # Too little or (especially) too many groups affects how this pipeline determines "well fit" clusters

  # If the output is chopping a lot of genes at a low threshold, such as -0.5, the input data is being clustered poorly with the 'complete' method. Use a mean correlation filter to remove some noise and assist the complete clustering. Or (not recommended) use another clustering method.

  cut1 <- best_k_labels(hc1, d1, expr, ...) #take best K
  labels_p1 <- setNames(cut1[["labels"]], row.names(expr))

  n_clusters_p1 <- length(unique(labels_p1))

  ## -- Step 3: Trim silhouette assignment ----

  sil_tab <- list(
    gene       = row.names(expr),
    cluster_p1 = labels_p1
  )

  if (n_clusters_p1 >= 2) {
    sil_tab[["sil_width"]] <- silhouette(labels_p1, dist = d1)[, "sil_width"]
  } else {
    warning("[", condition_name, "] Pass ", sil_threshold, " produced < 2 clusters; ",
            "silhouette undefined.")
  }

  ## Keep genes with silhouette >= threshold.
  keep_mask     <- !is.na(sil_tab[["sil_width"]]) &
    (sil_tab[["sil_width"]] > sil_threshold) #remove genes which have a silhouette score below the threshold

  expr_keep     <- expr[keep_mask, , drop = FALSE]
  n_removed     <- abs(nrow(expr) - nrow(expr_keep))
  rm(d1)
  rm(hc1)
  rm(labels_p1)
  rm(sil_tab)

  if (nrow(expr_keep) < 2)
    stop("[", condition_name, "] Fewer than 2 genes survived the silhouette ",
         "trim (threshold = ", sil_threshold, ")")

  ## -- Step 4: Pass-2 re-clustering on remaining genes ----

  d2 <- as.dist(1 - cor_expr[row.names(expr_keep),row.names(expr_keep)])
  hc2 <- hclust(d2, method = clus_method)

  cut2 <- best_k_labels(hc2, d2, expr_keep, ...)
  labels_final <- setNames(cut2$labels, row.names(expr_keep))

  ## -- Step 6: validation metrics on FINAL clusters ----
  ## mean silhouette of the final clustering
  if (length(unique(labels_final)) >= 2) {
    sil_final <- silhouette(labels_final, dist = d2)
    mean_sil_final <- mean(sil_final[, "sil_width"])
    sil_per_cluster <- tapply(sil_final[, "sil_width"], labels_final, mean)
  } else {
    mean_sil_final  <- NA_real_
    sil_per_cluster <- NA_real_
  } #metrics for reporting

  ## within-cluster SD/SE of the expression profile (per cluster + overall)
  # mean over the 6 time points of each cluster's per-time-point SD.

  var_res     <- calculate_cluster_var(expr_keep, cut2$labels) #overall score for reporting


  ## -- Step 7: Create list of metrics based on how this pipeline operated ----
  # No one metric is the definitive 'grade'
  # multiple metrics give insight into data refinement and changes over threshold iterations
  res <- list()
  if("metric" %in% return_output) {
    res[["metric"]] <- list(
      mean_silhouette_final = cut2$curve[cut2$curve$k == cut2$best_k,]$mean_sil,
      mean_silhouette_second = cut2$curve[cut2$curve$k == cut2$gain_k,]$mean_sil,
      within_cluster_sd_overall = mean(var_res$SD),
      within_cluster_var_overall = mean(var_res$Var),
      eigen = var_res[c("cluster", "eigen")],
      genes_removed = n_removed,
      n_clusters_final = cut2$best_k,
      n_clusters_second = cut2$gain_k,
      singlet = cut2$singlet,
      n_genes_in  = nrow(expr),
      n_genes_out = nrow(expr_keep),
      split_k = cut2[["split_k"]]
    )
  }

  ## For scan plotting: silhouette, SD, and 'percent genes remaining' scale naturally to 0-1 scale

  ## -- Step 8: Output list of values plus metrics (Step 7) ----
  if("expr" %in% return_output){
    res[["expr"]] <- expr_keep
  }

  if("data" %in% return_output){
    res[["data"]] <- list(
      genes_keep     = row.names(expr_keep),
      dist_final     = d2,
      hclust_final   = hc2,
      labels_final   = labels_final,    # Named survivors
      sil_curve_p1   = cut1[["curve"]],      # Silhouette curve via silhouette optimized (curve) method
      sil_curve_final= mean_sil_final
    )
  }

  if(length(return_output) == 1){
    res <- list_c(res)
  }
  return(res)

}
