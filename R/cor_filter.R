#' Apply High Pass Filter and Return Filter Information
#'
#' This function uses the average correlation of observations (i.e. genes) to remove those which have the smallest correlations to the system. This increases the cluster separation when using the 'complete' hierarchical clustering method. Increased cluster separation allows for the silhouette_filter function to handle input data more predictably. This function specifically returns various metrics for use in the cor_filter_scan function to determine the optimal initial high pass filter.
#'
#' @param expr A matrix object, row names as observations (i.e. genes) and column names as variables (i.e. time points)
#' @param cor_threshold The cutoff to remove genes with the lowest average correlation
#' @param cor_method Which method to use for correlation. Pearson is strongly recommended, but option for Kendall or Spearman is present.
#' @param clus_method Which method to use for hierarchical clustering. Complete method allows for non-Euclidian distances, since we are taking pairwise correlations between objects.
#' @param return_output Input one of "expr", "metric", or both by default. Returns the filtered data or the cluster metrics, respectively.
#' @param return_second_cluster TRUE/FALSE. Determines to pass on a second silhouette-based cluster amount, determined by the largest gain in silhouette width as cluster amount decreases. Useful for separating similar, but distinct groups.
#' @param verbose Print progress messages
#' @param ... Additional parameters to be passed on to [totoInferno::best_k_labels]
#' @inheritDotParams best_k_labels k_min k_max
#'
#' @return A data.frame object containing Standard deviation, Variance, and Silhouette curve.
#'
#' @export

cor_filter <- function(

  expr,
  cor_threshold      = 0,
  cor_method  = "pearson",
  clus_method = "complete",
  return_output = c("expr", "metric"),
  return_second_cluster = FALSE,
  verbose     = FALSE,

  ...

) {
  ## Initial processing of raw df
  mean_cor <- seq(1, nrow(expr)) %>%
    map(\(i) {
      res <- cor(expr[i,], y = t(expr[-i,]), method = cor_method) %>%
        abs() %>%
        mean()
      return(res)
    }) %>%
    list_c() %>%
    setNames(nm = row.names(expr))

  filter_mask <- mean_cor[mean_cor > cor_threshold] #remove genes below the cutoff
  expr_filter <- expr[row.names(expr) %in% names(filter_mask),]

  if(verbose == TRUE) print(paste0(length(mean_cor) - length(filter_mask), " Filtered at ", cor_threshold))

  res <- list()

  if("expr" %in% return_output){
    res[["expr"]] <- expr_filter
  }

  if("metric" %in% return_output){
    dist_res <- as.dist(1 - cor(t(expr_filter), method = cor_method))
    hclust_res <- hclust(dist_res, method = clus_method)

    sil_res <- best_k_labels(hclust_res, dist_res, expr_filter, ...)
    best_k <- sil_res[["best_k"]]

    var_res <- calculate_cluster_var(expr_filter, sil_res$labels)

    #mean_abs_cor = mean(filter_mask),
    res[["metric"]] <- list(
      threshold = cor_threshold,
      silhouette = sil_res$curve[sil_res$curve$k == sil_res$best_k,]$mean_sil,
      sd = mean(var_res[["SD"]][var_res[["SD"]] > 0]),
      var = mean(var_res[["Var"]][var_res[["Var"]] > 0]),
      eigen = var_res[c("cluster", "eigen")],
      remaining = length(filter_mask),
      n_cluster = best_k,
      singlet = sil_res$singlet,
      split_k = sil_res[["split_k"]]
    )
    if(return_second_cluster == TRUE){
      res[["metric"]][["n_cluster_second"]] <- sil_res$gain_k
      res[["metric"]][["silhouette_second"]] <- sil_res$curve[sil_res$curve$k == sil_res$gain_k,]$mean_sil
    }

  }

  if(length(return_output) == 1){
    res <- list_c(res)
  }
  return(res)
}
