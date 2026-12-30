#' Calculate Cluster Variance and Standard Deviation
#'
#' This helper function takes input data and clusters to calculate each cluster's standard deviation and variance per variable (i.e. time point)
#'
#' @param input_counts A matrix object, row names as observations (i.e. genes) and column names as variables (i.e. time points)
#' @param input_clusters A named int object, with names as genes and values as cluster assignment. Preferably, one produced by cutree$labels.
#'
#' @return A data.frame object containing metrics for the input clusters.
#'
#' @export

calculate_cluster_var <- function(

  input_counts,
  input_clusters

) {

  # For each cluster, isolate and find the values
  cluster_total <- unique(input_clusters)

  cluster_res <- map_dfr(cluster_total, \(cluster_i) {
    pickCluster <- input_clusters[input_clusters == cluster_i]

    if(length(pickCluster) > 1){
      pickGenes <- input_counts[names(pickCluster),]
      clusterVar <- apply(pickGenes, 2, var)
      clusterSD <- apply(pickGenes, 2, sd)

      ev_res <- eigen(crossprod(t(scale(t(pickGenes)))) / (ncol(pickGenes) - 1),
                      symmetric = TRUE, only.values = TRUE)$values
      ev_res <- (ev_res / sum(ev_res))[1]

      clusterInfo <- list( # Combine for graphing
        Var  = mean(clusterVar),
        sum_var = sum(clusterVar),
        SD = mean(clusterSD),
        cluster = as.character(cluster_i),
        n = length(pickCluster),
        eigen = ev_res,
        row.names = NULL
      )
      return(clusterInfo)
    }else{

      clusterInfo <- data.frame( # Combine for graphing
        Var  = 0,
        mean_var = mean(clusterVar),
        SD = 0,
        Cluster = as.character(cluster_i),
        n = length(pickCluster),
        row.names = NULL
      )
      return(clusterInfo)
    }
  })
  return(cluster_res)

}
