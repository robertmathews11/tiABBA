#' Find Silhouette-Optimized Clusters
#'
#' This helper function assists with finding the optimal number of clusters using the silhouette method.
#'
#' @param hc An object produced by the hclust() function. Hierarchical clustered data.
#' @param dist_obj An object produced by the as.dist() function. A one-dimensional vector of values, calculated as distance between pairwise correlations
#' @param input_counts Counts to determine if silhouette k+1 results in the freeing of a subcluster
#' @param k_min Minimum number of clusters to test
#' @param k_max Maximum number of clusters to test
#'
#' @return A list of labels assigned, the optimal k, and the silhouette curve.
#'
#' @export

best_k_labels <- function(

  hc,
  dist_obj,
  input_counts = NULL,
  k_min = 2L,
  k_max = 10L

) {

  kk <- k_min:k_max #k values to test

  curve <- sapply(kk, function(k) { #for each k value...
    lab <- cutree(hc, k = k) #cut the tree there
    if (length(unique(lab)) < 2) return(NA_real_) #NA redundency for 1 cluster
    mean(silhouette(lab, dist = dist_obj)[, "sil_width"]) #take average silhouette score
  })
  if (all(is.na(curve))) #return error if the entire silhouette failed
    stop("No valid k in [", k_min, ",", k_max,
         "] produced >= 2 clusters.")

  best_k <- kk[which.max(curve)] #take the best k
  assign_labels <- cutree(hc, k = best_k)

  curve_d <- curve[1:length(curve)-1] - lead(curve)[1:length(curve)-1]
  best_gain <- kk[which.max(curve_d)]

  split_res <- FALSE
  if(!is.null(input_counts)){
    alt_labels <- cutree(hc, k = (best_k + 1))

    count_labels <- tabulate(assign_labels) %>% setNames(nm = unique(assign_labels))
    count_alt <- tabulate(alt_labels) %>% setNames(nm = unique(alt_labels))
    filter_cluster <- count_alt[!count_alt %in% count_labels]


    if(max(count_labels) != max(count_alt) & min(filter_cluster) > 4){


      # Filter top and find eigenvector
      initial_top <- assign_labels[assign_labels == names(count_labels[which.max(count_labels)])]
      sub_top <- input_counts[row.names(input_counts) %in% names(initial_top),]

      ev_initial <- eigen(crossprod(t(scale(t(sub_top)))) / (ncol(sub_top) - 1),
                          symmetric = TRUE, only.values = TRUE)$values
      ev_initial <- (ev_initial / sum(ev_initial))[1:5]

      # Filter the larger split and find eigenvector
      split_top <- assign_labels[alt_labels == names(filter_cluster[which.max(filter_cluster)])]
      sub_split_top <- input_counts[row.names(input_counts) %in% names(split_top),]

      ev_split_top <- eigen(crossprod(t(scale(t(sub_split_top)))) / (ncol(sub_split_top) - 1),
                            symmetric = TRUE, only.values = TRUE)$values
      ev_split_top <- (ev_split_top / sum(ev_split_top))[1:5]

      # Filter the smaller split and find eigenvector
      split_bot <- assign_labels[alt_labels == names(filter_cluster[which.min(filter_cluster)])]
      sub_split_bot <- input_counts[row.names(input_counts) %in% names(split_bot),]

      ev_split_bot <- eigen(crossprod(t(scale(t(sub_split_bot)))) / (ncol(sub_split_bot) - 1),
                            symmetric = TRUE, only.values = TRUE)$values
      ev_split_bot <- (ev_split_bot / sum(ev_split_bot))[1:5]

      # Calculate if the split increases or decreases A2/A1
      if(
        (ev_initial[2]/ev_initial[1]) > ((ev_split_top[2]/ev_split_top[1]) + (ev_split_bot[2]/ev_split_bot[1]))
      ){
        assign_labels <- alt_labels
        best_k <- (best_k + 1)
        split_res <- TRUE
      }
    }
  }

  if(1 %in% tabulate(assign_labels)){3
    best_k <- kk[which.max(curve)+1]
    assign_labels <- cutree(hc, k = best_k)
    bump_k <- TRUE
  }else{bump_k <- FALSE}

  return(list( #return our data
    labels   = assign_labels,
    best_k   = best_k,
    gain_k = best_gain,
    curve    = data.frame(
      k       = kk,
      mean_sil = curve
    ),
    singlet = bump_k,
    split_k = split_res
  ))
}
