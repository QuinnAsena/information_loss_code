start_time <- Sys.time()

library(fst)
library(tidyfst)
library(fisheR) # https://github.com/UoA-eResearch/fisheR
library(tidyverse)
library(abind)
library(data.table)
library(parallel)

dir.create(paste0(Sys.getenv("saveDIR")))
burn_in <- 480 # multiples of a FI window size of 8

files <- list.files(path = Sys.getenv("loadDIR"), recursive = TRUE, pattern = ".fst", full.names = TRUE)


fisher_fst <- lapply(files, function(x){
  tryCatch({
    file <- fst(x)
  }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})
})

fisher_fst <- fisher_fst[which(fisher_fst != "NULL")]
fisher_fst <- fisher_fst[1:100]

print(object.size(fisher_fst), units = "Mb")

N_dfs <- lapply(fisher_fst, function(x){
  df <- x[x$df_name == "N", ]
  df <- df[burn_in:nrow(df), ]
  # filter_dt(data1, df_name == "N") #the tidyfst way of filtering fst data tables
})

print(object.size(N_dfs), units = "Mb")


N_dfs_metrics <- lapply(N_dfs, metrics_function)
#print(object.size(N_dfs_metrics), units = "Mb")
N_dfs_metrics <- rbindlist(N_dfs_metrics)
#print(object.size(N_dfs_metrics), units = "Mb")

N_dfs_metrics <- N_dfs_metrics %>%
  select(-contains("timeof") & which(!colSums(., na.rm = T) %in% 0))
dim(N_dfs_metrics)

N_dfs_metrics <- as.data.frame(N_dfs_metrics)

metrics_drop_func <- function(metrics_df, threshold = 0.7) {
  metrics_mat <- cor(metrics_df)
  metrics_drop <- 1
  while (sum(metrics_drop) > 0) {
    metrics_mat[lower.tri(metrics_mat, diag = T)] <- NA # fill lower half of matrix with NA (including diagonal 1s)
    metrics_drop <- apply(metrics_mat, MARGIN = 1, function(x) {
      metrics_remove <- sum(abs(x[which(abs(x) != "NA" & abs(x) > threshold)])) # find absolute sum of metrics  with covariane greater than threshold (using sum instead of length to account for amount of covariance)
    })
    metrics_drop <- metrics_drop[order(metrics_drop, decreasing = T)] # order from largest abs sum covariance, the following steps can be completed with max function too
    metrics_df <- metrics_df[, !colnames(metrics_df) %in% names(metrics_drop[1])] # drop row and column of matrix coressponding to largest covariance, This indexing returns TRUE/FALSE on data.table
    metrics_drop <- metrics_drop[2:length(metrics_drop)] # overwrite variable with remaining covariates 
    metrics_mat <- cor(metrics_df)
  }
  metrics_drop
}

metrics_to_keep <- metrics_drop_func(N_dfs_metrics)
print(length(metrics_to_keep))


### CLUSTER
cl <- makeCluster(strtoi(Sys.getenv('SLURM_CPUS_PER_TASK')))
#cl <- makeCluster(2)
clusterExport(cl, "metrics_to_keep")
clusterEvalQ(cl, {
  library(fst)
  library(fisheR)
  library(tidyverse)
  library(data.table)
})

metrics_mat <- lapply(fisher_fst, function(x) {

  split_fish <- split(as.data.frame(x), x$df_name)

  print(object.size(split_fish), units = "Mb")
  split_fish_metrics <- lapply(split_fish, metrics_function)
  print(object.size(split_fish_metrics), units = "Mb")
  split_fish_metrics <- lapply(split_fish_metrics, function(df){
    df <- df[, colnames(df) %in% names(metrics_to_keep)]
  })
  split_fish_metrics <- rbindlist(split_fish_metrics, idcol = "df_name")
  split_fish_metrics <- column_to_rownames(split_fish_metrics, "df_name")
  split_fish_metrics <- scale(split_fish_metrics)
  split_fish_metrics <- dist(split_fish_metrics, method = "euclidean")
})

stopCluster(cl)

metrics_mat <- lapply(metrics_mat, as.matrix)

z <- do.call(abind, c(metrics_mat, along = 3))
mean_mat <- apply(z, c(1,2), mean)
var_mat <- apply(z, c(1,2), var)
median_mat <- apply(z, c(1,2), median)
quantile_25_mat <- apply(z, c(1,2), quantile, probs = 0.25)
quantile_50_mat <- apply(z, c(1,2), quantile, probs = 0.50)
quantile_75_mat <- apply(z, c(1,2), quantile, probs = 0.75)

end_time <- Sys.time()
end_time - start_time

output <- list(metrics_mat = metrics_mat, mean_mat = mean_mat, var_mat = var_mat, median_mat = median_mat, quantile_25_mat = quantile_25_mat, quantile_50_mat = quantile_50_mat, quantile_75_mat = quantile_75_mat)

saveRDS(output, paste0(Sys.getenv("saveDIR"), "/", Sys.getenv("loadDIR"), "_end_matrices", ".rds"))
