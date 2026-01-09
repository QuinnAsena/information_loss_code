start_time <- Sys.time()

list.of.packages <- c("tidyverse", "matrixStats", "parallel", "data.table", "fst", "tidyfst", "abind")
new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]
if(length(new.packages)) install.packages(new.packages)

library(fst)
library(tidyfst)
library(tidyverse)
library(abind)
library(data.table)
library(parallel)
library(matrixStats)
source("prc_metrics_function.R")

dir.create(paste0(Sys.getenv("saveDIR")))

order_dfs <- read_fst("order_dfs.fst")
order_dfs$order_dfs <- paste0(order_dfs$order_dfs, "_prc")

dirs <- list.dirs(Sys.getenv("loadDIR"))
dirs <- dirs[!(dirs %in% c(Sys.getenv("loadDIR")))] #remove parent directory from list

prc_fst <- lapply(dirs, function(x){
  files <- list.files(path = x, pattern = "scores_prc_output_(.*?).fst", full.names = T)
  dfs <- lapply(files, function(i){
    tryCatch({
      file <- read_fst(i)
    }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})
  })
  dfs <- rbindlist(dfs) %>% arrange(factor(df_name, levels = order_dfs$order_dfs))
})


print(object.size(prc_fst), units = "Mb")

N_dfs <- lapply(prc_fst, function(x){
  df <- x[x$df_name == "N_df_mix.N_df_prc", ]
})

print(object.size(N_dfs), units = "Mb")

N_dfs_metrics <- lapply(N_dfs, prc_metrics_function)
N_dfs_metrics <- rbindlist(N_dfs_metrics)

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

cpus_per_task <- Sys.getenv('SLURM_CPUS_PER_TASK')

metrics_mat <- mclapply(prc_fst, function(x) {
  df_names <- unique(x$df_name)
  split_prc <- as.data.table(x)
  split_prc[, grp := .GRP, by = df_name]
  setkey(split_prc, grp)
  split_prc <- split_prc[, list(list(.SD)), by = grp]$V1
  names(split_prc) <- df_names
  print(object.size(split_prc), units = "Mb")
  split_prc_metrics <- lapply(split_prc, prc_metrics_function)
  print(object.size(split_prc_metrics), units = "Mb")
  split_prc_metrics <- lapply(split_prc_metrics, function(df){
    df <- df[, colnames(df) %in% names(metrics_to_keep)]
  })
  split_prc_metrics <- rbindlist(split_prc_metrics, idcol = "df_name")
  split_prc_metrics <- column_to_rownames(split_prc_metrics, "df_name")
  split_prc_metrics <- scale(split_prc_metrics)
  split_prc_metrics <- dist(split_prc_metrics, method = "euclidean")
}, mc.cores = cpus_per_task)

metrics_mat <- lapply(metrics_mat, as.matrix)

z <- do.call(abind, c(metrics_mat, along = 3))
mean_mat <- apply(z, c(1,2), mean)

var_mat <- apply(z, c(1,2), var)

quantile_25_mat <- apply(z, c(1,2), quantile, probs = 0.25)
quantile_50_mat <- apply(z, c(1,2), quantile, probs = 0.50)
quantile_75_mat <- apply(z, c(1,2), quantile, probs = 0.75)

end_time <- Sys.time()
end_time - start_time

output <- list(metrics_mat = metrics_mat, mean_mat = mean_mat, var_mat = var_mat, quantile_25_mat = quantile_25_mat, quantile_50_mat = quantile_50_mat, quantile_75_mat = quantile_75_mat)

saveRDS(output, paste0(Sys.getenv("saveDIR"), "/", Sys.getenv("loadDIR"), "prc_end_matrices", ".rds"))

purrr::walk(seq_along(output), function(i){
  write_fst(x = as.data.frame(output[[i]]), path = paste0(Sys.getenv("saveDIR"), "/", Sys.getenv("loadDIR"), "_", names(output[i]), ".fst"))
})
