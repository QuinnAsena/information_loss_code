start_time <- Sys.time()

list.of.packages <- c("tidyverse", "matrixStats", "parallel", "data.table", "fst", "analogue")
new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]
if(length(new.packages)) install.packages(new.packages)

library(tidyverse)
library(matrixStats)
library(fisheR) # https://github.com/UoA-eResearch/fisheR
library(parallel)
library(data.table)
library(analogue)
library(fst)

source('degradation_funcs_1.1.R')

dir.create(paste0(Sys.getenv("saveDIR")))

data_list <- paste0(Sys.getenv("loadDIR"), "/model_multirun_", Sys.getenv("SLURM_ARRAY_TASK_ID"),  "/", "species_output.rds")

print(data_list)

seed = Sys.getenv("SLURM_ARRAY_TASK_ID")
set.seed(seed)

fisher_run_func <- function(data_path) {

  print(data_path)
#  tryCatch({
    data <- readRDS(data_path)
#   }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})
# }

  data <- data[!names(data) %in% "N_df"] #drop N_df as included in mix

  print(object.size(data), units = "Mb")

  data[names(data) %in% c("N_df_mix")] <- lapply(data[names(data) %in% c("N_df_mix")], function(x){
    x <- lapply(x, function(i){
      i <- cbind(sim_time = 1:nrow(i), i)
      return(i)
    })
  })

  # So that FI is calculated from the start of the simulation as time = 1, adding a inverted age column for sim_time
  data[names(data) %in% c("N_df_mix_multi_sam_multi", "N_df_mix_multi_sam_multi_count_multi")] <- lapply(data[names(data) %in% c("N_df_mix_multi_sam_multi", "N_df_mix_multi_sam_multi_count_multi")], function(x){
    x <- lapply(x, function(i){
      i <- cbind(sim_time = 5001 - i$time_sliced, i)
      return(i)
    })
  })

  # remove rows that equal zero or NaN
  # This needs to be edited for when not using sim_time!
  data <- lapply(data, function(x){
    x <- lapply(x, function(i){
      i <- i %>% select(contains(c("sim_time","spp")))
      i <- i[!(rowMeans(i[,2:ncol(i)], na.rm = T) == "NaN"), ]
      i <- i[!(rowSums(i[,2:ncol(i)]) == 0), ]
      return(i)
    })
  })

  # apply relative abundance func to
  data[!names(data) %in% "N_df_mix"] <- lapply(data[!names(data) %in% "N_df_mix"], function(x){
    x <- lapply(x, function(i){
      # print(head(i))
      i[,grepl("spp", colnames(i))] <- i[,grepl("spp", colnames(i))]  <- relative_abund_func(i[,grepl("spp", colnames(i))]) #relative_abund_func changes NA rows to 0
      # print(head(i))
      return(i)
    })
  })

### Burn in sim time data by removing rows
  data[names(data) %in% c("N_df_mix", "N_df_mix_multi_count_multi")] <- lapply(data[names(data) %in% c("N_df_mix", "N_df_mix_multi_count_multi")], function(x){
    x <- lapply(x, function(i){
      # print(head(i))
      i <- i[501:nrow(i), ]
      # print(head(i))
      return(i)
    })
  })

### Time slices are reverse to sim_time and the closest time slice to the burn in is removed
  data[!names(data) %in% c("N_df_mix", "N_df_mix_multi_count_multi")] <- lapply(data[!names(data) %in% c("N_df_mix", "N_df_mix_multi_count_multi")], function(x){
    x <- lapply(x, function(i){
      i <- i[which.min(abs(i[,1] - 501)):nrow(i), ]
      return(i)
    })
  })

  print(object.size(data), units = "Mb")
  data <- unlist(data, recursive = F)

  gc()

    cat("environment size = \n")
    for (thing in ls()) { message(thing); print(object.size(get(thing)), units='auto') }


    array_id <- Sys.getenv("SLURM_ARRAY_TASK_ID")
    saveDIR <- Sys.getenv("saveDIR")
    loadDIR <- Sys.getenv("loadDIR")
    cpus_per_task <- Sys.getenv('SLURM_CPUS_PER_TASK')

    print(array_id)
    savedir <- paste0(Sys.getenv("saveDIR"), "/", "analyses_", Sys.getenv("SLURM_ARRAY_TASK_ID"))
    print(savedir)
    dir.create(savedir)

  ########## PrC

    print(paste0("I've started calculating PrC at ", Sys.time()))
    prc_start_time <- Sys.time()
    mclapply(seq_along(1:length(data)), function(i){
      savedir_fi_prc <- paste0(saveDIR, "/", "analyses_", array_id)
      print(i)
      x <- data[i]
      names(x) <- paste0(names(x), "_prc")
      time_col <- x[[1]] %>%
        select(-contains("spp"))

      x[[1]] <- x[[1]] %>%
        select(contains("spp"))
      x[[1]] <- prcurve(x[[1]], trace = T, maxit = 200, thresh = 0.005, method = "ca")
      saveRDS(x, paste0(savedir_fi_prc, "/", "prc_output_", i, "_", array_id,".rds"))
      x_fst <- as.data.frame(scores(x[[1]])) %>% 
        mutate(df_name = names(x)) %>% 
        bind_cols(time_col)
      write.fst(x = x_fst, path = paste0(savedir_fi_prc, "/", "scores_prc_output_", i, "_", array_id,".fst"))
      rm(x)
      gc()
    }, mc.cores = cpus_per_task)

    print(paste0("PrC time taken: ", sprintf("Completed in %.2f seconds", as.numeric(Sys.time()) - as.numeric(prc_start_time))))

    print(paste0("I've started calculating FI at ", Sys.time()))
    fisher_start_time <- Sys.time()

    fisher_output <- mclapply(data, fisher, w_incre = 2, mc.cores = cpus_per_task)
    print(object.size(fisher_output), units = "Mb")
    length(fisher_output)

    print(object.size(fisher_output), units = "Mb")
    print("I'm now saving FI")

    saveRDS(fisher_output, paste0(savedir, "/", "fisher_output_", Sys.getenv("SLURM_ARRAY_TASK_ID"),".rds"))

    write_fst(rbindlist(fisher_output, idcol = "df_name"), path = paste0(savedir, "/", "fisher_output_", Sys.getenv("SLURM_ARRAY_TASK_ID"),".fst"))

    print(paste0("Fisher time taken: ", sprintf("Completed in %.2f seconds", as.numeric(Sys.time()) - as.numeric(fisher_start_time))))
    rm(fisher_output)
    gc()

    # rm(prc_list)    
    rm(data)
    gc()

    end_time <- Sys.time()
    time_taken <-  print(sprintf("Completed in %.2f seconds", as.numeric(Sys.time()) - as.numeric(start_time)))
    print(time_taken)

}

lapply(data_list, function(x){
  tryCatch({
    fisher_run_func(x)
  }, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})
})
