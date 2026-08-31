# Note: data simulation and analysis takes a lot of memory, so I had to simulate them separately based on effect size.

source("~/CPCAT_manu_final_simu/source_functions.R", echo=FALSE)
nreps <- 6

# 1. Set effect size, 10%,  ####
effectsize <- 10

n_cores <- max(1, parallel::detectCores() - 1)
future::plan("multisession", workers = n_cores) 
message("Using ", n_cores, " cores for analysis.")

## 1.1 Simulation ####

# 1000 simulation for each scenario
# 4 replicates, the mean of treatment T1 = control (T0), the mean of T2 = -50% * control
# variance to mean ratio VMR (phi in the function) 


progressr::with_progress({ 
  dataframe_simulated_effectsize10_reps6 <- varying_vmr_control_mean(n_reps=nreps, 
                                                                     t0_grid=c(1:20, seq(25, 100, by=5), 125, 150, 
                                                                               seq(200, 600, by=100), 800, 1000), 
                                                                     vmr_grid=c(0.1, 0.25, 0.5, 0.7, 0.8, 0.9, 1, 1.05, 1.1,
                                                                                1.2, 1.5, 2.5, 5, 10,
                                                                                50, 100), 
                                                                     t1 = 0, 
                                                                     t2=-effectsize, 
                                                                     n_boot = 1000, 
                                                                     seed = 123)
  
}) # takes 2 min

dir.create("output", showWarnings = FALSE)
save(dataframe_simulated_effectsize10_reps6, file=paste0("output/dataframe_simulated_effectsize", effectsize, "_reps", nreps, ".rda"))

## 1.2. Data analysis ####
# Run analysis on all simulated datasets

# The furrr or future.apply package has maximum limit on the size of objects that can be passed to workers.
# split dataframe into 8 subsets for parallel processing

dataframe_chunks_effectsize10_reps6 <- split(dataframe_simulated_effectsize10_reps6, 
                                             cut(1:nrow(dataframe_simulated_effectsize10_reps6), 
                                                 breaks=8, labels=FALSE))

# write a for loop to run analysis on each chunk and save results as rds files
dir.create("temp_results_bigchunks", showWarnings = FALSE)
unlink("temp_results_bigchunks/*")

for (i in 1:length(dataframe_chunks_effectsize10_reps6)) {
  chunk <- dataframe_chunks_effectsize10_reps6[[i]]
  progressr::with_progress({ 
    res_chunk <- random_ana_multiple_rds(dataframe = chunk)
    saveRDS(res_chunk, file=paste0("temp_results_bigchunks/ana_res_effectsize", effectsize, "_reps", nreps, "_chunk", i, ".rds"))
  }) # it takes 6 h
  
}

future::plan(sequential) 

# read all rds files and combine results
res_files_effectsize10_reps6 <- list.files("temp_results_bigchunks", pattern = paste0("ana_res_effectsize", effectsize, "_reps", nreps, "_chunk"), 
                                           full.names = TRUE)

partial_list_effectsize10_reps6 <- lapply(res_files_effectsize10_reps6, readRDS)
simulated_results_effectsize10_reps6 <- data.table::rbindlist(partial_list_effectsize10_reps6, use.names = TRUE, fill = TRUE)

save(simulated_results_effectsize10_reps6, file = paste0("output/simulated_results_effectsize", effectsize, "_reps", nreps, ".rda"))



# 2. Set effect size, 35%,  ####
effectsize <- 35

n_cores <- max(1, parallel::detectCores() - 1)
future::plan("multisession", workers = n_cores) 
message("Using ", n_cores, " cores for analysis.")



## 2.1. Simulation ####

# 1000 simulation for each scenario
# 4 replicates, the mean of treatment T1 = control (T0), the mean of T2 = -50% * control
# variance to mean ratio VMR (phi in the function) 


progressr::with_progress({ 
  dataframe_simulated_effectsize35_reps6 <- varying_vmr_control_mean(n_reps=nreps, 
                                                                     t0_grid=c(1:20, seq(25, 100, by=5), 125, 150, 
                                                                               seq(200, 600, by=100), 800, 1000), 
                                                                     vmr_grid=c(0.1, 0.25, 0.5, 0.7, 0.8, 0.9, 1, 1.05, 1.1,
                                                                                1.2, 1.5, 2.5, 5, 10,
                                                                                50, 100), 
                                                                     t1 = 0, 
                                                                     t2=-effectsize, 
                                                                     n_boot = 1000, 
                                                                     seed = 123)
  
}) # takes 2 min

dir.create("output", showWarnings = FALSE)
save(dataframe_simulated_effectsize35_reps6, file=paste0("output/dataframe_simulated_effectsize",
                                                         effectsize, "_reps", nreps, ".rda"))

## 2.2 Data analysis ####
# Run analysis on all simulated datasets

# The furrr or future.apply package has maximum limit on the size of objects that can be passed to workers.
# split dataframe into 8 subsets for parallel processing

dataframe_chunks_effectsize35_reps6 <- split(dataframe_simulated_effectsize35_reps6, 
                                             cut(1:nrow(dataframe_simulated_effectsize35_reps6), 
                                                 breaks=8, labels=FALSE))

# write a for loop to run analysis on each chunk and save results as rds files
dir.create("temp_results_bigchunks", showWarnings = FALSE)
unlink("temp_results_bigchunks/*")

for (i in 1:length(dataframe_chunks_effectsize35_reps6)) {
  chunk <- dataframe_chunks_effectsize35_reps6[[i]]
  progressr::with_progress({ 
    res_chunk <- random_ana_multiple_rds(dataframe = chunk)
    saveRDS(res_chunk, file=paste0("temp_results_bigchunks/ana_res_effectsize", effectsize, 
                                   "_reps", nreps, "_chunk", i, ".rds"))
  }) # it takes 6 h
  
}

future::plan(sequential) 

# read all rds files and combine results
res_files_effectsize35_reps6 <- list.files("temp_results_bigchunks", pattern = paste0("ana_res_effectsize", 
                                                                                      effectsize, "_reps", nreps, "_chunk"), 
                                           full.names = TRUE)

partial_list_effectsize35_reps6 <- lapply(res_files_effectsize35_reps6, readRDS)
simulated_results_effectsize35_reps6 <- data.table::rbindlist(partial_list_effectsize35_reps6, 
                                                              use.names = TRUE, fill = TRUE)

save(simulated_results_effectsize35_reps6, file = paste0("output/simulated_results_effectsize", 
                                                         effectsize, "_reps", nreps, ".rda"))

# 3. Set effect size, 65%,  ####
effectsize <- 65

n_cores <- max(1, parallel::detectCores() - 1)
future::plan("multisession", workers = n_cores) 
message("Using ", n_cores, " cores for analysis.")

## 3.1. Simulation ####

# 1000 simulation for each scenario
# 4 replicates, the mean of treatment T1 = control (T0), the mean of T2 = -50% * control
# variance to mean ratio VMR (phi in the function) 


progressr::with_progress({ 
  dataframe_simulated_effectsize65_reps6 <- varying_vmr_control_mean(n_reps=nreps, 
                                                                     t0_grid=c(1:20, seq(25, 100, by=5), 125, 150, 
                                                                               seq(200, 600, by=100), 800, 1000), 
                                                                     vmr_grid=c(0.1, 0.25, 0.5, 0.7, 0.8, 0.9, 1, 1.05, 1.1,
                                                                                1.2, 1.5, 2.5, 5, 10,
                                                                                50, 100), 
                                                                     t1 = 0, 
                                                                     t2=-effectsize, 
                                                                     n_boot = 1000, 
                                                                     seed = 123)
  
}) # takes 2 min

dir.create("output", showWarnings = FALSE)
save(dataframe_simulated_effectsize65_reps6, file=paste0("output/dataframe_simulated_effectsize", 
                                                         effectsize, "_reps", nreps, ".rda"))

## 3.2. Data analysis ####
# Run analysis on all simulated datasets

# The furrr or future.apply package has maximum limit on the size of objects that can be passed to workers.
# split dataframe into 8 subsets for parallel processing

dataframe_chunks_effectsize65_reps6 <- split(dataframe_simulated_effectsize65_reps6, 
                                             cut(1:nrow(dataframe_simulated_effectsize65_reps6), 
                                                 breaks=8, labels=FALSE))

# write a for loop to run analysis on each chunk and save results as rds files
dir.create("temp_results_bigchunks", showWarnings = FALSE)
unlink("temp_results_bigchunks/*")

for (i in 1:length(dataframe_chunks_effectsize65_reps6)) {
  chunk <- dataframe_chunks_effectsize65_reps6[[i]]
  progressr::with_progress({ 
    res_chunk <- random_ana_multiple_rds(dataframe = chunk)
    saveRDS(res_chunk, file=paste0("temp_results_bigchunks/ana_res_effectsize", 
                                   effectsize, "_reps", nreps, "_chunk", i, ".rds"))
  }) # it takes 6 h
  
}

future::plan(sequential) 
# read all rds files and combine results
res_files_effectsize65_reps6 <- list.files("temp_results_bigchunks", 
                                           pattern = paste0("ana_res_effectsize", 
                                                            effectsize, "_reps", nreps, "_chunk"), 
                                           full.names = TRUE)

partial_list_effectsize65_reps6 <- lapply(res_files_effectsize65_reps6, readRDS)
simulated_results_effectsize65_reps6 <- data.table::rbindlist(partial_list_effectsize65_reps6, 
                                                              use.names = TRUE, fill = TRUE)

save(simulated_results_effectsize65_reps6, file = paste0("output/simulated_results_effectsize", 
                                                         effectsize, "_reps", nreps, ".rda"))
