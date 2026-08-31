# Title: simulation_lognormal_manuscript

# 1. Load required packages ####
rm(list=ls())

instal <- function(package){
  if(!is.element(package, installed.packages()[,1])){{install.packages(package)}}
}
# StatCharrms is not available on CRAN anymore. 
packages <- c("ggplot2", "tidyverse", "DescTools", "gt","ggpubr", "dplyr", "plyr", 
              "kableExtra", "readxl", "knitr", "tibble", "stringr", "shiny", "rmarkdown", 
              "RegEcotoxR", "MASS", "broom", "nparcomp", "data.table",
              "furrr", "purrr", "future", "multcomp", "CPCAT", "ggh4x", "scales", 
              "writexl")
sapply(packages, instal)
sapply(packages, FUN = function(X){do.call("require", list(X))})

# 2. Prepare function for simulation analysis ####
## 2.1. Data simulation (log-normal distribution) ####

# t0: the abundance of the control
# phi0/phi1/phi2: the variance/mean ratio of the control, T1 and T2, respectively
# t1/t2: the fold change in treatment 1 and 2, respectively

simulated_data <- function(n_reps,  t0, phi0, t1, phi1,
                           t2, phi2){
  
  if(n_reps != 0) {  
    
    find_lognormal_parameters <- function(mean, sd) {
      variance <- sd^2
      meanlog <- 2*log(mean) - 1/2* log(variance + mean^2)
      sdlog <- sqrt(-2*log(mean) + log(variance + mean^2))
      res <- list(meanlog = meanlog, sdlog = sdlog)
      return (res)
    }
    
    par0 <- find_lognormal_parameters(t0, sqrt(phi0*t0))
    par1 <- find_lognormal_parameters(t0*(1+t1/100), sqrt(phi1*t0*(1+t1/100))) # sd = sqrt(variance) = sqrt(dispersion*mean)
    par2 <- find_lognormal_parameters(t0*(1+t2/100), sqrt(phi2*t0*(1+t2/100)))
    
    mt0 <- round(stats::rlnorm(n_reps, par0[[1]], par0[[2]])) # here we assume that all group have equal dispersion
    mt1 <- round(stats::rlnorm(n_reps, par1[[1]], par1[[2]])) 
    mt2 <- round(stats::rlnorm(n_reps, par2[[1]], par2[[2]]))
    
    testdata <- data.frame(Count=c(mt0, mt1 , mt2), 
                           Treatment = factor(c(rep("Control", n_reps), 
                                                rep("T1", n_reps), 
                                                rep("T2", n_reps)), 
                                              levels=c("Control", "T1", "T2")))
    
    metadata <- data.frame(t0=t0, t1=t1,  t2=t2, vmr=phi0)
  } else { # when n_reps=0, we study the sample size effect
    
    testdata <- data.frame(Count=c(t0, t0*(1+t1/100), t0*(1+t2/100)), 
                           Treatment= factor(c("Control", "T1", "T2"), 
                                             levels=c("Control", "T1", "T2")))
    
    metadata <- data.frame(t0=t0, t1=t1,  t2=t2)
  }
  
  return(list(data=testdata, metadata=metadata))
}

# Example
# dataframe <- simulated_data(n_reps=4, t0=50, phi0=0.5, t1=0, phi1=0.5, t2=-50, phi2=0.5)


## 2.5. Simulate multiple datasets and do the analysis ####
repeated_simu <- function(n_reps, t0, phi0, t1, phi1,
                          t2, phi2, n_boot) {
  
  res.list <- 1:n_boot |> map(\(x) simulated_data(n_reps, t0, phi0, t1, phi1, t2, phi2))
  
  data <- lapply(res.list, function(x) x$data)
  metadata <- lapply(res.list, function(x) x$metadata)
  
  return(list(data=data, metadata=metadata))
}


# example
# vf <- repeated_simu(n_reps=4, t0=1, phi0=0.5, t1=0, phi1=0.5, t2=-50, phi2=0.5, n_boot=2)


## 2.6. Simulate multiple datasets with different means of the control group and do the analysis ####

# lambda_vector: mean abundance of control
varying_control_mean <- function(n_reps, t0_grid, phi0, t1, phi1,
                                 t2, phi2, n_boot){
  
  res.list <- t0_grid |> map(\(x) repeated_simu(n_reps, x, phi0, t1, phi1, t2, phi2,  n_boot))
  
  data <- lapply(res.list, function(x) x$data) |> unlist(recursive = FALSE)
  
  metadata <- lapply(res.list, function(x) x$metadata) |> unlist(recursive = FALSE)
  
  return(list(data=data, metadata=metadata))
  
}

# example
# res <- varying_control_mean(n_reps=4, t0_grid=c(10,2), phi0=0.5, t1=0, phi1=0.5, t2=-50, phi2=0.5, n_boot=2)


varying_vmr_control_mean <- function(n_reps, t0_grid, vmr_grid, t1, 
                                     t2, n_boot, seed=123) {
  
  p <- progressr::progressor(steps = length(vmr_grid))
  
  res.list <-  future.apply::future_lapply(vmr_grid, function(x) {
    
    p()
    Sys.sleep(.2)
    
    tryCatch(varying_control_mean(n_reps, t0_grid, phi0 = x, t1, phi1 = x,
                                  t2, phi2 = x, n_boot), 
             error=function(e) return(NULL))
    
  }, future.seed=seed
  ) 
  
  # write results 
  
  data <- lapply(res.list, function(x) x$data) |> unlist(recursive = FALSE)
  
  metadata <- lapply(res.list, function(x) x$metadata) |> unlist(recursive = FALSE)
  
  metadata.list <- data.table::rbindlist(metadata, idcol=".id" )
  data.list <- data.table::rbindlist(data, idcol=".id" )
  
  # combine data.list and metadata.list into one big dataframe based on .id
  dataframe <- data.list |> 
    dplyr::left_join(metadata.list, by=".id")
  
  return(dataframe)
}


# example
'n_cores <- max(1, parallel::detectCores() - 1)
future::plan("multisession", workers = n_cores) 
message("Using ", n_cores, " cores for analysis.")


progressr::with_progress({ 
  # For n_boot = 1000, 000, it takes c.a. 8 h
  datalist.simulated <- varying_vmr_control_mean(n_reps=4, 
                                       t0_grid=c(10, 3), 
                                       vmr_grid=c(4, 10), 
                                       t1 = 0, 
                                       t2=-50, 
                                       n_boot = 2, 
                                       seed = 123)
  
})
'


# 3. Data analysis ####

### 3.1. Summary data ####

random_summary_data <- function(dataframe){
  if (!is.data.frame(dataframe)) stop("dataframe must be a data.frame") 
  if (!all(c("Treatment", "Count") %in% colnames(dataframe))) { 
    stop("dataframe must contain columns: 'Treatment' and 'Count'") 
  }
  if (!is.factor(dataframe$Treatment)) dataframe$Treatment <- factor(dataframe$Treatment)
  
  summary_tbl <- dataframe |>
    dplyr::group_by(Treatment) |>
    dplyr::summarise(N = dplyr::n(),
                     s.Mean = mean(Count),
                     SD = sd(Count)) |>
    dplyr::mutate(s.Var = SD^2, 
                  s.VMR = s.Var/s.Mean,
                  s.Effect = (s.Mean-s.Mean[1])/s.Mean[1] * 100) |> 
    dplyr::select(Treatment, N, s.Mean, s.Var, 
                  s.VMR, s.Effect) 
  
  return(summary_tbl)
}
# example
# random_summary_data(dataframe)

### 3.2. Analysis of the simulated data ####
# Use different models for data based on the pre-defined distribution
# More method are applied for the analysis of the simulated data
# Different from the previous glm_select() version,
# we use poisson-GLM for poisson distributed data,
# quasi-poisson-GLM for underdispersed data,
# and negative binomial-GLM for overdispersed data

random_poisson_analysis <- function(dataframe, method, direction, seed = 123){
  
  dataframe <- as.data.frame(dataframe) |>
    dplyr::mutate(Treatment = as.factor(Treatment)) |>
    dplyr::select(Count, Treatment)
  
  # check if the input method match below:
  valid_method <- c("GLM_poisson_Dunnett", "GLM_quasipoisson_Dunnett", "GLM_nb_Dunnett", "Tamhane_Dunnett", 
                    "CPCAT", "Rank_Dunnett", "Dunnett", "Sqrt_Dunnett", "Log_Dunnett")
  if (!all(method %in% valid_method)) {
    stop("Invalid method specified. Valid method are: ", paste(valid_method, collapse = ", "))
  }
  res <- random_summary_data(dataframe)
  
  safe_mutate_col <- function(df, colname, value_vec) { 
    if (length(value_vec) != nrow(df)) { 
      warning("Length mismatch for ", colname, ": expected ", 
              nrow(df), " got ", length(value_vec), "; filling with NA.") 
      value_vec <- rep(NA, nrow(df)) 
    } 
    dplyr::mutate(df, !!colname := value_vec) 
  }
  
  if ("CPCAT" %in% method) { 
    set.seed(seed)
    if (requireNamespace("CPCAT", quietly = TRUE)) { 
      safe_try <- tryCatch({ 
        out <- CPCAT::CPCAT(dataframe) # assume CPCAT::CPCAT returns a data.frame and p-values in column 2 
        pvals <- if (is.data.frame(out) && ncol(out) >= 2) as.numeric(out[, 2]) else rep(NA_real_, nrow(res) - 1) 
        pcol <- c(NA_real_, pvals) # prepend NA for control 
        res <- safe_mutate_col(res, "CPCAT", pcol) }, error = function(e) { 
          warning("CPCAT failed: ", conditionMessage(e))
          res <- safe_mutate_col(res, "CPCAT", rep(NA_real_, nrow(res))) }) 
    } else { warning("Package 'CPCAT' not available; skipping CPCAT.") 
      res <- safe_mutate_col(res, "CPCAT", rep(NA_real_, nrow(res))) 
    } 
  }
  
  if ("Dunnett" %in% method) { 
    res <- tryCatch({ 
      ptab <- PMCMRplus::dunnettTest(Count ~ Treatment, data = dataframe, alternative = direction) 
      # PMCMRplus returns a list with slot e.g. $p.value; access appropriately 
      pv <- as.numeric(ptab$p.value) 
      pv_full <- c(NA_real_, pv) 
      safe_mutate_col(res, "Dunnett", pv_full) }, 
      error = function(e) { 
        warning("Dunnett (PMCMRplus) failed: ",
                conditionMessage(e)) 
        safe_mutate_col(res, "Dunnett", rep(NA_real_, nrow(res))) }) 
  }
  
  
  if ("Tamhane_Dunnett" %in% method) { 
    res <- tryCatch({ 
      ptab <- PMCMRplus::tamhaneDunnettTest(Count ~ Treatment, data = dataframe, alternative = direction) 
      pv <- as.numeric(ptab$p.value) 
      pv_full <- c(NA_real_, pv) 
      safe_mutate_col(res, "Tamhane_Dunnett", pv_full) }, 
      error = function(e) { 
        warning("Tamhane_Dunnett (PMCMRplus) failed: ", conditionMessage(e)) 
        safe_mutate_col(res, "Tamhane_Dunnett", rep(NA_real_, nrow(res))) }) 
  }
  
  if ("Rank_Dunnett" %in% method) { 
    res <- tryCatch({ 
      out <- nparcomp::mctp(Count ~ Treatment, data = dataframe, 
                            type = "Dunnett", asy.method = "log.odds", 
                            conf.level = 0.95, alternative = direction) 
      # out$Analysis$p.Value is often the vector of p-values (length = number of non-control groups) 
      pv <- tryCatch(as.numeric(out$Analysis$p.Value), 
                     error = function(e) rep(NA_real_, nrow(res) - 1)) 
      pv_full <- c(NA_real_, pv) 
      safe_mutate_col(res, "Rank_Dunnett", pv_full) }, 
      error = function(e) { 
        warning("Rank_Dunnett (nparcomp) failed: ", conditionMessage(e)) 
        safe_mutate_col(res, "Rank_Dunnett", rep(NA_real_, nrow(res))) }) 
  }
  
  glht_adj_pvals <- function(model) { 
    g <- tryCatch(multcomp::glht(model, 
                                 linfct = multcomp::mcp(Treatment = "Dunnett"), 
                                 alternative = direction), error = function(e) stop("glht failed: ", 
                                                                                    conditionMessage(e))) 
    s <- broom::tidy(g) # try common column names 
    if ("adj.p.value" %in% colnames(s)) return(s$adj.p.value) 
    if ("p.value" %in% colnames(s)) return(s$p.value) 
    stop("Adjusted p-values not found in glht tidy output") 
  }
  
  if ("GLM_poisson_Dunnett" %in% method) { 
    res <- tryCatch({ mod <- stats::glm(Count ~ Treatment, family = poisson(), data = dataframe) 
    pv <- glht_adj_pvals(mod) 
    pv_full <- c(NA_real_, as.numeric(pv)) 
    safe_mutate_col(res, "GLM_poisson_Dunnett", pv_full) }, 
    error = function(e) { warning("GLM_poisson or post-hoc glht failed: ", 
                                  conditionMessage(e)) 
      safe_mutate_col(res, "GLM_poisson_Dunnett", rep(NA_real_, nrow(res))) }) 
  }
  
  
  if ("GLM_quasipoisson_Dunnett" %in% method) { 
    res <- tryCatch({ 
      mod <- stats::glm(Count ~ Treatment, family = quasipoisson(), data = dataframe) 
      pv <- glht_adj_pvals(mod) 
      pv_full <- c(NA_real_, as.numeric(pv)) 
      safe_mutate_col(res, "GLM_quasipoisson_Dunnett", pv_full) }, 
      error = function(e) { 
        warning("GLM_quasipoisson or post-hoc glht failed: ", conditionMessage(e)) 
        safe_mutate_col(res, "GLM_quasipoisson_Dunnett", rep(NA_real_, nrow(res))) }) 
  }
  
  if ("GLM_nb_Dunnett" %in% method) { 
    res <- tryCatch({ 
      mod <- MASS::glm.nb(Count ~ Treatment, data = dataframe) 
      pv <- glht_adj_pvals(mod) 
      pv_full <- c(NA_real_, as.numeric(pv)) 
      safe_mutate_col(res, "GLM_nb_Dunnett", pv_full) }, 
      error = function(e) { 
        warning("GLM_nb or post-hoc glht failed: ", conditionMessage(e)) 
        safe_mutate_col(res, "GLM_nb_Dunnett", rep(NA_real_, nrow(res))) }) 
  }
  
  if ("Log_Dunnett" %in% method) { 
    res <- tryCatch({ 
      dflog <- dplyr::mutate(dataframe, Count = log(Count + 1)) 
      ptab <- PMCMRplus::dunnettTest(Count ~ Treatment, data = dflog, alternative = direction) 
      pv <- as.numeric(ptab$p.value) 
      pv_full <- c(NA_real_, pv) 
      safe_mutate_col(res, "Log_Dunnett", pv_full) }, 
      error = function(e) { warning("Log_Dunnett failed: ", conditionMessage(e)) 
        safe_mutate_col(res, "Log_Dunnett", rep(NA_real_, nrow(res))) }) 
  }
  
  if ("Sqrt_Dunnett" %in% method) { 
    res <- tryCatch({ 
      dfsqrt <- dplyr::mutate(dataframe, Count = sqrt(Count)) 
      ptab <- PMCMRplus::dunnettTest(Count ~ Treatment, data = dfsqrt, alternative = direction) 
      pv <- as.numeric(ptab$p.value) 
      pv_full <- c(NA_real_, pv) 
      safe_mutate_col(res, "Sqrt_Dunnett", pv_full) }, 
      error = function(e) { warning("Sqrt_Dunnett failed: ", conditionMessage(e)) 
        safe_mutate_col(res, "Sqrt_Dunnett", rep(NA_real_, nrow(res))) }) 
  }
  
  
  if ("Williams" %in% method) { 
    if (direction == "two.sided") { 
      warning("Williams test requires a direction; skipping Williams (direction == 'two.sided').") 
      res <- safe_mutate_col(res, "Williams", rep(NA, nrow(res))) 
    } else { 
      if(direction == "greater") direction1 <- "increasing"
      if(direction == "less") direction1 <- "decreasing"
      res <- tryCatch({ 
        wt <- xeredar::williamsTest(df, resp="Count", trt="Treatment", direction = direction1) %>%
          dplyr::arrange(-dplyr::row_number())
        pv <- ifelse(wt$Signif==".", 1, 0) 
        pv_full <- c(NA_real_, pv) 
        safe_mutate_col(res, "Williams", pv_full) }, 
        error = function(e) { warning("Williams failed: ", conditionMessage(e)) 
          safe_mutate_col(res, "Williams", rep(NA_real_, nrow(res))) 
        }) 
    }
  }
  return(res)
}

# example
'
random_poisson_analysis(dataframe, 
                        method=c("CPCAT", "Dunnett", "Tamhane_Dunnett", 
                                 "Rank_Dunnett","GLM_poisson_Dunnett", 
                                 "Log_Dunnett"), direction="two.sided")
'
## 3.3. add dispersion test ####
random_poisson_disper_ana <- function(dataframe, 
                                      #t0, vmr, t1, t2, 
                                      method, direction) {
  
  
  vmr <- unique(dataframe$vmr)
  t0 <- unique(dataframe$t0)
  t1 <- unique(dataframe$t1)
  t2 <- unique(dataframe$t2)
  
  processed_dataframe <- dataframe |>
    dplyr::mutate(Treatment = as.factor(Treatment)) |>
    dplyr::select(Count, Treatment)
  
  res <- random_poisson_analysis(processed_dataframe, method, direction) |> 
    dplyr::mutate(t0 = t0, .after="s.Effect")
  
  
  if(vmr > 1) {
    
    disp.res <- AER::dispersiontest(stats::glm(Count ~ Treatment, family = poisson, data = processed_dataframe),
                                    alternative = "greater")
    
    res$Dispersion_confirmed <- ifelse(disp.res$estimate > 1 & disp.res$p.value <= 0.05,
                                       "TRUE", "FALSE")
  } else if(vmr < 1) {
    disp.res <- AER::dispersiontest(stats::glm(Count ~ Treatment, family = poisson, data = processed_dataframe),
                                    alternative = "less")
    
    res$Dispersion_confirmed <- ifelse(disp.res$estimate < 1 & disp.res$p.value <= 0.05,
                                       "TRUE", "FALSE")
  } else {
    disp.res <- AER::dispersiontest(stats::glm(Count ~ Treatment, family = poisson, data = processed_dataframe),
                                    alternative = "two.sided")
    
    res$Dispersion_confirmed <- ifelse(disp.res$p.value > 0.05,
                                       "TRUE", "FALSE")
  }
  
  
  #res$t.Mean <- c(t0, t0*(1+t1/100), t0*(1+t2/100))
  res$t.VMR <- rep(vmr, 3)
  res <- res |> 
    tibble::add_column(t.Mean = c(t0, t0*(1+t1/100), t0*(1+t2/100))) |>
    tibble::add_column(t.Effect = c(0, t1, t2)) |>
    dplyr::mutate(t.Var = t.Mean * vmr, 
                  Dispersion = as.numeric(disp.res$estimate),
                  Dispersion_p = as.numeric(disp.res$p.value)) |>
    dplyr::select(all_of(c("Treatment" , "N", "t.Mean", "s.Mean", "t.Var", "s.Var", "t.VMR", 
                           "s.VMR", "s.Effect", "t.Effect", "Dispersion_confirmed", 
                           "Dispersion", "Dispersion_p",
                           method))) |>
    dplyr::mutate(mean_control = t0)
  
  return(res)
}

# example

'
random_poisson_disper_ana(dataframe = dataframe, 
                          method=c("CPCAT", "Dunnett", "Rank_Dunnett", "GLM_poisson_Dunnett"), 
                          direction="two.sided")

'

## 3.4. Analysis multiple RDs ####
random_ana_multiple_rds <- function(dataframe = dataframe, 
                                    #nreps=nreps, 
                                    method= c("CPCAT","Dunnett","Rank_Dunnett", 
                                              "GLM_poisson_Dunnett","GLM_quasipoisson_Dunnett",
                                              "GLM_nb_Dunnett", "Log_Dunnett", "Sqrt_Dunnett",
                                              "Tamhane_Dunnett"), 
                                    direction = "two.sided",
                                    seed = 123){

  
  
  # use data.table and future packages for faster processing
  DT <- dataframe
  data.table::setDT(DT)
  
  groups_per_chunk <- 5000 # number of group_ids to process per chunk
  tmp_output_dir <- "temp_results_chunks" 
  dir.create(tmp_output_dir, showWarnings = FALSE)
  unlink("temp_results_chunks/*")
  
  group_ids <- unique(DT$.id) 
  group_chunks <- split(group_ids, ceiling(seq_along(group_ids) / groups_per_chunk))
  
  process_chunk <- function(gids, DT, chunk_i, tmp_output_dir) {
    # subset DT for these group_ids
    subDT <- DT[.id %in% gids]
    #run per-group summary using data.table by= (fast)
    res_dt <- subDT[, { random_poisson_disper_ana(dataframe = .SD, 
                                                  method = method, 
                                                  direction = direction) }, 
                    by = .id]
    #save partial result
    out_file <- file.path(tmp_output_dir, sprintf("results_chunk_%04d.rds", chunk_i)) 
    saveRDS(res_dt, out_file)
    #return small result invisibly (optional)
    invisible(out_file) 
  }
  
  chunk_indices <- seq_along(group_chunks) 
  message(paste0("Data ID starts with ", min(dataframe$.id), "; Starting parallel processing with total chunk number = ", length(chunk_indices)))
  
  
  p <- progressr::progressor(steps = length(chunk_indices))
  res_files <-  future.apply::future_lapply(chunk_indices, function(i){ 
    p()
    
    Sys.sleep(.2)
    
    gids <- group_chunks[[i]] 
    process_chunk(gids, DT, i, tmp_output_dir) 
    
  }, future.seed = seed)
  
  
  res_files <- unlist(res_files) 
  partial_list <- lapply(res_files, readRDS) 
  final_results <- data.table::rbindlist(partial_list, use.names = TRUE, fill = TRUE)
  
  return(final_results)
  
}

# example
'

# combine data.list and metadata.list into one big dataframe based on .id
dataframe <- dataframe_simulated_effectsize10_reps6 |> dplyr::filter(.id <= 10)

n_cores <- max(1, parallel::detectCores() - 1)
future::plan("multisession", workers = n_cores) 
message("Using ", n_cores, " cores for analysis.")

# Run analysis on all simulated datasets
progressr::with_progress({ 
  ana_res <- random_ana_multiple_rds(dataframe = dataframe)
}) # it takes 10 h

future::plan(sequential) 
'

# 3.5. find the minimal required control mean count in each scenario based on geom_smooth() ####
find_smooth_x <- function(data= results_accuracy, single_method = "CPCAT", x = "mean_control", y = "Accuracy", 
                          vmr = 1, effect_size = "Effect size = 10%", threshold = 87.5) {
  
  
  data[, "x"] <- data[, x]
  data[, "y"] <- data[, y]
  
  data1 <- data |>
    dplyr::filter(method == single_method) |>
    dplyr::filter(t.VMR == vmr) |>
    dplyr::filter(effect == effect_size) |>
    droplevels() |>
    dplyr::mutate(t.VMR = factor(t.VMR))
  
  p <- data1 |>
    ggplot2::ggplot(ggplot2::aes(x=x, y=y)) +
    ggplot2::xlab("Control mean count") +
    ggplot2::ylab("Overall accuracy (%)") +
    ggplot2::geom_smooth(se=FALSE) +
    ggplot2::scale_x_log10(breaks = c(1, 5, 20, 80, 320, 1000)) 
  
  # use ggplot_build to find the code behind the curve - the first element of data in the result is the geom_smooth curve
  pp <- ggplot_build(p)$data[[1]]
  
  
  x_value <- pp |> 
    filter(y >= threshold) |>
    # find the min x
    summarise(min_x = min(x)) |>
    pull(min_x) 
  
  # back log-10 the value
  final_x <-  round(10^x_value)
  
  final <- data.frame(method = single_method, 
                      t.VMR = as.numeric(as.character(vmr)), 
                      effect = effect_size, 
                      threshold = threshold, 
                      min_control_mean_at_each_vmr = final_x,
                      Index = y) 
  
  return(final)
  
}


# for each method 

min_requirement_per_method <- function(
    dataframe,
    select_method = "CPCAT",
    measure = "Accuracy",
    benchmark = 87.5,
    x = "mean_control"
) {
  
  vmr_grid <- sort(unique(dataframe$t.VMR))
  
  effect_levels <- unique(dataframe$effect)
  
  minimal_requirements_min_control_mean_at_each_vmr <-
    lapply(effect_levels, function(eff) {
      
      lapply(vmr_grid, function(vmr) {
        
        find_smooth_x(
          data = dataframe,
          single_method = select_method,
          x = x,
          y = measure,
          vmr = vmr,
          effect_size = eff,
          threshold = benchmark
        )
        
      }) |>
        dplyr::bind_rows()
      
    }) |>
    dplyr::bind_rows() 
  
  f5 <-
    minimal_requirements_min_control_mean_at_each_vmr |>
    dplyr::filter(!is.infinite(min_control_mean_at_each_vmr)) |>
    ggplot2::ggplot(
      ggplot2::aes(
        x = factor(t.VMR),
        y = min_control_mean_at_each_vmr
      )
    ) +
    ggplot2::geom_bar(
      stat = "identity",
      color = "black",
      fill = "black",
      alpha = 0.5,
      linewidth = 0.5
    ) +
    ggplot2::facet_wrap(~effect, scales = "free", nrow = 1) +
    ggplot2::geom_text(
      ggplot2::aes(label = round(min_control_mean_at_each_vmr, 1)),
      vjust = 1.5,
      size = 2.5,
      color = "white"
    ) +
    ggplot2::theme_classic() +
    ggplot2::xlab("Variance-to-mean ratio (VMR)") +
    ggplot2::ylab("Minimum mean control count required") +
    ggplot2::theme(
      strip.text = ggplot2::element_text(size = 10, face = "bold"),
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1),
      panel.spacing = grid::unit(1.5, "lines"),
      strip.background = ggplot2::element_rect(fill = "white"),
      panel.grid.major = ggplot2::element_line(
        color = "lightgrey",
        linewidth = 0.1
      ),
      panel.grid.minor = ggplot2::element_line(
        color = "lightgrey",
        linewidth = 0.1
      )
    )
  
  list(
    minimum_requirement =
      minimal_requirements_min_control_mean_at_each_vmr,
    plot = f5
  )
}
