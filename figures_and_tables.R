# Result Visualization 

# Load simulation results and combine them
load("~/CPCAT_manu_final_simu/output/simulated_results_effectsize10_reps6.rda")
load("~/CPCAT_manu_final_simu/output/simulated_results_effectsize35_reps6.rda")
load("~/CPCAT_manu_final_simu/output/simulated_results_effectsize65_reps6.rda")


simulated_results_effectsize10_reps6 <- simulated_results_effectsize10_reps6 |> 
  dplyr::mutate(effect = "Effect size = 10%") 
simulated_results_effectsize35_reps6 <-  simulated_results_effectsize35_reps6 |>
  dplyr::mutate(effect = "Effect size = 35%")
simulated_results_effectsize65_reps6 <- simulated_results_effectsize65_reps6 |> 
  dplyr::mutate(effect = "Effect size = 65%")

simulated_results <- dplyr::bind_rows(simulated_results_effectsize10_reps6,
                                      simulated_results_effectsize35_reps6,
                                      simulated_results_effectsize65_reps6) 
alpha <- 0.05

# set up for plotting
method_level <- c("Dunnett", "Tamhane_Dunnett",  "Sqrt_Dunnett",
                  "Log_Dunnett", "Rank_Dunnett", "GLM_nb_Dunnett", 
                  "GLM_quasipoisson_Dunnett", "GLM_poisson_Dunnett", "CPCAT")

strip <- strip_themed(background_x = elem_list_rect(fill = c(rep("blue",6), "#888888",
                                                             rep("coral",9))))
strip_selected <- strip_themed(background_x = elem_list_rect(fill = c(rep("blue",2),
                                                                      "#888888", 
                                                                      rep("coral",3))))

strip_dispersion <- strip_themed(background_x = 
                                   elem_list_rect(fill = c("Underdispersed" = "blue", 
                                                           "Equidispersed" = "#888888", 
                                                           "Overdispersed" = "coral")))

bPalette <- c("CPCAT"="red", "Dunnett"="purple","Rank_Dunnett"= "#E69F00",
              "GLM_nb_Dunnett"= "#56B4E9","GLM_poisson_Dunnett"= "#009E73", 
              "Tamhane_Dunnett"="thistle1", "Log_Dunnett"= "lawngreen", 
              "Sqrt_Dunnett"="grey",
              "GLM_quasipoisson_Dunnett"= "#000000")



palette.vmr <- c("0.1" = paletteer::paletteer_d("RColorBrewer::Blues")[3], 
                 "0.25" = paletteer::paletteer_d("RColorBrewer::Blues")[4],
                 "0.5" = paletteer::paletteer_d("RColorBrewer::Blues")[5],
                 "0.7" = paletteer::paletteer_d("RColorBrewer::Blues")[6], 
                 "0.8" = paletteer::paletteer_d("RColorBrewer::Blues")[7], 
                 "0.9" = paletteer::paletteer_d("RColorBrewer::Blues")[8],
                 "1" = "#888888", 
                 "1.1" = "pink3", #paletteer::paletteer_d("RColorBrewer::Reds")[1],  
                 "1.05" = "lightpink", # paletteer::paletteer_d("RColorBrewer::Reds")[2],  
                 "1.2" = paletteer::paletteer_d("RColorBrewer::Reds")[3],
                 "1.5" = paletteer::paletteer_d("RColorBrewer::Reds")[4],  
                 "2.5" = paletteer::paletteer_d("RColorBrewer::Reds")[5],  
                 "5" = paletteer::paletteer_d("RColorBrewer::Reds")[6],
                 "10" = paletteer::paletteer_d("RColorBrewer::Reds")[7],  
                 "50" = paletteer::paletteer_d("RColorBrewer::Reds")[8], 
                 "100" = paletteer::paletteer_d("RColorBrewer::Reds")[9])


# Figures for main texts 
## 1. False positive rate ####
# Calculate PROBs for false positives

results_FP_all <- simulated_results |> 
  dplyr::filter(Treatment == "T1") |>
  dplyr::select(mean_control, effect, t.VMR, CPCAT, Dunnett, Rank_Dunnett,
                GLM_poisson_Dunnett, GLM_quasipoisson_Dunnett, GLM_nb_Dunnett,
                Log_Dunnett, Sqrt_Dunnett, Tamhane_Dunnett
  ) |>
  tidyr::pivot_longer(!c(mean_control, t.VMR, effect), names_to = "method", values_to = "p.value") |>
  dplyr::group_by(t.VMR, mean_control, method, effect) |> 
  dplyr::mutate(method = factor(method, levels = method_level)) |>
  # extract the number of false negative for each method
  dplyr::summarise(n_total = dplyr::n(), n_total_work = sum(!is.na(p.value), na.rm = TRUE), 
                   n_sig=sum(p.value < alpha, na.rm = TRUE)) |>
  dplyr::mutate(PROB = n_sig/n_total_work*100, PROB_total = n_sig/n_total*100)   # Note: datasets that do not match 50% effect is not removed

### Figure S7: False positive rate for different methods under different VMRs ####

custom_FPR <- list(
  scale_y_continuous(limits = c(0, 10), breaks = c(5, 10)),
  scale_y_continuous(limits = c(0, 10), breaks = c(5, 10)),
  scale_y_continuous(limits = c(0, 10), breaks = c(5, 10)),
  scale_y_continuous(limits = c(0, 10), breaks = c(5, 10)),
  scale_y_continuous(limits = c(0, 10), breaks = c(5, 10)),
  scale_y_continuous(limits = c(0, 10), breaks = c(5, 10)),
  scale_y_continuous(limits = c(0, 10), breaks = c(5, 10)),
  scale_y_continuous(limits = c(0, 10), breaks = c(5, 10)),
  scale_y_continuous(limits = c(0, 10), breaks = c(5, 10)),
  scale_y_continuous(limits = c(0, 10), breaks = c(5, 10)),
  scale_y_continuous(limits = c(0, 15), breaks = c(5, 10, 15)),
  scale_y_continuous(limits = c(0, 25), breaks = c(5, 10, 15, 20)),
  scale_y_continuous(limits = c(0, 50), breaks = c(5, 10, 20, 30, 40)),
  scale_y_continuous(limits = c(0, 60), breaks = c(5, 10, 20, 40, 60)),
  scale_y_continuous(limits = c(0, 90), breaks = c(5, 20, 50, 80)),
  scale_y_continuous(limits = c(0, 90), breaks = c(5, 20, 50, 80))
  
)

s7 <- results_FP_all |>
  dplyr::mutate(Dispersion = dplyr::case_when(t.VMR > 1 ~ "Overdispersed",
                                              t.VMR == 1 ~ "Equidispersed",
                                              t.VMR < 1 ~ "Underdispersed"),
                t.VMR = as.factor(t.VMR)) |>
  dplyr::mutate(Dispersion = factor(Dispersion, levels = c("Underdispersed", 
                                                           "Equidispersed", "Overdispersed"))) |>
  as.data.frame() |>
  ggplot2::ggplot(ggplot2::aes(x=mean_control, y=PROB, color=method)) +
  ggplot2::geom_point(size=0.6) + 
  ggh4x::facet_wrap2(~t.VMR, strip=strip, 
                     scales="free",
                     labeller=labeller(t.VMR = spaceNtime::label_facet(results_FP_all$t.VMR, "VMR = ")))+
  ggh4x::facetted_pos_scales(y = custom_FPR) +
  ggplot2::scale_color_manual(values=bPalette)+
  ggplot2::theme_classic() +
  ggplot2::theme(strip.text = element_text(colour = "white"))+
  ggplot2::xlab("Control mean count") +
  ggplot2::ylab("False positive rate (%)") +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::geom_smooth(se=FALSE) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE, title="Method")) +
  ggplot2::scale_x_log10(breaks = c(1, 5, 20, 80, 320, 1000)) +
  ggplot2::theme(#panel.spacing = grid::unit(1.5, "lines"), 
    strip.background = element_rect(fill="white"),
    panel.grid.major = element_line(color = "lightgrey",
                                    size = 0.1,
                                    linetype = 1)
  )

cowplot::ggdraw(s7) + 
  cowplot::draw_label("A", x = 0.03, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("B", x = 0.275, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("C", x = 0.52, y = 0.98, size = 14, fontface = "bold")+
  cowplot::draw_label("D", x = 0.764, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("E", x = 0.03, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("F", x = 0.275, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("G", x = 0.52, y = 0.76, size = 14, fontface = "bold")+
  cowplot::draw_label("H", x = 0.764, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("I", x = 0.03, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("J", x = 0.275, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("K", x = 0.52, y = 0.535, size = 14, fontface = "bold")+
  cowplot::draw_label("L", x = 0.764, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("M", x = 0.03, y = 0.318, size = 14, fontface = "bold") +
  cowplot::draw_label("N", x = 0.275, y = 0.318, size = 14, fontface = "bold") +
  cowplot::draw_label("O", x = 0.52, y = 0.318, size = 14, fontface = "bold")+
  cowplot::draw_label("P", x = 0.764, y = 0.318, size = 14, fontface = "bold")

ggsave("output/figures/FigureS7_FPR_different_methods.tiff", width=12, height=10, bg="white")

### Figure 2: False positive rate for CPCAT under different VMRs ####

# Summary statistics for CPCAT
results_FP_all |>
  dplyr::filter(method == "CPCAT") |>
  dplyr::select(t.VMR, PROB) |>
  dplyr::group_by(t.VMR) |>
  # remove all PROB = 0
  dplyr::filter(sum(PROB) != 0) |>
  dplyr::summarise(shapiro.p = rstatix::shapiro_test(PROB)$p.value,
                   mean_FPR = round(mean(PROB),2),
                   median_FPR = round(median(PROB),2)) |>
  View()


f2 <- results_FP_all |>
  dplyr::filter(method == "CPCAT") |>
  dplyr::mutate(Dispersion = dplyr::case_when(t.VMR > 1 ~ "Overdispersed",
                                              t.VMR == 1 ~ "Equidispersed",
                                              t.VMR < 1 ~ "Underdispersed"),
                t.VMR = as.factor(t.VMR)) |>
  dplyr::mutate(Dispersion = factor(Dispersion, levels = c("Underdispersed", 
                                                           "Equidispersed", "Overdispersed"))) |>
  as.data.frame() |>
  ggplot2::ggplot(ggplot2::aes(x=mean_control, y=PROB, color=t.VMR)) +
  ggplot2::geom_point(size=0.6) + 
  ggplot2::scale_color_manual(values=palette.vmr, drop=FALSE)+
  ggplot2::theme_classic() +
  ggh4x::facet_wrap2(~Dispersion, strip=strip_dispersion, scales="fixed")+
  ggplot2::theme(strip.text = element_text(colour = "white"))+
  ggplot2::xlab("Control mean count") +
  ggplot2::ylab("False positive rate (%)") +
  ggplot2::ylim(0, 90) +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE, title="VMR")) +
  ggplot2::scale_x_log10(breaks = c(1, 5, 20, 80, 320, 1000)) +
  ggplot2::scale_y_continuous(limits = c(0, 90), breaks = c(5, 10, 20, 40, 60, 80))+
  ggplot2::geom_smooth(se=FALSE) +
  ggplot2::theme(panel.spacing = grid::unit(1.5, "lines"), 
                 strip.background =element_rect(fill="white"),
                 panel.grid.major = element_line(color = "lightgrey",
                                                 size = 0.1,
                                                 linetype = 1)
  )

cowplot::ggdraw(f2) + 
  cowplot::draw_label("A", x = 0.038, y = 0.97, size = 14, fontface = "bold") +
  cowplot::draw_label("B", x = 0.363, y = 0.97, size = 14, fontface = "bold") +
  cowplot::draw_label("C", x = 0.685, y = 0.97, size = 14, fontface = "bold") 

ggsave("output/figures/Figure2_FPR_CPCAT_all.tiff", width=10, height=5, bg="white")

# boxplot
results_FP_all |>
  dplyr::filter(method == "CPCAT") |>
  dplyr::mutate(Dispersion = dplyr::case_when(t.VMR > 1 ~ "Overdispersed",
                                              t.VMR == 1 ~ "Equidispersed",
                                              t.VMR < 1 ~ "Underdispersed"),
                t.VMR = as.factor(t.VMR)) |>
  dplyr::mutate(Dispersion = factor(Dispersion, levels = c("Underdispersed", 
                                                           "Equidispersed", "Overdispersed"))) |>
  as.data.frame() |>
  ggplot2::ggplot(ggplot2::aes(x=t.VMR, y=PROB, color=t.VMR)) +
  ggplot2::geom_boxplot()+
  ggplot2::scale_color_manual(values=palette.vmr, drop=FALSE)+
  ggplot2::theme_classic() +
  ggplot2::theme(strip.text = element_text(colour = "white"))+
  ggplot2::xlab("VMR") +
  ggplot2::ylab("False positive rate (%)") +
  ggplot2::ylim(0, 90) +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE, title="VMR")) +
  ggplot2::scale_y_continuous(limits = c(0, 90), breaks = c(5, 10, 20, 40, 60, 80))+
  ggplot2::theme(panel.spacing = grid::unit(1.5, "lines"), 
                 strip.background =element_rect(fill="white"),
                 panel.grid.major = element_line(color = "lightgrey",
                                                 size = 0.1,
                                                 linetype = 1)
  )


## 2. False negative rate ####

# Calculate PROBs for false negatives

results_FN_all <- simulated_results |> 
  dplyr::filter(Treatment == "T2") |>
  dplyr::select(mean_control, effect, t.VMR, CPCAT, Dunnett, Rank_Dunnett,
                GLM_poisson_Dunnett, GLM_quasipoisson_Dunnett, GLM_nb_Dunnett,
                Log_Dunnett, Sqrt_Dunnett, Tamhane_Dunnett
  ) |>
  tidyr::pivot_longer(!c(mean_control, t.VMR, effect), names_to = "method", values_to = "p.value") |>
  dplyr::group_by(t.VMR, mean_control, method, effect) |> 
  dplyr::mutate(method = factor(method, levels = method_level)) |>
  # extract the number of false negative for each method
  dplyr::summarise(n_total = dplyr::n(), n_total_work = sum(!is.na(p.value), na.rm = TRUE), n_sig=sum(p.value > alpha, na.rm = TRUE)) |>
  dplyr::mutate(PROB = n_sig/n_total_work*100, PROB_total = n_sig/n_total*100)   # Note: datasets that do not match 50% effect is not removed


# Summary statistics for CPCAT
results_FN_all |>
  dplyr::filter(method == "CPCAT") |>
  dplyr::select(t.VMR, effect, PROB) |>
  dplyr::group_by(effect, t.VMR) |>
  # remove all PROB = 0
  dplyr::filter(sum(PROB) != 0) |>
  dplyr::summarise(shapiro.p = rstatix::shapiro_test(PROB)$p.value,
                   mean_FNR = round(mean(PROB), 2),
                   median_FNR = round(median(PROB), 2)) |>
  View()

### Figure S4: False negative rate at 10% effect for different methods ####

s4 <- results_FN_all |>
  dplyr::filter(effect == "Effect size = 10%") |>
  dplyr::mutate(Dispersion = dplyr::case_when(t.VMR > 1 ~ "Overdispersed",
                                              t.VMR == 1 ~ "Equidispersed",
                                              t.VMR < 1 ~ "Underdispersed"),
                t.VMR = as.factor(t.VMR)) |>
  dplyr::mutate(Dispersion = factor(Dispersion, levels = c("Underdispersed", 
                                                           "Equidispersed", "Overdispersed"))) |>
  as.data.frame() |>
  ggplot2::ggplot(ggplot2::aes(x=mean_control, y=PROB, color=method)) +
  ggplot2::geom_point(size=0.6) + 
  ggh4x::facet_wrap2(~t.VMR, strip=strip, 
                     scales="free",
                     labeller=labeller(t.VMR = spaceNtime::label_facet(results_FN_all$t.VMR, "VMR = ")))+
  ggplot2::scale_color_manual(values=bPalette)+
  ggplot2::theme_classic() +
  ggplot2::theme(strip.text = element_text(colour = "white"))+
  ggplot2::xlab("Control mean count") +
  ggplot2::ylab("False negative rate (%)") +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE, title="Method")) +
  ggplot2::scale_x_log10(breaks = c(1, 5, 20, 80, 320, 1000)) +
  ggplot2::scale_y_continuous(breaks = c(0, 20, 40, 60, 80, 100), limits = c(0, 100)) +
  ggplot2::ylim(0, 100) +
  ggplot2::geom_smooth(se=FALSE) +
  ggplot2::theme(#panel.spacing = grid::unit(1.5, "lines"), 
    strip.background =element_rect(fill="white"),
    panel.grid.major = element_line(color = "lightgrey",
                                    size = 0.1,
                                    linetype = 1)
  )

cowplot::ggdraw(s4) + 
  cowplot::draw_label("A", x = 0.03, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("B", x = 0.275, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("C", x = 0.52, y = 0.98, size = 14, fontface = "bold")+
  cowplot::draw_label("D", x = 0.765, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("E", x = 0.03, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("F", x = 0.275, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("G", x = 0.52, y = 0.76, size = 14, fontface = "bold")+
  cowplot::draw_label("H", x = 0.765, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("I", x = 0.03, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("J", x = 0.275, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("K", x = 0.52, y = 0.535, size = 14, fontface = "bold")+
  cowplot::draw_label("L", x = 0.765, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("M", x = 0.03, y = 0.318, size = 14, fontface = "bold") +
  cowplot::draw_label("N", x = 0.275, y = 0.318, size = 14, fontface = "bold") +
  cowplot::draw_label("O", x = 0.52, y = 0.318, size = 14, fontface = "bold")+
  cowplot::draw_label("P", x = 0.765, y = 0.318, size = 14, fontface = "bold")


ggsave("output/figures/FigureS4_FNR_effectsize_all_methods_effectsize10.tiff", width=12, height=10, bg="white")

### Figure S5: False negative rate at 35% effect for different methods ####
s5 <- results_FN_all |>
  dplyr::filter(effect == "Effect size = 35%") |>
  dplyr::mutate(Dispersion = dplyr::case_when(t.VMR > 1 ~ "Overdispersed",
                                              t.VMR == 1 ~ "Equidispersed",
                                              t.VMR < 1 ~ "Underdispersed"),
                t.VMR = as.factor(t.VMR)) |>
  dplyr::mutate(Dispersion = factor(Dispersion, levels = c("Underdispersed", 
                                                           "Equidispersed", "Overdispersed"))) |>
  as.data.frame() |>
  ggplot2::ggplot(ggplot2::aes(x=mean_control, y=PROB, color=method)) +
  ggplot2::geom_point(size=0.6) + 
  ggh4x::facet_wrap2(~t.VMR, strip=strip, 
                     scales="free",
                     labeller=labeller(t.VMR = spaceNtime::label_facet(results_FN_all$t.VMR, "VMR = ")))+
  ggplot2::scale_color_manual(values=bPalette)+
  ggplot2::theme_classic() +
  ggplot2::theme(strip.text = element_text(colour = "white"))+
  ggplot2::xlab("Control mean count") +
  ggplot2::ylab("False negative rate (%)") +
  ggplot2::ylim(0, 100) +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE, title="Method")) +
  ggplot2::scale_x_log10(breaks = c(1, 5, 20, 80, 320, 1000)) +
  ggplot2::scale_y_continuous(breaks = c(0, 20, 40, 60, 80, 100), limits = c(0, 100)) +
  ggplot2::geom_smooth(se=FALSE) +
  ggplot2::theme(#panel.spacing = grid::unit(1.5, "lines"), 
    strip.background =element_rect(fill="white"),
    panel.grid.major = element_line(color = "lightgrey",
                                    size = 0.1,
                                    linetype = 1)
  )

cowplot::ggdraw(s5) + 
  cowplot::draw_label("A", x = 0.03, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("B", x = 0.275, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("C", x = 0.52, y = 0.98, size = 14, fontface = "bold")+
  cowplot::draw_label("D", x = 0.765, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("E", x = 0.03, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("F", x = 0.275, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("G", x = 0.52, y = 0.76, size = 14, fontface = "bold")+
  cowplot::draw_label("H", x = 0.765, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("I", x = 0.03, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("J", x = 0.275, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("K", x = 0.52, y = 0.535, size = 14, fontface = "bold")+
  cowplot::draw_label("L", x = 0.765, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("M", x = 0.03, y = 0.318, size = 14, fontface = "bold") +
  cowplot::draw_label("N", x = 0.275, y = 0.318, size = 14, fontface = "bold") +
  cowplot::draw_label("O", x = 0.52, y = 0.318, size = 14, fontface = "bold")+
  cowplot::draw_label("P", x = 0.765, y = 0.318, size = 14, fontface = "bold")

ggsave("output/figures/FigureS5_FNR_effectsize_all_methods_effectsize35.tiff", width=12, height=10, bg="white")

### Figure S6: False negative rate at 65% effect for different methods ####
s6 <- results_FN_all |>
  dplyr::filter(effect == "Effect size = 65%") |>
  dplyr::mutate(Dispersion = dplyr::case_when(t.VMR > 1 ~ "Overdispersed",
                                              t.VMR == 1 ~ "Equidispersed",
                                              t.VMR < 1 ~ "Underdispersed"),
                t.VMR = as.factor(t.VMR)) |>
  dplyr::mutate(Dispersion = factor(Dispersion, levels = c("Underdispersed", 
                                                           "Equidispersed", "Overdispersed"))) |>
  as.data.frame() |>
  ggplot2::ggplot(ggplot2::aes(x=mean_control, y=PROB, color=method)) +
  ggplot2::geom_point(size=0.6) + 
  ggh4x::facet_wrap2(~t.VMR, strip=strip, 
                     scales="free",
                     labeller=labeller(t.VMR = spaceNtime::label_facet(results_FN_all$t.VMR, "VMR = ")))+
  ggplot2::scale_color_manual(values=bPalette)+
  ggplot2::theme_classic() +
  ggplot2::theme(strip.text = element_text(colour = "white"))+
  ggplot2::xlab("Control mean count") +
  ggplot2::ylab("False negative rate (%)") +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE, title="Method")) +
  ggplot2::scale_x_log10(breaks = c(1, 5, 20, 80, 320, 1000)) +
  ggplot2::scale_y_continuous(breaks = c(0, 20, 40, 60, 80, 100), limits = c(0, 100)) +
  ggplot2::geom_smooth(se=FALSE) +
  ggplot2::theme(#panel.spacing = grid::unit(1.5, "lines"), 
    strip.background =element_rect(fill="white"),
    panel.grid.major = element_line(color = "lightgrey",
                                    size = 0.1,
                                    linetype = 1)
  )

cowplot::ggdraw(s6) + 
  cowplot::draw_label("A", x = 0.03, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("B", x = 0.275, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("C", x = 0.52, y = 0.98, size = 14, fontface = "bold")+
  cowplot::draw_label("D", x = 0.765, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("E", x = 0.03, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("F", x = 0.275, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("G", x = 0.52, y = 0.76, size = 14, fontface = "bold")+
  cowplot::draw_label("H", x = 0.765, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("I", x = 0.03, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("J", x = 0.275, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("K", x = 0.52, y = 0.535, size = 14, fontface = "bold")+
  cowplot::draw_label("L", x = 0.765, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("M", x = 0.03, y = 0.318, size = 14, fontface = "bold") +
  cowplot::draw_label("N", x = 0.275, y = 0.318, size = 14, fontface = "bold") +
  cowplot::draw_label("O", x = 0.52, y = 0.318, size = 14, fontface = "bold")+
  cowplot::draw_label("P", x = 0.765, y = 0.318, size = 14, fontface = "bold")


ggsave("output/figures/FigureS6_FNR_effectsize_all_methods_effectsize65.tiff", width=12, height=10, bg="white")

### Figure 3. False negative rate for CPCAT method ####

results_FN_all |>
  dplyr::filter(method == "CPCAT") |>
  dplyr::filter(effect == "Effect size = 10%") |>
  dplyr::filter(t.VMR ==1) |>
  dplyr::filter(PROB < 20) |>
  dplyr::select(t.VMR, PROB, mean_control) |>
  dplyr::group_by(t.VMR) |>
  dplyr::summarise(min_count = min(mean_control))

results_FN_all |>
  # remove all PROB = 0
  dplyr::filter(method == "CPCAT") |>
  dplyr::filter(sum(PROB) != 0) |>
  dplyr::summarise(shapiro.p = rstatix::shapiro_test(PROB)$p.value,
                   mean_FNR = round(mean(PROB),2),
                   median_FNR = round(median(PROB),2)) 

f3 <- results_FN_all |>
  dplyr::filter(method == "CPCAT") |>
  dplyr::mutate(Dispersion = dplyr::case_when(t.VMR > 1 ~ "Overdispersed",
                                              t.VMR == 1 ~ "Equidispersed",
                                              t.VMR < 1 ~ "Underdispersed"),
                t.VMR = as.factor(t.VMR)) |>
  dplyr::mutate(Dispersion = factor(Dispersion, levels = c("Underdispersed", 
                                                           "Equidispersed", "Overdispersed"))) |>
  as.data.frame() |>
  ggplot2::ggplot(ggplot2::aes(x=mean_control, y=PROB, color=t.VMR)) +
  ggplot2::geom_point(size=0.6) + 
  ggplot2::scale_color_manual(values=palette.vmr)+
  ggplot2::theme_classic() +
  ggplot2::facet_wrap(~effect, scales="fixed", nrow = 1)+
  ggplot2::xlab("Control mean count") +
  ggplot2::ylab("False negative rate (%)") +
  ggplot2::ylim(0, 100) +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE, title="VMR")) +
  ggplot2::geom_smooth(se=FALSE) +
  ggplot2::scale_x_log10(breaks = c(1, 5, 20, 80, 320, 1000)) +
  ggplot2::scale_y_continuous(breaks = c(0, 20, 40, 60, 80, 100), limits = c(0, 100)) +
  ggplot2::theme(panel.spacing = grid::unit(1.5, "lines"), 
                 strip.background =element_rect(fill="white"),
                 panel.grid.major = element_line(color = "lightgrey",
                                                 size = 0.1,
                                                 linetype = 1)
  )


cowplot::ggdraw(f3) + 
  cowplot::draw_label("A", x = 0.038, y = 0.97, size = 14, fontface = "bold") +
  cowplot::draw_label("B", x = 0.363, y = 0.97, size = 14, fontface = "bold") +
  cowplot::draw_label("C", x = 0.685, y = 0.97, size = 14, fontface = "bold") 

ggsave("output/figures/Figure3_FNR_CPCAT_all.tiff", width=10, height=5, bg="white")


## 3. Accuracy of methods ####
results_accuracy <- results_FP_all |> 
  dplyr::mutate(FP = PROB) |>
  dplyr::select(t.VMR, mean_control, method, FP, effect) |>
  dplyr::left_join(results_FN_all |>
                     dplyr::mutate(FN = PROB) |>
                     dplyr::select(t.VMR, mean_control, method, FN, effect), 
                   by=c("t.VMR", "mean_control", "method", "effect")) |>
  dplyr::mutate(Accuracy = (100-FP + 100-FN)/200*100)

### Figure 4: Accuracy of CPCAT ####

results_accuracy |>
  dplyr::select(Accuracy, effect, method) |>
  dplyr::group_by(method, effect) |>
  # remove all PROB = 0
  dplyr::filter(sum(Accuracy) != 0) |>
  dplyr::summarise(shapiro.p = rstatix::shapiro_test(Accuracy)$p.value,
                   mean_accuracy = round(mean(Accuracy),2),
                   median_accuracy = round(median(Accuracy),2)) |>
  View()


f4 <- results_accuracy |>
  dplyr::mutate(Dispersion = dplyr::case_when(t.VMR > 1 ~ "Overdispersed",
                                              t.VMR == 1 ~ "Equidispersed",
                                              t.VMR < 1 ~ "Underdispersed")) |>
  dplyr::mutate(Dispersion = factor(Dispersion, levels = c("Underdispersed", 
                                                           "Equidispersed", "Overdispersed"))) |>
  dplyr::filter(method %in% c("CPCAT")) |>
  dplyr::mutate(t.VMR = factor(t.VMR)) |>
  ggplot2::ggplot(ggplot2::aes(x=mean_control, y=Accuracy, color=t.VMR)) +
  ggplot2::geom_point(size=0.6) + 
  ggplot2::scale_color_manual(values=palette.vmr)+
  ggplot2::theme_classic() +
  ggplot2::facet_wrap(~effect, scales="fixed", nrow = 1)+
  ggplot2::xlab("Control mean count") +
  ggplot2::ylab("Overall accuracy (%)") +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE, title="VMR")) +
  ggplot2::annotate("rect", fill = "#C7E9C0FF", alpha = 0.3, 
                    xmin=1, xmax=1000, ymin=87.5, ymax=100) +
  ggplot2::geom_smooth(se=FALSE, span = 0.75) +
  ggplot2::scale_x_log10(breaks = c(1, 5, 20, 80, 320, 1000)) +
  ggplot2::scale_y_continuous(breaks = c(40, 60, 80, 100), limits = c(40, 100)) +
  ggplot2::theme(panel.spacing = grid::unit(1.5, "lines"), 
                 strip.background =element_rect(fill="white"),
                 panel.grid.major = element_line(color = "lightgrey",
                                                 size = 0.1,
                                                 linetype = 1)
  )

cowplot::ggdraw(f4) + 
  cowplot::draw_label("A", x = 0.038, y = 0.97, size = 14, fontface = "bold") +
  cowplot::draw_label("B", x = 0.363, y = 0.97, size = 14, fontface = "bold") +
  cowplot::draw_label("C", x = 0.685, y = 0.97, size = 14, fontface = "bold") 


ggsave("output/figures/Figure4_Accuracy_CPCAT_curves.tiff", width=10, height=5, bg="white")


### Acceptable accuracy ####
# The minimal requirement is extracted based on the loess (Locally Weighted Regression)

### Figure 5: minimal requirements plot for CPCAT ####

cpcat_minimal_requirements_min_control_mean_at_each_vmr <- min_requirement_per_method(dataframe = results_accuracy, 
                                                                                      select_method = "CPCAT")

f5 <- cpcat_minimal_requirements_min_control_mean_at_each_vmr$plot

cowplot::ggdraw(f5) + 
  cowplot::draw_label("A", x = 0.04, y = 0.97, size = 14, fontface = "bold") +
  cowplot::draw_label("B", x = 0.37, y = 0.97, size = 14, fontface = "bold") +
  cowplot::draw_label("C", x = 0.7, y = 0.97, size = 14, fontface = "bold") 

ggsave("output/figures/Figure5_Minimum mean control count per VMR for 87.5% overall accuracy.tiff",
       width=10, height=4, bg="white")


### Figure 6: Accuracy of all methods at selected VMRs at 35% effect size ####

View(results_accuracy |>
       dplyr::group_by(method) |>
       dplyr::filter(effect =="Effect size = 65%") |>
       dplyr::summarise(shapiro.p = rstatix::shapiro_test(Accuracy)$p.value,
                        mean_accuracy = round(mean(Accuracy),2),
                        median_accuracy = round(median(Accuracy),2)))


results_accuracy |> 
  # boxplot
  ggplot2::ggplot(ggplot2::aes(x = method, y = Accuracy, fill = method)) +
  ggplot2::annotate("rect", fill = "#C7E9C0FF", alpha = 0.3, 
                    xmin=0, xmax=10, ymin=87.5, ymax=100) +
  ggplot2::geom_boxplot(color = "black", alpha = 0.7) +
  ggplot2::facet_wrap(~effect)+
  ggplot2::theme_classic() +
  ggplot2::scale_fill_manual(values=bPalette)+
  ggplot2::ylab("Overall accuracy (%)") +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE, title="Method")) +
  ggplot2::theme(panel.spacing = grid::unit(1.5, "lines"), 
                 strip.background =element_rect(fill="white"),
                 panel.grid.major = element_line(color = "lightgrey",
                                                 size = 0.1,
                                                 linetype = 1),
                 panel.grid.minor = element_line(color = "lightgrey",
                                                 size = 0.1,
                                                 linetype = 1),
                 axis.title.x=element_blank(),
                 axis.text.x=element_blank(),
                 axis.ticks.x=element_blank())



f6 <- results_accuracy |>
  dplyr::filter(t.VMR %in% c(0.25, 0.5, 1, 2.5, 5, 10)) |>
  dplyr::filter(effect == "Effect size = 35%") |>
  dplyr::mutate(t.VMR = factor(t.VMR)) |>
  ggplot2::ggplot(ggplot2::aes(x=mean_control, y=Accuracy, color=method)) +
  ggplot2::geom_point(size=0.6) + 
  ggplot2::theme_classic() +
  ggplot2::theme(strip.text = element_text(colour = "white"))+
  ggh4x::facet_wrap2(~t.VMR, strip=strip_selected, scales="free",
                     labeller=labeller(t.VMR = spaceNtime::label_facet(results_accuracy$t.VMR, "VMR = ")))+
  ggplot2::scale_color_manual(values=bPalette)+
  ggplot2::xlab("Control mean count") +
  ggplot2::ylab("Overall accuracy (%)") +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE, title="Method")) +
  ggplot2::annotate("rect", fill = "#C7E9C0FF", alpha = 0.3, 
                    xmin=1, xmax=1000, ymin=87.5, ymax=100) +
  ggplot2::geom_smooth(se=FALSE) +
  ggplot2::scale_x_log10(breaks = c(1, 5, 20, 80, 320, 1000)) +
  ggplot2::scale_y_continuous(breaks = c(40, 60, 80, 100), limits = c(40, 100)) +
  ggplot2::theme(panel.spacing = grid::unit(1.5, "lines"), 
                 strip.background =element_rect(fill="white"),
                 panel.grid.major = element_line(color = "lightgrey",
                                                 size = 0.1,
                                                 linetype = 1)
  )

cowplot::ggdraw(f6) + 
  cowplot::draw_label("A", x = 0.04, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("B", x = 0.37, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("C", x = 0.7, y = 0.98, size = 14, fontface = "bold")+
  cowplot::draw_label("D", x = 0.04, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("E", x = 0.37, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("F", x = 0.7, y = 0.535, size = 14, fontface = "bold")

ggsave("output/figures/Figure6_Accuracy_allmethod_selectedVMRs_effectsize35.tiff", width=10, height=8, bg="white")


### Figure S1: curves - Accuracy of all methods with 10% effect####
s1 <- results_accuracy |>
  dplyr::filter(effect == "Effect size = 10%") |>
  dplyr::mutate(t.VMR = factor(t.VMR)) |>
  ggplot2::ggplot(ggplot2::aes(x=mean_control, y=Accuracy, color=method)) +
  ggplot2::geom_point(size=0.6) + 
  ggplot2::theme_classic() +
  ggplot2::theme(strip.text = element_text(colour = "white"))+
  ggh4x::facet_wrap2(~t.VMR, strip=strip, scales="free",
                     labeller=labeller(t.VMR = spaceNtime::label_facet(results_accuracy$t.VMR, "VMR = ")))+
  ggplot2::scale_color_manual(values=bPalette)+
  ggplot2::xlab("Control mean count") +
  ggplot2::ylab("Overall accuracy (%)") +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE, title="Method")) +
  ggplot2::annotate("rect", fill = "#C7E9C0FF", alpha = 0.3, 
                    xmin=1, xmax=1000, ymin=87.5, ymax=100) +
  ggplot2::geom_smooth(se=FALSE) +
  ggplot2::scale_x_log10(breaks = c(1, 5, 20, 80, 320, 1000)) +
  ggplot2::scale_y_continuous(breaks = c(40, 60, 80, 100), limits = c(40, 100)) +
  ggplot2::theme(#panel.spacing = grid::unit(1.5, "lines"), 
    strip.background =element_rect(fill="white"),
    panel.grid.major = element_line(color = "lightgrey",
                                    size = 0.1,
                                    linetype = 1)
  )

cowplot::ggdraw(s1) + 
  cowplot::draw_label("A", x = 0.032, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("B", x = 0.275, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("C", x = 0.52, y = 0.98, size = 14, fontface = "bold")+
  cowplot::draw_label("D", x = 0.767, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("E", x = 0.032, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("F", x = 0.275, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("G", x = 0.52, y = 0.76, size = 14, fontface = "bold")+
  cowplot::draw_label("H", x = 0.767, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("I", x = 0.032, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("J", x = 0.275, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("K", x = 0.52, y = 0.535, size = 14, fontface = "bold")+
  cowplot::draw_label("L", x = 0.767, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("M", x = 0.032, y = 0.318, size = 14, fontface = "bold") +
  cowplot::draw_label("N", x = 0.275, y = 0.318, size = 14, fontface = "bold") +
  cowplot::draw_label("O", x = 0.52, y = 0.318, size = 14, fontface = "bold")+
  cowplot::draw_label("P", x = 0.767, y = 0.318, size = 14, fontface = "bold") 


ggsave("output/figures/FigureS1_Accuracy_CPCAT_all_methods_effectsize10.tiff", 
       width=12, height=10, bg="white")


### Figure S2: curves - Accuracy of all methods with 35% effect ####
s2 <- results_accuracy |>
  dplyr::filter(effect == "Effect size = 35%") |>
  dplyr::mutate(t.VMR = factor(t.VMR)) |>
  ggplot2::ggplot(ggplot2::aes(x=mean_control, y=Accuracy, color=method)) +
  ggplot2::geom_point(size=0.6) + 
  ggplot2::theme_classic() +
  ggplot2::theme(strip.text = element_text(colour = "white"))+
  ggh4x::facet_wrap2(~t.VMR, strip=strip, scales="free",
                     labeller=labeller(t.VMR = spaceNtime::label_facet(results_accuracy$t.VMR, "VMR = ")))+
  ggplot2::scale_color_manual(values=bPalette)+
  ggplot2::xlab("Control mean count") +
  ggplot2::ylab("Overall accuracy (%)") +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE, title="Method")) +
  ggplot2::annotate("rect", fill = "#C7E9C0FF", alpha = 0.3, 
                    xmin=1, xmax=1000, ymin=87.5, ymax=100) +
  ggplot2::geom_smooth(se=FALSE) +
  ggplot2::scale_x_log10(breaks = c(1, 5, 20, 80, 320, 1000)) +
  ggplot2::scale_y_continuous(breaks = c(40, 60, 80, 100), limits = c(40, 100)) +
  ggplot2::theme(#panel.spacing = grid::unit(1.5, "lines"), 
    strip.background =element_rect(fill="white"),
    panel.grid.major = element_line(color = "lightgrey",
                                    size = 0.1,
                                    linetype = 1)
  )

cowplot::ggdraw(s2) + 
  cowplot::draw_label("A", x = 0.032, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("B", x = 0.275, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("C", x = 0.52, y = 0.98, size = 14, fontface = "bold")+
  cowplot::draw_label("D", x = 0.767, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("E", x = 0.032, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("F", x = 0.275, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("G", x = 0.52, y = 0.76, size = 14, fontface = "bold")+
  cowplot::draw_label("H", x = 0.767, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("I", x = 0.032, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("J", x = 0.275, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("K", x = 0.52, y = 0.535, size = 14, fontface = "bold")+
  cowplot::draw_label("L", x = 0.767, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("M", x = 0.032, y = 0.318, size = 14, fontface = "bold") +
  cowplot::draw_label("N", x = 0.275, y = 0.318, size = 14, fontface = "bold") +
  cowplot::draw_label("O", x = 0.52, y = 0.318, size = 14, fontface = "bold")+
  cowplot::draw_label("P", x = 0.767, y = 0.318, size = 14, fontface = "bold") 


ggsave("output/figures/FigureS2_Accuracy_CPCAT_all_methods_effectsize35.tiff",
       width=12, height=10, bg="white")


### Figure S3: curves - Accuracy of all methods with 65% effect ####


s3 <- results_accuracy |>
  dplyr::filter(effect == "Effect size = 65%") |>
  dplyr::mutate(t.VMR = factor(t.VMR)) |>
  ggplot2::ggplot(ggplot2::aes(x=mean_control, y=Accuracy, color=method)) +
  ggplot2::geom_point(size=0.6) + 
  ggplot2::theme_classic() +
  ggplot2::theme(strip.text = element_text(colour = "white"))+
  ggh4x::facet_wrap2(~t.VMR, strip=strip, scales="free",
                     labeller=labeller(t.VMR = spaceNtime::label_facet(results_accuracy$t.VMR, "VMR = ")))+
  ggplot2::scale_color_manual(values=bPalette)+
  ggplot2::xlab("Control mean count") +
  ggplot2::ylab("Overall accuracy (%)") +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE, title="Method")) +
  ggplot2::annotate("rect", fill = "#C7E9C0FF", alpha = 0.3, 
                    xmin=1, xmax=1000, ymin=87.5, ymax=100) +
  ggplot2::geom_smooth(se=FALSE) +
  ggplot2::scale_x_log10(breaks = c(1, 5, 20, 80, 320, 1000)) +
  ggplot2::scale_y_continuous(breaks = c(40, 60, 80, 100), limits = c(40, 100)) +
  ggplot2::theme(#panel.spacing = grid::unit(1.5, "lines"), 
    strip.background =element_rect(fill="white"),
    panel.grid.major = element_line(color = "lightgrey",
                                    size = 0.1,
                                    linetype = 1)
  ) 

cowplot::ggdraw(s3) + 
  cowplot::draw_label("A", x = 0.032, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("B", x = 0.275, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("C", x = 0.52, y = 0.98, size = 14, fontface = "bold")+
  cowplot::draw_label("D", x = 0.767, y = 0.98, size = 14, fontface = "bold") +
  cowplot::draw_label("E", x = 0.032, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("F", x = 0.275, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("G", x = 0.52, y = 0.76, size = 14, fontface = "bold")+
  cowplot::draw_label("H", x = 0.767, y = 0.76, size = 14, fontface = "bold") +
  cowplot::draw_label("I", x = 0.032, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("J", x = 0.275, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("K", x = 0.52, y = 0.535, size = 14, fontface = "bold")+
  cowplot::draw_label("L", x = 0.767, y = 0.535, size = 14, fontface = "bold") +
  cowplot::draw_label("M", x = 0.032, y = 0.318, size = 14, fontface = "bold") +
  cowplot::draw_label("N", x = 0.275, y = 0.318, size = 14, fontface = "bold") +
  cowplot::draw_label("O", x = 0.52, y = 0.318, size = 14, fontface = "bold")+
  cowplot::draw_label("P", x = 0.767, y = 0.318, size = 14, fontface = "bold") 


ggsave("output/figures/FigureS3_Accuracy_CPCAT_all_methods_effectsize65.tiff", width=12, height=10, bg="white")


### Acceptable accuracy for all methods ####
# The minimal requirement is extracted based on the loess (Locally Weighted Regression)

min_requirement <- lapply(method_level, function(x) min_requirement_per_method(dataframe = results_accuracy, 
                                                                               select_method = x)[[1]]) |>
  dplyr::bind_rows() |>
  # replace Inf values with n.d.
  dplyr::mutate(min_control_mean_at_each_vmr = ifelse(is.infinite(min_control_mean_at_each_vmr), 
                                                      "n.d.", min_control_mean_at_each_vmr))

head(min_requirement)

final_min_requirement <- min_requirement |>
  dplyr::group_by(method) |>
  dplyr::rename(VMR = t.VMR, Method = method, Effect = effect, min_control_mean = min_control_mean_at_each_vmr ) |>
  dplyr::select(Method, Effect, VMR, min_control_mean) 

# save as excel
openxlsx::write.xlsx(final_min_requirement, "output/tables/Minimum_requirements_for_acceptable_accuracy.xlsx")



## 4. Dispersion test ####

### Figure 7. Probability of accuracy of dispersion test ####

# randomly generate a dataset that fits to a GLM Poisson model 

wrong_dispersion_data <- simulated_results |>
  dplyr::filter(Treatment == "Control") |>
  dplyr::select(t.VMR, mean_control, Dispersion_confirmed) |>
  dplyr::group_by(t.VMR, mean_control) |>
  dplyr::summarise(n_total = dplyr::n(), n_total_work = sum(!is.na(Dispersion_confirmed), na.rm = TRUE), 
                   n_sig=sum(Dispersion_confirmed=="FALSE", na.rm=TRUE ))|>
  dplyr::mutate(PROB = n_sig/n_total_work*100, PROB_total = n_sig/n_total)  

f7 <- wrong_dispersion_data |>
  dplyr::mutate(Dispersion = dplyr::case_when(t.VMR > 1 ~ "Overdispersed",
                                              t.VMR == 1 ~ "Equidispersed",
                                              t.VMR < 1 ~ "Underdispersed"),
                t.VMR = as.factor(t.VMR)) |>
  dplyr::mutate(Dispersion = factor(Dispersion, levels = c("Underdispersed", 
                                                           "Equidispersed", "Overdispersed"))) |>
  as.data.frame() |>
  ggplot2::ggplot(ggplot2::aes(x=mean_control, y=100-PROB, color=t.VMR)) +
  ggplot2::geom_point(size=0.6) + 
  ggplot2::scale_color_manual(values=palette.vmr, name = "VMR")+
  ggplot2::theme_classic() +
  ggh4x::facet_wrap2(~Dispersion, strip=strip_dispersion, scales="fixed")+
  ggplot2::theme(strip.text = element_text(colour = 'white'))+
  ggplot2::guides(fill= ggplot2::guide_legend(nrow=2, byrow=TRUE)) +
  ggplot2::xlab("Control mean count") +
  ggplot2::ylab("Dispersion‑test accuracy (%)") +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE)) +
  ggplot2::geom_smooth(se=FALSE, alpha=0.15) +
  ggplot2::scale_x_log10(breaks = c(1, 5, 20, 80, 320, 1000)) +
  ggplot2::scale_y_continuous(breaks = c(0, 5, 10, 20, 40, 60, 80, 90, 95, 100)) +
  ggplot2::theme(panel.spacing = grid::unit(1.5, "lines"), 
                 strip.background = element_rect(fill="white"),
                 panel.grid.major = element_line(color = "lightgrey",
                                                 size = 0.1,
                                                 linetype = 1)
  ) 

cowplot::ggdraw(f7) + 
  cowplot::draw_label("A", x = 0.038, y = 0.97, size = 14, fontface = "bold") +
  cowplot::draw_label("B", x = 0.363, y = 0.97, size = 14, fontface = "bold") +
  cowplot::draw_label("C", x = 0.685, y = 0.97, size = 14, fontface = "bold") 

ggsave("output/figures/Figure7_Dispersion_accuracy_by_VMR.tiff", width=10, height=5, bg="white")


### Figure S8. Probability of misclassification rate of dispersion test (nreps = 4) ####
load("~/CPCAT_manu_final_simu/output/simulated_results_effectsize50_reps4.rda")
simulated_results_effectsize50_reps4 <- simulated_results

wrong_dispersion_data_reps4 <- simulated_results_effectsize50_reps4 |>
  dplyr::filter(Treatment == "Control") |>
  dplyr::select(t.VMR, mean_control, Dispersion_confirmed) |>
  dplyr::group_by(t.VMR, mean_control) |>
  dplyr::summarise(n_total = dplyr::n(), n_total_work = sum(!is.na(Dispersion_confirmed), na.rm = TRUE), 
                   n_sig=sum(Dispersion_confirmed=="FALSE", na.rm=TRUE ))|>
  dplyr::mutate(PROB = n_sig/n_total_work*100, PROB_total = n_sig/n_total)  

s8 <- wrong_dispersion_data_reps4 |>
  dplyr::mutate(Dispersion = dplyr::case_when(t.VMR > 1 ~ "Overdispersed",
                                              t.VMR == 1 ~ "Equidispersed",
                                              t.VMR < 1 ~ "Underdispersed"),
                t.VMR = as.factor(t.VMR)) |>
  dplyr::mutate(Dispersion = factor(Dispersion, levels = c("Underdispersed", 
                                                           "Equidispersed", "Overdispersed"))) |>
  as.data.frame() |>
  ggplot2::ggplot(ggplot2::aes(x=mean_control, y=100-PROB, color=t.VMR)) +
  ggplot2::geom_point(size=1) + 
  ggplot2::scale_color_manual(values=palette.vmr, name = "VMR")+
  ggplot2::scale_color_manual(values=palette.vmr, name = "VMR")+
  ggplot2::theme_classic() +
  ggh4x::facet_wrap2(~Dispersion, strip=strip_dispersion, scales="fixed")+
  ggplot2::theme(strip.text = element_text(colour = 'white'))+
  ggplot2::guides(fill= ggplot2::guide_legend(nrow=2, byrow=TRUE)) +
  ggplot2::xlab("Control mean count") +
  ggplot2::ylab("Dispersion‑test accuracy (%)") +
  ggplot2::theme(strip.text = element_text(size = 10, face="bold")) +
  ggplot2::theme(legend.position = "bottom") +
  ggplot2::guides(col= ggplot2::guide_legend(nrow=2, byrow=TRUE)) +
  ggplot2::geom_smooth(se=FALSE, alpha=0.15) +
  ggplot2::scale_x_log10(breaks = c(1, 5, 20, 80, 320, 1000)) +
  ggplot2::scale_y_continuous(breaks = c(0, 5, 10, 20, 40, 60, 80, 90, 95, 100)) +
  ggplot2::theme(panel.spacing = grid::unit(1.5, "lines"), 
                 strip.background = element_rect(fill="white"),
                 panel.grid.major = element_line(color = "lightgrey",
                                                 size = 0.1,
                                                 linetype = 1)
  ) 

cowplot::ggdraw(s8) + 
  cowplot::draw_label("A", x = 0.038, y = 0.97, size = 14, fontface = "bold") +
  cowplot::draw_label("B", x = 0.363, y = 0.97, size = 14, fontface = "bold") +
  cowplot::draw_label("C", x = 0.685, y = 0.97, size = 14, fontface = "bold") 

ggsave("output/figures/FigureS8_Dispersion_accuracy_by_VMR_nreps4.tiff", width=10, height=5, bg="white")

