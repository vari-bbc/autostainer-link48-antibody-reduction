# run vai model
# This file was created for easy hpc/bash script running since the permutation test can take a while for this 
#!/usr/bin/env Rscript
# ============================================================
# run_vai_model.R
# Converted from Rmd chunks (VAI TMA core H-score analysis)
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(kableExtra)
  library(broom)
  library(data.table)
  library(patchwork)
  library(gridExtra)
  library(car)
  library(nlme)
  library(pgirmess)
  library(HLMdiag)
  library(lmeresampler)
  library(readxl)
  library(emmeans)

})

out_dir  <- "~/bbc-research/TURL_vial_trick_VBCS-1423/lme_model_final/data"
plot_dir <- "~/bbc-research/TURL_vial_trick_VBCS-1423/lme_model_final/plots"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# TODO: 'cols' was used in the original code (scale_color_manual(values = cols))
# but never defined in the chunks provided. Replace with your real mapping.
cols <- c("Full" = "#1b9e77", "Vial" = "#d95f02")

# ------------------------------------------------------------
# Read in and clean VAI data
# ------------------------------------------------------------
dat_vai <- read_csv("/varidata/researchtemp/collab/VialTrick-VBCS1423-OIC134-20250702/TMA_Core_measurements.csv")

# remove .svs to create vial vs. full volume groups
dat_vai <- dat_vai %>% mutate(Group_num = sub(".svs", "", Image)) %>% relocate(Group_num)

group_dat_vai <- read_excel("~/bbc-research/TURL_vial_trick_VBCS-1423/data/group_dat.xlsx", col_names = FALSE)
colnames(group_dat_vai) <- c("External Case Id", "Stain", "Group_num", "Slide", "Group")
group_dat_vai <- group_dat_vai %>% dplyr::select("External Case Id", "Group_num", "Group", "Slide")

final_data_vai <- merge(dat_vai, group_dat_vai, by = "Group_num")
final_data_vai <- final_data_vai %>% relocate(Group) %>% arrange(Group)
final_data_vai$Group <- factor(final_data_vai$Group, levels = c("Full", "Vial"))
final_data_vai$Image <- factor(final_data_vai$Image, levels = unique(final_data_vai$Image))

# transform h-score in different ways to assess normality
min_hscore <- min(final_data_vai$`H-score`[final_data_vai$`H-score` != 0], na.rm = TRUE)
final_data_vai <- final_data_vai %>% mutate(
  min              = min_hscore,
  log10_hscore     = log10(`H-score`),
  log1001_hscore   = log10(`H-score` + 0.01),
  log100001_hscore = log10(`H-score` + 0.00001),
  log10_minhscore  = log10(`H-score` + 0.1 * min),
  log2_hscore      = log2(`H-score`),
  log201_hscore    = log2(`H-score` + 0.01)
)

final_data_vai$Tissue_Type <- final_data_vai$Name
saveRDS(final_data_vai, file.path(out_dir, "final_data_vai.rds"))

# model data: drop missing H-scores and manually-excluded small-N groups
model_data_vai <- final_data_vai %>% filter(!is.na(`H-score`))
model_data_vai <- model_data_vai %>% filter(!Name %in% c("A-1", "A-2", "A-4"))
saveRDS(model_data_vai, file.path(out_dir, "model_data_vai.rds"))

# ------------------------------------------------------------
# Missingness check
# ------------------------------------------------------------
missingness_check <- dat_vai %>%
  mutate(CHECKME = ifelse(is.na(`H-score`), "Missing", "Present")) %>%
  group_by(Name) %>%
  count(CHECKME)
print(missingness_check)

# ------------------------------------------------------------
# Pairing / naming setup
# ------------------------------------------------------------
set.seed(666)
letters_pool <- LETTERS[-c(1:4)]  # E:Z

model_data_vai <- model_data_vai %>%
  mutate(
    pair = case_when(
      Name %in% c("A-3", "A-4") ~ "A_paired",
      Name %in% c("B-3", "B-4") ~ "B_paired",
      Name %in% c("C-2", "C-3") ~ "C_paired",
      Name %in% c("D-5", "C-5") ~ "C_D_paired",
      !Name %in% c("A-3", "A-4", "B-3", "B-4", "C-2", "C-3", "D-5", "C-5") ~ Name
    )
  ) %>%
  relocate(Name, pair) %>%
  arrange(pair)

model_data_vai <- model_data_vai %>%
  mutate(Name_Group = paste(sub("-", "", model_data_vai$Name), Group, sep = "-"))

model_data_vai$Name_Group <- factor(model_data_vai$Name_Group,
                                    levels = sort(unique(model_data_vai$Name_Group)))
model_data_vai$H_Score <- model_data_vai$`H-score`

# ------------------------------------------------------------
# Summary table of raw H-scores
# ------------------------------------------------------------
raw_table2 <- model_data_vai %>%
  dplyr::select(Tissue_Type, Group, `H-score`) %>%
  group_by(Tissue_Type, Group) %>%
  summarize(
    Mean     = mean(`H-score`),
    Variance = var(`H-score`),
    Median   = median(`H-score`),
    IQR      = IQR(`H-score`),
    Range    = paste0("[", round(min(`H-score`), 2), ", ", round(max(`H-score`), 2), "]"),
    .groups  = "drop"
  )

raw_table2[3:5] <- round(raw_table2[3:5], 2)

kbl_table2 <- raw_table2 %>%
  kbl(caption = "Raw H-Scores Across Tissue Types & Group") %>%
  kable_classic_2(full_width = FALSE)
saveRDS(kbl_table2, file.path(out_dir, "raw_hscore_kbl_table.rds"))

# ------------------------------------------------------------
# Raw H-score boxplots (one per Tissue_Type), saved to plot_dir
# ------------------------------------------------------------
raw_hscore_boxplots <- lapply(unique(model_data_vai$Tissue_Type), function(tt) {
  
  p <- model_data_vai %>%
    filter(Tissue_Type == tt) %>%
    ggplot(aes(`H-score`, x = Group, color = Group)) +
    geom_point(position = position_jitterdodge(dodge.width = 0.9)) +
    geom_boxplot(width = 0.2, fill = NA, outlier.colour = NA, position = position_dodge(width = 0.9)) +
    theme_bw() +
    labs(title = paste("Tissue Type:", tt), x = "") +
    scale_color_manual(values = cols)
  
  nm    <- paste0("raw_hscore_boxplots_", tt, ".png")
  flnm  <- file.path(plot_dir, nm)
  ggsave(flnm, plot = p, width = 8, height = 6)
  
  return(p)
})
names(raw_hscore_boxplots) <- unique(model_data_vai$Name)

# ------------------------------------------------------------
# Levene's tests per tissue type
# ------------------------------------------------------------
levene.vai <- lapply(unique(model_data_vai$Name), function(type) {
  df <- model_data_vai[model_data_vai$Name == type, ]
  lt <- car::leveneTest(`H-score` ~ Group, data = df)
  lt.df <- tidy(lt) %>%
    mutate(Test = "Levene Test of Equal Variances", Organization = "VAI", Tissue_Type = type) %>%
    relocate(Test, Organization, Tissue_Type)
  return(lt.df)
})
names(levene.vai) <- unique(model_data_vai$Name)

levene.vai.df <- data.table::rbindlist(levene.vai) %>% relocate(Test, Organization, Tissue_Type)
saveRDS(levene.vai.df, file.path(out_dir, "levene_vai_df.rds"))

# distribution plots of Levene p-values
p_hist <- levene.vai.df %>%
  ggplot() + geom_histogram(aes(p.value), bins = 10) +
  scale_x_continuous(breaks = seq(0, 1.1, by = 0.1)) +
  theme_bw() + labs(title = "Distribution of Levene's P-values", y = "# Tissue Types w/ measured pval")
ggsave(file.path(plot_dir, "levene_pvalue_histogram.png"), p_hist, width = 8, height = 6)

p_dens <- levene.vai.df %>%
  ggplot() + geom_density(aes(p.value)) +
  scale_x_continuous(breaks = seq(0, 1.1, by = 0.1)) +
  theme_bw() + labs(title = "Distribution of Levene's P-values", y = "# Tissue Types w/ measured pval")
ggsave(file.path(plot_dir, "levene_pvalue_density.png"), p_dens, width = 8, height = 6)

# ------------------------------------------------------------
# Boxplots annotated with Levene p-value brackets, saved per tissue type
# ------------------------------------------------------------
final_plots_w_levenes <- lapply(unique(model_data_vai$Name), function(tt) {
  levene.res <- levene.vai[[tt]]
  levene.as.grob <- gridExtra::tableGrob(levene.res, rows = NULL)
  
  p_val <- levene.res$p.value
  p_label <- if (p_val < 0.05) {
    paste0("p = ", signif(p_val, 3), " *")
  } else {
    paste0("p = ", signif(p_val, 3))
  }
  
  max_y <- model_data_vai %>%
    filter(Name == tt) %>%
    summarise(max_val = max(`H-score`, na.rm = TRUE)) %>%
    pull(max_val)
  
  bracket_y <- max_y * 1.15
  text_y    <- max_y * 1.22
  
  hscore_boxplots <- raw_hscore_boxplots[[tt]] +
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
    theme(plot.margin = margin(5, 5, 5, 5)) +
    annotate("segment", x = 1, xend = 2, y = bracket_y, yend = bracket_y) +
    annotate("segment", x = 1, xend = 1, y = bracket_y, yend = bracket_y * 0.97) +
    annotate("segment", x = 2, xend = 2, y = bracket_y, yend = bracket_y * 0.97) +
    annotate("text", x = 1.5, y = text_y, label = p_label, size = 4)
  
  centered_table <- plot_spacer() + wrap_elements(levene.as.grob) + plot_spacer() +
    plot_layout(widths = c(1, 3, 1))
  
  final_plot_w_levenes <- (hscore_boxplots / centered_table) + plot_layout(heights = c(3, 1))
  
  ggsave(file.path(plot_dir, paste0("boxplot_with_levene_", tt, ".png")),
         final_plot_w_levenes, width = 8, height = 8)
  
  return(final_plot_w_levenes)
})
names(final_plots_w_levenes) <- unique(model_data_vai$Name)

# ------------------------------------------------------------
# Mixed-effects model
# ------------------------------------------------------------
# Model.02 <- lme(H_Score ~ Name * Group,
#                 random  = ~1 | pair,
#                 method  = "REML",
#                 weights = varIdent(form = ~1 | Name_Group),
#                 data    = model_data_vai)
# 
# print(summary(Model.02))

extract_contrast <- function(model) {
  emm <- emmeans(model, trt.vs.ctrl ~ Group, adjust = "none")
  as.data.frame(emm$contrasts)$estimate
}

data.split <- split(model_data_vai, model_data_vai$Name)

results <- lapply(data.split, function(d) {
  
  # fit the model
  mod <- do.call(lme, list(
    fixed   = H_Score ~ Group,
    random  = ~1 | pair,
    method  = "REML",
    weights = varIdent(form = ~1 | Group),
    data    = d
  ))
  
  # emmeans contrasts
  # Warning in qt((1 - level)/adiv, df) : NaNs produced? <- for emmeans probz due to rand effect + VarIdent()
  emm_pval_diff <- data.frame(emmeans(mod, trt.vs.ctrl ~ Group, adjust = "none", ref = "Full")$contrasts)
  ## emmeans estimate confidence interval on estimate
  emm_FC_conf <- data.frame(confint(emmeans(mod, trt.vs.ctrl ~ Group, adjust = "none", ref = "Full")$contrasts))
  
  # combine to inclue confint for estimate, important for SGPV portion 
  contrast_df <- merge(emm_pval_diff, emm_FC_conf, by = intersect(colnames(emm_pval_diff),colnames(emm_FC_conf)))
  
  # permutation test on lme
  perm <- PermTest(mod)
  contrast_df$p.value.permutation.test <- perm$resultats$p.value[2] # [2] grabs pvalue of non-intercept term
  
  # bootstrapped CI (case bootstrap)
  boot_out <- case_bootstrap(
    mod,
    .f        = extract_contrast,
    B         = 1000,
    resample  = c(TRUE, TRUE),
    orig_data = d,
    .refit    = TRUE
  )
  
  # check column names once — may need adjustment below
  boot_ci <- confint(boot_out, type = "basic")  
  # print(boot_ci)
  
  # attach bootstrap CI to the contrast data frame
  contrast_df$boot.lower <- boot_ci$lower
  contrast_df$boot.upper <- boot_ci$upper
  contrast_df$Name <- unique(d$Name)
  # exclude FC level info bc additive description of results is far clearer
  # contrast_df$FC <- exp(contrast_df$estimate)
  # contrast_df$FC.lower.CL <- exp(contrast_df$lower.CL)
  # contrast_df$FC.upper.CL <- exp(contrast_df$upper.CL)
  # 
  contrast_df$SGPV <- sgpv::sgpvalue(
    est.lo  = contrast_df$lower.CL, # lower.CL of estimate
    est.hi  = contrast_df$upper.CL, # upper.CL of estimate
    null.lo = -15,
    null.hi = 15
  )$p.delta
  
  contrast_df <- contrast_df %>% relocate(Name, contrast, 
                                          estimate, lower.CL, upper.CL,
                                          p.value, boot.lower, boot.upper, p.value.permutation.test, # FDR goes here
                                          SGPV) %>% dplyr::select(-c(SE, df, t.ratio))
  
  list(
    model              = mod,
    permutation_test   = perm,
    bootstrap          = boot_out,
    boot_ci = boot_ci,
    contrasts          = contrast_df
  )
})


saveRDS(results, file.path(out_dir, "results_hpc_run.rds"))

lapply(names(results), function(nm){
  
  mod <- results[[nm]][["model"]]
  resids <- resid(mod)
  
  png(file.path(plot_dir, paste0(nm, "_residual_plot.png")), width = 800, height = 600)
  plot(mod)
  dev.off()
  
  png(file.path(plot_dir, paste0(nm, "_qqplot.png")), width = 800, height = 600)
  qqnorm(resids, main = paste0(nm, ": lme Name*Group + (1|pair), unequal variances"))
  qqline(resids, col = "red", lwd = 2)
  dev.off()
  
})


compiled_results_FDR <- 
  lapply(names(results), function(res) {
    contrasts <- results[[res]][["contrasts"]]
    return(contrasts)
  })

compiled_results_FDR <- data.table::rbindlist(compiled_results_FDR)
compiled_results_FDR <- compiled_results_FDR %>% mutate(FDR.lme = p.adjust(p.value), FDR.perm = p.adjust(p.value.permutation.test))


saveRDS(compiled_results_FDR, file.path(out_dir, "compiled_results_FDR_hpc_run.rds"))


fc_breaks <- seq(-25.25, 20, by = 0.5)

vai_errorbar_plot_R <- compiled_results_FDR %>%  ## ---- 
mutate(
  Significance = ifelse(FDR.lme < 0.05, "FDR < 0.05", "FDR ≥ 0.05"),
  SGPV_signif = case_when(
    near(SGPV, 1)      ~ "Evidence of equivalence",
    near(SGPV, 0)      ~ "Evidence of conclusive difference",
    between(SGPV, 0, 1) ~ "Inconclusive",
    TRUE               ~ NA_character_
  )
) %>% 
  ggplot(aes(estimate, Name)) +
  geom_vline(
    xintercept =  c(-15,15),
    color = "gray",
    linetype = "dashed"
  ) +
  geom_errorbar(
    aes(xmin = lower.CL, xmax = upper.CL, color = Significance),
    orientation = "y",
    width = 0.15
  ) +
  geom_point(
    aes(color = Significance),
    size = 1.5
  ) +
  scale_color_manual(
    values = c(
      "FDR < 0.05" = "red",
      "FDR ≥ 0.05" = "black"
    )
  ) +
  scale_shape_manual(
    values = c(
      "Evidence of equivalence" = 15,
      "Evidence of conclusive difference" = 17,
      "Inconclusive" = 1
    )
  ) +
  scale_x_continuous(breaks = seq(-28, 18, by = 2)) + 
  coord_cartesian(
    xlim = range(fc_breaks),
    expand = TRUE
  ) +
  labs(
    x = "Log Fold change",
    y = "",
    color = "",
    shape = "Second-Generation P-Value",
    title = "Estimated Log Fold Changes and Confidence Intervals",
    subtitle = "Van Andel Institute"
  ) +
  theme_bw() +
  theme(panel.grid.minor = element_blank())



saveRDS(vai_errorbar_plot_R, file.path(out_dir, "vai_errorbar_plot_R_hpc_run.rds"))


cat("\nAll done. Outputs written to:\n  ", out_dir, "\n  ", plot_dir, "\n", sep = "")
