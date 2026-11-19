# run premier model

#!/usr/bin/env Rscript
# ============================================================
# run_premier_model.R
# Converted from Rmd chunks (premier TMA core H-score analysis)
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
set.seed(666)
out_dir  <- "~/bbc-research/TURL_vial_trick_VBCS-1423/lme_model_final/data_premier"
plot_dir <- "~/bbc-research/TURL_vial_trick_VBCS-1423/lme_model_final/plots_premier"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# TODO: 'cols' was used in the original code (scale_color_manual(values = cols))
# but never defined in the chunks provided. Replace with your real mapping.
cols <- c("Full" = "#1b9e77", "Vial" = "#d95f02")

# ------------------------------------------------------------
# Read in and clean PREMIER data
# ------------------------------------------------------------
### ===== premier labs data ==========

collab_df <- read_csv("/varidata/research/projects/pbc/primary/Lisa-JOH article materials for Vial trick/QuPath_Project_20260409/20260302_Collab_Batch_TMA_Measurements.csv", na = "NaN")
collab_df$Name <- collab_df$`TMA Core`
dat <- collab_df %>% mutate(Image = sub(".svs", "", Image))
group_dat0 <- read_excel("data/group_dat.xlsx", col_names = F)
group_dat <- read_csv("/varidata/research/projects/pbc/primary/Lisa-JOH article materials for Vial trick/QuPath_Project_20260409/Batch_Condition_Metadata.csv", col_names = T)
group_dat <- group_dat[group_dat$Batch == "Premier",]
group_dat$Image <- sub(".svs", "", group_dat$Image)
group_dat$Group <- group_dat$Condition
group_dat <- group_dat %>% dplyr::select("Image", "Batch", "Group")

final_data <- merge(dat, group_dat, by = "Image")
final_data <- final_data %>% relocate(Group) %>%  arrange(Group)
final_data$Group <- factor(final_data$Group, levels = c("Full", "Vial"))
final_data$Image <- factor(final_data$Image, levels = unique(final_data$Image))
min_hscore <- min(final_data$`H-score`[final_data$`H-score` != 0], na.rm = T)
final_data <- final_data %>% mutate(
  min = min_hscore,
  log10_hscore = log10(`H-score`),
  log1001_hscore = log10(`H-score` + 0.01),
  log100001_hscore = log10(`H-score` + 0.00001),
  log10_minhscore = log10(`H-score` + 0.1*min), # 0.1*min(hscore)
  log2_hscore = log2(`H-score`),
  log201_hscore = log2(`H-score` + 0.01)
)
# final_data
final_data$Name <- final_data$`TMA Core`
final_data$Tissue_Type <- final_data$Name
saveRDS(final_data, file.path(out_dir, "final_data_premier.rds"))
# model data contains no groups with missing hscores and no groups with N < 4
model_data_premier <- final_data %>% filter(!is.na(`H-score`))
model_data_premier$Group <- factor(model_data_premier$Group, c("Vial", "Full"))
model_data_premier$Num_Negative <- model_data_premier$`Num Negative`
model_data_premier$H_Score <- model_data_premier$`H-score`
saveRDS(model_data_premier, file.path(out_dir, "model_data_premier.rds"))

# ------------------------------------------------------------
# Missingness check
# ------------------------------------------------------------
missingness_check <- model_data_premier %>%
  mutate(CHECKME = ifelse(is.na(`H-score`), "Missing", "Present")) %>%
  group_by(Name) %>%
  count(CHECKME)
print(missingness_check)
# ------------------------------------------------------------
# Pairing / naming setup
# ------------------------------------------------------------
set.seed(666)
letters_pool <- LETTERS[-c(1:4)]  # E:Z
# assign same identifier for paired samples, all other samples get unique id
model_data_premier <- model_data_premier %>%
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

model_data_premier <- model_data_premier %>%
  mutate(Name_Group = paste(sub("-", "", model_data_premier$Name), Group, sep = "-"))

model_data_premier$Name_Group <- factor(model_data_premier$Name_Group,
                                    levels = sort(unique(model_data_premier$Name_Group)))
model_data_premier$H_Score <- model_data_premier$`H-score`


# ------------------------------------------------------------
# Summary table of raw H-scores
# ------------------------------------------------------------
raw_table2_premier <- model_data_premier %>%
  dplyr::select(Tissue_Type, Group, `H-score`) %>%
  group_by(Tissue_Type, Group) %>%  dplyr::summarize(
    Mean = mean(`H-score`),
    Variance = var(`H-score`),
    Median = median(`H-score`),
    IQR = IQR(`H-score`),
    Range = paste0("[", round(min(`H-score`), 2), ", ", round(max(`H-score`), 2), "]"
    ))

raw_table2_premier[3:5] <- round(raw_table2_premier[3:5], 2)

# write.csv(raw_table,"~/bbc-research/TURL_vial_trick_VBCS-1423/for_martha_0415/premier_kbl_table.csv", row.names = F)

kbl_table2_premier <- raw_table2_premier %>% kbl(caption = "Premier - Raw H-Scores Across Tissue Types & Group") %>%  kable_classic_2(full_width = F)

saveRDS(kbl_table2_premier, file.path(out_dir, "premier_raw_hscore_kbl_table.rds"))

# ------------------------------------------------------------
# Raw H-score boxplots (one per Tissue_Type), saved to plot_dir
# ------------------------------------------------------------
raw_hscore_boxplots <- lapply(unique(model_data_premier$Tissue_Type), function(tt) {
  
  p <- model_data_premier %>%
    filter(Tissue_Type == tt) %>%
    ggplot(aes(`H-score`, x = Group, color = Group)) +
    geom_point(position = position_jitterdodge(dodge.width = 0.9)) +
    geom_boxplot(width = 0.2, fill = NA, outlier.colour = NA, position = position_dodge(width = 0.9)) +
    theme_bw() +
    labs(title = paste("Premier Labs - Tissue Type:", tt), x = "") +
    scale_color_manual(values = cols)
  
  nm    <- paste0("premier_raw_hscore_boxplots_", tt, ".png")
  flnm  <- file.path(plot_dir, nm)
  ggsave(flnm, plot = p, width = 8, height = 6)
  
  return(p)
})
names(raw_hscore_boxplots) <- unique(model_data_premier$Name)

# ------------------------------------------------------------
# Levene's tests per tissue type
# ------------------------------------------------------------
levene.premier <- lapply(unique(model_data_premier$Name), function(type) {
  df <- model_data_premier[model_data_premier$Name == type, ]
  lt <- car::leveneTest(`H-score` ~ Group, data = df)
  lt.df <- tidy(lt) %>%
    mutate(Test = "Levene Test of Equal Variances", Organization = "Premier", Tissue_Type = type) %>%
    relocate(Test, Organization, Tissue_Type)
  return(lt.df)
})
names(levene.premier) <- unique(model_data_premier$Name)

levene.premier.df <- data.table::rbindlist(levene.premier) %>% relocate(Test, Organization, Tissue_Type)
saveRDS(levene.premier.df, file.path(out_dir, "premier_levene_df.rds"))

# distribution plots of Levene p-values
p_hist <- levene.premier.df %>%
  ggplot() + geom_histogram(aes(p.value), bins = 10) +
  scale_x_continuous(breaks = seq(0, 1.1, by = 0.1)) +
  theme_bw() + labs(title = "Distribution of Levene's P-values", y = "# Tissue Types w/ measured pval")
ggsave(file.path(plot_dir, "premier_levene_pvalue_histogram.png"), p_hist, width = 8, height = 6)

p_dens <- levene.premier.df %>%
  ggplot() + geom_density(aes(p.value)) +
  scale_x_continuous(breaks = seq(0, 1.1, by = 0.1)) +
  theme_bw() + labs(title = "Distribution of Levene's P-values", y = "# Tissue Types w/ measured pval")
ggsave(file.path(plot_dir, "premier_levene_pvalue_density.png"), p_dens, width = 8, height = 6)

# ------------------------------------------------------------
# Boxplots annotated with Levene p-value brackets, saved per tissue type
# ------------------------------------------------------------
final_plots_w_levenes <- lapply(unique(model_data_premier$Name), function(tt) {
  levene.res <- levene.premier[[tt]]
  levene.as.grob <- gridExtra::tableGrob(levene.res, rows = NULL)
  
  p_val <- levene.res$p.value
  p_label <- if (p_val < 0.05) {
    paste0("p = ", signif(p_val, 3), " *")
  } else {
    paste0("p = ", signif(p_val, 3))
  }
  
  max_y <- model_data_premier %>%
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
  
  ggsave(file.path(plot_dir, paste0("premier_boxplot_with_levene_", tt, ".png")),
         final_plot_w_levenes, width = 8, height = 8)
  
  return(final_plot_w_levenes)
})
names(final_plots_w_levenes) <- unique(model_data_premier$Name)
final_plots_w_levenes
# ------------------------------------------------------------
# Mixed-effects model
# ------------------------------------------------------------
# THIS CHANGED ON 2026-11-19 TO BE IDENTICAL TO THE LME MODEL RAN FOR VAI
# function to extract the Group contrast estimate from a fitted model

extract_contrast <- function(model) {
  emm <- emmeans(model, trt.vs.ctrl ~ Group, adjust = "none")
  as.data.frame(emm$contrasts)$estimate
}

data.split <- split(model_data_premier, model_data_premier$Name)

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
  set.seed(666)
  perm <- PermTest(mod)
  contrast_df$p.value.permutation.test <- perm$resultats$p.value[2] # [2] grabs pvalue of non-intercept term
  
  contrast_df$Name <- unique(d$Name)
  
  contrast_df$SGPV <- sgpv::sgpvalue(
    est.lo  = contrast_df$lower.CL, # lower.CL of estimate
    est.hi  = contrast_df$upper.CL, # upper.CL of estimate
    null.lo = -15,
    null.hi = 15
  )$p.delta
  
  contrast_df <- contrast_df %>% relocate(Name, contrast, 
                                          estimate, lower.CL, upper.CL,
                                          p.value, p.value.permutation.test) %>% dplyr::select(-c(SE, df, t.ratio))
  
  list(
    model              = mod,
    permutation_test   = perm,
    contrasts          = contrast_df
  )
})

saveRDS(results, file.path(out_dir, "results_premier.rds"))

## QQPLOTs
lapply(names(results), function(nm){
  
  mod <- results[[nm]][["model"]]
  resids <- resid(mod)
  
  png(file.path(plot_dir, paste0(nm, "_premier_residual_plot.png")), width = 800, height = 600)
  plot(mod)
  dev.off()
  
  png(file.path(plot_dir, paste0(nm, "_premier_qqplot.png")), width = 800, height = 600)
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
cp_view <- compiled_results_FDR %>% select(Name , contrast , estimate , lower.CL , upper.CL , p.value , FDR.lme , p.value.permutation.test,  FDR.perm )

saveRDS(compiled_results_FDR, file.path(out_dir, "premier_compiled_results_FDR_hpc_run.rds"))

premier_errorbar_plot_R <- compiled_results_FDR %>%  ## ---- 
mutate(
  Significance = ifelse(FDR.lme < 0.05, "FDR < 0.05", "FDR ≥ 0.05")) %>% 
  ggplot(aes(estimate, Name)) +
  geom_errorbar(
    aes(xmin = lower.CL, xmax = upper.CL, color = Significance),
    orientation = "y",
    width = 0.15
  ) +
  geom_point(
    aes(color = Significance),
    size = 1.25
  ) +
  scale_color_manual(
    values = c(
      "FDR < 0.05" = "red",
      "FDR ≥ 0.05" = "black"
    )
  ) +
  scale_x_continuous(breaks = seq(-26, 26, by = 2)) + 
  coord_cartesian(
    xlim = range(seq(-26, 26, by = 2)),
    expand = TRUE
  ) +
  labs(
    x = "H-score estimate",
    y = "",
    color = "",
    title = "Estimated Differences in H-score and Confidence Intervals",
    subtitle = "Premier Labs"
  ) +
  theme_bw() +
  theme(panel.grid.minor = element_blank())

premier_errorbar_plot_R

saveRDS(premier_errorbar_plot_R, file.path(out_dir, "premier_errorbar_plot_R_hpc_run.rds"))
ggsave(plot = premier_errorbar_plot_R,file.path(out_dir, "premier_errorbar_20261119.pdf"), width = 8, height = 4)


cat("\nAll done. Outputs written to:\n  ", out_dir, "\n  ", plot_dir, "\n", sep = "")
