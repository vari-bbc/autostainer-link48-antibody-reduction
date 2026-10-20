library(tidyverse)
library(readxl)

## This script cleans up the data from both VAI and PREMIER Lab to then be modeled 

## VAI TMA SlIDE DATA

dat <- read_csv("/varidata/researchtemp/collab/VialTrick-VBCS1423-OIC134-20250702/TMA_Core_measurements.csv")
# Remove these images as they're pilot data 
# 243494	Vial
# 243495	Full volume
# 243496	Vial
# 243497	Full volume

# External Case Id	Stain	Image ID	Slide ID	Volume Type
# TMA000122 0027	Ki67	249309	206676	Full
# TMA000122 0028	Ki67	249310	206677	Vial
# TMA000122 0029	Ki67	249311	206678	Full
# TMA000122 0030	Ki67	249312	206679	Vial
# TMA000122 0031	Ki67	249313	206680	Full
# TMA000122 0032	Ki67	249314	206681	VIal
# TMA000122 0033	Ki67	249315	206682	Full
# TMA000122 0034	Ki67	249316	206683	Vial
# TMA000122 0035	Ki67	249317	206684	Full
# TMA000122 0036	Ki67	249318	206685	Vial
# remove .svs to create vial vs. full volume groups 

dat <- dat %>% mutate(Group_num = sub(".svs", "", Image)) %>%  relocate(Group_num)
group_dat <- read_excel("data/group_dat.xlsx", col_names = F)
colnames(group_dat) <- c("External Case Id",	"Stain",	"Group_num",	"Slide",	"Group")
group_dat <- group_dat %>% dplyr::select("External Case Id", "Group_num", "Group", "Slide")

final_data <- merge(dat, group_dat, by = "Group_num")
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
final_data$Tissue_Type <- final_data$Name
saveRDS(final_data, "~/bbc-research/TURL_vial_trick_VBCS-1423/data/final_data.rds")
# model data contains not groups with missing hscores and no groups with N < 4
model_data <- final_data %>% filter(!is.na(`H-score`))
model_data <- model_data %>% filter(!Name %in% c("A-2", "A-4")) #manually remove groups w/ small sample size
saveRDS(model_data, "~/bbc-research/TURL_vial_trick_VBCS-1423/data/model_data.rds")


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
saveRDS(final_data, "~/bbc-research/TURL_vial_trick_VBCS-1423/liz-project/data/premier_final_data.rds")
# model data contains no groups with missing hscores and no groups with N < 4
model_data <- final_data %>% filter(!is.na(`H-score`))
model_data$Group <- factor(model_data$Group, c("Vial", "Full"))
model_data$Num_Negative <- model_data$`Num Negative`
saveRDS(model_data, "~/bbc-research/TURL_vial_trick_VBCS-1423/liz-project/data/premier_model_data.rds")
