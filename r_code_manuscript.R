
################################################################################

# R code for the statistical analysis in "Hypothalamic and pituitary volume are related to proteomic changes in multiple neurodegenerative diseases"
# Author: Dr Axel Anders Stefan Laurell
# Date: 09/12/2026

# Load Packages
library(rio)
library(tidyverse)
library(mosaic)
library(MASS)
library(sjPlot)
library(sjmisc)
library(emmeans)
library(ggplot2)
library(ggeffects)
library(RColorBrewer)
library(interactions)
library(psych)
library(robustbase)
library(ggpubr)
library(sfsmisc)
library(haven)
library(svglite)
library(scales)
library(lme4)
library(lmerTest)
library(interactions)
library(bestNormalize)

select <- dplyr::select
alpha <-ggplot2::alpha
filter <-dplyr::filter
replace_na <-tidyr::replace_na

#Import all compiled scans with hypothalamic segmentation and SynthSeg output.
#Remove participants without a diagnosis of interest, with missing data, or where scans failed QC.
#Regroup participants in 6 diagnostic groups.

df1 <- import("[path_to_file]") %>% 
  filter(!diagnosis %in% c("MSA", "PD-NC", "MND")) %>% 
  filter(!is.na(diagnosis)) %>%
  filter(!is.na(Age)) %>% 
  filter(!is.na(Sex)) %>% 
  filter(!is.na(scannertype)) %>% 
  filter(Include_ss == 1) %>% 
  filter(Include == 1) %>% 
  mutate(diagnosis2 = case_when(diagnosis == "HC" ~ "HC",
                                diagnosis == "AD" ~ "AD",
                                diagnosis == "MCI" ~ "AD",
                                diagnosis == "LBD" ~ "LBD",
                                diagnosis == "MCI-LB" ~ "LBD",
                                diagnosis == "FTD" ~ "FTD",
                                diagnosis == "PSP" ~ "PSP",
                                diagnosis == "CBS" ~ "CBS")) %>%
  drop_na()

#Import and apply amyloid biomarker inclusion / exclusion criteria
amyloid1 <- import("[path_to_file]") %>% 
  select(subjectID, diagnosis2, amyloid_combined) %>% 
  drop_na()

amyloid2 <- amyloid %>%
  mutate(diagnosis3 = case_when(diagnosis2 == "HC" & amyloid_combined == "Positive" ~ "Exclude",
                                diagnosis2 == "HC" & amyloid_combined == "Intermediate" ~ "HC",
                                diagnosis2 == "HC" & amyloid_combined == "Negative" ~ "HC",
                                diagnosis2 == "MCI/AD" & amyloid_combined == "Positive" ~ "AD",
                                diagnosis2 == "MCI/AD" & amyloid_combined == "Intermediate" ~ "Exclude",
                                diagnosis2 == "MCI/AD" & amyloid_combined == "Negative" ~ "Exclude",
                                diagnosis2 == "LBD" ~ "LBD",
                                diagnosis2 == "FTD" ~ "FTD",
                                diagnosis2 == "PSP" ~ "PSP",
                                diagnosis2 == "CBS" & amyloid_combined == "Positive" ~ "AD",
                                diagnosis2 == "CBS" & amyloid_combined == "Intermediate" ~ "CBS",
                                diagnosis2 == "CBS" & amyloid_combined == "Negative" ~ "CBS")) %>% 
  mutate(diagnosis3 = fct_relevel(diagnosis3, "Exclude", "HC", "AD", "LBD", "FTD", "PSP", "CBS")) %>% 
  select(subjectID, diagnosis3, amyloid_combined) %>% 
  drop_na()

#Apply amyloid inclusion / exclusion criteria to original dataframe
df2 <- merge(amyloid2, df1, by = "subjectID", all.y = TRUE) %>%
  mutate(diagnosis4 = case_when(
    diagnosis2 %in% c("LBD", "FTD", "PSP") ~ diagnosis2,
    diagnosis3 %in% c("AD", "HC", "CBS", "Exclude") ~ diagnosis3,
    diagnosis2 %in% c("AD", "HC", "CBS") & is.na(diagnosis3) ~ "Exclude",
    TRUE ~ NA_character_)) %>% 
  filter(!diagnosis4 == "Exclude") %>% 
  mutate(diagnosis4 = fct_relevel(diagnosis4, "HC", "AD", "LBD", "FTD", "PSP", "CBS")) %>% 
  select(subjectID, session_date, Age, Sex, scannertype,
         diagnosis_subtype, diagnosis4,
         bil_ant_sup, bil_ant_inf, bil_tub_sup, bil_tub_inf, bil_post, hthal_whole, GMV, TIV) %>% 
  drop_na()

#Save the dataset and then restart R for longCombat as this packege does not work with tidyverse)
write.csv(df2, "[path_to_file]", row.names = FALSE)

#Load packages
library(rio)
library(mosaic)
library(longCombat)

#Import dataframe and restructure it for longCombat
df2 <- import("[path_to_file]") %>% 
  mutate(diagnosis_num = case_when(diagnosis4 == "HC" ~ 1,
                                   diagnosis4 == "AD" ~ 2,
                                   diagnosis4 == "LBD" ~ 3,
                                   diagnosis4 == "FTD" ~ 4,
                                   diagnosis4 == "PSP" ~ 5,
                                   diagnosis4 == "CBS" ~ 6)) %>% 
  mutate(Sex_num = case_when(Sex == "Male" ~ 0,
                             Sex == "Female" ~ 1)) %>% 
  mutate(scanner_num = case_when(scannertype == "7T" ~ 1,
                                 scannertype == "Achieva" ~ 2,
                                 scannertype == "Prisma" ~ 3,
                                 scannertype == "SIGNA_PET_MR" ~ 4,
                                 scannertype == "Skyra_fit" ~ 5,
                                 scannertype == "TrioTim" ~ 6,
                                 scannertype == "Verio" ~ 7))
df2 <- df2 %>%
  group_by(subjectID) %>%
  mutate(session_date = as.Date(session_date),
         time = as.numeric(difftime(session_date,
                                    min(session_date),
                                    units = "days")) / 365.25) %>%
  ungroup() %>% 
  select(subjectID, session_date, time, diagnosis_num, Age, Sex_num, scanner_num,
         bil_ant_sup, bil_ant_inf, bil_tub_sup, bil_tub_inf, bil_post, hthal_whole,
         GMV, TIV)

df2 <- as.data.frame(df2)

vols <- c("bil_ant_sup", "bil_ant_inf", "bil_tub_sup", "bil_tub_inf", "bil_post", "hthal_whole", "GMV", "TIV")

#Run longCombat
df3 <- longCombat(idvar='subjectID',
                    timevar='time',
                    batchvar='scanner_num',
                    features=vols,
                    formula='Age + Sex_num + diagnosis_num*time',
                    ranef='(1|subjectID)',
                    data=df2)

df3_harmonized <- df3$data_combat
vols.combat <- names(df3_harmonized)[4:11]
df4 <- merge(df2, df3_harmonized[,c(1,2,4:11)], by=c('subjectID', 'time'))

write.csv(df4, "[path_to_file]", row.names = FALSE)

#Import and restructure harmonised dataframe
df5 <- import("[path_to_file]")
df5$session_date <- as.Date(df5$session_date, format = "%d/%m/%Y")
df5$subjectID <- as.numeric(df5$subjectID)
df5 <- df5 %>% 
  mutate(diagnosis = case_when(diagnosis_num == 1 ~ "HC",
                               diagnosis_num == 2 ~ "AD",
                               diagnosis_num == 3 ~ "LBD",
                               diagnosis_num == 4 ~ "FTD",
                               diagnosis_num == 5 ~ "PSP",
                               diagnosis_num == 6 ~ "CBS")) %>% 
  mutate(scannertype = case_when(scanner_num == 1 ~ "7T",
                                 scanner_num == 2 ~ "Achieva",
                                 scanner_num == 3 ~ "Prisma",
                                 scanner_num == 4 ~ "SIGNA_PET_MR",
                                 scanner_num == 5 ~ "Skyra_fit",
                                 scanner_num == 6 ~ "TrioTim",
                                 scanner_num == 7 ~ "Verio")) %>% 
  mutate(Sex = case_when(Sex_num == 0 ~ "Male",
                         Sex_num == 1 ~ "Female")) %>%
  mutate(diagnosis = fct_relevel(diagnosis, "HC", "AD", "LBD", "FTD", "PSP", "CBS")) %>% 
  group_by(subjectID) %>%
  mutate(Age_baseline = Age[time == 0][1]) %>%
  ungroup() %>%
  select(subjectID, session_date, time, scannertype, Age, Age_baseline, Sex, diagnosis,
         bil_ant_sup.combat, bil_ant_inf.combat, bil_tub_sup.combat, bil_tub_inf.combat, bil_post.combat, hthal_whole.combat, GMV.combat, TIV.combat) %>% 
  drop_na()

#Import data on diagnostic subtypes
subtype <- import("[path_to_file]") %>% 
  mutate(subtype = case_when(diagnosis_subtype == "AD" ~ "AD",
                             diagnosis_subtype == "AD (LPA)" ~ "AD-LPA",
                             diagnosis_subtype == "AD (PCA)" ~ "AD-PCA",
                             diagnosis_subtype == "Alzheimer's disease" ~ "AD",
                             diagnosis_subtype == "Alzheimer's Disease" ~ "AD",
                             diagnosis_subtype == "Alzheimer's disease (AD)" ~ "AD",
                             diagnosis_subtype == "Behavioural Variant Frontotemporal Dementia (bvFTD)" ~ "bvFTD",
                             diagnosis_subtype == "bvFTD" ~ "bvFTD",
                             diagnosis_subtype == "Control" ~ "HC",
                             diagnosis_subtype == "Corticobasal Syndrome (19)" ~ "CBS",
                             diagnosis_subtype == "Corticobasal Syndrome (CBS)" ~ "CBS",
                             diagnosis_subtype == "Dementia with Lewy Bodies (DLB)" ~ "DLB",
                             diagnosis_subtype == "DLB" ~ "DLB",
                             diagnosis_subtype == "Frontotemporal dementia - behavioural variant (15)" ~ "bvFTD",
                             diagnosis_subtype == "Frontotemporal dementia - non-fluent variant aphasia (16)" ~ "nfvPPA",
                             diagnosis_subtype == "FTD" ~ "FTD",
                             diagnosis_subtype == "HC" ~ "HC",
                             diagnosis_subtype == "LBD" ~ "LBD",
                             diagnosis_subtype == "lvPPA" ~ "AD-LPA",
                             diagnosis_subtype == "MCI" ~ "MCI",
                             diagnosis_subtype == "MCI-AD" ~ "MCI",
                             diagnosis_subtype == "MCI-LB" ~ "MCI-LB",
                             diagnosis_subtype == "MND" ~ "MND",
                             diagnosis_subtype == "Multiple System Atrophy (MSA)" ~ "MSA",
                             diagnosis_subtype == "nfvPPA" ~ "nfvPPA",
                             diagnosis_subtype == "Parkinson's disease" ~ "PD-NC",
                             diagnosis_subtype == "Parkinson's Disease" ~ "PD-NC",
                             diagnosis_subtype == "Parkinson's disease dementia" ~ "PDD",
                             diagnosis_subtype == "PDD" ~ "PDD",
                             diagnosis_subtype == "Possible DLB" ~ "DLB",
                             diagnosis_subtype == "Posterior cortical atrophy" ~ "AD-PCA",
                             diagnosis_subtype == "Posterior Cortical Atrophy" ~ "AD-PCA",
                             diagnosis_subtype == "PPAOS" ~ "PPA",
                             diagnosis_subtype == "Progressive Supranuclear Palsy (18)" ~ "PSP",
                             diagnosis_subtype == "Progressive Supranuclear Palsy (PSP)" ~ "PSP",
                             diagnosis_subtype == "PSP" ~ "PSP",
                             diagnosis_subtype == "SD" ~ "SD",
                             diagnosis_subtype == "DLB (?progression)" ~ "DLB",
                             diagnosis_subtype == "AD (?progression)" ~ "AD")) %>% 
  select(subjectID, session_date, diagnosis_subtype, subtype)
subtype$session_date <- as.Date((subtype$session_date), format = "%Y%m%d")

df6 <- df5 %>%
  left_join(
    subtype,
    by = c("subjectID" = "subjectID","session_date" = "session_date")) %>% 
  select(subjectID, session_date, time, Age, Age_baseline, Sex, diagnosis, subtype,
         bil_ant_sup.combat, bil_ant_inf.combat, bil_tub_sup.combat, bil_tub_inf.combat, bil_post.combat, hthal_whole.combat, GMV.combat, TIV.combat) %>% 
  drop_na()

write.csv(df6, "[path_to_file]", row.names = FALSE)

#Import pituitary segmentations and remove duplicate scans
pit1  <- import("[path_to_file]")
pit1$session_date <- as.Date(as.character(pit1$session), format = "%Y%m%d")
pit1 <- pit1 %>% 
  select(subjectID, session_date, Pituitary_Ant, Infundibulum, Pituitary_Post)
pit2 <- pit1[!duplicated(pit1[c("subjectID", "session_date")]), ]

hthal <- import("[path_to_file]")
hthal$session_date <- as.Date(hthal$session_date, format = "%d/%m/%Y")

#Remove pituitary segmentations which don't match to a scan with retained hypothalamic segmentation
pit3 <- pit2 %>%
  left_join(
    hthal,
    by = c("subjectID" = "subjectID","session_date" = "session_date")) %>% 
  select(subjectID, session_date, scannertype, Age, Sex, diagnosis4, diagnosis_subtype,
         Pituitary_Ant, Infundibulum, Pituitary_Post, TIV, hthal_whole) %>% 
  drop_na()

#Remove pituitary segmentations which did not pass QC
pitqc <- import("[path_to_file]") %>% 
  select(subjectID, session_date, Include_pit)
pitqc$session_date <- as.Date(pitqc$session_date, format = "%d/%m/%Y")

pit3a <- pit3 %>%
  left_join(
    pitqc,
    by = c("subjectID" = "subjectID","session_date" = "session_date")) %>% 
  filter(Include_pit == 1) %>%
  select(subjectID, session_date, scannertype, Age, Sex, diagnosis4, diagnosis_subtype,
         Pituitary_Ant, Infundibulum, Pituitary_Post) %>% 
  drop_na()

#Save the imputed dataset and then restart R for longCombat
write.csv(pit3a, "[path_to_file]", row.names = FALSE)

#Load packages
library(rio)
library(mosaic)
library(longCombat)

#Import dataframe and restructure it for longCombat
pit4 <- import("[path_to_file]") %>% 
  mutate(diagnosis_num = case_when(diagnosis4 == "HC" ~ 1,
                                   diagnosis4 == "AD" ~ 2,
                                   diagnosis4 == "LBD" ~ 3,
                                   diagnosis4 == "FTD" ~ 4,
                                   diagnosis4 == "PSP" ~ 5,
                                   diagnosis4 == "CBS" ~ 6)) %>% 
  mutate(Sex_num = case_when(Sex == "Male" ~ 0,
                             Sex == "Female" ~ 1)) %>% 
  mutate(scanner_num = case_when(scannertype == "7T" ~ 1,
                                 scannertype == "Achieva" ~ 2,
                                 scannertype == "Prisma" ~ 3,
                                 scannertype == "Verio" ~ 4,
                                 scannertype == "Skyra_fit" ~ 5,
                                 scannertype == "TrioTim" ~ 6,
                                 scannertype == "SIGNA_PET_MR" ~ 7))

pit4$session_date <- as.Date(pit4$session_date, format = "%d/%m/%Y")

pit4 <- pit4 %>%
  group_by(subjectID) %>%
  mutate(session_date = as.Date(session_date),  # ensure Date format
         time = as.numeric(difftime(session_date,
                                    min(session_date),
                                    units = "days")) / 365.25) %>%
  ungroup() %>% 
  select(subjectID, session_date, time, diagnosis_num, Age, Sex_num, scanner_num,
         Pituitary_Ant, Infundibulum, Pituitary_Post)

pit4 <- as.data.frame(pit4)

vols <- c("Pituitary_Ant", "Infundibulum", "Pituitary_Post")

#Run longCombat
pit5 <- longCombat(idvar='subjectID',
                        timevar='time',
                        batchvar='scanner_num',
                        features=vols,
                        formula='Age + Sex_num + diagnosis_num*time',
                        ranef='(1|subjectID)',
                        data=pit4)

pit5_harmonized <- pit5$data_combat
vols.combat <- names(pit5_harmonized)[4:6]
pit6 <- merge(pit4, pit5_harmonized[,c(1,2,4:6)], by=c('subjectID', 'time'))

write.csv(pit6, "[path_to_file]", row.names = FALSE)

#combine harmonised hypothalamic and pituitary segmentations
hthal_data <- import("[path_to_file]") %>% 
  select(subjectID, session_date, time, Age, Sex, 
         subtype, diagnosis,
         bil_ant_sup.combat, bil_ant_inf.combat, bil_tub_sup.combat, bil_tub_inf.combat, bil_post.combat, hthal_whole.combat,
         GMV.combat, TIV.combat)

pit_data <- import("[path_to_file]") %>% 
  mutate(time_pit = time) %>% 
  select(subjectID, session_date, time_pit,
         Pituitary_Ant.combat, Infundibulum.combat, Pituitary_Post.combat)

hthal_data$session_date <- as.Date((hthal_data$session_date), format = "%Y%m%d")
pit_data$session_date <- as.Date((pit_data$session_date), format = "%Y%m%d")

combined1 <- hthal_data %>%
  left_join(
    pit_data,
    by = c("subjectID" = "subjectID","session_date" = "session_date")) %>% 
  select(subjectID, session_date, time, time_pit, Age, Sex,
         subtype, diagnosis,
         bil_ant_sup.combat, bil_ant_inf.combat, bil_tub_sup.combat, bil_tub_inf.combat, bil_post.combat, hthal_whole.combat,
         GMV.combat, TIV.combat,
         Pituitary_Ant.combat, Infundibulum.combat, Pituitary_Post.combat)

#Import dataframe with ACER scores compiled from all studies.
#If there are duplicate ACER scores, keep only the highest score
#Remove scores where ACER == 0

acer_long <- import("[path_to_file]") 
ids <- combined1 %>% 
  select(subjectID, session_date)
acer_long2 <- merge(ids, acer_long, by = "subjectID", all.x = TRUE) %>% 
  drop_na()
acer_long2$acer_date <- as.Date(acer_long2$acer_date, format = "%d/%m/%Y")
acer_long2$session_date <- as.Date(acer_long2$session_date, format = "%d/%m/%Y")
acer_long2$subjectID <- as.factor(acer_long2$subjectID)
acer_long3 <- acer_long2 %>%
  group_by(subjectID, acer_date) %>%
  slice_max(acer, n = 1, with_ties = FALSE) %>%
  ungroup() %>% 
  filter(acer >0)

#Identify the earliest scan for each participant, and exclude ACER scores more than 6 months from the first scan
acer_long4 <- acer_long3 %>% 
  group_by(subjectID) %>%
  mutate(earliest_mri = min(session_date, na.rm = TRUE),
         time_from_mri = as.numeric(acer_date - earliest_mri)) %>%
  ungroup() %>% 
  filter(time_from_mri >= -183)

acer_long5 <- acer_long4 %>%
  group_by(subjectID) %>%
  filter(session_date == earliest_mri,
         abs(time_from_mri) <= 183) %>%
  slice_min(abs(time_from_mri), n = 1, with_ties = FALSE) %>%
  ungroup() %>% 
  select(subjectID, acer_date, acer, time_from_mri)

#Restructure and combine the dataframes for analysis
combined3 <- combined1 %>%
  group_by(subjectID) %>%
  mutate(Age_baseline_hthal = Age[!is.na(time) & time == 0][1],
         Age_baseline_pit = Age[!is.na(time_pit) & time_pit == 0][1]) %>%
  ungroup() %>%
  mutate(pit_whole = (Pituitary_Ant.combat + Pituitary_Post.combat + Infundibulum.combat)) %>% 
  mutate(diagnosis = fct_relevel(diagnosis, "HC", "AD", "LBD", "FTD", "PSP", "CBS"))

#This is the primary dataframe for analysis
#Only select hypothalamic segmentations, "time", and "Age_baseline_hthal" for analysis of hypothalamic volume
#Only select pituitary segmentations, "time_pit", and "Age_baseline_pit" for analysis of pituitary volume
#filter(time or time_pit == 0) for analysis at baseline
#Add "acer" only for baseline descriptions of ACER scores

combined3_acer <- merge(combined3, acer_long6, by = "subjectID", all.x = TRUE, all.y = TRUE) %>% 
  mutate(ftd_subtype = case_when(subtype == "bvFTD" ~ "bvFTD",
                                 subtype == "nfvPPA" ~ "nfvPPA",
                                 subtype == "SD" ~ "SD")) %>%
  mutate(ad_subtype = case_when(subtype == "AD" ~ "Typical",
                                subtype == "MCI" ~ "Typical",
                                subtype == "AD-LPA" ~ "Atypical",
                                subtype == "AD-PCA" ~ "Atypical",
                                subtype == "CBS" ~ "Atypical")) %>% 
  mutate(diagnosis = fct_relevel(diagnosis, "HC", "AD","LBD", "FTD", "PSP", "CBS")) %>%
  select(subjectID, session_date, diagnosis, time, time_pit, Age_baseline_hthal, Age_baseline_pit, Age, Sex, acer,
         bil_ant_sup.combat, bil_ant_inf.combat, bil_tub_sup.combat, bil_tub_inf.combat, bil_post.combat, hthal_whole.combat,
         GMV.combat, TIV.combat,
         pit_whole, Pituitary_Ant.combat, Pituitary_Post.combat, Infundibulum.combat) %>%
  drop_na()

# One-way ANOVA with post-hoc FDR correction
m1 <- aov(Age ~ diagnosis, data = combined3_acer)
summary(m1)
posthoc <- pairs(emmeans(m1, ~ diagnosis), adjust = "none")
posthoc_df <- as.data.frame(posthoc)
posthoc_df$p.value.fdr <- p.adjust(posthoc_df$p.value, method = "BH")
posthoc_df

#Chi square over all groups with FDR correction
diagnoses <- unique(combined3_acer$diagnosis)
pairwise_results <- combn(diagnoses, 2, simplify = FALSE) %>%
  lapply(function(x) {
    dat <- combined3_acer %>%
      filter(diagnosis %in% x) %>%
      droplevels()
    test <- chisq.test(table(dat$diagnosis, dat$Sex))
    data.frame(group1 = x[1],
               group2 = x[2],
               p = test$p.value)}) %>%
  bind_rows() %>%
  mutate(p_FDR = p.adjust(p, method = "fdr"))
pairwise_results

#Baseline differences in volume
m1 <- rlm([volume] ~ Age + Sex + TIV.combat + diagnosis, data = combined3_acer)
summary(m1)
emmeans(m1, pairwise ~ diagnosis, adjust="none")
p.adjust(c(), method="fdr")

#Longitudinal differences in volume
m1 <- lmer([volume] ~ time*diagnosis + Age_baseline_htal + TIV.combat + (1|subjectID), REML = F, data = combined3_acer)
summary(m1)
p.adjust(c(), method="fdr")

#Import OLINK proteomics data, remove participants with missing demographics, and apply amyloid inclusion/exclusion criteria
leoprotein1 <- import("[path_to_file]") %>%
  filter(!is.na(Age)) %>% 
  select(subjectID, SampleID, Age, Sex, diagnosis_combined, amyloid_combined2,
         leo_crh, leo_lh, leo_agrp, leo_fsh, leo_npy, leo_pmch, leo_pomc, leo_gh, leo_lep, leo_oxt, leo_prl, leo_tsh)

leoprotein2 <- leoprotein1 %>%
  mutate(diagnosis_combined2 = case_when(diagnosis_combined == "HC" & amyloid_combined2 == "Positive" ~ "Exclude",
                                         diagnosis_combined == "HC" & amyloid_combined2 == "Intermediate" ~ "HC",
                                         diagnosis_combined == "HC" & amyloid_combined2 == "Negative" ~ "HC",
                                         diagnosis_combined == "MCI/AD" & amyloid_combined2 == "Positive" ~ "AD",
                                         diagnosis_combined == "MCI/AD" & amyloid_combined2 == "Intermediate" ~ "Exclude",
                                         diagnosis_combined == "MCI/AD" & amyloid_combined2 == "Negative" ~ "Exclude",
                                         diagnosis_combined == "LBD" ~ "LBD")) %>% 
  filter(!is.na(diagnosis_combined2)) %>% 
  filter(!diagnosis_combined2 == "Exclude") %>% 
  mutate(diagnosis_combined2 = fct_relevel(diagnosis_combined2, "HC", "AD", "LBD"))

#Transform PMCH
leoprotein2$leo_pmch_trans <- predict(yeojohnson(leoprotein2$leo_pmch))

#Group comparisons of OLINK proteomics data
m1 <- rlm([protein] ~ Age + Sex + leo_lep + diagnosis_combined2, data = leoprotein2)
summary(m1)
emmeans(m1, pairwise ~ diagnosis_combined2, adjust="none")
p.adjust(c(), method="fdr")

#Import OLINK and ALAMAR proteomics data
#Only include mau_XX for ALAMAR comparisons and leo_XX for OLINK comparisons
proteins4a <- import("[path_to_file]")
proteins4 <- proteins4a %>% 
  select(subjectID, mau_bloods_date, mau_agrp, mau_npy, mau_crh,
         nim_bloods_date, leo_crh, leo_lh, leo_agrp, leo_fsh, leo_npy, leo_pmch, leo_pomc, leo_gh, leo_lep, leo_oxt, leo_prl, leo_tsh)

bloods_dates <- proteins4 %>% 
  select(subjectID, mau_bloods_date) %>% 
  drop_na()

#Combine with brain volumes
#Select the scan which is closest in date to the date of the blood draw
#Remove scans where bloods were taken more than 6 months from the scan
bloods_dates$mau_bloods_date <- as.Date(bloods_dates$mau_bloods_date, format = "%Y%m%d")
bloods_dates$nim_bloods_date <- as.Date(bloods_dates$nim_bloods_date, format = "%Y%m%d")
combined3_acer$session_date <- as.Date(combined3_acer$session_date, format = "%Y%m%d")

combined4 <- combined3_acer %>%
  inner_join(bloods_dates, by = "subjectID") %>%
  mutate(
    mri_bloods_time = as.numeric(session_date - mau_bloods_date),
    abs_time = abs(mri_bloods_time)
  ) %>%
  group_by(subjectID) %>%
  slice_min(abs_time, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(-abs_time)

combined4 <- combined4 %>% 
  filter(abs(mri_bloods_time) <= 183)

#This is the primary dataframe for assessment of group differences in the ALAMAR proteomics, and to assess associations between volume and proteins.
#Only include OLINK proteins for analysis of OLINK group, and ALAMAR proteins for analysis of ALAMAR group.
#Only include hypothalamic data for analysis of hypothalamic volume, and pituitary data for analysis of pituitary volume

combined5 <- merge(combined4, proteins4, by = "subjectID", all.x = TRUE) %>% 
  mutate(diagnosis5 = case_when(diagnosis == "HC" ~ "HC",
                                diagnosis == "AD" ~ "AD",
                                diagnosis == "LBD" ~ "LBD",
                                diagnosis == "FTD" ~ "FTD",
                                diagnosis == "PSP" ~ "PSP")) %>%
  mutate(diagnosis6 = case_when(diagnosis == "HC" ~ "HC",
                                diagnosis == "AD" ~ "AD",
                                diagnosis == "LBD" ~ "LBD")) %>%
  mutate(diagnosis5 = fct_relevel(diagnosis5, "HC", "AD", "LBD", "FTD", "PSP")) %>% 
  mutate(diagnosis6 = fct_relevel(diagnosis6, "HC", "AD", "LBD")) %>%
  select(subjectID, Age, Sex, diagnosis5,
         hthal_whole.combat, bil_ant_sup.combat, bil_ant_inf.combat, bil_tub_sup.combat, bil_tub_inf.combat, bil_post.combat, hthalper,
         mau_agrp, mau_npy, mau_crh) %>% 
  drop_na()

#Group comparisons of ALAMAR proteomics data
m1 <- rlm([protein] ~ Age + Sex + diagnosis5, data = combined5)
summary(m1)
emmeans(m1, pairwise ~ diagnosis5, adjust="none")
p.adjust(c(), method="fdr")

#Assess associations between volume and proteins
m1 <- rlm(mau_agrp ~ Age + Sex + hthal_whole.combat, data = combined5)
summary(m1)
f.robftest(m1, var = "hthal_whole.combat")
p.adjust(c(), method="fdr")

#Assess correlations between OLINK and ALAMAR proteins
proteins4 <- proteins4 %>% 
  select(mau_agrp, mau_npy, mau_crh,
         leo_agrp, leo_npy, leo_crh) %>% 
  drop_na()

cor.test(proteins4$leo_agrp, proteins4$mau_agrp, method = "spearman")
cor.test(proteins4$leo_npy, proteins4$mau_npy, method = "spearman")
cor.test(proteins4$leo_crh, proteins4$mau_crh, method = "spearman")

################################################################################