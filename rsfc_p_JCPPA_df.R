#####Title: Alterations in resting-state functional connectivity relate to psychopathology trajectories during emerging adolescence 
#####Author: Jenna Jones Devine
#####Date: 09-10-2025

# read in libraries
library(dplyr)

# setwd
dir = "C:/Users/jjonesdevine/OneDrive - Virginia Tech/rsfc_p_abcd/data"
setwd(dir)

# setwd if on AR computer
#setwd("/Users/adrienneromer/Library/CloudStorage/OneDrive-VirginiaTech/rsfc_p_abcd/data")


##### CREATE DATAFRAME #####
dem <- read.csv("abcd_demographics_data_baseline.csv")
betnet <- read.csv("mri_y_rsfmr_cor_gp_gp.csv")
p <- read.csv ("abcd_psychopathology_factor_scores.csv")
scan <- read.csv("smri_freesurfer_aparc_baseline.csv")
site <- read.csv("abcd_y_lt.csv")
incl <- read.csv("mri_y_qc_incl.csv")
motion <- read.csv("mri_y_qc_motion.csv")
med <- read.csv("ph_p_meds.csv")
race <- read.csv("abcd_p_demo.csv")

## filter data to only include baseline
betnet <- filter(betnet, eventname == "baseline_year_1_arm_1")
site <- filter(site, eventname == "baseline_year_1_arm_1")
incl <- filter(incl, eventname == "baseline_year_1_arm_1")
motion <- filter(motion, eventname == "baseline_year_1_arm_1")
med <- filter(med, eventname == "baseline_year_1_arm_1")
race <- filter(race, eventname == "baseline_year_1_arm_1")

## filter data to only include relevant variables
p <- p%>%select(src_subject_id, p_fs_ho1, p_fs_ho2, p_fs_ho3, p_fs_ho4) # higher order pfactor scores
scan <- scan%>%select(src_subject_id, Achieva, Prisma, Discovery, Ingenia) # scanner dummy variables
site <- site%>%select(src_subject_id, site_id_l) # site id
incl <- incl%>%select(src_subject_id, imgincl_rsfmri_include) # ABCD recommended y/n inclusion for fMRI analyses
motion <- motion%>%select(src_subject_id, rsfmri_ntpoints, rsfmri_meanmotion) # mean FD across resting state scans
med <- med%>%select(src_subject_id, brought_medications)
race <- race%>% select(src_subject_id, race_ethnicity)

## merge data to one dataframe
colnames(dem)[1] <- "src_subject_id"

df <- left_join(dem, p, by = "src_subject_id")%>%left_join(., betnet, by = "src_subject_id")%>%
  left_join(., site, by = "src_subject_id")%>%left_join(., scan, by = "src_subject_id")%>%left_join(., incl, by = "src_subject_id")%>%
  left_join(., motion, by = "src_subject_id")%>%left_join(., med, by = "src_subject_id")%>%left_join(., race, by = "src_subject_id")

## exclude based on ABCD recommendations for fMRI QA
df_exc <- filter(df, imgincl_rsfmri_include == 1)

## exclude site22 participants due to low n (n=26)
df_exc <- df_exc%>%filter(site_id_l!="site22")

## exclude participants with missing baseline p-factor scores (n=4)
df_exc <- df_exc[complete.cases(df_exc$p_fs_ho1),]


### not removing random sibling pairs -- will include a random intercept in analyses

# n = 9344

# write csv to transform to LONG FORM
write.csv(df_exc, file = "rsfc_p_jcppa_wide_FINAL.csv")

## TRANSFORM DATA FRAME FROM WIDE FORM TO LONG FORM THEN RUN REST OF ANALYSES


