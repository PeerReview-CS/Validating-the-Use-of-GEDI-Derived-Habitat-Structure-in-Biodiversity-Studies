################################################################################
# Paper Title: Validating the Use of GEDI-Derived Habitat Structure in Biodiversity Studies
# 
# Step 10: Merge All Data for Final Models
# R Version: 4.4.0

#
# Input:
# BBS_CompleteBiodiversity_UsableFilter_Routes.csv
# BBS_DaymetClimate.csv
# GEDI_metrics.csv
# Airborne_metrics.csv
# Chp3_NLCD_ForestResample_ClassAreaPerRoute.csv
# 
# Output:
# Chp3_model_data.csv
# 
# Purpose: Create unified dataframe to be used as input for Final Models 
###############################################################################
# Load Packages -------------------------------------------------------------------
library(tidyverse)

###############################################################################
# Load Data -------------------------------------------------------------------
# Biodiversity data: 
CompleteFD_SpRich_SimpShan_MultiSpecies_CWM_B <- read.csv(paste0(main_wd, "Data/BBS/Diversity/BBS_CompleteBiodiversity_UsableFilter_Routes.csv"))%>%select( -c("obs.rank") )

# Climate Data:
daymet_elevation_bysite <- read.csv(paste0(main_wd, "Data/Climate/BBS_DaymetClimate.csv"))

# Structure Data:
GEDI_metrics <- read.csv(paste0(main_wd,"Data/LiDAR/Metrics/","GEDI_metrics.csv") )%>%select( -c("Area") ) # Area is also in Airborne metrics so only need one version of this column 
# colnames(GEDI_metrics )
Airborne_metrics <- read.csv(paste0(main_wd,"Data/LiDAR/Metrics/","Airborne_metrics.csv") )

# NLCD Class Area Data:
NLCD_Area_df <- read.csv( paste0(main_wd, "Data/nlcd/Chp3_NLCD_ForestResample_ClassAreaPerRoute.csv") )


# Combine ----------------------------------------------------------------------
combined_df <- CompleteFD_SpRich_SimpShan_MultiSpecies_CWM_B%>%left_join(daymet_elevation_bysite,  by="RTENO")%>%left_join(GEDI_metrics, by="RTENO")%>%left_join(Airborne_metrics, by="RTENO")%>%left_join(NLCD_Area_df, by="RTENO")
# head(combined_df)

# Export combined dataframe ----------------------------------------------------
write.csv(combined_df, paste0(main_wd, "Data/Combined/Chp3_model_data.csv"), row.names = F)
