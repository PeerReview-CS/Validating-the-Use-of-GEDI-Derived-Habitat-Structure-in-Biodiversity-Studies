################################################################################
# Paper Title: Validating the Use of GEDI-Derived Habitat Structure in Biodiversity Studies
# 
# Step 9: Calculate NLCD landcover class area per route
# R Version: 4.4.0

# 
# Purpose: Create summary of landcover classes
################################################################################
# Load Packages ----------------------------------------------------------------
library(terra)
library(sf)
library(tidyverse)
library(landscapemetrics)


################################################################################
# Load Data --------------------------------------------------------------------
main_wd <- "/Users/Author/Documents/Documents/PhD/Chapter3/"
main_wd_NLCD <- "/Users/Author/Documents/Documents/PhD/Chapter2/"
df_models <- read.csv(paste0(main_wd, "Data/BBS/Diversity/BBS_CompleteBiodiversity_UsableFilter_Routes.csv"))%>%select( -c("obs.rank") )

################################################################################
RTENOs <- df_models$RTENO%>%unique()
# length(RTENOs) # 237

output <- matrix(data=NA, nrow=237, ncol=14)

for(i in 1:length(RTENOs) ){
  # i=1
  # Load route -------------------------------------------------------------------
  NLCD_raster <- rast( paste0(main_wd_NLCD, "/Data/nlcd/2019_ForestResample/","NLCD_2019_1km_ForestResample_RTENO_",RTENOs[i],".tif") )
  # plot(NLCD_raster_pt)
  
  TotClassArea <- lsm_c_ca(NLCD_raster, directions = 8) # Total Class Area
  
  TotClassArea_Wate <- CA_row <- TotClassArea%>%filter(class==11)%>%select(value)
  TotClassArea_Snow <- CA_row <- TotClassArea%>%filter(class==21)%>%select(value)
  TotClassArea_DevL <- CA_row <- TotClassArea%>%filter(class==22)%>%select(value)
  TotClassArea_DevM <- CA_row <- TotClassArea%>%filter(class==23)%>%select(value)
  TotClassArea_DevH <- CA_row <- TotClassArea%>%filter(class==24)%>%select(value)
  TotClassArea_Barr <- CA_row <- TotClassArea%>%filter(class==31)%>%select(value)
  TotClassArea_Fore <- CA_row <- TotClassArea%>%filter(class==43)%>%select(value)
  TotClassArea_Scru <- CA_row <- TotClassArea%>%filter(class==52)%>%select(value)
  TotClassArea_Gras <- CA_row <- TotClassArea%>%filter(class==71)%>%select(value)
  TotClassArea_Past <- CA_row <- TotClassArea%>%filter(class==81)%>%select(value)
  TotClassArea_Crop <- CA_row <- TotClassArea%>%filter(class==82)%>%select(value)
  TotClassArea_WetW <- CA_row <- TotClassArea%>%filter(class==90)%>%select(value)
  TotClassArea_WetH <- CA_row <- TotClassArea%>%filter(class==95)%>%select(value)
  
  full_metric_row <- c(RTENOs[i], TotClassArea_Wate, TotClassArea_Snow, TotClassArea_DevL, TotClassArea_DevM, TotClassArea_DevH, TotClassArea_Barr, TotClassArea_Fore, TotClassArea_Scru, TotClassArea_Gras, TotClassArea_Past, TotClassArea_Crop, TotClassArea_WetW, TotClassArea_WetH)
  
  for(k in 2:14){
    temp <- full_metric_row[[k]]
    if(length(which(!is.na(temp))) ==0){
      temp <- 0
    }
    output[i,k] <- temp
    output[i,1] <- RTENOs[i]
  }
  
}

# Clean up Data and export -----------------------------------------------------
# Add column names:
output <- output%>%as.data.frame()
colnames(output) <- c("RTENO", "Area_Water", "Area_Snow", "Area_DevLow", "Area_DevMed", "Area_DevHig", "Area_Barren", "Area_Forest", "Area_Scrub", "Area_Grass", "Area_Pasture", "Area_Crop", "Area_WtlndWoody", "Area_WtlndHrb")

# Create seperate object:
NLCD_Area_df <- output

# Export to file:
write.csv(NLCD_Area_df, paste0(main_wd, "Data/nlcd/Chp3_NLCD_ForestResample_ClassAreaPerRoute.csv"),row.names = F)



