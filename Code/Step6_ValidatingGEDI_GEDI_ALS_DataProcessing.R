################################################################################
# Paper Title: Validating the Use of GEDI-Derived Habitat Structure in Biodiversity Studies
# 
# Step 6: GEDI PAVD processing and ALS Data aggregation 
# R Version: 4.4.0

# 
# Inputs: 
# BBS_StPoint_Locations.csv
# "PAVD_4Strata_RTENO_",RTENOs[i],".tif"
# "VolumeOutput_RTENO_",RTENOs[i],"_Vox_2_5_Rast_5m.csv"
# 
# Outputs:
# GEDI_metrics.csv

################################################################################
# Load packages ----------------------------------------------------------------
library(terra)
library(ggplot2)
library(tidyterra)
library(sf)
library(dplyr)
library(stringr)

library(vegan)

################################################################################
# Load Data --------------------------------------------------------------------
main_wd <- "/Users/Author/Documents/Documents/PhD/Chapter2/"
dataVersion <- c("FullRoutes")

# Read in list of locations (predetermined by chapter 2 analysis)
BBS_StPoint_Locations <-  read.csv(paste0(main_wd, "/Data/Locations/BBS_StPoint_Locations.csv") ) # 237 points plus lat long of starting points

# Create list of RTENOs 
RTENOs <- BBS_StPoint_Locations$RTENO

################################################################################
# Loop through each route and process GEDI data --------------------------------
main_wd <- "/Users/Author/Documents/Documents/PhD/Chapter3/"
output <- c()
# i=1

for(i in 1:length(RTENOs)){
# Read in GEDI raster layer -----
GEDI_Raster <- rast(paste0(main_wd,"Data/GEDI_Export/PAVD_4Strata_RTENO_",RTENOs[i],".tif") )

# Rename layers to match vertical strata name -----
# Order determined by GEE code: 
# var PAVD_4Strata_RTE = ee.Image(Understory_PAVD_clip).addBands(Midstory_PAVD_clip).addBands(SubCanopy_PAVD_clip).addBands(Canopy_PAVD_clip).toFloat();
GEDI_Raster <- GEDI_Raster %>% rename(
  # new_name = old_name
  Understory = paste0("RTENO_", RTENOs[i]),
  Midstory = paste0("RTENO_",RTENOs[i],"_1" ),
  SubCanopy = paste0("RTENO_",RTENOs[i],"_2" ),
  Canopy = paste0("RTENO_",RTENOs[i],"_3" )
)

# Preprocess data --------------------------------------------------------------
# Calculate sum of LAI/PAVD*5 per vertical strata 
und <- values(GEDI_Raster$Understory)
und <- sum(und[!is.na(und)]) # sum of all pixels with values 

mid <- values(GEDI_Raster$Midstory)
mid <- sum(mid[!is.na(mid)]) # sum of all pixels with values 

sub <- values(GEDI_Raster$SubCanopy)
sub <- sum(sub[!is.na(sub)]) # sum of all pixels with values 

can <- values(GEDI_Raster$Canopy)
can <- sum(can[!is.na(can)]) # sum of all pixels with values 


# Calculate vertical configuration
vert_var <- var( c(und, mid, sub, can)  )
vert_shan <- diversity(c(und, mid, sub, can), index = "shannon")

# Sum up values per route 
RouteRow <- c(RTENOs[i], und, mid, sub, can, vert_var, vert_shan)
# Add to output
output <- rbind(output,RouteRow)

} # End of for loop: RTENOs[i]

# Clean up output object
GEDI_metrics <-  output%>%as.data.frame()
colnames(GEDI_metrics) <- c("RTENO", "UndLAI_GEDI", "MidLAI_GEDI", "SubLAI_GEDI", "CanLAI_GEDI", "vert_var_GEDI", "vert_shan_GEDI")
rownames(GEDI_metrics) <- NULL

View(GEDI_metrics)

# Export GEDI data -------------------------------------------------------------
write.csv(GEDI_metrics, paste0(main_wd,"Data/LiDAR/Metrics/","GEDI_metrics.csv"), row.names = F)



################################################################################
# Now process the Airborne LiDAR too -------------------------------------------
# Loop through each route and process Airborne data:
main_wd <- "/Users/Author/Documents/Documents/PhD/Chapter2/"
output <- c()
# i=1

# # # # #
# Only if needed (already run, errors, etc.)
remove <- c(14013, 14420, 85319)
RTENOs <- RTENOs[!RTENOs %in% remove ]
# # # # #

# Read in and aggregate data from super computer processing --------------------
for(i in 1:length(RTENOs)){
    AirborneRasterVolumeOutput <- read.csv(paste0(main_wd,"Data/LiDAR/BBS_Route_LiDAR/RTENO_",
                                                  RTENOs[i],"_USGS_LiDAR/rasterLiDAR/VolumeOutput_RTENO_",RTENOs[i],"_Vox_2_5_Rast_5m.csv"))
    AirborneRasterVolumeOutput <- AirborneRasterVolumeOutput%>%select(RTENO, Mission,Vox_label,Raster_label, UndSum, MidSum,SubSum,CanSum)
  # Select row
  output <- rbind(output, filter(AirborneRasterVolumeOutput, RTENO==RTENOs[i]))

} # End of for loop: RTENOs[i]

SupComAirborne <- output


# Missing 3 Routes so need to rerun from the Rasters directly

# Process Airborne LiDAR from Rasters again ------------------------------------
# Load Mission quality checklist 
MissionQuality_list <- read.csv(paste0(main_wd, "Data/Keys/LiDAR_Availibility_Tracker_VerdictB.csv"))
new_colB <- str_replace(MissionQuality_list$Mission, "(?=_LAS)[^&]*", "") #drop string from Mission names
MissionQuality_list$Mission <- new_colB # replace old Mission column with updated one. 
# Filter all missions that are good/usable 
Mission_list_GOOD <- MissionQuality_list%>%filter(Verdict=="Y")%>%select(RTENO, Mission)
# Set list of Missions to use per route: 1:1
Mission_list <- Mission_list_GOOD

RasterTypeList <- c("Und", "Mid", "Sub", "Can")
j=1
i=1

# Create list of RTENOs 
RTENOs <- BBS_StPoint_Locations$RTENO

# Create blank output file 
output <- c()

# Loop Through RTENOS to calculate metrics at each height strata 
for(i in 1:length(RTENOs)){
  for(j in 1:length(RasterTypeList) ){
    
    # Get single mission for the route of interest: 
    Mission_list_RTE <- Mission_list%>%filter(RTENO==RTENOs[i])
    
    # Read in Airborne LiDAR rasters 
    AirborneRaster <- rast( paste0(main_wd,"Data/LiDAR/BBS_Route_LiDAR/","RTENO_",
                                   RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",
                                   RTENOs[i],"_",
                                   Mission_list_RTE$Mission,
                                   "_Vox_2_5_Rast_5m_",
                                   RasterTypeList[j],
                                   ".tif") )
    
    if( RasterTypeList[j]=="Und" ){
      AirborneRaster_Und <- AirborneRaster
    }
    if( RasterTypeList[j]=="Mid" ){
      AirborneRaster_Mid <- AirborneRaster
    }
    if( RasterTypeList[j]=="Sub" ){
      AirborneRaster_Sub <- AirborneRaster
    }
    if( RasterTypeList[j]=="Can" ){
      AirborneRaster_Can <- AirborneRaster
    }
    
  } # End of for loop: RasterTypeList[j]
  
  # Sum up all pixels per height strata 
  und <- values(AirborneRaster_Und)
  und <- sum(und[!is.na(und)]) # sum of all pixels with values 
  
  mid <- values(AirborneRaster_Mid)
  mid <- sum(mid[!is.na(mid)]) # sum of all pixels with values 
  
  sub <- values(AirborneRaster_Sub)
  sub <- sum(sub[!is.na(sub)]) # sum of all pixels with values 
  
  can <- values(AirborneRaster_Can)
  can <- sum(can[!is.na(can)]) # sum of all pixels with values 
  
  # Calculate vertical configuration
  vert_var <- var( c(und, mid, sub, can)  )
  vert_shan <- diversity(c(und, mid, sub, can), index = "shannon")
  
  # Sum up values per route 
  RouteRow <- c(RTENOs[i], Mission_list_RTE$Mission, und, mid, sub, can, vert_var, vert_shan)
  
  # Add to output
  output <- rbind(output,RouteRow)
  
} # End of for loop: RTENOs[i]

# Clean up output object
Airborne_metrics <-  output%>%as.data.frame()

colnames(Airborne_metrics) <- c("RTENO","Mission", "Und_Air", "Mid_Air", "Sub_Air", "Can_Air", "vert_var_Air", "vert_shan_Air")
rownames(Airborne_metrics) <- NULL

View(Airborne_metrics)

# Export Airborne data -------------------------------------------------------------
main_wd <- "/Users/Author/Documents/Documents/PhD/Chapter3/"
write.csv(Airborne_metrics, paste0(main_wd,"Data/LiDAR/Metrics/","Airborne_metrics.csv"), row.names = F)

################################################################################
# Airborne_metrics <- read.csv( paste0(main_wd,"Data/LiDAR/Metrics/","Airborne_metrics.csv"))
# GEDI_metrics <- read.csv(paste0(main_wd,"Data/LiDAR/Metrics/","GEDI_metrics.csv"))
# Calculate Area of Route Raster -----------------------------------------------
main_wd <- "/Users/Author/Documents/Documents/PhD/Chapter2/"

RTENOs <- Airborne_metrics$RTENO
length(RTENOs) #237 
output <- NA

# Loop through routes to calculate fragmentation metrics 
for(i in 1:length(RTENOs)){
  # Load route -------------------------------------------------------------------
  NLCD_raster_route <- rast( paste0(main_wd, "/Data/nlcd/2019/","NLCD_2019_1km_RTENO_",RTENOs[i],".tif") )
  # plot(NLCD_raster_route)
  
  # Run metrics ------------------------------------------------------------------
  Area <- terra::expanse(NLCD_raster_route) # Area of the entire raster 
  Area_row <- Area$area
  
  # Create route-specific metric row 
  full_metric_row <- c(RTENOs[i], Area_row) 
  
  output <- rbind(output, full_metric_row)
  
} # end of for loop[i]: RTENOs 

# Add column names and clean up dataframe 
output <- output%>%as.data.frame()
colnames(output) <- c("RTENO", "Area")
rownames(output) <-NULL
output <- output[complete.cases(output[ ,"RTENO"]),] 

BBS_RouteArea <- output

main_wd <- "/Users/Author/Documents/Documents/PhD/Chapter3/"

# Export Final Data ------------------------------------------------------------
write.csv(BBS_RouteArea, paste0(main_wd, "Data/LiDAR/Metrics/","BBS_RouteArea.csv") ,row.names = F)

################################################################################
# Combine Data  ----------------------------------------------------------------
# Airborne
Airborne_metricsB <- Airborne_metrics%>%left_join(BBS_RouteArea,  by="RTENO")

temp <- data.frame( RTENO=Airborne_metrics$RTENO, 
                    Und_Air_AreaCor=Airborne_metricsB$Und_Air/Airborne_metricsB$Area,
                    Mid_Air_AreaCor=Airborne_metricsB$Mid_Air/Airborne_metricsB$Area,
                    Sub_Air_AreaCor=Airborne_metricsB$Sub_Air/Airborne_metricsB$Area,
                    Can_Air_AreaCor=Airborne_metricsB$Can_Air/Airborne_metricsB$Area
                    )

Airborne_metricsB <- Airborne_metricsB%>%left_join(temp,  by="RTENO")

write.csv(Airborne_metricsB, paste0(main_wd,"Data/LiDAR/Metrics/","Airborne_metrics.csv"), row.names = F)

# GEDI
GEDI_metricsB <- GEDI_metrics%>%left_join(BBS_RouteArea,  by="RTENO")

temp <- data.frame( RTENO=GEDI_metrics$RTENO, 
                    UndLAI_GEDI_AreaCor=GEDI_metricsB$UndLAI_GEDI/GEDI_metricsB$Area,
                    MidLAI_GEDI_AreaCor=GEDI_metricsB$MidLAI_GEDI/GEDI_metricsB$Area,
                    SubLAI_GEDI_AreaCor=GEDI_metricsB$SubLAI_GEDI/GEDI_metricsB$Area,
                    CanLAI_GEDI_AreaCor=GEDI_metricsB$CanLAI_GEDI/GEDI_metricsB$Area
)

GEDI_metricsB <- GEDI_metricsB%>%left_join(temp,  by="RTENO")
write.csv(GEDI_metricsB, paste0(main_wd,"Data/LiDAR/Metrics/","GEDI_metrics.csv"), row.names = F)

