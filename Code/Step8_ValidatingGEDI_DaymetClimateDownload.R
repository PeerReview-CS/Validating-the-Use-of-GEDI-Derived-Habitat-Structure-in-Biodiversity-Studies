################################################################################
# Paper Title: Validating the Use of GEDI-Derived Habitat Structure in Biodiversity Studies
# 
# Step 8: Download Climate Data from Daymet
# R Version: 4.4.0

#
# Input:
# BBS_CompleteBiodiversity_UsableFilter_Routes.csv
# 
# Output:
# BBS_DaymetClimate.csv
# 
# 
################################################################################
# Load packages ----------------------------------------------------------------
library(tidyverse)

library(funrar)
library("daymetr")
library(elevatr)

###############################################################################
# Load Data --------------------------------------------------------------------
main_wd <- "/Users/Author/Documents/Documents/PhD/Chapter3/"
dataVersion <- c("Routes")

CompleteFD_SpRich_SimpShan_MultiSpecies_CWM_B <- read.csv(paste0(main_wd, "Data/BBS/Diversity/BBS_CompleteBiodiversity_UsableFilter_Routes.csv"))%>%select( -c("obs.rank") )

# Download Climate Data from Daymet -------------------------------------------
# Set GPS coordinates for locations of interest
locations <- data.frame(
  RTENO = c(CompleteFD_SpRich_SimpShan_MultiSpecies_CWM_B$RTENO),
  lat = c(CompleteFD_SpRich_SimpShan_MultiSpecies_CWM_B$lat),
  long = c(CompleteFD_SpRich_SimpShan_MultiSpecies_CWM_B$long)
)
write.table(locations, file=paste0(main_wd, "Data/Locations/BBS_",dataVersion,"_Locations.txt"), append = FALSE, sep = ",", dec = ".",
            row.names = F, col.names = TRUE)

# Download daily Daymet data for each location
daymet_data <-download_daymet_batch(
  file_location = paste0(main_wd, "Data/Locations/BBS_",dataVersion,"_Locations.txt"),
  start = 2016,
  end = 2023,
  internal = TRUE,
  force = FALSE,
  silent = FALSE,
  path = tempdir(),
  simplify = FALSE
)

View(daymet_data)

# Loop to calculated mean values per site for percipitation and temp
range_temp_site <- c()
ave_temp_site <- c()
total_precip_site <- c()

for(i in 1:length(CompleteFD_SpRich_SimpShan_MultiSpecies_CWM_B$RTENO) ){
  # Filter out single RTENO:
  daymet_site <- daymet_data[[i]]$data
  
  # Filter out days to include only May-June (breeding season)
  daymet_site_mod <- daymet_site%>%filter(yday>=121)%>%filter(yday<=212)
  
  # Temperature range (max-min per day, averaged for May-June)
  range_temp_site[i] <-mean(daymet_site_mod$tmax..deg.c. - daymet_site_mod$tmin..deg.c.) 
  
  # Average Temperature (calculate average per day: (max + min)/2, then averaged over May-June) 
  ave_temp_site[i] <- mean((daymet_site_mod$tmax..deg.c. + daymet_site_mod$tmin..deg.c.)/(2))
  
  # Total precipitation 
  # First need to select individual years 
  daymet_site_2016 <- daymet_site_mod%>%filter(year==2016)
  daymet_site_2017 <- daymet_site_mod%>%filter(year==2017)
  daymet_site_2018 <- daymet_site_mod%>%filter(year==2018)
  daymet_site_2019 <- daymet_site_mod%>%filter(year==2019)
  daymet_site_2020 <- daymet_site_mod%>%filter(year==2020)
  daymet_site_2021 <- daymet_site_mod%>%filter(year==2021)
  daymet_site_2022 <- daymet_site_mod%>%filter(year==2022)
  daymet_site_2023 <- daymet_site_mod%>%filter(year==2023)
  # sum for May-June, per year, then average across all temporal range:
  # total_precip_site[i] <- sum(daymet_site_mod$prcp..mm.day.)
  total_precip_site[i]<-  mean( sum(daymet_site_2016$prcp..mm.day.), sum(daymet_site_2017$prcp..mm.day.), sum(daymet_site_2018$prcp..mm.day.), sum(daymet_site_2019$prcp..mm.day.), sum(daymet_site_2020$prcp..mm.day.), sum(daymet_site_2021$prcp..mm.day.), sum(daymet_site_2022$prcp..mm.day.), sum(daymet_site_2023$prcp..mm.day.))
  
}

# Combine output into dataframe:
daymet_data_bysite <- cbind(RTENO=locations$RTENO, temp_range=range_temp_site, temp_ave=ave_temp_site, precip_total=total_precip_site)%>%as.data.frame()

# Get Elevation Data -----------------------------------------------------------
examp_sf <- sf::st_as_sf(locations, coords = c("long", "lat"), crs = 4326) # Create sf dataframe
# Extract Elevation Data per RTENO StPt: 
df_elev_epqs <- get_elev_point(examp_sf, prj = 4326, src = "epqs") # From USGS 

elevation_bysite <- data.frame( RTENO=df_elev_epqs$RTENO, Elevation=df_elev_epqs$elevation)

# Combine climate and elevation data -----------------------------------------
daymet_elevation_bysite <- daymet_data_bysite%>%left_join(elevation_bysite,  by="RTENO")

# Export Combined Climate Data:
# write.csv(daymet_data_bysite, paste0(main_wd, "Data/CombinedData/BBS_",dataVersion,"_DaymetClimate.csv"),row.names = F)
write.csv(daymet_elevation_bysite, paste0(main_wd, "Data/Climate/BBS_DaymetClimate.csv"),row.names = F)
# length(daymet_elevation_bysite$RTENO) #237

