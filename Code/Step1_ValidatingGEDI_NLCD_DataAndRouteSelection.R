################################################################################
# Paper Title: Validating the Use of GEDI-Derived Habitat Structure in Biodiversity Studies
# 
# Step 1: Selecting BBS routes based on landcover and filtering by sample coverage
# R Version: 4.4.0

#
# Input Files: 
# BBS route shapefile (All routes, edited using dissolved tool in QGIS)

# Output files:
# NLCD 1km buffer files with 50% or greater forest
# shapefiles: BBS_routes_forest, BBS_routes_1kmBuffer_forest, BBS_routes_forested_individual (978) - Intermediate data products
# CSV: RT_list_complete (list of forested BBS routes)
# BBS_routes_1kmBuffer_forest_LiDARMatch_2016filter (Shapefile of forested BBS routes with data from after 2016)
# BBS_forest_lidar_4yrs.csv (list of BBS forested routes with at least four years of data)
# BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs.shp (This is now the appropriate datafile to use to load in the LiDAR data in the next R script for downloading LiDAR data).


################################################################################
# Steps:
# Read in shapefiles of buffered 1km BBS routes
# Download NLCD data and use these data to select majority forested routes and then export shapefiles and CSV files
# Read in BBS data and filter out all data from before 2016, then filter forested routes so you are left with majority forested BBS routes with data from 2016 and later only
# 

################################################################################
# Load packages ----------------------------------------------------------------
library(terra)
library(tidyterra)
library(sf)
library(FedData)
library(ggplot2)
library(dplyr)
library(stringr)
library(plyr)

# setwd("/Users/Author/Documents/Documents/PhD/Chapter2")

################################################################################
# Load in Data -----------------------------------------------------------------
# Key information 
# NLCD Data Projection: EPSG:5070
# 
# BBS Routes
# BBS_routes <- terra::vect("./Data/BBS/RouteShapefile_1966_1998/bbsrtsl020.shp") #original shapefile
#duplicated (BBS_routes$RTENO)
#duplicated (BBS_routes$RTENAME)

BBS_routes <- terra::vect("./Data/BBS/BBS_RouteDissolve/bbsrtsI020_dissolve.shp") # dissolved BBS routes by RTENO
BBS_routes_reproject <- terra::project(BBS_routes, "EPSG:5070")

################################################################################
# Route selection: find BBS routes with 50% or greater forest cover
# 
# Create a data frame for final list of BBS routes ----------------------------
RT_list <- data.frame(matrix(ncol = 2, nrow = 0)) # output 
RT_list <- rbind(RT_list, c(NA,NA)) # Added just to convert to correct R data type to allow r bind later
colnames(RT_list) <- c('RTENO', 'RTENAME')
RT_list
# For loop to process BBS routes -----------------------------------------------

  # Create 1 km buffer area 
  # Albers Equal Area: ESRI:102003
  test2 <- terra::project(BBS_routes_reproject, "ESRI:102003") # reproject BBS routes to meters projection
  test3 <- buffer(test2, 1000) # units (m)

  for(j in 1:length(test3$RTENO)){
    # Subset single BBS route 1km buffer 
    test4 <- subset(test3, test3$RTENO == test3$RTENO[j]) # subsetted route buffer
    # Pull NLCD Data
    test4_reproject <- terra::project(test4, "EPSG:5070") # reproject to match NLCD data
    label <- test4_reproject$RTENO # unique label for each NLCD download
    
    NLCD_test4 <- get_nlcd(
      template= test4_reproject,
      label=label, # for some reason this has to change each time this is run 
      year = 2019,
      dataset = "landcover",
      landmass = "L48",
      # extraction.dir = file.path("Data", "nlcd", "HORSE_CREEK"),
      raster.options = c("COMPRESS=DEFLATE", "ZLEVEL=9"),
      force.redo = FALSE
    )
    # cut out area of interest 
    test5 <- mask(NLCD_test4, test4_reproject) # cut out just the 1km buffer area
    
    # select based on forest cover percentage 
    temp <- freq(test5)
    total_forest <- temp %>% filter((value == "Deciduous Forest" | value == "Evergreen Forest"| value == "Mixed Forest"))
    
    if(sum(total_forest$count)/sum(temp$count)*100 >= 50){
      
      # create file path for raster export 
      f <- file.path("./Data/nlcd/2019",paste0("NLCD_2019_1km_RTENO_",test3$RTENO[j], ".tif"))
      
      # Save raster as tif 
      terra::writeRaster(
        x = test5,
        filename = f,
        datatype = "INT1U",
        gdal = c("COMPRESS=DEFLATE","ZLEVEL=9"),
        overwrite = T
      )
      
      # Create list of BBS routes with greater than 50% forest cover
      temp2 <- c(test3$RTENO[j], test3$RTENAME[j])
      RT_list <- rbind(RT_list, temp2)
      
      print(j)
      print(temp2)
    } # if statement 
    
  }

# Data clean list (as needed) --------------------------------------------------
RT_list2 <- RT_list %>% distinct() # if full row is duplicated
RT_list2 <- RT_list2[!is.na(RT_list2$RTENO),] # Drop NAs that were added at the start

# write.csv(RT_list2, "./Data/nlcd/RT_list.csv") # Save list of canidate routes. 

# LEAVE R Studio ---------------------------------------------------------------
# Visually inspect routes in nlcd data folder. 

# Remove individual routes whose routes are discontinous -----------------------
RT_list3 <- RT_list2[!(RT_list2$RTENO %in% c("14184", "14308", "46125", "47120", "51900", "85156", "88020", "88021", "88903", "88911", "88915")),]

length(RT_list2$RTENO) - length(RT_list3$RTENO) # should be 11 lost 

write.csv(RT_list3, "./Data/nlcd/RT_list_complete.csv") # Save list of candidate routes. 

# Read in RT_list as needed ----------------------------------------------------
# RT_list3 <- read.csv("./Data/nlcd/RT_list_complete.csv")

# Subset BSS shapefile by list of forested BBS routes --------------------------
ForestRT_list <- RT_list3$RTENO # list of routes 
length(ForestRT_list) # 978

BBS_routes_forest <- subset(BBS_routes, BBS_routes$RTENO ==ForestRT_list[1] ) # first entry

for(x in 2:length(ForestRT_list)){
  temp <- subset(BBS_routes, BBS_routes$RTENO ==ForestRT_list[x] ) 
  BBS_routes_forest <- rbind(BBS_routes_forest, temp)
}

# Visualize 
plot(BBS_routes_forest)

# export shapefile of forested BBS routes
terra::writeVector(
  x = BBS_routes_forest,
  filename = "./Data/BBS/BBS_routes/BBS_routes_forested/BBS_routes_forest.shp"
)

################################################################################
# create 1km buffer layer of forested routes -----------------------------------
BBS_routes_forest_reproject <- terra::project(BBS_routes_forest, "ESRI:102003") # reproject BBS routes to meters projection
temp3 <- buffer(BBS_routes_forest_reproject, 1000) # units (m)

# Export shapefile
terra::writeVector(
  x = temp3,
  filename = "./Data/BBS/BBS_routes/BBS_routes_forested/BBS_routes_1kmBuffer_forest.shp"
)

################################################################################
# POSSIBLY WRONG: EXPORTED NAMES APPEAR NOT TO MATCH FILE DATA 
# Create individual 1km buffer shapefiles for each forested route ---------------
  for(j in 1:length(BBS_routes_forest_reproject$RTENO)){
    # Subset single BBS route 1km buffer 
    temp4 <- subset(temp3, temp3$RTENO == temp3$RTENO[j]) # subsetted route buffer
    temp4_reproject <- terra::project(temp4, "EPSG:5070") # reproject to match NLCD data
    
    f <- file.path("./Data/BBS/BBS_routes/BBS_routes_forested_individual",paste0("BBS_2019_1km_RTENO_",test3$RTENO[j], ".shp"))
    
    terra::writeVector(
      x = temp4_reproject,
      filename = f
    )
    print(j)
    print(BBS_routes_forest_reproject$RTENO[j])
  }
###

################################################################################
# Intermediate steps completed in QGIS
# Took BBS_routes_1kmBuffer_forest.shp and filtered based on overlap with WESM.gpkg shapefile (USGS LiDAR coverage map obtained from: https://www.usgs.gov/3d-elevation-program/3dep-spatial-metadata )
# WESM was first filtered from 2016-present (circa March 2024)
# Filtered WESM shapefiles were then used to filter BBS routes to produce a new shapefile of just BBS routes containing forested routes fully within the boundaries of a single USGS LiDAR project bounds.
# /Users/Author/Documents/Documents/PhD/Chapter2/Data/BBS/BBS_routes/BBS_routes_forested/BBS_routes_1kmBuffer_forest_WithinLiDARProjectBoundary.shp

################################################################################
# Filter BBS routes by BBS survey years ----------------------------------------
# Create empty dataframe to populate in the for loop
BBS_50_stop_2016_updateB <- c("RouteDataID"=NA,"CountryNum"=NA,"StateNum"=NA,"Route"=NA,"RPID"=NA,"Year"=NA,"AOU"=NA,"Stop1"=NA,"Stop2"=NA,"Stop3"=NA,"Stop4"=NA,"Stop5"=NA,"Stop6"=NA,"Stop7"=NA  ,"Stop8"=NA,"Stop9"=NA,"Stop10"=NA,"Stop11"=NA,"Stop12"=NA,"Stop13"=NA, "Stop14"=NA, "Stop15"=NA, "Stop16"=NA,"Stop17"=NA,"Stop18"=NA,"Stop19"=NA, "Stop20"=NA, "Stop21"=NA, "Stop22"=NA,"Stop23"=NA,"Stop24"=NA,"Stop25"=NA, "Stop26"=NA, "Stop27"=NA, "Stop28"=NA,"Stop29"=NA,"Stop30"=NA,"Stop31"=NA, "Stop32"=NA, "Stop33"=NA, "Stop34"=NA,"Stop35"=NA,"Stop36"=NA,"Stop37"=NA, "Stop38"=NA, "Stop39"=NA, "Stop40"=NA,"Stop41"=NA,"Stop42"=NA,"Stop43"=NA, "Stop44"=NA, "Stop45"=NA, "Stop46"=NA,"Stop47"=NA,"Stop48"=NA,"Stop49"=NA, "Stop50"=NA,
 "RTENO"=NA)

################################################################################
# Aggregate and Filter BBS data by year ----------------------------------------

# BBS count data is stored in 10 different files. Need to loop through each file and filter data
for (j in 1:10){
  # Read in CSV with count data (10 different files)
  BBS_50_stop <- read.csv(paste0("./Data/BBS/2023Release_Nor/50-StopData/fifty",j,".csv"))
  
  # Filter out years earlier than 2016
  BBS_50_stop_2016 = filter(BBS_50_stop , Year >=2016 )
  
  # Recreate Route IDs  using Route and StateNum columns: State ID plus Route number
  # single digit and double digit route numbers must have zeros added to them. 
  test_rt <- BBS_50_stop_2016$Route
  test_st <- BBS_50_stop_2016$StateNum
  
  output<- c() # place holder for output 
  
  # This next part is just to get the data in the same format (different lengths)
  for(i in 1:length(test_rt)){
    
    if(test_rt[i]<=9){
      temp <- paste0(test_st[i], 0,0,test_rt[i])
      output <- c(output, temp)
      
    } else{
      
      if(test_rt[i]<=99 & test_rt[i]>=10){
        temp <- paste0(test_st[i],0,test_rt[i])
        output <- c(output, temp)
        
      } else{
        if(test_rt[i]>=100){
          temp <- paste0(test_st[i], test_rt[i])
          output <- c(output, temp)
          
        }# end of 3rd if statement 
      } # end of 3rd else statement
    } # end of 2nd else statement 
  } # end of for loop # 2
  
  # Create single row of data, adding the updated RTENO to the end
  BBS_50_stop_2016_update <- cbind(BBS_50_stop_2016, RTENO= output)
  # Add the new data row to the output file that was created just before the for loop
  BBS_50_stop_2016_updateB <- rbind(BBS_50_stop_2016_updateB, BBS_50_stop_2016_update)
  
} # end of for loop # 1

# Filter out NAs
BBS_50_stop_2016_updateC <- BBS_50_stop_2016_updateB[complete.cases(BBS_50_stop_2016_updateB),]
# Write Summary Data 
write.csv(BBS_50_stop_2016_updateC, "./Data/BBS/2023_CurratedData/BBS_50_stop_2016.csv")
# BBS_50_stop_2016_updateC <- read.csv("./Data/BBS/2023_CurratedData/BBS_50_stop_2016.csv")

################################################################################
# Now use the Forest list and the year list to compare routes.

# BBS_routes_1kmBuffer_forest <- st_read("./Data/BBS/BBS_routes/BBS_routes_forested/BBS_routes_1kmBuffer_forest.shp") # original pre-LiDAR overlap filted BBS shapefile
BBS_routes_1kmBuffer_forest_LiDARfilter <- st_read("./Data/BBS/BBS_routes/BBS_routes_forested/BBS_routes_1kmBuffer_forest_WithinLiDARProjectBoundary.shp") # new LiDAR overlap filtered BBS shapefile
# plot(BBS_routes_1kmBuffer_forest_LiDARfilter$geometry)

# Filter based on matching RTENO
# should remove all routes on the year list not found on the forest/LiDAR list
BBS_50_stop_2016_Forest_LiDAR <- BBS_50_stop_2016_updateC %>% 
  filter(RTENO%in% BBS_routes_1kmBuffer_forest_LiDARfilter$RTENO)

# Check lengths/matches 
length(unique(BBS_50_stop_2016_Forest_LiDAR$RTENO)) # 310
length(BBS_routes_1kmBuffer_forest_LiDARfilter$RTENO) # 378
# check to see if they all match (if they don't then one or more is missing from the list)
match(unique(BBS_50_stop_2016_Forest_LiDAR$RTENO), BBS_routes_1kmBuffer_forest_LiDARfilter$RTENO) 

# Create a list of the route numbers 
# This is a list of RT numbers of BBS routes used in 2016 and later, with 50% or greater forest cover AND with spatial overlap with LiDAR data
BBS_50_stop_2016_Forest_LiDAR_List <- unique(BBS_50_stop_2016_Forest_LiDAR$RTENO) # 310

################################################################################
# Filter shapefile to contain only forested routes with 2016 or later data -----
# Start with the first entry (create the file for for loop)
BBS_routes_1kmBuffer_forest_LiDARMatch_2016filter <- subset(BBS_routes_1kmBuffer_forest_LiDARfilter, BBS_routes_1kmBuffer_forest_LiDARfilter$RTENO ==BBS_50_stop_2016_Forest_LiDAR_List[1] ) # first entry

# now loop through all the route numbers 
for(x in 2:length(BBS_50_stop_2016_Forest_LiDAR_List)){
  temp <- subset(BBS_routes_1kmBuffer_forest_LiDARfilter, BBS_routes_1kmBuffer_forest_LiDARfilter$RTENO ==BBS_50_stop_2016_Forest_LiDAR_List[x] ) 
  
  BBS_routes_1kmBuffer_forest_LiDARMatch_2016filter <- rbind(BBS_routes_1kmBuffer_forest_LiDARMatch_2016filter, temp)
} # end of for loop

# plot(BBS_routes_1kmBuffer_forest_LiDARMatch_2016filter$geometry)

# Export shapefile for future use ----------------------------------------------
st_write(BBS_routes_1kmBuffer_forest_LiDARMatch_2016filter,"./Data/BBS/BBS_routes/BBS_routes_forested/BBS_routes_1kmBuffer_forest_LiDARMatch_2016filter.shp")

# BBS_routes_1kmBuffer_forest_LiDARMatch_2016filter <- terra::vect("./Data/BBS/BBS_routes/BBS_routes_forested/BBS_routes_1kmBuffer_forest_LiDARMatch_2016filter.shp") 

################################################################################
# Collapse 50pts to create single species count per species per route ----------
BBS_50_stop_2016_Forest_B <- dplyr::mutate(BBS_50_stop_2016_Forest_LiDAR, Count = Stop1+Stop2+ Stop3+Stop4+Stop5+Stop6+Stop7+Stop8+Stop9+Stop10+Stop11+Stop12+Stop13+Stop14+Stop15+Stop16+Stop17+Stop18+Stop19+Stop20+Stop21+Stop22+Stop23+Stop24+Stop25+Stop26+Stop27+Stop28+Stop29+Stop30+Stop31+Stop32+Stop33+Stop34+Stop35+Stop36+Stop37+Stop38+Stop39+Stop40+Stop41+Stop42+Stop43+Stop44+Stop45+Stop46+Stop47+Stop48+Stop49+Stop50)
# Create a reduced data table without each of the 50 stops
BBS_50_stop_2016_Forest_B <- select(BBS_50_stop_2016_Forest_B, RTENO, CountryNum, StateNum, Route, RPID, Year, AOU, Count, RouteDataID)

################################################################################
# Create data summary of routes ------------------------------------------------
# Create table of RTENOs and the years available per route 
RT_Yr_ID <- BBS_50_stop_2016_Forest_B %>% distinct(RTENO, Year, RouteDataID)

RT_Yr_ID_B <-dplyr::count(RT_Yr_ID, RTENO) # table of RTENO and number of years per route 

table(RT_Yr_ID_B$n) # table of number of route with specific number of years available

# Get summary of range of data 
summary(dplyr::count(RT_Yr_ID, RTENO))
# summary of number of routes that contain a specific year in their dataset 
dplyr::count(RT_Yr_ID_B, Year)

################################################################################
# Filter Routes: Keep those with 4 or more years of data ---------------------
# Starting out with 310 routes, will reduce down to the 250 that have 4 or more years of data

RT_Yr_ID_C <- filter(RT_Yr_ID_B, n>=4) # list of routes with 4 or more years of surveys
RT_Yr_ID_C_list <- RT_Yr_ID_C$RTENO

# Subset data (sp count per yr, per rt, for forested rts) by list of rts with 4 or + yrs data -----
# Start with the first entry (create the file for for loop)
df_all_years <- subset(BBS_50_stop_2016_Forest_B, BBS_50_stop_2016_Forest_B$RTENO==RT_Yr_ID_C_list[1])
# now loop through all the route numbers 
for(z in 2:length(RT_Yr_ID_C_list)){
  temp <- subset(BBS_50_stop_2016_Forest_B, BBS_50_stop_2016_Forest_B$RTENO==RT_Yr_ID_C_list[z])
  df_all_years <- rbind(df_all_years, temp)
} 

df_all_years # data frame now has 4+ year data
length(unique(df_all_years$RTENO)) # 250 

################################################################################
# Filter Routes: Remove extra sample periods (RPIDs not = 101) -------------------
# RPID 1010: Standard BBS Protocol: 3-minute counts, 1 observer, single run per year
df_all_years_101 <- subset(df_all_years, df_all_years$RPID=="101")

################################################################################
# Scout out data to see the spread of data across different years -------------------
# Create table of RTENOs and the years available per route 
df_all_years_RT_Yr_101_ID <- df_all_years_101 %>% distinct(RTENO, Year, RouteDataID)
df_all_years_RT_Yr_101_ID_B <-dplyr::count(df_all_years_RT_Yr_101_ID, RTENO) # table of RTENO and number of years per route 

table(df_all_years_RT_Yr_101_ID_B$n) # table of number of route with specific number of years available
# 4   5   6 
# 46  48 156 

# summary of number of routes that contain a specific year in their dataset 
dplyr::count(df_all_years_RT_Yr_101_ID , Year)
# Year   n
# 2016 237
# 2017 239
# 2018 232
# 2019 234
# 2021 208
# 2022 210

################################################################################
# Filter Routes: For routes with more than 4 years of data, drop extra years -------------------
df_all_years_101_list <- unique(df_all_years_101$RTENO) # list of 250 routes by RTENO

# Create placeholder df for output to go into
output <- matrix(, nrow = 1, ncol = 9)%>%as.data.frame()
colnames(output) <-colnames(temp2)

# loop through each route and remove extra years so all routes only have 4 years of data. 
# if 6 years, remove first two years, if 5 years remove first year, if 4 do nothing. 
for(j in 1:length(df_all_years_101_list)){
  
  temp <- filter(df_all_years_101, df_all_years_101$RTENO==df_all_years_101_list[j]) # single route data
  temp_yrs <- unique(temp$Year) # list of all years per route 
  
  if(length(temp_yrs)==6){
    temp2 <- temp%>%filter(!(Year==temp_yrs[1]))%>%filter(!(Year==temp_yrs[2])) 

  } else{
    if(length(temp_yrs)==5){
      temp2 <- temp%>%filter(!(Year==temp_yrs[1]))

    } else{
      temp2 <- temp # by default, only length(temp_yrs)==4 are left, with not filtering needed. 
      
    } # end of second if/else statement 
  }# end of first if/else statement 
  
  output <- rbind(output, temp2) # save filtered output into output dataframe 
  
} # end of for loop
# Output should now contain early years filtered out and all routes now containing 4 years of data
# Filter out NAs
df_4yrs <- output[complete.cases(output),]
length(unique(df_4yrs$RTENO)) # 250

# Check data before outputting -------------------
# Create table of RTENOs and the years available per route 
df_4yrs_ID <- df_4yrs %>% distinct(RTENO, Year, RouteDataID)
df_4yrs_ID_B <-dplyr::count(df_4yrs_ID, RTENO) # table of RTENO and number of years per route 

table(df_4yrs_ID_B$n) # table of number of route with specific number of years available
# 4 
# 250 

# summary of number of routes that contain a specific year in their dataset 
dplyr::count(df_4yrs_ID , Year)
# Year   n
# 2016  39
# 2017  77
# 2018 232
# 2019 234
# 2021 208
# 2022 210

# Write Summary Data 
write.csv(df_4yrs, "./Data/BBS/2023_CurratedData/BBS_forest_lidar_4yrs.csv")
# df_4yrs <- read.csv("./Data/BBS/2023_CurratedData/BBS_forest_lidar_4yrs.csv")

################################################################################
# Filter shapefiles to contain only forested routes with four years of data from 2016 or later -----
# Start with the first entry (create the file for for loop)

# Could just reuse other list but creating list of routes 
df_4yrs_list <- unique(df_4yrs$RTENO) # list of 250 routes by RTENO

BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs <- subset(BBS_routes_1kmBuffer_forest_LiDARMatch_2016filter, RTENO ==df_4yrs_list[1] ) # first entry

# now loop through all the route numbers 
for(x in 2:length(df_4yrs_list)){
  temp <- subset(BBS_routes_1kmBuffer_forest_LiDARMatch_2016filter, RTENO ==df_4yrs_list[x] )
  
  BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs <- rbind(BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs, temp)
} # end of for loop

# plot(BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs$geometry)

# Export shapefile for future use ----------------------------------------------
# This is now the appropriate datafile to use to load in the LiDAR data in the next R script for downloading LiDAR data. 
st_write(BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs,"./Data/BBS/BBS_routes/BBS_routes_forested/BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs.shp")

# BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs <- terra::vect("./Data/BBS/BBS_routes/BBS_routes_forested/BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs.shp") 














################################################################################
# NEW: Calculate starting pt
################################################################################
BBS_50_stop_2016 <- read.csv("./Data/BBS/2023_CurratedData/BBS_50_stop_2016.csv")

# Starting Pts
StructureMetrics_StartPt <-read.csv( paste0(main_wd, "Data/CombinedData/","StructureMetrics_StartPt.csv") ) # From later steps to get list of RTENOs

# Filter based on matching RTENO
# should remove all routes on the year list not found on the forest/LiDAR list
BBS_50_stop_2016_filter <- BBS_50_stop_2016 %>% 
  filter(RTENO%in% StructureMetrics_StartPt$RTENO) # 237 RTs

# Check lengths/matches 
# length(unique(StructureMetrics_StartPt$RTENO)) # 237
# length(unique(BBS_50_stop_2016_filter$RTENO) )# 237

# Collapse 50pts to create single species count per species per route ----------
BBS_Abund_CountStPt <- dplyr::mutate(BBS_50_stop_2016_filter, CountStPt = Stop1)
# Create a reduced data table without each of the 50 stops
BBS_Abund_CountStPt <- BBS_Abund_CountStPt%>%select(RTENO, CountryNum, StateNum, Route, RPID, Year, AOU, CountStPt, RouteDataID)

# Filter Routes: Remove extra sample periods (RPIDs not = 101) -------------------
# RPID 1010: Standard BBS Protocol: 3-minute counts, 1 observer, single run per year
BBS_Abund_CountStPt_101 <- subset(BBS_Abund_CountStPt, BBS_Abund_CountStPt$RPID=="101")

# Filter Routes: For routes with more than 4 years of data, drop extra years -------------------
BBS_Abund_CountStPt_101_list <- unique(BBS_Abund_CountStPt_101$RTENO) # list of 250 routes by RTENO

# Create placeholder df for output to go into
output <- matrix(, nrow = 1, ncol = 9)%>%as.data.frame()
colnames(output) <-colnames(BBS_Abund_CountStPt_101)

# loop through each route and remove extra years so all routes only have 4 years of data. 
# if 6 years, remove first two years, if 5 years remove first year, if 4 do nothing. 
for(j in 1:length(BBS_Abund_CountStPt_101_list) ){
  
  temp <- filter(BBS_Abund_CountStPt_101, BBS_Abund_CountStPt_101$RTENO==BBS_Abund_CountStPt_101_list[j]) # single route data
  temp_yrs <- unique(temp$Year) # list of all years per route 
  
  if(length(temp_yrs)==6){
    temp2 <- temp%>%filter(!(Year==temp_yrs[1]))%>%filter(!(Year==temp_yrs[2])) 
    
  } else{
    if(length(temp_yrs)==5){
      temp2 <- temp%>%filter(!(Year==temp_yrs[1]))
      
    } else{
      temp2 <- temp # by default, only length(temp_yrs)==4 are left, with not filtering needed. 
      
    } # end of second if/else statement 
  }# end of first if/else statement 
  
  output <- rbind(output, temp2) # save filtered output into output dataframe 
  
} # end of for loop

# Output should now contain early years filtered out and all routes now containing 4 years of data
# Filter out NAs
df_stpt_4yrs <- output[complete.cases(output),]

# Check data before outputting -------------------
# Create table of RTENOs and the years available per route 
df_stpt_4yrs_ID <- df_stpt_4yrs %>% distinct(RTENO, Year, RouteDataID)
df_stpt_4yrs_ID_B <-dplyr::count(df_stpt_4yrs_ID, RTENO) # table of RTENO and number of years per route 

table(df_stpt_4yrs_ID_B$n) # table of number of route with specific number of years available
# 4 
# 237

# summary of number of routes that contain a specific year in their dataset 
dplyr::count(df_stpt_4yrs_ID , Year)
# Year   n
# 2016  38
# 2017  73
# 2018 219
# 2019 221
# 2021 199
# 2022 198

# Write Summary Data 
write.csv(df_stpt_4yrs, "./Data/BBS/2023_CurratedData/BBS_forest_lidar_startpt_4yrs.csv")
# df_4yrs <- read.csv("./Data/BBS/2023_CurratedData/BBS_forest_lidar_4yrs.csv")

###



################################################################################
# Next Steps: Average across 4 years to get adjusted estimates of abundance
################################################################################
# df_4yrs <- read.csv("./Data/BBS/2023_CurratedData/BBS_forest_lidar_4yrs.csv")%>%select(2:10) # read in and clean up first dummy column.
# Save both average abundance and standard deviation

length(unique(df_4yrs$AOU)) # 387 species
RTENO_4yrs <- sort(unique(df_4yrs$RTENO))
# Sp_AOU <- sort(unique(df_4yrs$AOU)) # list of all species as AOU codes 
# length(sort(unique(df_4yrs$AOU))) # 387

# Need to collapse Yellow-rumped Warbler, Dark-eyed Junco, and Northern Flicker subspecies (to match trait databases)
# Yellow-rumped Warbler AOU: 6560, 6550
df_4yrs["AOU"][df_4yrs["AOU"] == "6550"] <- "6560"
# Dark-eyed Junco AOU: 5690, 5671, 5670, 5660, 5680
df_4yrs["AOU"][df_4yrs["AOU"] == "5671"] <- "5690"
df_4yrs["AOU"][df_4yrs["AOU"] == "5670"] <- "5690"
df_4yrs["AOU"][df_4yrs["AOU"] == "5660"] <- "5690"
df_4yrs["AOU"][df_4yrs["AOU"] == "5680"] <- "5690"
# Northern Flicker AOU: 4120, 4130
df_4yrs["AOU"][df_4yrs["AOU"] == "4130"] <- "4120"
# length(sort(unique(df_4yrs$AOU))) # 381

# ALSO, collapse Woodhouse's Scrub-Jay and California Scrub Jay (considered same species until 2016). No trait databases have Woodhouse's Scrub-Jay as a separate species. 
df_4yrs["AOU"][df_4yrs["AOU"] == "4813"] <- "4812"

# Create output dataframe
temp4 <- c(RTENO=NA, 
           CountryNum=NA, 
           StateNum=NA, 
           Route=NA, 
           RPID=NA, 
           AOU=NA, 
           Ave_Abun=NA,
           Med_Abun=NA,
           SD_Abun=NA, 
           Yr1=NA, 
           Yr2=NA, 
           Yr3=NA, 
           Yr4=NA)

# Loop through the routes 
for(i in 1:length(RTENO_4yrs)){ # For each route
  
  # First, select a single route (All sp, all years)
  temp <- df_4yrs%>%filter((RTENO==RTENO_4yrs[i])) 
  # Create a list of species per route to then loop through 
  temp_AOU <- sort(unique(temp$AOU)) 
  
  for(k in 1:length(temp_AOU)){ # For each species per route
    # filter by a single species (counts for all years present, up to 4 years)
    temp2 <- temp%>%filter((AOU==temp_AOU[k]))
    
    # Now there should just be a max of 4 rows with count data for a single route, for a single species, across the 4 years we are using. 
    temp2_years <- unique(temp2$Year) # Create list of years used to create ave. abund. 
    temp2_Count <- temp2$Count # list of abundances of all years present 

    # Calculate average abundance and standard deviation across the 4 years, then save in output dataframe, looping for each individual species. 
    # library(reshape2)

    # Now add 0s if species is absent for 1 or more years
    while(length(temp2_Count)<4){
      temp2_Count <- c(temp2_Count, 0)
    }
    
    temp3 <- as.data.frame(c(# temp2[1,c(2:6, 8)], # if reading in csv later without cleaning up data first (dummy first column)
                             temp2[1,c(1:5,7)], # if you do clean it up first. 
                             Ave_Abun=unique(ave(temp2_Count)), # Calculate Average of 4 years
                             Med_Abun=unique(median(temp2_Count)), # Calculate Median of 4 years
                             SD_Abun=sd(temp2_Count), # Calculate Standard Deviation of 4 years
                             Yr1=temp2_years[1], 
                             Yr2=temp2_years[2], 
                             Yr3=temp2_years[3], 
                             Yr4=temp2_years[4]))
    
    temp4 <- rbind(temp4, temp3) # output data frame. 
    
  } # End of for loop # 2 indexed by Sp_AOU
} # End of for loop # 1 indexed by RTENO 

# Data Clean
BBS_AveAbund_ForestLiDAR4Yrs <- temp4[complete.cases(temp4[ , 1:6]),]%>%as.data.frame()
rownames(BBS_AveAbund_ForestLiDAR4Yrs) <- NULL

length(unique(BBS_AveAbund_ForestLiDAR4Yrs$AOU)) # 387 species, 380 species after collapsing
length(unique(BBS_AveAbund_ForestLiDAR4Yrs$RTENO)) # 250 Routes

# Write csv to file
# write.csv(BBS_AveAbund_ForestLiDAR4Yrs, "./Data/BBS/2023_CurratedData/BBS_AveAbund_ForestLiDAR4Yrs.csv") # OLD
write.csv(BBS_AveAbund_ForestLiDAR4Yrs, "./Data/BBS/2023_CurratedData/BBS_AveAbund_ForestLiDAR4Yrs_SpCollapsed.csv")
# BBS_AveAbund_ForestLiDAR4Yrs <-  read.csv("./Data/BBS/2023_CurratedData/BBS_AveAbund_ForestLiDAR4Yrs.csv")

# Associate species names to data (currently listed by BBS AOU codes) ----------
# Need to get a list of taxonomic names to associate with AOU codes
AOU_Key <- read.csv("./Data/BBS/BBS_SummaryData/AOU_Key.csv")
AOU_Key_simple <- AOU_Key%>%select(AOU, English_Common_Name, Genus, Species)%>%mutate(scientificName = paste0(Genus," ",Species))%>%as.data.frame()
AOU_Key_simple$AOU<-as.character(AOU_Key_simple$AOU) # Get formats to match so left_join will work

# now update Key so that subspecies names are generalized
AOU_Key_simple["English_Common_Name"][AOU_Key_simple["English_Common_Name"] == "(Yellow-shafted Flicker) Northern Flicker"] <- "Northern Flicker"
AOU_Key_simple["English_Common_Name"][AOU_Key_simple["English_Common_Name"] == "(Gray-headed Junco) Dark-eyed Junco"] <- "Dark-eyed Junco"
AOU_Key_simple["English_Common_Name"][AOU_Key_simple["English_Common_Name"] == "(Audubon's Warbler) Yellow-rumped Warbler"] <- "Yellow-rumped Warbler"

# Add species names with dataframe 
df_BBS_AveAbund_ForestLiDAR4Yrs_sp <- left_join( BBS_AveAbund_ForestLiDAR4Yrs, AOU_Key_simple, by="AOU")
# filter out non-species level observations (unid means un-identified)
df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel <- df_BBS_AveAbund_ForestLiDAR4Yrs_sp%>% filter(!str_detect(English_Common_Name, regex("unid", ignore_case = TRUE)))

############################################################################################
# Now that the Route level data is curated, summarize the trait data for species of interest 
############################################################################################
# Create List of all species present across the routes -------------------------
# Create list of the 387 species
BBS_spList <- df_BBS_AveAbund_ForestLiDAR4Yrs_sp%>%select(English_Common_Name, AOU, Genus, Species, BBS_scientificName=scientificName)%>%distinct()
# length(BBS_spList$English_Common_Name) # 387
# Like before, filter out non-species level observations. 
BBS_spList_splevel <- BBS_spList %>% filter(!str_detect(English_Common_Name, regex("unid", ignore_case = TRUE)))
# length(BBS_spList_splevel$English_Common_Name) # 368, 362 after subspecies collapse

# Read in Trait data -----------------------------------------------------------
# Elton Traits, AVONET, Nest Trait datasets X 2 
# Add Elton Traits: Body Mass, Foraging Stratum, Diet 
# Get alternative taxonomic names for the BBS species 
setwd("/Users/Author/Documents/Documents/Datasets/Traits") # WD for Traits if saved separately from main project 
# setwd("/Users/Author/Documents/Documents/PhD/Chapter2")
# SAvi <- read.csv("./martaajarzyna-SAviTraits_database-4efc644/database-files-v1.0/SAviTraits_1-0_3.csv")

# Read in traits and select only those traits needed
Elton <-read.csv("./Elton/Elton_Birds.csv")

# IN PROGRESS ------
Elton2 <- Elton%>%dplyr::mutate(Elton_scientificName = paste0(Elton$Genus," ", Elton$Species))%>%dplyr::select(Elton_scientificName, 11:20,25:32, Nocturnal, BodyMass.Value)%>% mutate(Elton_scientificName = str_squish(Elton_scientificName))
# head(Elton2)

# The original "scientificNameStd" column is suspect (does not match genus/species columns in all cases). Therefore, creating a new column.
# Elton2 <-Elton%>%dplyr::select(Elton_scientificName=scientificNameStd, 11:20,25:32, Nocturnal, BodyMass.Value)
###

AVONET <-read.csv("./AVONET/ELEData/TraitData/AVONET_Raw_Data.csv")%>%as.data.frame()
AVONET2 <-dplyr::select(AVONET,AVONET_scientificName=Species1_BirdLife, Sex,Beak.Width,Beak.Depth,Beak.Length_Culmen, Hand.wing.Index)
AVONET2<-AVONET2 %>% group_by(AVONET_scientificName)%>%
  summarize_at(c('Beak.Width','Beak.Depth','Beak.Length_Culmen','Hand.wing.Index'),mean, na.rm = TRUE) %>%as.data.frame()# create average values for each species
# head(AVONET2)

NESTS <- read.csv("./Nests/A global database of bird nest traits_Yuan Chia/NestTrait_v2.csv")
NESTS2 <- NESTS%>%select(NEST_scientificName=Scientific_name, 8, 10:23)

# Code if using the other nest dataset
NESTS_S1 <- read.csv("./Nests/Nest traits for the worlds birds_Sheard/Dataset-S1.csv")
NESTS_S1B <- NESTS_S1%>%select(English_Common_Name=Species.common.name, NEST_scientificName=Species.scientific.name, Nest_ht_max=Nest.height.max..m.)
NESTS_S1B <- NESTS_S1B[!is.na(as.numeric(as.character(NESTS_S1B$Nest_ht_max))),]
NESTS_S1B$Nest_ht_max <- as.numeric(NESTS_S1B$Nest_ht_max)

NESTS_S1C <- ddply(NESTS_S1B,. (English_Common_Name, NEST_scientificName), summarise, Nest_ht_max=max(Nest_ht_max))%>%select(NEST_scientificName,Nest_ht_max)
# droplevels(subset (NESTS_S1C, English_Common_Name=='Paradise Tanager'))
# tail (NESTS_S1C)

# NESTS_S2 <- read.csv("./Nests/Nest traits for the worlds birds_Sheard/Dataset-S2.csv")
# NESTS_S2B <- NESTS_S2%>%select(NEST_scientificName=Species.scientific.name, 9:27)
# NESTS <- left_join(NESTS_S1B, NESTS_S2B, by="NEST_scientificName")
# View(NESTS_S1)

# Join data --------------------------------------------------------------------
# test <- left_join(df_BBS_AveAbund_ForestLiDAR4Yrs_sp, Elton2, by="scientificName")
# test2 <- test[!duplicated(test$scientificName ), ]%>%select(c(13:17)) # get a list of only names of the 387 
test <- left_join(BBS_spList_splevel, Elton2, by=join_by("BBS_scientificName"=="Elton_scientificName"))
test <- left_join(test, AVONET2, by=join_by("BBS_scientificName"=="AVONET_scientificName"))
test <- left_join(test, NESTS2, by=join_by("BBS_scientificName"=="NEST_scientificName"))

test <- left_join(BBS_spList_splevel, NESTS_S1C, by=join_by("BBS_scientificName"=="NEST_scientificName"))
View(test)
# write.csv(test, "./Data/BBS/2023_CurratedData/INPROGRESS_BBS_4yrs_SpList_spLevel.csv")
# create list of mismatched species 
test2 <- test[!duplicated(test$BBS_scientificName ), ]%>%select(c(1:5)) # get a list of only names of the 387 
length(test2$English_Common_Name) #368, 361 after collapsing subspecies 

# Get a list of the species that have naming issues 
test3 <- test[!complete.cases(test),]
length(test3$English_Common_Name) #50 problem species, 44 after collapsing subspecies 
MisNames <- test3$English_Common_Name
MisNames

# Get Missing Names ---------------------------------------
# EXTRA CODE: If you need to check the datasets for individual species by name 

#Elton3[Elton3$Elton_scientificName == "Dryobates villosus",]
#Elton[Elton$English == "Hairy Woodpecker",]
 NESTS_S1B[NESTS_S1B$English_Common_Name== "American Goldfinch",]
 NESTS_S1B[NESTS_S1B$NEST_scientificName== "Spinus tristis",]

# Unify naming conventions ----------------------------------------------------
setwd("/Users/Author/Documents/Documents/PhD/Chapter2")
MissingBBS_NamesKey <- read.csv("./Data/Keys/MissingBBS_NamesKeyB.csv")
# MissingBBS_NamesKey

# Need to rename mismatched names 
AVONET3 <- AVONET2
AVONET_MisSp <- MissingBBS_NamesKey%>%filter(AVONETMismatch=="YES") # subset list to specific dataset
AVONET_names <- AVONET_MisSp$AVONET_NAME # list of current names
BBS_names_AVONET <- AVONET_MisSp$BBS_scientificName # updated names
for(i in 1:length(AVONET_names)){
  AVONET3["AVONET_scientificName"][AVONET3["AVONET_scientificName"] == AVONET_names[i] ] <- BBS_names_AVONET[i]
}

Elton3 <- Elton2
ELTON_MisSp <- MissingBBS_NamesKey%>%filter(ELTONMismatch=="YES") # subset list to specific dataset
ELTON_names <- ELTON_MisSp$ELTON_NAME # list of current names
BBS_names_ELTON <- ELTON_MisSp$BBS_scientificName # updated names
for(j in 1:length(ELTON_names)){
  Elton3["Elton_scientificName"][Elton3["Elton_scientificName"] == ELTON_names[j] ] <- BBS_names_ELTON[j]
}

NESTS3 <- NESTS2
NEST_MisSp <- MissingBBS_NamesKey%>%filter(NESTMismatch=="YES") # subset list to specific dataset
NEST_names <- NEST_MisSp$NEST_NAME # list of current names
BBS_names_NEST <- NEST_MisSp$BBS_scientificName # updated names
for(k in 1:length(NEST_names)){
  NESTS3["NEST_scientificName"][NESTS3["NEST_scientificName"] == NEST_names[k] ] <- BBS_names_NEST[k]
}

# Now fix the misc species issues ----------------------------------------------
# california scrub jay (All), mexican whip-poor-will (ELTON), golden-winged warbler OR pine warbler (Elton), Winter wren (Elton)

# Create new entry for California Scrub Jay (kept since the MissingBBS_NamesKey file has Woodhouse scrub-jay). Doesn't matter if collapsing but doesn't hurt either. 
# Used California Scrub Jay data for Woodhouse's Scrub-Jay (considered same species until 2016). Need to add data back in. 
Elton_test <- Elton2%>%filter(Elton_scientificName== "Aphelocoma californica") # original name from original data frame
AVONET_test <- AVONET2%>%filter(AVONET_scientificName== "Aphelocoma californica") # original name from original data frame
NEST_test <- NESTS2%>%filter(NEST_scientificName== "Aphelocoma californica") # original name from original data frame

Elton3 <- rbind(Elton3, Elton_test) # Add new entry to existing data frame
AVONET3 <- rbind(AVONET3, AVONET_test) # Add new entry to existing data frame
NESTS3 <- rbind(NESTS3, NEST_test) # Add new entry to existing data frame

# Create new entry for Mexican whip-poor-will 
Elton_test <- Elton2%>%filter(Elton_scientificName== "Caprimulgus vociferus") # original name from original data frame
Elton_test["Elton_scientificName"][Elton_test["Elton_scientificName"] == "Caprimulgus vociferus" ] <- "Antrostomus arizonae"
Elton3 <- rbind(Elton3, Elton_test) # Add new entry to existing data frame

# Create new entry for golden-winged warbler (NEED TO DOUBLE CHECK THIS IS THE CORRECT SPECIES FOR DATA IMPUTATION)
# We are changing the name earlier to create an entry for the blue-winged warbler. Therefore, need to add this back in in case the species is present too
Elton_test <- Elton2%>%filter(Elton_scientificName== "Vermivora chrysoptera") # original name from original data frame
Elton3 <- rbind(Elton3, Elton_test) # Add new entry to existing data frame

# Create new entry for Wrinter Wren
Elton_test <- Elton2%>%filter(Elton_scientificName== "Troglodytes troglodytes") # original name from original data frame
Elton_test["Elton_scientificName"][Elton_test["Elton_scientificName"] == "Troglodytes troglodytes" ] <- "Troglodytes hiemalis"
Elton3 <- rbind(Elton3, Elton_test) # Add new entry to existing data frame

# Sage Wren: Add missing value for HWI. Value came from Sheard et al Nest trait data
#AVONET3[AVONET3$AVONET_scientificName == "Cistothorus stellaris",]
AVONET3[AVONET3$AVONET_scientificName %in% "Cistothorus stellaris", "Hand.wing.Index"] <- 16.85185185


# DATA CLEANING ----------------------------------------------------------------
# Cheeck to make sure there aren't duplicated rows before merging datasets
summary(duplicated(BBS_spList_splevel$English_Common_Name)) # All Good
summary(duplicated(AVONET3$AVONET_scientificName)) # All Good
summary(duplicated(NESTS3$NEST_scientificName)) # ??
summary(duplicated(Elton3$Elton_scientificName)) # BOOOOOOO

Elton4 <- unique(Elton3) # Eliminate redundant columns
summary(duplicated(Elton4$Elton_scientificName)) # YAY!
# View(Elton4[duplicated(Elton4$Elton_scientificName)|duplicated(Elton4$Elton_scientificName, fromLast=TRUE),])
# View(NESTS3[duplicated(NESTS3$NEST_scientificName)|duplicated(NESTS3$NEST_scientificName, fromLast=TRUE),])

# Merge datasets ---------------------------------------------------------------

# Now add trait data to species list to get a list of the trait values for the species of interest. 
# Now repeat the same steps from above to make sure there are no longer missing species data. 
traits <- left_join(BBS_spList_splevel, Elton4, by=join_by("BBS_scientificName"=="Elton_scientificName"))
traits <- left_join(traits, AVONET3, by=join_by("BBS_scientificName"=="AVONET_scientificName"))
traits <- left_join(traits, NESTS3, by=join_by("BBS_scientificName"=="NEST_scientificName"))

# IN PROGRESS ---
traits <- left_join(traits, NESTS_S1C, by=join_by("BBS_scientificName"=="NEST_scientificName"))
traitsB <- traits
library(dplyr)
library(tidyr)
traitsB <- traitsB %>%
  mutate(across(31:37, ~ replace(1== 'x', cur_column()))) %>%
  unite(NestSite, 31:37, na.rm = TRUE, remove = TRUE)

lattice::bwplot(NestSite ~ Nest_ht_max , data = traitsB)

colnames(traitsB)
"NestSite_ground"      1_0_0_0_0_0_0 
"NestSite_tree"        0_1_0_0_0_0_0 
"NestSite_nontree"     0_0_1_0_0_0_0 
"NestSite_cliff_bank"  0_0_0_1_0_0_0 
"NestSite_underground" 0_0_0_0_1_0_0 
"NestSite_waterbody"   0_0_0_0_0_1_0 

"NestSite_termite_ant" 0_0_0_0_0_0_1


###

# Double check for missing data (as needed)
traits[!complete.cases(traits),] # View columns with missing data (meaning one or more database has an issue)
summary(duplicated(traits$English_Common_Name)) # All FALSE means no double entries

traitsB <- traits[!complete.cases(traits),] # list of species with missing data
length(traitsB$English_Common_Name) # 0 YAY!!!!!!!
MisNames <- traitsB$English_Common_Name
MisNames
MisNames_Sci <- cbind(traitsB$English_Common_Name, traitsB$BBS_scientificName)%>%as.data.frame()

# Get Missing Names ---------------------------------------
# EXTRA CODE: If you need to check the datasets for individual species by name 
# temp2 <- NULL
# blah <- MisNames_Sci$V1
# 
# for(i in 1:length(MisNames_Sci$V1)){
#   blah2 <- blah[i]
#   temp <- Elton[Elton$English == blah2,]
#   temp2 <- rbind(temp2, temp)
# }
# 
# write.csv(temp2%>%select(English,Genus, Species)%>%mutate(scientificName = paste0(Genus," ",Species)), "/Users/Author# /Desktop/blah.csv")
# colnames(temp2)

# Elton[Elton$English == "Black-throated Gray Warbler",]
# Elton[Elton$scientificNameStd == "Artemisiospiza belli",]
# Elton2[Elton2$Elton_scientificName == "Dendroica nigrescens",]
# Elton3[Elton3$Elton_scientificName == "Artemisiospiza bellis",]

# Elton3[Elton3$Elton_scientificName == "Caprimulgus carolinensis",]
# Elton[Elton$Genus == "Aphelocoma",]
# Elton[Elton$Species == "nigrescens",]

# Elton2[Elton2$Elton_scientificName == "Vermivora cyanoptera",]

# AVONET2[AVONET2$scientificName == "Colaptes auratus",]
# 
# AVONET[AVONET$Species2_eBird == "Picoides dorsalis",]%>%drop_na(Species2_eBird)
# AVONET[AVONET$Species3_BirdTree == "Butorides virescens",]%>%drop_na(Species3_BirdTree)
# AVONET[AVONET$eBird.species.group== "Butorides virescens",]%>%drop_na(eBird.species.group)
# 
# summary(AVONET$Species2_eBird %in% "Butorides virescens")
# 

# NESTS[NESTS$Scientific_name == "Picoides tridactylus",]
# NESTS[NESTS$Common_name == "American Three-toed Woodpecker",]
# NESTS2[NESTS2$NEST_scientificName == "Picoides tridactylus",]
# 
# NESTS3[NESTS3$NEST_scientificName == "Picoides dorsalis",]

# test[test$BBS_scientificName == "Nyctanassa violacea",]

# BBS_spList_splevel[BBS_spList_splevel$BBS_scientificName == "Vermivora chrysoptera",]
# Looks like some species are duplicated.... Multiple columns with same species but different values in each...
# View(traits)
# View(traits[duplicated(traits$English_Common_Name)|duplicated(traits$English_Common_Name, fromLast=TRUE),])

###

# Save dataframe for future use. 
write.csv(traits, "./Data/BBS/2023_CurratedData/BBS_4Yrs_SpCollapsed_SpListWithTraits.csv")

traits <- read.csv("./Data/BBS/2023_CurratedData/BBS_4Yrs_SpCollapsed_SpListWithTraits.csv")

################################################################################
# Now merge trait data with count data -----------------------------------------
################################################################################
traitsC <- traits%>%select(5:44) # Remove redundant columns

df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_traits <- left_join(df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel, traitsC, by=join_by("scientificName"=="BBS_scientificName"))

# Remove nocturnal and pelagic species 
df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_traits_filter <- df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_traits%>%filter(PelagicSpecialist== 0, Nocturnal==0)

# Test if average abundance and median abundance are correlated
cor(df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_traits_filter$Ave_Abun, df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_traits_filter$Med_Abun)
# 0.9935212 # VERY


################################################################################
# Calculate Species Richness per route -----------------------------
# IN PROGRESS ---------
duplicated(df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel[df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel$RTENO=="2010",])

# NEED TO FILTER OUT NOCTURNAL SPECIES/OTHER LOW DETECTION SPECIES 
# Combine nocturnal trait data (to then filter out noctural species)
traits2 <- traits%>%select(AOU, BBS_scientificName, Nocturnal)


test <- left_join(df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel, traits2, by="AOU")
duplicated(test[test$RTENO=="2010",])
tail(test)
View(test)


# calculate species richness based on number of rows of species present (after having filtered out non-species level)
#spRich_df <- BBS_AveAbund_ForestLiDAR4Yrs%>% group_by(RTENO) %>% summarize(species.richness = n()) %>% ungroup()%>%as.data.frame()
spRich_df <- df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel%>% group_by(RTENO) %>% summarize(species.richness = n()) %>% ungroup()%>%as.data.frame()

# intermediate table of the 250 routes
temp <- BBS_AveAbund_ForestLiDAR4Yrs[!duplicated(BBS_AveAbund_ForestLiDAR4Yrs$RTENO), ]%>%select(c(2:5))
# merge the 250 routes to the spRich values 
spRich_df <- left_join(temp, spRich_df, by="RTENO") # dataframe should now just have spRich values per route 
tail(spRich_df)

hist(spRich_df$species.richness, breaks=40)

# Save as CSV for future use. 
write.csv(spRich_df, "./Data/BBS/2023_CurratedData/spRich_df_4yrs_splevel.csv")
###

