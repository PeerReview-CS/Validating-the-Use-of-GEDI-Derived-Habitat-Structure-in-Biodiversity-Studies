################################################################################
# Paper Title: Validating the Use of GEDI-Derived Habitat Structure in Biodiversity Studies
# 
# Step 4B: LiDAR data processing step - Supercomputer
# R Version: 4.4.0

# 
# Inputs: 
# BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs.shp
# DataSummary_LAZ_complete_250rts_boundingbox.csv
# LiDAR_Availibility_Tracker_Verdict.csv
# crs_NA.rds
# AllUnits_output_metadata_CRS.csv
# 
################################################################################
# Load packages ----------------------------------------------------------------
library(terra) 
library(tidyterra) 
library(sf) 
library(stringr)
library(dplyr)
library(lidR)
library(vegan)
# parallel processing
library(foreach)
library(doParallel)
library(future)

################################################################################
# Create functions -------------------------------------------------------------
# Point filtering 
filter_outlier = function(las)
{
  if (is(las, "LAS"))
  {
    # filter points: outliers & witheld points 
    las<- filter_poi(las, Classification != 18 & Classification != 7 & Withheld_flag != "TRUE" #& Z >= -20 & Z<117 
    )
    return(las)
  }
  
  if (is(las, "LAScatalog"))
  {
    options <- list(
      need_output_file = TRUE,    # Throw an error if no output template is provided
      need_buffer = TRUE)         # Throw an error if buffer is 0
    res <- catalog_map(las, filter_outlier, .options = options)
    return(res)
  }
}

#################################
# Set functions for LiDAR metric calculations ----------------------------------
#################################
# Meters Version (original) ------
# Intermediate Function to get from voxels to inventory function
TempList <- function(p) {
  #n <- plyr::count(p@data$Z) # pull out only the height info
  n <- plyr::count(p) # pull out only the height info
  return(n)}

# Canopy Volume Function - 4 heights (0-5, 5-15, 15-25, 25-higher)
ForestCount <- function(n) {
  m <- list(
    Understory =sum((dplyr::filter(n, x>0 & x<= 5))$freq),
    Midstory=sum((dplyr::filter(n, x> 5 & x<=15))$freq),
    SubCanopy=sum((dplyr::filter(n, x> 15 & x<=25))$freq),
    Canopy =sum((dplyr::filter(n, x> 25))$freq))
  return(m)
}

# Combines intermediate function and Forest count function
# ForestInventory <- function(p){
#  q <- TempList(p)%>%ForestCount()
#  return(q)}

# Version without Piping (since it might have an issue with LAScatalog objects)
ForestInventory <- function(p){
  q <- TempList(p)
  q <- ForestCount(q)
  return(q)}

# Creates an inventory of all desired metrics
vert_configuration <- function(x) {
  temp <- ForestInventory(x)
  
  list(mean = mean(x), 
       sd = sd(x),
       max = max(x),
       shannon = vegan::diversity(c(temp$Understory, temp$Midstory, temp$SubCanopy, temp$Canopy), index = "shannon") , # Shannon Diversity
       # simpson = vegan::diversity(c(temp$Understory, temp$Midstory, temp$SubCanopy, temp$Canopy), index = "simpson") , # Simpson Diversity
       variance = var(c(temp$Understory, temp$Midstory, temp$SubCanopy, temp$Canopy)), # Variance
       Und=temp$Understory, 
       Mid=temp$Midstory, 
       Sub=temp$SubCanopy, 
       Can=temp$Canopy
  )
  
} # end of user defined metric 

# Function for using LASCatalog 
apply_vert_configuration <-function(las, res) {
  return(pixel_metrics(las, ~vert_configuration(Z), res) )# calculate grid metrics
}

#################################
# Foot Version (secondary) ------
# Canopy Volume Function - 4 heights (0-5, 5-15, 15-25, 25-higher)
ForestCount_FT <- function(n) {
  m <- list(
    Understory =sum((dplyr::filter(n, x>0 & x<= 16.4042))$freq),# 0-5m
    Midstory=sum((dplyr::filter(n, x> 16.4042 & x<=49.2126))$freq), # 5-15m
    SubCanopy=sum((dplyr::filter(n, x> 49.2126 & x<=82.021))$freq), # 15m-25m
    Canopy =sum((dplyr::filter(n, x> 82.021))$freq)) # >25m
  return(m)
}

# Combines intermediate function and Forest count function
# ForestInventory <- function(p){
#  q <- TempList(p)%>%ForestCount_FT()
#  return(q)}

# Version without Piping (since it might have an issue with LAScatalog objects)
ForestInventory_FT <- function(p){
  q <- TempList(p)
  q <- ForestCount_FT(q)
  return(q)}

# Creates an inventory of all desired metrics
vert_configuration_FT <- function(x) {
  temp <- ForestInventory_FT(x)
  
  list(mean = mean(x), 
       sd = sd(x),
       max = max(x),
       shannon = vegan::diversity(c(temp$Understory, temp$Midstory, temp$SubCanopy, temp$Canopy), index = "shannon") , # Shannon Diversity
       # simpson = vegan::diversity(c(temp$Understory, temp$Midstory, temp$SubCanopy, temp$Canopy), index = "simpson") , # Simpson Diversity
       variance = var(c(temp$Understory, temp$Midstory, temp$SubCanopy, temp$Canopy)), # Variance
       Und=temp$Understory, 
       Mid=temp$Midstory, 
       Sub=temp$SubCanopy, 
       Can=temp$Canopy
  )
  
} # end of user defined metric 

# Function for using LASCatalog 
apply_vert_configuration_FT <-function(las, res) {
  return(pixel_metrics(las, ~vert_configuration_FT(Z), res) )# calculate grid metrics
}

##############################################################################
# Load in files and set WD path ------------------------------------------------
main_wd <- "data/"

# Load in Route shapefiles -----------------------------------------------------
BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs <- st_read(paste0(main_wd,"BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs.shp") )
BBS_reproject <- sf::st_transform(BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs, crs="EPSG:4326") # Convert to lat long

# Read in list of LAZ files to download ----------------------------------------
# Full list
Full_LAZ <- read.csv(paste0(main_wd,"DataSummary_LAZ_complete_250rts_boundingbox.csv"))
Full_LAZ <- Full_LAZ%>%select(2,7:18)%>%unique() #Fix columns and duplicates

# Extract routes for testing leaf on vs leaf off
Full_LAZ_filter <- Full_LAZ%>%
  droplevels()%>% # remove data hierarchy (just in case)
  filter(StartDate > '2015-12-31')%>% # filter by year
  distinct(RTENO,LAZ_name, .keep_all= TRUE) # because some are crosslisted

# Create complete Mission List -------------------------------------------------
MissionQuality_list <- read.csv(paste0(main_wd, "LiDAR_Availibility_Tracker_Verdict.csv"))
new_colB <- str_replace(MissionQuality_list$Mission, "(?=_LAS)[^&]*", "") #drop string from Mission names
MissionQuality_list$Mission <- new_colB # replace old Mission column with updated one. 
# Filter all missions that are good/usable 
Mission_list_GOOD <- MissionQuality_list%>%filter(Verdict=="Y")%>%select(RTENO, Mission)
# Set list of Missions to use per route: 1:1
Mission_list <- Mission_list_GOOD

# Read in crs_NA for reporjection issues ---------------------------------------
# crs_NA <- readRDS("/Users/Author/Documents/Documents/PhD/Chapter2/SuperComputer/data/crs_NA.rds")
crs_NA <- readRDS(paste0(main_wd, "crs_NA.rds") )


# Read in list of projections
CRS_list <- read.csv(paste0( main_wd,"AllUnits_output_metadata_CRS.csv") )
CRS_list <-CRS_list%>%rename(RTENO=V1, Mission = V2, Units = V3, CRS=V4)
# Create list of feet and meters units 
CRS_list_meters <- CRS_list%>%filter(Units =="m")%>%select(RTENO, Units)
CRS_list_feet <- CRS_list%>%filter(Units !="m")%>%select(RTENO, Units)

###############################################################################
# Create list of routes----------------------------------------------------
RTENOs <- unique(Mission_list$RTENO) # this Could be updated as needed now that successful routes are known (see list of 237 routes)

# This next section is Mainly for skipping already run routes, removing routes that cause crashes, for either metric or imperial or as needed. 
# Numbers used in "remove" are to be manually changed as needed. The last run as been left as is as an example but should not be run as is if you wish to do a full data run. 

# Remove any that are already completed 
remove <- c(6079,50033,14013,14185,14418,14420,85319,89080) # Leaf on Vs Leaf off routes 
RTENOs <- RTENOs[!RTENOs %in% remove ]
remove <- c(81029,88914, 88910) # These all have issues with crs (deal with later)
RTENOs <- RTENOs[!RTENOs %in% remove ]

# # # # # Remove either feet or meters as needed # # # # # # # #
# To run meters and feet separately 
# Run only meters by removing all feet routes 
remove <- unique(CRS_list_feet$RTENO) # Feet List 
# Run only feet by removing all meters routes 
remove <- unique(CRS_list_meters$RTENO) # Meters List

RTENOs <- RTENOs[!RTENOs %in% remove ]
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #


# # # # # # # # # #UPDATE PER NEW RUN # # # # # # # # # # # # # 
remove <- RTENOs[1:156] # Update each run as routes are processed 62, 82
RTENOs <- RTENOs[!RTENOs %in% remove ]
# length(RTENOs)
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

# Key track of what is completed ----------------
# CompletedRTEs <- unique(CRS_list_meters$RTENO) 
# remove <- unique(6065, 14022,14095,14419, # OOM
#                  17034, 17040, # floating point exception (core dumped)
#                  81029,88914, 88910, # CRS ISSUES
#                  # These ones could be added later
#                  87002,88924, # Wrong mission name
#                  44134,52018,67103 # Fixed naming error
#                  )
# CompletedRTEs <- CompletedRTEs[!CompletedRTEs %in% remove ]
# length(CompletedRTEs)

# Total should number should equal 238/should be accounted for
# length(unique(Mission_list$RTENO))


# 
length(unique(CRS_list_feet$RTENO)) # 50 Missing

# Problem Routes:
# Out of memory errors 
# RTENOs <- c(6055, 14022, 14095,14419) # Running list to follow up with later on. 
# write.csv errors?
# RTENOs <- c(44134, 52018, 67103 )
# Floating piont exception (core dumped)
# RTENOs <- c(17034)

# Run specific routes
# RTENOs <- c(17154, 17215)

###############################################################################
# Create Output objects --------------------------------------------------------
VolumeOutput <- data.frame(RTENO=NA, Mission=NA, Vox_label=NA, Raster_label=NA, UndSum=NA, MidSum=NA, SubSum=NA, CanSum=NA )
AllUnits_output <- NA

# Set up parallel processing for LiDAR ---------------------------------------
# write.csv(availableCores(), paste0(main_wd, "availibleCores_test.csv") ) # TEST
# write.csv(availableWorkers(), paste0(main_wd, "availibleWorkers_test.csv") ) # TEST

# plan(multisession, workers = 48L) # workers sets the number of cores (set 2 below number on local machine)
# plan(multisession, workers=availableCores()) 
# plan(cluster, workers = availableCores()) # original
# plan(cluster, workers = availableWorkers()) # Test
plan(multicore, workers=availableCores()) # not on windows or RStudio sessions

# Set number of threads ()
# 0 means to utilize all CPU available.
set_lidr_threads(0) # For nested parallelism 

################################################################################
# Loop through each route to process LiDAR Data --------------------------------
for(i in 1:length(RTENOs) ){ 
  
  # Diagnostic Text (not needed except for troubleshooting) --------------------
  print(paste0("Start of RTENO_", RTENOs[i], " Analysis") )
  
  # Create Output objects ------------------------------------------------------
  VolumeOutput_RTE <- data.frame(RTENO=NA, Mission=NA, Vox_label=NA, Raster_label=NA, UndSum=NA, MidSum=NA, SubSum=NA, CanSum=NA )
  # for(i in 1:1){ # TESTING ONLY 
  dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/")) # Not necessary if data is in same folder
  # Read in all files in RAW_LAZ folder (mixed mission)
  
  Raw_LAZ_WD <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/Raw_LAZ/") # original
  
  # Create list of files in directory 
  list_RAW_LAZ <- list.files(Raw_LAZ_WD)
  # length(list_RAW_LAZ)
  
  # For diagnostic purposes, print list of try to see if LAZ files are being properly read
  # print(list_RAW_LAZ )
  
  # Create list of missions for each route -------------------------------------
  Mission_list_RTE <- Mission_list%>%filter(RTENO==RTENOs[i])%>%select(Mission)%>%as.list()
  Mission_list_RTE <- Mission_list_RTE$Mission
  
  # loop through missions ------------------------------------------------------
  for (k in 1:length(Mission_list_RTE) ){
    # filter by Mission
    try <- str_subset(list_RAW_LAZ, paste0(Mission_list_RTE[k]) )
    # length(try)
    
    # For diagnostic purposes, print list of try to see if LAZ files are being properly read
    print(paste0(RTENOs[i]," list_RAW_LAZ length: ", length(try)) )
    
    # Reset outputs
    list_laz <- NA
    metrics <- NA
    
    # Create list of unique missions (as determined by year)
    if(length(try)>=2){ # removes any random single tiles 
      for (j in 1:length(try) ){
        # Create a filepath to an individual laz file
        # laz_filepath <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR","/Raw_LAZ/",try[j] )
        laz_filepath <- paste0(Raw_LAZ_WD, try[j] )
        
        # Create a list 
        list_laz[j] <- laz_filepath
      } # End of for loop (j): loop through laz files
      
      
      # Read in RAW laz files-----------------------------------------------------
      LAScatalog <- readLAScatalog(list_laz)
      # Print for diagnostic purposes
      # print(LAScatalog)

      # Save projection of RAW LiDAR for later ---------------------------------
      RAW_CRS <- st_crs(LAScatalog) # seems to work best
      # RAW_CRS <- projection(LAScatalog)
      
      # Fix projection issues --------------------------------------------------
      # Some LAZ files are missing crs (BOOOOOOO!!!!). Fix it using meta data information
      if( st_crs(LAScatalog) == crs_NA ){
        
        # RTENO: 88910 
        if(RTENOs[i]==88910){
          # https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/metadata/VA_UpperMiddleNeck_2018_D18/USGS_VA_UpperMiddleNeckQL2_B3_2018_Project_Report.pdf
          projection(LAScatalog) <- 6350 # set to Conus Albers 
        }
        
        # RTENO:88914
        if(RTENOs[i]==88914){
          # https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/metadata/VA_UpperMiddleNeck_2018_D18/USGS_VA_UpperMiddleNeckQL2_B3_2018_Project_Report.pdf
          projection(LAScatalog) <- 6350 # set to Conus Albers 
        }
        
        # RTENO:81029, SD_Southwest_NRCS_SD_2018_D18, B5
        if(RTENOs[i]==81029){
          # https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/metadata/SD_Southwest_NRCS_SD_2018_D18/USGS_SD_Southwest_NRCS_SD_2018_D18_Project_Report.pdf
          projection(LAScatalog) <- 6342 # UTM zone 13N 
        }
        
      } # End of if statement (crs_NA)
      
      
      # Extract LAZ units  -----------------------------------------------------------
      # patternUNITs <- "(?<=LENGTHUNIT\\[\")[^s]*?(?=\",1)" # ignore.case=TRUE, perl=TRUE
      # OLD 
      # patternUNITs <- "(?<=LENGTHUNIT\\[\\\")[^&]*?(?=\")" # ignore.case=TRUE, perl=TRUE
      # test <- st_crs(LAScatalog)%>%as.vector()
      # test <- test$wkt
      # rt_units <- str_extract_all(test, patternUNITs)
      # rt_units <- rt_units[[1]] # simplify file format
      # rt_units <-rt_units[-1] # remove the first one, which is the same for all and will cause false TRUEs in the next if statement 
      
      # NEW
      patternCRS_IDs <-"(?<=\\+units\\=)[^&]*?(?=\\ )"
      rt_units <- str_extract_all(st_crs(LAScatalog)$proj4string, patternCRS_IDs)
      rt_units <- rt_units[[1]] # simplify file format
      
      # Print units for diagnostic testing as needed
      print(paste0(RTENOs[i]," RouteUnits: ", rt_units) )
      
      # Save units for export
      RTE_units <- c(RTENOs[i], Mission_list_RTE[k], unique(rt_units) )
      AllUnits_output <- rbind(AllUnits_output,RTE_units)
      # Export unit metadata 
      # write.csv(RTE_units, paste0(main_wd,RTENOs[i],"/", "RTENO_",RTENOs[i],"_",Mission_list_RTE[k],"_metadata.csv") )
      # write.csv(RTE_units, paste0(main_wd, "RTENO_",RTENOs[i],"_USGS_LiDAR/", "RTENO_",RTENOs[i],"_",Mission_list_RTE[k],"_metadata.csv") )
      
      # Save metadata for all routes (should overwrite each loop and add to it as it goes)
      # write.csv(AllUnits_output, paste0(main_wd, "AllUnits_output_metadata.csv") ) # MIGHT BE CAUSING ERRORS 
      
      ##########################################################################
      # Only proceed if units are in METERS (use both english and british spellings)
      if( any(str_detect(rt_units, fixed("meter", ignore_case = T))) | any(str_detect(rt_units, fixed("metre", ignore_case = T)))| any(str_detect(rt_units, fixed("m", ignore_case = T))) ){ 
        
        # Reproject single route to clip LAS catalog
        rt_single <- terra::subset(BBS_reproject, BBS_reproject$RTENO == RTENOs[i]) # extract single sf route
        rt_single_reproject <- sf::st_transform(rt_single, st_crs(LAScatalog)) # make route the same projection as LAScatalog
        
        # Use the reprojected route to select only the tiles with spatial overlap to the route. 
        LAScatalog <- catalog_intersect(
          LAScatalog,
          rt_single_reproject
        )
        # plot(LAScatalog)
        # plot(rt_single_reproject$geometry, add=T)
        
        # Filter outliers ------------------------------------------------------------
        dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/filterLiDAR/")) 
        # TEST: If this file has not yet been created, then procceed. If it has, then this step can be skipped. 
        if(file.exists(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/filterLiDAR/", Mission_list_RTE[k], "/") )==F ){
        dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/filterLiDAR/", Mission_list_RTE[k], "/")) 
        # LAScatalog <- readLAScatalog(r'(C:\Users\colin\OneDrive\Documents\Documents\PhD\Chapter2\Windows_Test\RTENO_2053_USGS_LiDAR\Raw_LAZ)') # 12 tile sample
        # plot(LAScatalog)
        
        opt_output_files(LAScatalog) <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/filterLiDAR/", Mission_list_RTE[k], "/Route_", RTENOs[i],"{XLEFT}_","{YBOTTOM}_","{XRIGHT}_", "{YTOP}_","filter")
        opt_laz_compression(LAScatalog) = TRUE
        #opt_chunk_size(LAScatalog) <- 500 # Processing chunks of 500 x 500
        #opt_chunk_buffer(LAScatalog) <- 50 # Default is 30m 
        opt_chunk_size(LAScatalog) <- 250 # Processing chunks of 250 x 250
        opt_chunk_buffer(LAScatalog) <- 30 # Default is 30m 
        #opt_output_files(LAScatalog) <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/Route_", RTENOs[i],"_{ORIGINALFILENAME}_","norm")
        #opt_chunk_size(LAScatalog) <- 0 # tile size
        # WARNING: opt_stop_early used to avoid loops breaking BUT might result in missing tiles/holes in output!! (adjust as needed)
        opt_stop_early(LAScatalog) <- FALSE
        # opt_progress(LAScatalog) <- FALSE # Turn off loading bar progress/tile output progress
        
        # filter out "withheld" point: Might occur if tiles overlap and contain the same points (causing issues)
        # https://gis.stackexchange.com/questions/345919/overlapping-las-tiles 
        # Might be redundant given the "filter_outlier" custom function.. but can't hurt
        opt_filter(LAScatalog) <- "-drop_withheld"
        
        # filter points
        LiDAR_filter <- filter_outlier(LAScatalog) # Custom function 
        # LiDAR_filter <- filter_poi(LAScatalog, Classification != 18 & Classification != 7 & Withheld_flag != "TRUE")
        } # End of if statement: Filter Outliers step. 
        
        # Height Normalize -----------------------------------------------------------
        LAScatalog <- readLAScatalog( paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/filterLiDAR/", Mission_list_RTE[k], "/") )
        dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/")) 
        if(file.exists(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/", Mission_list_RTE[k], "/") )==F ){
        dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/", Mission_list_RTE[k], "/")) 
        
        opt_output_files(LAScatalog) <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/", Mission_list_RTE[k], "/Route_", RTENOs[i],"{XLEFT}_","{YBOTTOM}_","{XRIGHT}_", "{YTOP}_","filter")
        opt_laz_compression(LAScatalog) = TRUE
        #opt_chunk_size(LAScatalog) <- 500 # Processing chunks of 500 x 500
        #opt_chunk_buffer(LAScatalog) <- 50 # Default is 30m 
        #opt_chunk_size(LAScatalog) <- 250 # Processing chunks of 250 x 250
        opt_chunk_buffer(LAScatalog) <- 30 # Default is 30m 
        # WARNING: opt_stop_early used to avoid loops breaking BUT might result in missing tiles/holes in output!! (adjust as needed)
        opt_stop_early(LAScatalog) <- FALSE
        # opt_progress(LAScatalog) <- FALSE # Turn off loading bar progress/tile output progress
        
        # normalize
        LiDAR_norm <- normalize_height(LAScatalog, tin(extrapolate = knnidw(k = 10, p = 2, rmax = 50)))
        } # End of if statement: Height Normalize step
        
        ################
        # THIS NEXT STEP MIGHT NOT BE NEEDED (can just filter pixels at raster step)
        # Filter Extreme Values ------------------------------------------------
      #  LAScatalog <- readLAScatalog(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/", Mission_list_RTE[k], "/"))
      #  dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/")) 
      #  if(file.exists(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/", Mission_list_RTE[k], "/") )==F ){
      #    dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/", Mission_list_RTE[k], "/")) 
      #    
      #    opt_output_files(LAScatalog) <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/", Mission_list_RTE[k], "/Route_", RTENOs[i],"{XLEFT}_","{YBOTTOM}_","{XRIGHT}_", "{YTOP}_","2_5m_vox")
      #    opt_laz_compression(LAScatalog) = TRUE # makes the output a laz file not a las file (smaller file size!)
      #    #opt_chunk_size(LAScatalog) <- 500 # Processing chunks of 500 x 500
      #    #opt_chunk_buffer(LAScatalog) <- 50 # Default is 30m 
      #    #opt_chunk_size(LAScatalog) <- 250 # Processing chunks of 250 x 250
      #    opt_chunk_buffer(LAScatalog) <- 30 # Default is 30m 
      #    # WARNING: opt_stop_early used to avoid loops breaking BUT might result in missing tiles/holes in output!! (adjust as needed)
      #    opt_stop_early(LAScatalog) <- FALSE
      #    # opt_progress(LAScatalog) <- FALSE # Turn off loading bar progress/tile output progress
      #    
      #    # voxelize
      #    sans <- filter_height(LAScatalog)# Remove extreme high and low points 
      #  } # End of if statement: Filter Extreme Values step
        ################
        
        # Voxelize LiDAR -------------------------------------------------------------
        LAScatalog <- readLAScatalog(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/", Mission_list_RTE[k], "/"))
        # LAScatalog <- readLAScatalog(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/", Mission_list_RTE[k], "/"))
        dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/voxLiDAR/")) 
        if(file.exists(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/voxLiDAR/", Mission_list_RTE[k], "/") )==F ){
        dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/voxLiDAR/", Mission_list_RTE[k], "/")) 
          
          opt_output_files(LAScatalog) <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/voxLiDAR/", Mission_list_RTE[k], "/Route_", RTENOs[i],"{XLEFT}_","{YBOTTOM}_","{XRIGHT}_", "{YTOP}_","2_5m_vox")
          opt_laz_compression(LAScatalog) = TRUE # makes the output a laz file not a las file (smaller file size!)
        #opt_chunk_size(LAScatalog) <- 500 # Processing chunks of 500 x 500
        #opt_chunk_buffer(LAScatalog) <- 50 # Default is 30m 
        #opt_chunk_size(LAScatalog) <- 250 # Processing chunks of 250 x 250
        opt_chunk_buffer(LAScatalog) <- 30 # Default is 30m 
        # WARNING: opt_stop_early used to avoid loops breaking BUT might result in missing tiles/holes in output!! (adjust as needed)
        opt_stop_early(LAScatalog) <- FALSE
        # opt_progress(LAScatalog) <- FALSE # Turn off loading bar progress/tile output progress
        
        # voxelize
        vox <- voxelize_points(LAScatalog, 2.5) # 1 unit pixels (1m x 1m) #shouldn't be any smaller than 5m x 5m (based on )
        } # End of if statement: voxelization step
        
        # Create Rasters of  Metrics --------------------------------------------
        # Load voxels 
        LAScatalog <- readLAScatalog(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/voxLiDAR/", Mission_list_RTE[k], "/") )
        
        # For a subset of the routes, the CRS appears to be lost prior to this point, creating an Error (even if the RAW LAZ file had one)
        # Reattach CRS if missing
        if( st_crs(LAScatalog) == crs_NA ){
          # Reattach the RAW LAZ crs to the voxel LAScatalog object 
          projection(LAScatalog) <-RAW_CRS 
        }
        
        # Adjust size of chunks. 
        #opt_chunk_size(LAScatalog) <- 500 # Processing chunks of 500 x 500
        #opt_chunk_size(LAScatalog) <- 0 # Processing by files
        #opt_chunk_buffer(LAScatalog) <- 50 # Default is 30m 
        #opt_chunk_size(LAScatalog) <- 250 # Processing chunks of 250 x 250
        opt_chunk_buffer(LAScatalog) <- 30 # Default is 30m 
        # WARNING: opt_stop_early used to avoid loops breaking BUT might result in missing tiles/holes in output!! (adjust as needed)
        opt_stop_early(LAScatalog) <- FALSE
        # opt_progress(LAScatalog) <- FALSE # Turn off loading bar progress/tile output progress
        
        # Set options for catalog_map function 
        options <- list(raster_alignment = 15) # provide buffer for aligning raster 
        
        dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/"))
        if(file.exists(paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_Can.tif") )==F ){
        # Creater rasters at set pixel resolution 
        metrics <- catalog_map(LAScatalog, 
                               apply_vert_configuration, # Custom function 
                               res = 5, # resolution 
                               .options = options)
        
        
        # Clip Rasters to BBS Route ----------------------------------------------------
        if( st_crs(metrics) == crs_NA  ){ # if there is no coordinate reference for raster layer 
          # Use RAW_CRS projection if there is a lost CRS
          rt_single_reproject <-sf::st_transform(rt_single, RAW_CRS )
        }else{
          # ORIGINAL (if there are no CRS issues)
          rt_single_reproject <- sf::st_transform(rt_single, st_crs(metrics)) # make route the same projection as LAScatalog
        }

        # Create clipped metrics 
        Route_RasterMetrics <- terra::mask(metrics, rt_single_reproject) # Might produce warning message if there is a mismatch
        # TEST ONLY 
        # Route_RasterMetrics <- metrics # in case there is no overlap but you want to test individual tiles 
        
        # Correlations of metrics 
        Corelation_output <- layerCor(Route_RasterMetrics, "pearson")
        #Corr_output <- rbind(Corr_output, NA, Corelation_output$correlation)
        write.csv(Corelation_output$correlation, 
                  paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k],"_Vox_","2_5", "_Rast", "_5m","_CorrOutput.csv") )
        
        # save as png image in specific directory --------------------------------------
        png(file=paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_MetricPlot.png"),
            width=2000, height=2400)
        # the plot to be saved
        plot(Route_RasterMetrics, col = height.colors(50))
        # Add Title of resolutions 
        mtext(paste0(RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m"), 
              side = 3, 
              line = 2.5, 
              col = "black", 
              cex = 1.4)
        # a function call to save the file
        dev.off()
        
        # Export Rasters ---------------------------------------------------------------
        
        fp_all <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_all.tif")
        
        fp_mean <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_mean.tif")
        fp_sd <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_sd.tif")
        fp_max <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_max.tif")
        fp_shannon <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_shannon.tif")
        # fp_simpson <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_simpson.tif")
        fp_var <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_var.tif")
        fp_Und <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_Und.tif")
        fp_Mid <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_Mid.tif")
        fp_Sub <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_Sub.tif")
        fp_Can <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_Can.tif")
        
        terra::writeRaster(metrics, fp_all, overwrite=F) #save the unclipped version in case it's needed in the future
        
        terra::writeRaster(Route_RasterMetrics$mean, fp_mean, overwrite=F)
        terra::writeRaster(Route_RasterMetrics$sd, fp_sd, overwrite=F)
        terra::writeRaster(Route_RasterMetrics$max, fp_max, overwrite=F)
        terra::writeRaster(Route_RasterMetrics$shannon, fp_shannon, overwrite=F)
        # terra::writeRaster(Route_RasterMetrics$simpson, fp_simpson, overwrite=F)
        terra::writeRaster(Route_RasterMetrics$variance, fp_var, overwrite=F)
        terra::writeRaster(Route_RasterMetrics$Und, fp_Und, overwrite=F)
        terra::writeRaster(Route_RasterMetrics$Mid, fp_Mid, overwrite=F)
        terra::writeRaster(Route_RasterMetrics$Sub, fp_Sub, overwrite=F)
        terra::writeRaster(Route_RasterMetrics$Can, fp_Can, overwrite=F)
        
        # Sum up raster strata layers ------------------------------------------
        UndSum <-global(Route_RasterMetrics$Und, "sum", na.rm=TRUE) 
        MidSum <-global(Route_RasterMetrics$Mid, "sum", na.rm=TRUE) 
        SubSum <-global(Route_RasterMetrics$Sub, "sum", na.rm=TRUE) 
        CanSum <-global(Route_RasterMetrics$Can, "sum", na.rm=TRUE) 
        
        # Save volume data -----------------------------------------------------
        VolumeRow <-  c(RTENOs[i], Mission_list_RTE[k], 2.5, 5, UndSum$sum, MidSum$sum, SubSum$sum, CanSum$sum )
        VolumeOutput <- rbind(VolumeOutput, VolumeRow)
        VolumeOutput_RTE <- rbind(VolumeOutput_RTE, VolumeRow)
        } # End of if statement: raster step
      }else{
        print(paste0(RTENOs[i],"_Not Meters") )
      } # End of if statement: meters vs feet: METERS 
      
      
      ##########################################################################
      # Only proceed if units are in FEET
      if( any(str_detect(rt_units, fixed("foot", ignore_case = T))) | any(str_detect(rt_units, fixed("ft", ignore_case = T))) | any(str_detect(rt_units, fixed("us-ft", ignore_case = T))) ){ 
        
        # Reproject single route to clip LAS catalog
        rt_single <- terra::subset(BBS_reproject, BBS_reproject$RTENO == RTENOs[i]) # extract single sf route
        rt_single_reproject <- sf::st_transform(rt_single, st_crs(LAScatalog)) # make route the same projection as LAScatalog
        
        # Use the reprojected route to select only the tiles with spatial overlap to the route. 
        LAScatalog <- catalog_intersect(
          LAScatalog,
          rt_single_reproject
        )
        # plot(LAScatalog)
        # plot(rt_single_reproject$geometry, add=T)
        
        # Filter outliers ------------------------------------------------------------
        dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/filterLiDAR/")) 
        # TEST: If this file has not yet been created, then procceed. If it has, then this step can be skipped. 
        if(file.exists(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/filterLiDAR/", Mission_list_RTE[k], "/") )==F ){
          dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/filterLiDAR/", Mission_list_RTE[k], "/")) 
          # LAScatalog <- readLAScatalog(r'(C:\Users\colin\OneDrive\Documents\Documents\PhD\Chapter2\Windows_Test\RTENO_2053_USGS_LiDAR\Raw_LAZ)') # 12 tile sample
          # plot(LAScatalog)
          
          opt_output_files(LAScatalog) <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/filterLiDAR/", Mission_list_RTE[k], "/Route_", RTENOs[i],"{XLEFT}_","{YBOTTOM}_","{XRIGHT}_", "{YTOP}_","filter")
          opt_laz_compression(LAScatalog) = TRUE
          #opt_chunk_size(LAScatalog) <- 500 # Processing chunks of 500 x 500
          #opt_chunk_buffer(LAScatalog) <- 50 # Default is 30m 
          opt_chunk_size(LAScatalog) <- 820.21 # Processing chunks of 250m x 250m/820.21ft x 820.21ft/820.208333 US-ft x 820.208333 US-ft
          opt_chunk_buffer(LAScatalog) <- 98.4252 # Default is 30m/98.4252ft
          #opt_output_files(LAScatalog) <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/Route_", RTENOs[i],"_{ORIGINALFILENAME}_","norm")
          #opt_chunk_size(LAScatalog) <- 0 # tile size
          # WARNING: opt_stop_early used to avoid loops breaking BUT might result in missing tiles/holes in output!! (adjust as needed)
          opt_stop_early(LAScatalog) <- FALSE
          # opt_progress(LAScatalog) <- FALSE # Turn off loading bar progress/tile output progress
          
          # filter out "withheld" point: Might occur if tiles overlap and contain the same points (causing issues)
          # https://gis.stackexchange.com/questions/345919/overlapping-las-tiles 
          # Might be redundant given the "filter_outlier" custom function.. but can't hurt
          opt_filter(LAScatalog) <- "-drop_withheld"
          
          # filter points
          LiDAR_filter <- filter_outlier(LAScatalog) # Custom function 
          # LiDAR_filter <- filter_poi(LAScatalog, Classification != 18 & Classification != 7 & Withheld_flag != "TRUE")
        } # End of if statement: Filter Outliers step. 
        
        # Height Normalize -----------------------------------------------------------
        LAScatalog <- readLAScatalog( paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/filterLiDAR/", Mission_list_RTE[k], "/") )
        dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/")) 
        if(file.exists(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/", Mission_list_RTE[k], "/") )==F ){
          dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/", Mission_list_RTE[k], "/")) 
          
          opt_output_files(LAScatalog) <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/", Mission_list_RTE[k], "/Route_", RTENOs[i],"{XLEFT}_","{YBOTTOM}_","{XRIGHT}_", "{YTOP}_","filter")
          opt_laz_compression(LAScatalog) = TRUE
          #opt_chunk_size(LAScatalog) <- 500 # Processing chunks of 500 x 500
          #opt_chunk_buffer(LAScatalog) <- 50 # Default is 30m 
          #opt_chunk_size(LAScatalog) <- 250 # Processing chunks of 250 x 250
          opt_chunk_buffer(LAScatalog) <- 98.4252 # Default is 30m/98.4252ft
          # WARNING: opt_stop_early used to avoid loops breaking BUT might result in missing tiles/holes in output!! (adjust as needed)
          opt_stop_early(LAScatalog) <- FALSE
          # opt_progress(LAScatalog) <- FALSE # Turn off loading bar progress/tile output progress
          
          # normalize
          LiDAR_norm <- normalize_height(LAScatalog, tin(extrapolate = knnidw(k = 10, p = 2, rmax = 164.042))) # rmax =50
        } # End of if statement: Height Normalize step
        
        # Filter Extreme Values ------------------------------------------------
      #  LAScatalog <- readLAScatalog(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/", Mission_list_RTE[k], "/"))
      #  dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/")) 
      #  if(file.exists(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/", Mission_list_RTE[k], "/") )==F ){
      #    dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/", Mission_list_RTE[k], "/")) 
      #    
      #    opt_output_files(LAScatalog) <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/", Mission_list_RTE[k], "/Route_", RTENOs[i],"{XLEFT}_","{YBOTTOM}_","{XRIGHT}_", "{YTOP}_","2_5m_vox")
      #    opt_laz_compression(LAScatalog) = TRUE # makes the output a laz file not a las file (smaller file size!)
      #    #opt_chunk_size(LAScatalog) <- 500 # Processing chunks of 500 x 500
      #    #opt_chunk_buffer(LAScatalog) <- 50 # Default is 30m 
      #    #opt_chunk_size(LAScatalog) <- 250 # Processing chunks of 250 x 250
      #    opt_chunk_buffer(LAScatalog) <- 98.4252 # Default is 30m/98.4252ft
      #    # WARNING: opt_stop_early used to avoid loops breaking BUT might result in missing tiles/holes in output!! (adjust as needed)
      #    opt_stop_early(LAScatalog) <- FALSE
      #    # opt_progress(LAScatalog) <- FALSE # Turn off loading bar progress/tile output progress
      #    
      #    # voxelize
      #    sans <- filter_height_ft(LAScatalog)# Remove extreme high and low points 
      #  } # End of if statement: Height Normalize step
        
        # Voxelize LiDAR -------------------------------------------------------------
        LAScatalog <- readLAScatalog(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/", Mission_list_RTE[k], "/"))
        # LAScatalog <- readLAScatalog(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/", Mission_list_RTE[k], "/"))
        dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/voxLiDAR/")) 
        if(file.exists(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/voxLiDAR/", Mission_list_RTE[k], "/") )==F ){
          dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/voxLiDAR/", Mission_list_RTE[k], "/")) 
          
          opt_output_files(LAScatalog) <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/voxLiDAR/", Mission_list_RTE[k], "/Route_", RTENOs[i],"{XLEFT}_","{YBOTTOM}_","{XRIGHT}_", "{YTOP}_","2_5m_vox")
          opt_laz_compression(LAScatalog) = TRUE # makes the output a laz file not a las file (smaller file size!)
          #opt_chunk_size(LAScatalog) <- 500 # Processing chunks of 500 x 500
          #opt_chunk_buffer(LAScatalog) <- 50 # Default is 30m 
          #opt_chunk_size(LAScatalog) <- 250 # Processing chunks of 250 x 250
          opt_chunk_buffer(LAScatalog) <- 98.4252 # Default is 30m/98.4252ft
          # WARNING: opt_stop_early used to avoid loops breaking BUT might result in missing tiles/holes in output!! (adjust as needed)
          opt_stop_early(LAScatalog) <- FALSE
          # opt_progress(LAScatalog) <- FALSE # Turn off loading bar progress/tile output progress
          
          # voxelize
          vox <- voxelize_points(LAScatalog, 8.2021) # 1 unit pixels (2.5m x 2.5m) (8.2021ft x 8.2021ft)
        } # End of if statement: voxelization step
        
        # Create Rasters of  Metrics --------------------------------------------
        # Load voxels 
        LAScatalog <- readLAScatalog(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/voxLiDAR/", Mission_list_RTE[k], "/") )
        # Adjust size of chunks. 
        #opt_chunk_size(LAScatalog) <- 500 # Processing chunks of 500 x 500
        #opt_chunk_size(LAScatalog) <- 0 # Processing by files
        #opt_chunk_buffer(LAScatalog) <- 50 # Default is 30m 
        #opt_chunk_size(LAScatalog) <- 250 # Processing chunks of 250 x 250
        opt_chunk_buffer(LAScatalog) <- 98.4252 # Default is 30m/98.4252ft
        # WARNING: opt_stop_early used to avoid loops breaking BUT might result in missing tiles/holes in output!! (adjust as needed)
        opt_stop_early(LAScatalog) <- FALSE
        # opt_progress(LAScatalog) <- FALSE # Turn off loading bar progress/tile output progress
        
        # Set options for catalog_map function 
        options <- list(raster_alignment = 15) # provide buffer for aligning raster 
        
        # For a subset of the routes, the CRS appears to be lost prior to this point, creating an Error (even if the RAW LAZ file had one)
        # Reattach CRS if missing
        if( st_crs(LAScatalog) == crs_NA ){
          # Reattach the RAW LAZ crs to the voxel LAScatalog object 
          projection(LAScatalog) <-RAW_CRS 
        }
        
        dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/"))
        if(file.exists(paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_Can.tif") )==F ){
          # Creater rasters at set pixel resolution 
          metrics <- catalog_map(LAScatalog, 
                                 apply_vert_configuration_FT, # Custom function: FEET 
                                 res = 16.4042, # resolution 5m / 16.4042 ft
                                 .options = options)
          
          
          # Clip Rasters to BBS Route ----------------------------------------------------
          # rt_single_reproject <- sf::st_transform(rt_single, st_crs(metrics)) # make route the same projection as LAScatalog
          
          # Clip Rasters to BBS Route ----------------------------------------------------
          if( st_crs(metrics) == crs_NA  ){ # if there is no coordinate reference for raster layer 
            # Use RAW_CRS projection if there is a lost CRS
            rt_single_reproject <-sf::st_transform(rt_single, RAW_CRS )
          }else{
            # ORIGINAL (if there are no CRS issues)
            rt_single_reproject <- sf::st_transform(rt_single, st_crs(metrics)) # make route the same projection as LAScatalog
          }
          
          
          # Create clipped metrics 
          Route_RasterMetrics <- terra::mask(metrics, rt_single_reproject)
          # Route_RasterMetrics <-metrics
          
          # Correlations of metrics 
          Corelation_output <- layerCor(Route_RasterMetrics, "pearson")
          #Corr_output <- rbind(Corr_output, NA, Corelation_output$correlation)
          write.csv(Corelation_output$correlation, 
                    paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k],"_Vox_","2_5", "_Rast", "_5m","_CorrOutput.csv") )
          
          # save as png image in specific directory --------------------------------------
          png(file=paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_MetricPlot.png"),
              width=2000, height=2400)
          # the plot to be saved
          plot(Route_RasterMetrics, col = height.colors(50))
          # Add Title of resolutions 
          mtext(paste0(RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m"), 
                side = 3, 
                line = 2.5, 
                col = "black", 
                cex = 1.4)
          # a function call to save the file
          dev.off()
          
          # Export Rasters ---------------------------------------------------------------
          
          fp_all <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_all.tif")
          
          fp_mean <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_mean.tif")
          fp_sd <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_sd.tif")
          fp_max <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_max.tif")
          fp_shannon <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_shannon.tif")
          # fp_simpson <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_simpson.tif")
          fp_var <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_var.tif")
          fp_Und <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_Und.tif")
          fp_Mid <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_Mid.tif")
          fp_Sub <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_Sub.tif")
          fp_Can <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_Can.tif")
          
          terra::writeRaster(metrics, fp_all, overwrite=F) #save the unclipped version in case it's needed in the future
          
          terra::writeRaster(Route_RasterMetrics$mean, fp_mean, overwrite=F)
          terra::writeRaster(Route_RasterMetrics$sd, fp_sd, overwrite=F)
          terra::writeRaster(Route_RasterMetrics$max, fp_max, overwrite=F)
          terra::writeRaster(Route_RasterMetrics$shannon, fp_shannon, overwrite=F)
          # terra::writeRaster(Route_RasterMetrics$simpson, fp_simpson, overwrite=F)
          terra::writeRaster(Route_RasterMetrics$variance, fp_var, overwrite=F)
          terra::writeRaster(Route_RasterMetrics$Und, fp_Und, overwrite=F)
          terra::writeRaster(Route_RasterMetrics$Mid, fp_Mid, overwrite=F)
          terra::writeRaster(Route_RasterMetrics$Sub, fp_Sub, overwrite=F)
          terra::writeRaster(Route_RasterMetrics$Can, fp_Can, overwrite=F)
          
          # Sum up raster strata layers ------------------------------------------
          UndSum <-global(Route_RasterMetrics$Und, "sum", na.rm=TRUE) 
          MidSum <-global(Route_RasterMetrics$Mid, "sum", na.rm=TRUE) 
          SubSum <-global(Route_RasterMetrics$Sub, "sum", na.rm=TRUE) 
          CanSum <-global(Route_RasterMetrics$Can, "sum", na.rm=TRUE) 
          
          # Save volume data -----------------------------------------------------
          VolumeRow <-  c(RTENOs[i], Mission_list_RTE[k], 2.5, 5, UndSum$sum, MidSum$sum, SubSum$sum, CanSum$sum )
          VolumeOutput <- rbind(VolumeOutput, VolumeRow)
          VolumeOutput_RTE <- rbind(VolumeOutput_RTE, VolumeRow)
        } # End of if statement: raster step
      }else{
        print(paste0(RTENOs[i],"_Not Feet") )
      }# End of if statement: meters vs feet: FEET
      
    } # End of if statement: for single mission 
  } # end of for loop (k): loop through Mission_list_RTE
  
  # Export Route Specific Volume Comparisons
  write.csv(VolumeOutput_RTE, paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/","VolumeOutput_RTENO_", RTENOs[i],"_Vox_","2_5", "_Rast", "_5m",".csv"), row.names=FALSE)
  write.csv(VolumeOutput, paste0("output/VolumeOutput","_Vox_","2_5", "_Rast", "_5m",".csv"), row.names=FALSE)
  
} # end of for loop (i): loop through RTENOs
# write.csv(VolumeOutput, paste0(main_wd,"LeafOnLeafOff_VolumeOutput","_Vox_","2_5", "_Rast", "_5m",".csv"), row.names=FALSE)

