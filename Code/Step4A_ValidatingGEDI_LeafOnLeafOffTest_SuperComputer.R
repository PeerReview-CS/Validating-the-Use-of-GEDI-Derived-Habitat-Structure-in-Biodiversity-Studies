################################################################################
# Paper Title: Validating the Use of GEDI-Derived Habitat Structure in Biodiversity Studies
# 
# Step 4B: Leaf on vs Leaf off data processing step - Supercomputer
# R Version: 4.4.0

# 
# Inputs: 
# BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs.shp
# DataSummary_LAZ_complete_250rts_boundingbox.csv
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

# Height filtering
filter_height = function(las)
{
  if (is(las, "LAS"))
  {
    # filter points: outliers & witheld points 
    las<- filter_poi(las, Z >= -20 & Z<117 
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

# Set functions for LiDAR metric calculations 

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
ForestInventory <- function(p){
  q <- TempList(p)%>%ForestCount()
  return(q)}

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
       simpson = vegan::diversity(c(temp$Understory, temp$Midstory, temp$SubCanopy, temp$Canopy), index = "simpson") , # Simpson Diversity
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
# metrics <- pixel_metrics(LAScatalog, .stdmetrics, 10) # calculate standard metrics
# plot(metrics, col = height.colors(50))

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
# Mission_list <- unique(Full_LAZ_filter[c("RTENO", "Mission")]) # OLD
Mission_list <- Full_LAZ_filter%>%distinct(RTENO,Mission, .keep_all= TRUE)%>%select(RTENO, StartDate, EndDate, Mission )
new_col <- str_replace(Mission_list$Mission, "(?=_LAS)[^&]*", "") #drop string from Mission names
Mission_list$Mission <- new_col # replace old Mission column with updated one. 

###############################################################################
# LEAF ON VS LEAF OFF TEST ----------------------------------------------------
# Create list of routes
RTENOs <- c(6079, 14013, 14185, 14418, 50033, 85319, 89080) # 14420

# Create Output objects 
VolumeOutput <- data.frame(RTENO=NA, Mission=NA, Vox_label=NA, Raster_label=NA, UndSum=NA, MidSum=NA, SubSum=NA, CanSum=NA )

# Set up parallel processing for LiDAR ---------------------------------------
plan(multicore, workers=availableCores()) # not on windows or RStudio sessions (SET TO ONE LESS ON PERSONAL MACHINE)

# Set number of threads ()
# 0 means to utilize all CPU available.
set_lidr_threads(0) # For nested parallelism 

# Loop through each route to process LiDAR Data --------------------------------
for(i in 1:length(RTENOs) ){ 
  # Diagnostic Text (not needed except for troubleshooting)
  print(paste0("Start of RTENO_", RTENOs[i], " Analysis") )
  # Create Output objects 
  VolumeOutput_RTE <- data.frame(RTENO=NA, Mission=NA, Vox_label=NA, Raster_label=NA, UndSum=NA, MidSum=NA, SubSum=NA, CanSum=NA )
  # for(i in 1:1){ # TESTING ONLY 
  dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/")) # Not necessary if data is in same folder
  # Read in all files in RAW_LAZ folder (mixed mission)
  
  Raw_LAZ_WD <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/Raw_LAZ/") # original
  
  # Create list of files in directory 
  list_RAW_LAZ <- list.files(Raw_LAZ_WD)
  # length(list_RAW_LAZ)
  
  # Create list of missions for each route -------------------------------------
  Mission_list_RTE <- Mission_list%>%filter(RTENO==RTENOs[i])%>%select(Mission)%>%as.list()
  Mission_list_RTE <- Mission_list_RTE$Mission
  
  # loop through possible years ------------------------------------------------
  for (k in 1:length(Mission_list_RTE) ){
    # filter by Mission
    try <- str_subset(list_RAW_LAZ, paste0("_", Mission_list_RTE[k]) ) # LAZ_download_list4
    # length(try)
    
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
      
      # Extract LAZ units  -----------------------------------------------------------
      # patternUNITs <- "(?<=LENGTHUNIT\\[\")[^s]*?(?=\",1)" # ignore.case=TRUE, perl=TRUE
      patternUNITs <- "(?<=LENGTHUNIT\\[\\\")[^&]*?(?=\")" # ignore.case=TRUE, perl=TRUE
      
      test <- st_crs(LAScatalog)%>%as.vector()
      test <- test$wkt
      rt_units <- str_extract_all(test, patternUNITs)
      rt_units <- rt_units[[1]] # simplify file format (convenient>necessary)
      rt_units <-rt_units[-1] # remove the first one, which is the same for all and will cause false TRUEs in the next if statement 
      
      # Only proceed if units are in METERS (use both english and british spellings)
      if( any(str_detect(rt_units, fixed("meter", ignore_case = T))) | any(str_detect(rt_units, fixed("metre", ignore_case = T))) ){ 
        
        # Reproject single route to clip LAS catalog
        rt_single <- terra::subset(BBS_reproject, BBS_reproject$RTENO == RTENOs[i]) # extract single sf route
        rt_single_reproject <- sf::st_transform(rt_single, st_crs(LAScatalog)) # make route the same projection as LAScatalog
        
        # Use the reprojected route to select only the tiles with spatial overlap to the route. 
        LAScatalog <- catalog_intersect(
          LAScatalog,
          rt_single_reproject
        )
        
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
        
        # Filter Extreme Values ------------------------------------------------
        LAScatalog <- readLAScatalog(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/normLiDAR/", Mission_list_RTE[k], "/"))
        dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/")) 
        if(file.exists(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/", Mission_list_RTE[k], "/") )==F ){
          dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/", Mission_list_RTE[k], "/")) 
          
          opt_output_files(LAScatalog) <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/", Mission_list_RTE[k], "/Route_", RTENOs[i],"{XLEFT}_","{YBOTTOM}_","{XRIGHT}_", "{YTOP}_","2_5m_vox")
          opt_laz_compression(LAScatalog) = TRUE # makes the output a laz file not a las file (smaller file size!)
          #opt_chunk_size(LAScatalog) <- 500 # Processing chunks of 500 x 500
          #opt_chunk_buffer(LAScatalog) <- 50 # Default is 30m 
          #opt_chunk_size(LAScatalog) <- 250 # Processing chunks of 250 x 250
          opt_chunk_buffer(LAScatalog) <- 30 # Default is 30m 
          # WARNING: opt_stop_early used to avoid loops breaking BUT might result in missing tiles/holes in output!! (adjust as needed)
          opt_stop_early(LAScatalog) <- FALSE
          # opt_progress(LAScatalog) <- FALSE # Turn off loading bar progress/tile output progress
          
          # voxelize
          sans <- filter_height(LAScatalog)# Remove extreme high and low points 
        } # End of if statement: voxelization step
        
        # Voxelize LiDAR -------------------------------------------------------------
        LAScatalog <- readLAScatalog(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/sansOutlierLiDAR/", Mission_list_RTE[k], "/"))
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
        rt_single_reproject <- sf::st_transform(rt_single, st_crs(metrics)) # make route the same projection as LAScatalog
        # Create clipped metrics 
        Route_RasterMetrics <- terra::mask(metrics, rt_single_reproject)
        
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
        fp_simpson <- paste0( main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/",RTENOs[i], "_",Mission_list_RTE[k], "_Vox_","2_5", "_Rast", "_5m","_simpson.tif")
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
        terra::writeRaster(Route_RasterMetrics$simpson, fp_simpson, overwrite=F)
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
      } # End of if statement: meters vs feet
    } # End of if statement: for single mission 
  } # end of for loop (k): loop through Mission_list_RTE
  # Export Route Specific Volume Comparisons
  write.csv(VolumeOutput_RTE, paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/rasterLiDAR/","LeafOnLeafOff_VolumeOutput_RTENO_", RTENOs[i],"_Vox_","2_5", "_Rast", "_5m",".csv"))
} # end of for loop (i): loop through RTENOs
write.csv(VolumeOutput, paste0(main_wd,"LeafOnLeafOff_VolumeOutput","_Vox_","2_5", "_Rast", "_5m",".csv"))


