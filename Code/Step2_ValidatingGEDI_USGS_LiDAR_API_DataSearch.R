################################################################################
# Paper Title: Validating the Use of GEDI-Derived Habitat Structure in Biodiversity Studies
# 
# Step 2: Downloading LAZ Metadata
# R Version: 4.4.0

#
# Input: BBS routes with 50% more forest cover, 4 years of data after 2016, and overlap with LiDAR 
# Output: LAZ metadata with overlap for BBS routes filtered by year (>2016) 
#
################################################################################
# Steps:

# Load in shapefile made up of multiple routes. 
# Loop through one route at a time
# Create grids for a single route 
# Loop through each grid-cell bounding box to search for LAZ files
# Create list of LAZ files and quality filter data. 

################################################################################
# Load packages ----------------------------------------------------------------
library(terra) 
library(tidyterra) 
library(sf) 
library(ggplot2) 

library(stringr)
library(dplyr)
library(curl) 
library(lidR) 
library(rvest)
library(sbtools)

################################################################################
# Load Data --------------------------------------------------------------------

# New filtered shapefile (complete list of candidate BBS routes)
BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs <- st_read("./Data/BBS/BBS_routes/BBS_routes_forested/BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs.shp") 
BBS_reproject <- st_transform(BBS_routes_1kmBuffer_forest_LiDARMatch_4yrs, crs="EPSG:4326") # Convert to lat long
#plot(BBS_reproject$geometry)

################################################################################
# Step 1: Create Objects for Loop ----------------------------------------------

# Export directory: Local
main_wd <- "/Users/Author/Documents/Documents/PhD/Chapter2/Data/LiDAR/BBS_Route_LiDAR/" 

# list of all routes
RTENOs <- BBS_reproject$RTENO 
# TESTING 
# RTENOs <- 2016

# Save file for all metadata
DataSummary_LAZ <- c(RTENO=NA, 
                     xmin=NA, 
                     ymin=NA, 
                     xmax=NA, 
                     ymax=NA, 
                     LAZ_name=NA, 
                     LAZ_Url=NA, 
                     vendorMetaUrl=NA, 
                     LAZ_minX=NA, 
                     LAZ_minY=NA, 
                     LAZ_maxX=NA, 
                     LAZ_maxY=NA, 
                     # GRID_ID=NA,
                     StartDate=NA,
                     EndDate=NA,
                     Citation=NA,
                     Mission=NA # Added in Route_MetaData4
) 

# Save metadata for all metadata, including those LiDAR data not downloaded
DataSummary_LAZ_complete <- c(RTENO=NA, 
                              xmin=NA, 
                              ymin=NA, 
                              xmax=NA, 
                              ymax=NA, 
                              LAZ_name=NA, 
                              LAZ_Url=NA, 
                              vendorMetaUrl=NA, 
                              LAZ_minX=NA, 
                              LAZ_minY=NA, 
                              LAZ_maxX=NA, 
                              LAZ_maxY=NA, 
                              # GRID_ID=NA,
                              StartDate=NA,
                              EndDate=NA,
                              Citation=NA,
                              Mission=NA
) 

# Timer objects (for troubleshooting purposes mainly)
# Timer_liDAR <- NULL
# Timer_Meta <- NULL

################################################################################
# DOWNLOAD LiDAR METADATA ------------------------------------------------------
################################################################################
# Loop Through Each BBS Route --------------------------------------------------
for(i in 1:length(RTENOs)){
  #for(i in 201:250){ # TESTING ONLY 
  # Create save file for each BBS route ----------------------------------------
  dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR")) 
  
  # Extract single route -----
  rt_single <- subset(BBS_reproject, BBS_reproject$RTENO == RTENOs[i]) # extract single sf route
  # plot(rt_single$geometry)
  # st_bbox(rt_single) # Get bounding box for single route
  
  # Create Grid for one route ----
  # Grids are needed because if a route is too large, the API request will max out before ALL laz files are found. 
  rt_single_grid = st_make_grid(rt_single, what = "polygons", square = TRUE)
  # plot(rt_single_grid)
  
  # TEST: Subset Grid to match route
  intersections_index <- st_intersects(rt_single, rt_single_grid, sparse = F) # code T/F for overlap
  intersected_grid <- rt_single_grid[intersections_index, ] # Keep only overlapping tiles (T)
  # To sf and add grid ID
  rt_single_grid_sf = st_sf(intersected_grid) %>%
    mutate(grid_id = 1:length(lengths(intersected_grid))) # add grid ID
  # Create list of GRID IDs for for-loop 
  GRIDIDs <- rt_single_grid_sf$grid_id
  
  #  plot(st_geometry(rt_single), 
  #       #col = sf.colors(12, categorical = TRUE), 
  #       #border = 'grey', 
  #       axes = TRUE)
  #  plot(st_geometry(rt_single_grid), pch = 3, 
  #       #col = 'red', 
  #       add = TRUE)
  #  plot(st_geometry(intersected_grid),
  #       col = 'red', 
  #       add = TRUE)
  # 
  ### 
  
  #  Original: GRIDIDS not in order this way (still works)
  #  # To sf and add grid ID
  #  rt_single_grid_sf = st_sf(rt_single_grid) %>%
  #    # add grid ID
  #   mutate(grid_id = 1:length(lengths(rt_single_grid)))
  # # filter grid based on spatial overlap with route
  #  rt_single_grid_sf_B <- st_filter(rt_single_grid_sf,  rt_single)
  # # Create list of GRID IDs for for loop 
  #  GRIDIDs <- rt_single_grid_sf_B$grid_id
  
  # Create an empty Data file for each route to save MetaData ------------------
  Route_MetaData <- c(RTENO=NA, 
                      xmin=NA, 
                      ymin=NA, 
                      xmax=NA, 
                      ymax=NA, 
                      LAZ_name=NA, 
                      LAZ_Url=NA, 
                      vendorMetaUrl=NA, 
                      LAZ_minX=NA, 
                      LAZ_minY=NA, 
                      LAZ_maxX=NA, 
                      LAZ_maxY=NA, 
                      # GRID_ID=NA,
                      StartDate=NA,
                      EndDate=NA,
                      Citation=NA,
                      Mission=NA
  )
  
  ##############################################################################
  # LOOP #2: Loop through each GRID ID to generate API URLs  -------------------
  for(k in 1:length(GRIDIDs)){
    # Loop through to extract each grid cell and it's bounding box
    #rt_single_grid_sf_C = filter(rt_single_grid_sf_B, grid_id ==GRIDIDs[k] ) # original 
    # BBS_extent <- st_bbox(rt_single_grid_sf_C) # bounding box of single grid cell. 
    rt_single_grid_sf_B = filter(rt_single_grid_sf, grid_id ==GRIDIDs[k] )
    BBS_extent <- st_bbox(rt_single_grid_sf_B) # bounding box of single grid cell. 
    
    # For testing purposes: Create bounding box for a single route 
    # BBS_extent <- st_bbox(rt_single)
    
    # Extract bounding box [USGS URL format:xMin,yMin,xMax,yMax] -----------------
    BBS_extent_bbox <- c(BBS_extent[1], BBS_extent[2], BBS_extent[3], BBS_extent[4]) # Summary of BBS Extent
    
    # Create a URL to search for LAZ files based on spatial overlap --------------
    # Max appears to be 1000 for USGS, but set as higher just in case. 
    # Start date: 2015-01-01
    temp <- paste0("https://tnmaccess.nationalmap.gov/api/v1/products?bbox=",
                   BBS_extent[1],",", # xMin
                   BBS_extent[2],",", # yMin
                   BBS_extent[3],",", # xMax
                   BBS_extent[4],",", # yMax
                   "%20&datasets=Lidar%20Point%20Cloud%20(LPC)&prodFormats=LAS,LAZ&",
                   "start=2015-01-01&max=4000") # Adjust start and max number as needed. 
    
    # Download list of LAZ URLs from USGS ----------------------------------------
    req <- curl_fetch_memory(temp) # Downloads data from temp url
    #temp2 <- jsonlite::prettify(rawToChar(req$content)) # converts downloaded data into actual text data. 
    temp2 <- rawToChar(req$content) # converts downloaded data into actual text data.
    
    # Extract all metadata files -------------------------------------------------
    patternB <- "(?<=\"vendorMetaUrl\": \")https\\:[^{]*?(?=\")" # perl=TRUE
    list_meta <- str_extract_all(temp2,  patternB ) # pull all URLs
    list_meta <- list_meta[[1]] # simplify file format (convenient>necessary)
    
    # Extract all laz URLs--------------------------------------------------------
    pattern <- "(?<=\"LAZ\": \")https\\:[^{]*?\\.laz" # perl=TRUE"
    list_laz <- str_extract_all(temp2,  pattern ) # pull all URLs
    list_laz <- list_laz[[1]] # simplify file format (convenient>necessary)
    
    # Extract LAZ Metadata and LAZ bounding box coordinates ----------------------
    pattern_minX <- "(?<=\"minX\": )[^s]*?(?=,)"
    list_minX <- str_extract_all(temp2, pattern_minX)
    list_minX <- list_minX[[1]] # simplify file format (convenient>necessary)
    
    pattern_minY <- "(?<=\"minY\": )[^s]*?(?=,)"
    list_minY <- str_extract_all(temp2, pattern_minY)
    list_minY <- list_minY[[1]] # simplify file format (convenient>necessary)
    
    pattern_maxX <- "(?<=\"maxX\": )[^s]*?(?=,)"
    list_maxX <- str_extract_all(temp2, pattern_maxX)
    list_maxX <- list_maxX[[1]] # simplify file format (convenient>necessary)
    
    pattern_maxY <- "(?<=\"maxY\": )[^}]*?(?=\\})"
    list_maxY <- str_extract_all(temp2, pattern_maxY)
    list_maxY <- list_maxY[[1]] # simplify file format (convenient>necessary)
    list_maxY = gsub("\n            ","",list_maxY,fixed=T) # Fix Weird Formatting for just this one
    
    ##############################################################################
    # LOOP #3: Save laz metadata  ------------------------------------------------
    if (length(list_laz)>1) { # if there is lidar data present
      # In Progress ------------------------------------------------------------------
      # Extract LAZ specific Metadata from LAZ Metadata URL -------------------
      # This URL contains dates and full project names 
      # temp2 contains the LAZ metadata URLS (metaURL should match length of list_laz)
      # meta_pattern <- "(?<=\"metaUrl\": \")[^}]*?(?=\",)" # perl=TRUE
      # metaURL <- str_extract_all(temp2, meta_pattern) # extract MetaURLs for each LAZ file
      # metaURL<- metaURL[[1]] # contains a list of ALL metadata URLs for each LAZ file in each grid cell
      
      # Get sourceIds to query ScienceBase in the for loop 
      sourceId_pattern <- "(?<=\"sourceId\": \")[^}]*?(?=\",)" # perl=TRUE
      sourceId <- str_extract_all(temp2, sourceId_pattern) # extract scienceBase IDS for each LAZ file
      sourceId<- sourceId[[1]]
      
      for(j in 1:length(list_laz)){ # For each lidar tile 
        #for(j in 129:length(list_laz)){ # IF USGS FAILS PART WAY THROUGH: RERUN LOOP FROM FAILURE POINT
        
        # Download with sciencebase R package ------------------------
        LAZ_MetaData = item_get(sourceId[j]) # index
        #LAZ_MetaData = item_get("5d71260ee4b0c4f70cfd35c2") # index
        #LAZ_MetaData$link
        
        # Get dates 
        LAZ_MetaData_dates <- LAZ_MetaData$dates
        
        begdate <- LAZ_MetaData_dates[[2]]
        list_begdate <- begdate$dateString
        
        enddate <- LAZ_MetaData_dates[[3]]
        list_enddate <- enddate$dateString
        
        # Get Citation
        list_Citation <- LAZ_MetaData$citation
        
        # Get URL (Option 2)
        # list_LAZ_URL <- LAZ_MetaData$webLinks
        # list_LAZ_URL <- list_LAZ_URL[[7]]
        # list_LAZ_URL <- list_LAZ_URL$uri
        
        # Get Mission Name
        list_Mission <- list_laz[j] # list_LAZ_URL
        Mission_naming_pattern <- "(?<=Projects/)[^}]*?(?=(?i)/LAZ)" # perl=TRUE 
        list_Mission2 <- str_extract_all(list_Mission, Mission_naming_pattern)%>% unlist(recursive=FALSE)
        list_Mission2 <- gsub("\\/.*", "",list_Mission2)
        
        # Combine Data for reference -------------------------------------------------
        Data_row <- c(RTENO=RTENOs[i], 
                      BBS_extent_bbox, #xmin, xmax, ymin, ymax # NOTE: This is the Grid extent 
                      LAZ_name=gsub("[.].+$", "", basename(list_laz[j])), 
                      LAZ_Url=list_laz[j], # list_LAZ_URL,
                      vendorMetaUrl=list_meta[j], 
                      LAZ_minX=list_minX[j], 
                      LAZ_minY=list_minY[j],
                      LAZ_maxX=list_maxX[j],
                      LAZ_maxY=list_maxY[j], 
                      # GRID_ID=GRIDIDs[k],
                      StartDate=list_begdate,
                      EndDate=list_enddate,
                      Citation=list_Citation,
                      Mission=list_Mission2
        ) # RTENO and BBS_extent_bbox index separately from the rest. GRIDID is only k index
        
        # Add Data row to route file -------------------------------------------------
        # Grid_MetaData<- rbind(Grid_MetaData, Data_row) # Combine Data
        Route_MetaData <- rbind(Route_MetaData, Data_row)
        
        # View(Route_MetaData)
        
        # IF THE USGS SERVER FAILS/RESTRICTS IP ADDRESS, use the following to save your temporary progress
        # wd_metadata_inprogress <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/LiDAR_MetaData_RTENO_",RTENOs[i], "_InProgress_",j-1,"_completed_outof_",length(list_laz),".csv" )
        #write.csv(Route_MetaData, wd_metadata_inprogress) # Export Route Specific Metadata 
        
        # Keep Count -----------------------------------------------------------------
        print(paste0(gsub("[.].+$", "", basename(list_laz[j])),":    " ,j, " LAZ out of ", length(list_laz), 
                     #"  : for ", k, " in ", length(GRIDIDs), " grids", 
                     "  : for ", i, " in ",length(RTENOs)," routes"))
        
        
      } # End of loop #3 (LAZ Metadata) # IF USGS FAILS PART WAY THROUGH: RERUN LOOP FROM FAILURE POINT
      
    } else { # if there isn't lidar data present
      #
      # Combine Data for reference -------------------------------------------------
      Data_row <- c(RTENO=RTENOs[i], 
                    BBS_extent_bbox, # Currently GRID bbox extent
                    LAZ_name=NA, 
                    LAZ_Url=NA, 
                    vendorMetaUrl=NA, 
                    LAZ_minX=NA, 
                    LAZ_minY=NA,
                    LAZ_maxX=NA,
                    LAZ_maxY=NA, 
                    # GRID_ID=GRIDIDs[k],
                    StartDate=NA,
                    EndDate=NA,
                    Citation=NA,
                    Mission=NA
      )
      
      # Add Data row to route file -------------------------------------------------
      # Grid_MetaData<- rbind(Grid_MetaData, Data_row) # Combine Data
      Route_MetaData <- rbind(Route_MetaData, Data_row)
      
      # Keep Count ---------------------------------------------------------------
      print( paste0("NO LAZ for Route ",RTENOs[i],
                    ":  ", k, " in ", length(GRIDIDs)," grids ",
                    "  : for ", i, " in ",length(RTENOs)," routes"))
      
    } # end of 1st if/else statement
    
    # Save Route Metadata for export----------------------------------------------
    # Route_MetaData <- rbind(Route_MetaData, Grid_MetaData)
    
  } # end of for loop #2 (GRIDIDs)
  
  # Save route specific metadata------------------------------------------------
  # Quick Data Cleaning 
  
  #Route_MetaData2 <- Route_MetaData[complete.cases(Route_MetaData),] # Remove NAs # TEST WITHOUT
  #Route_MetaData2 <- as.data.frame(Route_MetaData2) # Create data frame
  
  Route_MetaData2 <- as.data.frame(Route_MetaData) # Create data frame
  rownames(Route_MetaData2) <- NULL # Remove row names
  
  # Process Data Table  --------------------------------------------------------
  # Remove duplicated LAZ files
  Route_MetaData3 <- Route_MetaData2[!duplicated(Route_MetaData2$LAZ_Url), ]#%>% filter(StartDate > '2016-01-01') # WRONG? 
  Route_MetaData3 <- unique(Route_MetaData3[!is.na(Route_MetaData3$RTENO),]) # filter NAs RTENO and duplicated rows. 
  
  # Filter by Date: (2016 and later)??
  # This is a necessary step because the lidar search feature ANNOYINGLY indexes by date added to USGS NOT date sampled
  # Leave out filtering for now.... Filter by date down below. If not here, then in preprocessing for LiDAR download.
  
  # Create a list of all LAZ missions in each route 
  naming_pattern <- "(?<=Projects/)[^}]*?(?=(?i)/LAZ)" # perl=TRUE 
  list_LAZ_mission <- str_extract_all(Route_MetaData3$LAZ_Url, naming_pattern)%>% unlist(recursive=FALSE)
  list_LAZ_mission <- gsub("\\/.*", "",list_LAZ_mission)
  
  # OUT OF DATE: Put mission code per row   
  #   # Add mission name to datafile 
  #   Route_MetaData4 <- cbind(Route_MetaData3, Mission=list_LAZ_mission) # ISSUE with i=50 (mismatch in length)
  
  # Make a list of the different mission names (might only have 1)  
  list_LAZ_mission_names <- unique(gsub("\\/.*", "",list_LAZ_mission))
  
  # Filter out mismatched mission LiDAR: from multiple years/missions for same location
  # If there is more than one LAZ mission in the data, filter out all but most recent mission. 
  if(length(list_LAZ_mission_names)>1){
    # Get a representative row of each LAZ mission
    temp_df = Route_MetaData3[!duplicated(Route_MetaData3$Mission),] # retains only one row that has the same Mission name
    # Select mission that has the later date
    temp_df<- temp_df %>% filter(StartDate >= max(temp_df$StartDate)) # Now only should have 1 row, with latest date present.
    # filter out all non matching mission data. 
    Route_MetaData4 <- Route_MetaData3%>% filter(Mission == temp_df$Mission) 
    
    # Save Metadata (will only save if there is more than one LAZ mission)
    wd_metadata <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/LiDAR_MetaDataSingleMission_RTENO_",RTENOs[i], ".csv" )
    write.csv(Route_MetaData4, wd_metadata) # Export Route Specific Metadata (filtered by date)
  }
  
  # Save Route-level Metadata --------------------------------------------------
  wd_metadatafull <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/LiDAR_MetaDataFull_RTENO_",RTENOs[i], ".csv" )
  write.csv(Route_MetaData3, wd_metadatafull) # Export Route Specific Metadata (non-filtered by date)
  
  # Aggregate Data for CSV output-----------------------------------------------
  DataSummary_LAZ_complete <- rbind(DataSummary_LAZ_complete, Route_MetaData) # Master List: No filtering
  
  DataSummary_LAZ <- rbind(DataSummary_LAZ, Route_MetaData3) # Combine Data for List of LAZ metadata
  
  
  # Export summary data ----------------------------------------------------------
  # Clean up data
  DataSummary_LAZ2 <- DataSummary_LAZ[!is.na(DataSummary_LAZ$RTENO),] # Remove Fully NA columns
  DataSummary_LAZ2 <- as.data.frame(DataSummary_LAZ2) # Create data frame
  rownames(DataSummary_LAZ2) <- NULL # Remove row names
  
  # Write current summary data file
  write.csv(DataSummary_LAZ2, paste0(main_wd,"DataSummary_LAZ_running.csv"))
  write.csv(DataSummary_LAZ_complete, paste0(main_wd,"DataSummary_LAZ_complete_running.csv"))
  
  # Read file back in if R script crashes part way through to avoid redoing all data download. 
  # DataSummary_LAZ2 <- read.csv( paste0(main_wd,"DataSummary_LAZ_running.csv"))
  # DataSummary_LAZ <- DataSummary_LAZ2[,2:17]
  
  # Print to keep track 
  print( paste0("Route ",RTENOs[i],
                "  DONE!: ", i, " in ",length(RTENOs)," routes"))
} # end of loop 1: Loop through each BBS route

###############################################################################
# Export single mission data summary -------------------------------------------
# DataSummary_LAZ3 <- DataSummary_LAZ[complete.cases(DataSummary_LAZ),] # Remove NAs
# DataSummary_LAZ3 <-DataSummary_LAZ[!is.na(DataSummary_LAZ$RTENO),] # Remove NAs
DataSummary_LAZ3 <- DataSummary_LAZ[complete.cases(DataSummary_LAZ$RTENO),] # Remove NAs

DataSummary_LAZ3 <- as.data.frame(DataSummary_LAZ3) # Create data frame
rownames(DataSummary_LAZ3) <- NULL # Remove row names
#head(DataSummary_LAZ3 )
#tail(DataSummary_LAZ3)
#table(DataSummary_LAZ3$RTENO)
#summary(duplicated(DataSummary_LAZ3)) # Check for duplication
# DataSummary_LAZ3 <- unique(DataSummary_LAZ3) # Remove any duplicated rows 
DataSummary_LAZ3 <- DataSummary_LAZ3[!duplicated(DataSummary_LAZ3), ] # Remove any duplicated rows 

write.csv(DataSummary_LAZ3, paste0(main_wd,"DataSummary_LAZ_cleaned_250rts.csv"))

# Export summary data complete -------------------------------------------------
#DataSummary_LAZ_complete2 <- DataSummary_LAZ_complete[complete.cases(DataSummary_LAZ_complete),] # Remove NAs
#DataSummary_LAZ_complete2 <- as.data.frame(DataSummary_LAZ_complete2) # Create data frame
DataSummary_LAZ_complete2 <- as.data.frame(DataSummary_LAZ_complete) # Create data frame
rownames(DataSummary_LAZ_complete2) <- NULL # Remove row names

DataSummary_LAZ_complete3 <- DataSummary_LAZ_complete2[complete.cases(DataSummary_LAZ_complete2$RTENO),] # Remove NAs
#head(DataSummary_LAZ_complete2 )
#tail(DataSummary_LAZ_complete2)
#View(DataSummary_LAZ_complete2)
#table(as.data.frame(DataSummary_LAZ_complete2)$RTENO)
#summary(duplicated(DataSummary_LAZ_complete2)) # Check for duplication
#DataSummary_LAZ_complete2 <- unique(DataSummary_LAZ_complete2) # Remove any duplicated rows 

write.csv(DataSummary_LAZ_complete3, paste0(main_wd,"DataSummary_LAZ_complete_250rts.csv"))
# DataSummary_LAZ_complete3 <- read.csv( paste0(main_wd,"DataSummary_LAZ_complete_250rts.csv"))
# DataSummary_LAZ_complete3 <- DataSummary_LAZ_complete3[,-1] # eliminate the extra column

##############################################################################
# END OF METADATA AQUISITION ---------------------------------------------------
##############################################################################

# Summarize LiDAR metadata -----------------------------------------------------
# Create bounding box columns
DataSummary_LAZ4 <- DataSummary_LAZ3
DataSummary_LAZ4$wkt=paste0("POLYGON ((", DataSummary_LAZ4$LAZ_maxX, " ", DataSummary_LAZ4$LAZ_minY, ", ", 
                            DataSummary_LAZ4$LAZ_minX, " ", DataSummary_LAZ4$LAZ_minY, ", ", 
                            DataSummary_LAZ4$LAZ_minX, " ", DataSummary_LAZ4$LAZ_maxY, ", ", 
                            DataSummary_LAZ4$LAZ_maxX, " ", DataSummary_LAZ4$LAZ_maxY, ", ", 
                            DataSummary_LAZ4$LAZ_maxX, " ", DataSummary_LAZ4$LAZ_minY, "))")
#write.csv(DataSummary_LAZ4, paste0(main_wd,"DataSummary_LAZ_test_boundingbox.csv"))
write.csv(DataSummary_LAZ4, paste0(main_wd,"DataSummary_LAZ_cleaned_250rts_boundingbox.csv"))

# Create bounding box columns
DataSummary_LAZ_complete4 <- DataSummary_LAZ_complete3
DataSummary_LAZ_complete4$wkt=paste0("POLYGON ((", DataSummary_LAZ_complete4$LAZ_maxX, " ", DataSummary_LAZ_complete4$LAZ_minY, ", ", 
                                     DataSummary_LAZ_complete4$LAZ_minX, " ", DataSummary_LAZ_complete4$LAZ_minY, ", ", 
                                     DataSummary_LAZ_complete4$LAZ_minX, " ", DataSummary_LAZ_complete4$LAZ_maxY, ", ", 
                                     DataSummary_LAZ_complete4$LAZ_maxX, " ", DataSummary_LAZ_complete4$LAZ_maxY, ", ", 
                                     DataSummary_LAZ_complete4$LAZ_maxX, " ", DataSummary_LAZ_complete4$LAZ_minY, "))")

write.csv(DataSummary_LAZ_complete4, paste0(main_wd,"DataSummary_LAZ_complete_250rts_boundingbox.csv"))


################################################################################
# Data clean -------------------------------------------------------------------
# Filter out all legacy and data older than 2016 and remove duplicate rows. 
# test <- DataSummary_LAZ_complete3%>%filter(StartDate > '2015-12-31')%>%droplevels()%>%unique() # Doesn't work because 
test <- DataSummary_LAZ_complete3%>%
  droplevels()%>% # remove data hierarchy (just in case)
  filter(StartDate > '2015-12-31')%>% # filter by year
  select(1,6:16)%>% # remove bad columns (GridIDs not needed anymore)
  #distinct()
  distinct(RTENO,LAZ_name, .keep_all= TRUE) # because some are crosslisted

nrow(test)
length(unique(test$LAZ_name))
summary(duplicated(test$LAZ_name)) # some laz files are repeated (presumably found in multiple routes)
#test
# %>% filter(StartDate >= max(temp_df$StartDate)) # Now only should have 1 row, with latest date present.
# %>% filter(Mission == temp_df$Mission) 

# Filter out all but most recent data for each 
# filteredData <- test %>% group_by(RTENO) %>% 
#   filter(StartDate == max(StartDate)) 

# Create a list of the most recent data Missions. To be used to filter 
test2 <- test %>%
  group_by(RTENO) %>% 
  arrange(StartDate) %>% 
  slice(1)%>% # Get the first row, which when arranged by StartDate, should be the most recent mission per route
  ungroup()%>%
  arrange(RTENO)

# Create list of Mission data to filter LAZ files by. 
Mission_list <- c(test2$Mission,
                  "CA_SantaCruzCounty_2020_A20", 
                  "UT_FEMA_FS_FlamingGorge_2020_B20", 
                  "CO_Southwest_NRCS_2018_D18",
                  "NC_HurricaneFlorence_2020_D20",
                  "MD_Western_2021_D21",
                  "IN_Indiana_Statewide_LiDAR_2017_B17",
                  "MS_Central_Delta_2018_D18")
# At this point, remove any route data you want to exclude as well. 
Mission_list # Remove as needed. 


# Subset rows, keeping only the mission data that is desired. 
test3 <- filter(test,
                Mission %in% Mission_list)
# nrow(test3)
# nrow(test)

# Create list of RTENO to 
RTENOs_B <- unique(test3$RTENO)
output <- NA

# Loop through each route and filter out extra missions (leaving one mission per route)
for(i in 1:length(RTENOs_B)){
  blah <- test3 %>%filter(test3$RTENO == RTENOs_B[i])
  
  if(length(unique(blah$Mission))>1){
    blah <- blah%>%group_by(Mission)%>%
      mutate(size = n())#%>% # Add "size" column
    # Create index of most common mission (hopefully the one we need, but must visually inspect after)
    temp <- max (blah$size)
    blah <- blah%>%
      filter(size == temp)%>% # filter out all but the Mission with the most data available. 
      ungroup()%>%
      as.data.frame()
    blah <- blah[,1:12] # remove newly added "size" column
  }
  
  # IN PROGESS 
  #filter(blah, duplicated(blah$LAZ_minX, blah$LAZ_minY, blah$LAZ_maxX, blah$LAZ_maxY))
  #dx[dx$ID %in% dx$ID[duplicated(dx$ID)],]
  ###
  
  # Add to output after filtering step completed. 
  output <- rbind(output, blah)
}

cleaned_LAZ <- output
nrow(cleaned_LAZ)
length(unique(cleaned_LAZ$LAZ_name))
summary(duplicated(cleaned_LAZ$LAZ_name))

# Export list with Bounding Box data column added. 
cleaned_LAZ$wkt=paste0("POLYGON ((", cleaned_LAZ$LAZ_maxX, " ", cleaned_LAZ$LAZ_minY, ", ", 
                       cleaned_LAZ$LAZ_minX, " ", cleaned_LAZ$LAZ_minY, ", ", 
                       cleaned_LAZ$LAZ_minX, " ", cleaned_LAZ$LAZ_maxY, ", ", 
                       cleaned_LAZ$LAZ_maxX, " ", cleaned_LAZ$LAZ_maxY, ", ", 
                       cleaned_LAZ$LAZ_maxX, " ", cleaned_LAZ$LAZ_minY, "))")

# Export list of laz tiles now that the extra ones have been filtered out
write.csv(cleaned_LAZ, paste0(main_wd,"DataSummary_LAZ_cleaned_LAZ_boundingbox2.csv"))


# IN PROGRESS ------
# Filter out extra tiles that aren't needed in QGIS

###


################################################################################
# main_wd <- "/Users/Author/Documents/Documents/PhD/Chapter2/Data/LiDAR/BBS_Route_LiDAR/" 

# Read in LiDAR tracker Key: Manually entered after visual inspection in QGIS 
LiDAR_Key <- read.csv("./Data/Keys/LiDAR_Availibility_Tracker.csv")
# Create list of dates of the data
temp <- cleaned_LAZ%>%select(RTENO, StartDate, EndDate, Mission)%>%distinct(RTENO, Mission, .keep_all= TRUE)%>%drop_na()

# 
LiDAR_KeyB <-left_join(LiDAR_Key, temp, by = join_by(RTENO))
# write.csv(LiDAR_KeyB, "./Data/Keys/LiDAR_Availibility_Tracker_Dates.csv")

# Filter list based on the three data check columns. 
LiDAR_Key_Good <- LiDAR_KeyB%>%filter(LiDAR=="Y" & Complete=="Y" & Projection=="Y")

nrow(LiDAR_Key_Good) # 169
# LiDAR_Key_Good


# Use the list of good missions to filter laz metadata -------------------------
# Create list of BBS routes with data that doesn't need adjustments
RTENO_good <- LiDAR_Key_Good$RTENO
# Filter list of LAZ files so that only the "good" tiles are left. 
cleaned_LAZ_good <- filter(cleaned_LAZ,RTENO %in% RTENO_good)
# Export list
write.csv(cleaned_LAZ_good, paste0(main_wd,"DataSummary_LAZ_cleaned_LAZ_good_boundingbox.csv"))


# Create summary time plot -----------------------------------------------------
LiDAR_Key_GoodB <- LiDAR_Key_Good
# Format columns 
LiDAR_Key_GoodB$StartDate <- as.Date(LiDAR_Key_GoodB$StartDate, "%Y-%m-%d")
LiDAR_Key_GoodB$EndDate <- as.Date(LiDAR_Key_GoodB$EndDate, "%Y-%m-%d")
LiDAR_Key_GoodB$RTENO <- as.factor(LiDAR_Key_GoodB$RTENO)
LiDAR_Key_GoodB$State <- as.factor(LiDAR_Key_GoodB$State)

# Make a plot of the date ranges by month/year 
p <- ggplot(data=LiDAR_Key_GoodB) + 
  geom_segment(aes(x = StartDate, xend = EndDate, 
                   y = RTENO, yend = RTENO, 
                   colour = State),
               size =1)+
  scale_x_date(date_breaks = "1 month", 
               minor_breaks = NULL, 
               date_labels = "%Y %b")+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0, hjust = 0, size=5)
  )+
  # winter months
  annotate("rect", xmin = as.Date("2016-01-01"), xmax = as.Date("2016-03-15"),
           ymin=0, ymax=Inf, alpha=0.2, fill="red")+
  annotate("rect", xmin = as.Date("2016-12-15"), xmax = as.Date("2017-03-15"),
           ymin=0, ymax=Inf, alpha=0.2, fill="red")+
  annotate("rect", xmin = as.Date("2017-12-15"), xmax = as.Date("2018-03-15"),
           ymin=0, ymax=Inf, alpha=0.2, fill="red")+
  annotate("rect", xmin = as.Date("2018-12-15"), xmax = as.Date("2019-03-15"),
           ymin=0, ymax=Inf, alpha=0.2, fill="red")+
  annotate("rect", xmin = as.Date("2019-12-15"), xmax = as.Date("2020-03-15"),
           ymin=0, ymax=Inf, alpha=0.2, fill="red")+
  annotate("rect", xmin = as.Date("2020-12-15"), xmax = as.Date("2021-03-15"),
           ymin=0, ymax=Inf, alpha=0.2, fill="red")+
  annotate("rect", xmin = as.Date("2021-12-15"), xmax = as.Date("2022-03-15"),
           ymin=0, ymax=Inf, alpha=0.2, fill="red")

p 


#scale_fill_manual(values = c("#00AFBB", "#E7B800", "#FC4E07"))
#scale_colour_manual(values = c("New York" = "#E08214", "New Jersey" = "#E08214", "New Hampshire" = "#336699"))

####-------------------------

# Regular Expression Translation: 
# positive look back: (?<=)
# Match single character not present in data: [^ ], in this case "{" (chosen so as to be guaranteed never to appear in a URL)
# Quantifier: *? match previous token ([^}]) up to unlimited times
# Positive look ahead: (?=), using " as the end of the URL
