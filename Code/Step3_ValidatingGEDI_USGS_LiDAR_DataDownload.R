################################################################################
# Paper Title: Validating the Use of GEDI-Derived Habitat Structure in Biodiversity Studies
# 
# Step 3: Downloading LAZ Files on Supercomputer 
# R Version: 4.4.0

#
# Input: LAZ metadata with overlap for BBS routes filtered by year (>2016) 
# Output: LAZ files
#
################################################################################
# Steps:
# Read in list of LAZ files
# Filter and clean list of Routes as needed. 
# Loop through each route
# Select route list of LAZ files
# Download LAZ files in parallel using "foreach"/curldownload 

################################################################################
# Load packages ----------------------------------------------------------------
library(stringr)
library(dplyr)
library(curl) 

# parallel processing
library(foreach)
library(doParallel)

##############################################################################
# Load in files and set WD path ------------------------------------------------
# Supercomputer
main_wd <- "data/"

# Read in list of LAZ files to download 
# Full list (filter by year)
Full_LAZ <- read.csv(paste0(main_wd,"DataSummary_LAZ_complete_250rts_boundingbox.csv"))
Full_LAZ <- Full_LAZ%>%select(2,7:17)%>%unique() #Fix columns and duplicates

Full_LAZ <- Full_LAZ%>%
  droplevels()%>% # remove data hierarchy (just in case)
  filter(StartDate > '2015-12-31')%>% # filter by year
  distinct(RTENO,LAZ_name, .keep_all= TRUE) # because some are crosslisted

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# These next steps are just to clean up data as you go if there are issues with USGS Data
# Ignore/comment out as needed
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

# Cleaned list
cleaned_LAZ_good <- read.csv( paste0(main_wd,"DataSummary_LAZ_cleaned_LAZ_good_boundingbox_QGISOverlap.csv") )
cleaned_LAZ_good <- cleaned_LAZ_good%>%select(2:13)%>%unique() #Fix columns and duplicates
# unique(cleaned_LAZ_good$RTENO) # 85319, 89080

# IN CASE SCRIPT FAILS DUE TO TIME OR SERVER ERROR # # # # #
# Files to remove from one list
Full_LAZ_RTENOs <- unique(Full_LAZ$RTENO)

# Remove from Full_LAZ: list of cleaned LAZ list, CT routes, and however many routes currently run in order (50)
removal_list_Full <- c(unique(cleaned_LAZ_good$RTENO), 87005, 87006, 87007, 87012, Full_LAZ_RTENOs[1:50])%>%unique() # list of routes to remove from full list

### ADDED for getting additional Mission data for specific routes 
removal_list_Full <- removal_list_Full[removal_list_Full != 85319]
removal_list_Full <- removal_list_Full[removal_list_Full != 89080]

removal_list_Full <- removal_list_Full[removal_list_Full != 50033]
removal_list_Full <- removal_list_Full[removal_list_Full != 72126]
removal_list_Full <- removal_list_Full[removal_list_Full != 72127]
###

blah <- Full_LAZ%>%filter(!RTENO %in% removal_list_Full) # filtered Full list. The rest to come from cleaned list

# Remove from cleaned list: CT routes, and however many routes currently run in order (50)
# removal_list_cleaned <- c(Full_LAZ_RTENOs[1:50],87005, 87006, 87007, 87012)%>%unique() # Original 
###
removal_list_cleaned <- c(Full_LAZ_RTENOs[1:50],87005, 87006, 87007, 87012, 85319, 89080, 50033, 72127, 72126)%>%unique() # ADDED 
###
blah2 <- cleaned_LAZ_good%>%filter(!RTENO %in% removal_list_cleaned)

# Create a list of remaining LAZ files to be downloaded
RemainingLAZ <- rbind(blah, blah2)

### 
# test <- RemainingLAZ%>%filter(RTENO==72127)
# unique(test$Mission)
# Remove missions already downloaded/not needed 
MissionsToRemove <- c("WA_Mount_Adams_LiDAR_2016_D16", "UT_FEMA_FS_FlamingGorge_2020_B20", "UT_StatewideSouth_2020_A20", "MN_LakeCounty_2018_C20", "PA_South_Central_2017_D17")
RemainingLAZ <- RemainingLAZ%>%filter(!Mission %in% MissionsToRemove)
###
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #



# select which list for download 
# LAZ_download_list <- cleaned_LAZ_good # filtered list
LAZ_download_list <- Full_LAZ

# For Interrupted downloading 
# LAZ_download_list <- RemainingLAZ

##############################################################################
# Download LIDAR DATA --------------------------------------------------------

# Create list of routes
RTENOs <- unique(LAZ_download_list$RTENO)
# RTENOs <- c(14013, 14185, 14418, 14420)
# RTENOs <- RTENOs[118:196] # Remove those already downloaded (ad needed). UPDATE as data is downloaded. 
# RTENOs <- 7027 # Missing
# RTENOs <- c(85319, 89080, 72126, 72127, 50033) # LeafOnLeafOff additional routes 

# Create clusters for parallel processing
# How many cores does your CPU have
n_cores <- detectCores()

# Register cluster
cluster <- makeCluster(n_cores) # ok to do on supercomputer. DON't do this on a local machine (Always use at least one less than total number)
registerDoParallel(cluster)

# Counter
LAZ_counter <- NA

# Loop through each route to download data. ------------------------------------
for(i in 1:length(RTENOs)){
  #for(i in 37:length(RTENOs)){
  #for(i in 100:100 ){
  # Save LAZ file to route directory--------------------------------------------
  # Create filepath for saving LAZ files
  dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/")) 
  dir.create(paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/Raw_LAZ/")) 
  
  # Create List of all LAZ files to download per route -------------------------
  # Create filepath for export
  #wd_rt <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/") # route file path
  
  # Get a list of all LAZ files per route 
  LAZList_rt <- LAZ_download_list%>%filter(RTENO==RTENOs[i])
  
  # Create a list of all LAZ download URLs 
  LAZList_URL_rt <-LAZList_rt$LAZ_Url # unique added just in case filtering steps were incomplete
  
  # Set number of LAZ files to process -----------------------------------------
  foreach(m=1:length(LAZList_URL_rt),
          .packages=c('stringr','dplyr','curl'),
          .combine=rbind )%dopar% {
            
            # Start of second loop -------------------------------------------
            # Create filepath to export laz file 
            wd_laz <- paste0(main_wd,"RTENO_",RTENOs[i],"_USGS_LiDAR/Raw_LAZ/",
                             LAZList_rt$LAZ_name[m], # insert name of LAZ file
                             #gsub("[.].+$", "", basename(list_laz_FULL[m])), # OLD
                             ".laz" )
            
            # Download LAZ file to directory ---------------------------------------
            curl_download(LAZList_URL_rt[m], wd_laz) 
            # curl_fetch_disk()
            # multi_download(LAZList_URL_rt[m], wd_laz)
          } # end of foreach loops 
  
  # print(paste0("Done! Downloaded ", length(LAZList_URL_rt), " LAZ in Route ", RTENOs[i], ": ", i, " in ", length(RTENOs), " routes"))
  LAZ_counter[i] <- paste0("Done! Downloaded ", length(LAZList_URL_rt), " LAZ in Route ", RTENOs[i], ": ", i, " in ", length(RTENOs), " routes")
  write.csv(LAZ_counter, paste0(main_wd, "LAZ_counter.csv"))
}


################################################################################
# CT Data download
#  RTENOs_B <- c(87005, 87006, 87007, 87012)
#  
#  # loop through the CT routes 
#  for(i in 1:length(RTENOs_B)){
#    # Create export directories 
#    dir.create(paste0(main_wd,"RTENO_",RTENOs_B[i],"_USGS_LiDAR/")) 
#    dir.create(paste0(main_wd,"RTENO_",RTENOs_B[i],"_USGS_LiDAR/Raw_LAZ/")) 
#    
#    # Read in tiles and create list of file names to download 
#    # CT_tiles <- read.csv(paste0(main_wd,"/RTENO_",RTENOs_B[i],"_USGS_LiDAR/LiDAR_CTRiverTiles_RTENO_",RTENOs_B[i],".csv"))
#    CT_tiles <- read.csv(paste0(main_wd,"LiDAR_CTRiverTiles_RTENO_",RTENOs_B[i],".csv"))
#    
#    CT_tiles <- CT_tiles$Name # Just Grab the tile names
#    
#    # Reset each run through 
#    LAZList_URL_rtB <- NA
#    
#    # Create list of download URLs 
#    for(j in 1:length(CT_tiles)){
#      LAZList_URL_rtB[j] <- paste0("https://rockyweb.usgs.gov/vdelivery/Datasets/Staged/Elevation/LPC/Projects/USGS_LPC_VT_Connecticut_River_2016_LAS_2018/LAZ/USGS_LPC_VT_Connecticut_River_2016_",CT_tiles[j],"_LAS_2018.laz")
#    }
#    
#    foreach(m=1:length(LAZList_URL_rtB),
#            .packages=c('stringr','dplyr','curl'),
#            .combine=rbind )%dopar% {
#              
#              # Start of second loop -------------------------------------------
#              # Create filepath to export laz file 
#              wd_laz <- paste0(main_wd,"RTENO_",RTENOs_B[i],"_USGS_LiDAR/Raw_LAZ/",
#                               "29178_ConnecticutRiverVT_Tile_",
#                               CT_tiles[m], # insert name of LAZ file
#                               #gsub("[.].+$", "", basename(list_laz_FULL[m])), # OLD
#                               ".laz" )
#              
#              # Download LAZ file to directory ---------------------------------------
#              curl_download(LAZList_URL_rtB[m], wd_laz) 
#              
#            } # end of foreach loops 
#    LAZ_counter[i] <- paste0("Done! Downloaded ", length(LAZList_URL_rtB), " LAZ in Route ", RTENOs_B[i], ": ", i, " in ", length(RTENOs_B), " routes")
#    write.csv(LAZ_counter, paste0(main_wd, "LAZ_counter.csv"))
#  }
#  
#  # Don't forget to stop the cluster
#  stopCluster(cl = cluster)






