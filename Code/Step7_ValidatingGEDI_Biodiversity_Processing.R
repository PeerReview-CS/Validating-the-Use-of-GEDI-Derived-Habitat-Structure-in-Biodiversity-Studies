################################################################################
# Paper Title: Validating the Use of GEDI-Derived Habitat Structure in Biodiversity Studies
# 
# Step 7: Biodiversity Metrics: Generate SpRich, FRichness, sp abundances
# R Version: 4.4.0

#
# Input:
# BBS_forest_lidar_4yrs.csv
# Airborne_metrics.csv
# AOU_Key.csv
# Elton_Birds.csv
# AVONET_Raw_Data.csv
# BBS_StPoint_Locations.csv
# species rangemaps
#
# Output:
# BBS_CompleteBiodiversity_UsableFilter_Routes.csv
# 
################################################################################
# Load packages ----------------------------------------------------------------
library(terra) 
library(tidyterra) 
library(sf) 
library(sp)

library(tidyverse)
library(tidyr)

library(ggplot2)
library(data.table)  

library(phytools)    
library(picante)      
library(hypervolume) 
library(usedist)      
library(vegan)        
library(moments) 
library(ape)
library(funspace)
library(FD)
library(gawdis)


################################################################################
# Load Data --------------------------------------------------------------------
main_wd <- "/Users/Author/Documents/Documents/PhD/Chapter3/"

# Routes/Species counts
df_4yrs <- read.csv(paste0(main_wd,"./Data/BBS/BBS_forest_lidar_4yrs.csv") ) 
head(df_4yrs)

################################################################################
# Average across 4 years to get adjusted estimates of abundance
################################################################################
# FULL ROUTES ------------------------------------------------------------------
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

length(unique(df_4yrs$AOU)) # 380 species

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
for(i in 1:length(RTENO_4yrs) ){ # For each route
  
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
write.csv(BBS_AveAbund_ForestLiDAR4Yrs, "./Data/BBS/BBS_AveAbund_ForestLiDAR4Yrs_SpCollapsed.csv", row.names = F)
# BBS_AveAbund_ForestLiDAR4Yrs <-  read.csv("./Data/BBS/2023_CurratedData/BBS_AveAbund_ForestLiDAR4Yrs.csv")#%>%select(2:13)
# BBS_AveAbund_ForestLiDAR4Yrs <- transform(BBS_AveAbund_ForestLiDAR4Yrs, AOU = as.character(AOU)) # Seems needed if data is reloaded in 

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
df_BBS_AveAbund_ForestLiDAR4Yrs_sp <- dplyr::left_join( BBS_AveAbund_ForestLiDAR4Yrs, AOU_Key_simple, by="AOU")
# filter out non-species level observations (unid means un-identified)
df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel <- df_BBS_AveAbund_ForestLiDAR4Yrs_sp%>% filter(!str_detect(English_Common_Name, regex("unid", ignore_case = TRUE)))

# Export data ----------------------
# This is a list of species at each of the 250 routes (but not the final list where data is available)
write.csv(df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel , paste0(main_wd,"Data/BBS/","df_BBS_AveAbund_Route_ForestLiDAR4Yrs_sp_splevel.csv"), row.names = F)
# length(df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel$RTENO%>%unique()) # 250

# Remove any unusable data -----------------------------------------------------
# df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel <- read.csv( paste0(main_wd,"Data/BBS/","df_BBS_AveAbund_Route_ForestLiDAR4Yrs_sp_splevel.csv"))# %>%select(2:18)

# Read in structure data to select only the routes needed 
Airborne_metrics <- read.csv(paste0(main_wd, "/Data/LiDAR/Metrics/Airborne_metrics.csv"))
RTENOs <- Airborne_metrics$RTENO # 237 

# Routes with data gaps (should be removed): # c(6058,33029,92105)
df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_usable <- df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel%>%filter(RTENO %in% c(RTENOs) ) # This is now your final list of just the 237 routes 
# length(unique(df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel$RTENO)) #250
# length(unique(df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_usable$RTENO)) #237


############################################################################################
# Now that the Route level data is curated, summarize the trait data for species of interest 
############################################################################################
# Create List of all species present across the routes -------------------------
# Create list of the species
BBS_spList <- df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_usable%>%select(English_Common_Name, AOU, Genus, Species, BBS_scientificName=scientificName)%>%distinct()
# length(BBS_spList$English_Common_Name) # 361

# Like before, filter out non-species level observations. 
BBS_spList_splevel <- BBS_spList %>% filter(!str_detect(English_Common_Name, regex("unid", ignore_case = TRUE)))
# length(BBS_spList_splevel$English_Common_Name) # 361 after subspecies collapse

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

# NESTING TRAITS
NESTS <- read.csv("./Nests/A global database of bird nest traits_Yuan Chia/NestTrait_v2.csv") # Site, structure 
NESTS2 <- NESTS%>%select(NEST_scientificName=Scientific_name, 8, 10:23)
# colnames(NESTS2)


# Join data --------------------------------------------------------------------
# test <- left_join(df_BBS_AveAbund_ForestLiDAR4Yrs_sp, Elton2, by="scientificName")
# test2 <- test[!duplicated(test$scientificName ), ]%>%select(c(13:17)) # get a list of only names of the 387 
test <- left_join(BBS_spList_splevel, Elton2, by=join_by("BBS_scientificName"=="Elton_scientificName"))
test <- left_join(test, AVONET2, by=join_by("BBS_scientificName"=="AVONET_scientificName"))
test <- left_join(test, NESTS2, by=join_by("BBS_scientificName"=="NEST_scientificName"))

# test <- left_join(test, NESTS_S1C, by=join_by("BBS_scientificName"=="NEST_scientificName")) # ADD BACK IN IF NEST HEIGHT DATA CAN BE FOUND
View(test)

# write.csv(test, "./Data/BBS/2023_CurratedData/INPROGRESS_BBS_4yrs_SpList_spLevel.csv")
# create list of mismatched species 
test2 <- test[!duplicated(test$BBS_scientificName ), ]%>%select(c(1:5)) # get a list of only names of the 387 
length(test2$English_Common_Name) # 361

# Get a list of the species that have naming issues 
# nrow(test[!complete.cases(test),]) # 87
test3 <- test[!complete.cases(test),]
length(test3$English_Common_Name) # 50 problem species, 44 after collapsing subspecies 
MisNames <- test3$English_Common_Name
MisNames

# Get Missing Names ---------------------------------------
# EXTRA CODE: If you need to check the datasets for individual species by name 

#Elton3[Elton3$Elton_scientificName == "Dryobates villosus",]
#Elton[Elton$English == "Hairy Woodpecker",]

# Unify naming conventions ----------------------------------------------------
setwd("/Users/Author/Documents/Documents/PhD/Chapter3")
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


################################################################################
# Merge datasets ---------------------------------------------------------------
# Now add trait data to species list to get a list of the trait values for the species of interest. 
# Now repeat the same steps from above to make sure there are no longer missing species data. 
traits <- left_join(BBS_spList_splevel, Elton4, by=join_by("BBS_scientificName"=="Elton_scientificName"))
traits <- left_join(traits, AVONET3, by=join_by("BBS_scientificName"=="AVONET_scientificName"))
traits <- left_join(traits, NESTS3, by=join_by("BBS_scientificName"=="NEST_scientificName"))
# View(traits)
nrow(traits[!complete.cases(traits),])

################################################################################
# SIDE QUEST -------------------------------------------------------------------
traitsB <- traits 
# Create plots of nest sites and nest heights to see if there is a relationship between the two (since many nest heights are missing)
traitsB <- traitsB %>%
  mutate(across(31:37, ~ replace(1== 'x', cur_column()))) %>%
  unite(NestSite, 31:37, na.rm = TRUE, remove = TRUE)

lattice::bwplot(NestSite ~ Nest_ht_max , data = traitsB) # boxplot 

# colnames(traitsB)
# KEY:
# "NestSite_ground"      1_0_0_0_0_0_0 
# "NestSite_tree"        0_1_0_0_0_0_0 
# "NestSite_nontree"     0_0_1_0_0_0_0 
# "NestSite_cliff_bank"  0_0_0_1_0_0_0 
# "NestSite_underground" 0_0_0_0_1_0_0 
# "NestSite_waterbody"   0_0_0_0_0_1_0 
# 
# "NestSite_termite_ant" 0_0_0_0_0_0_1

traitsB <- traitsB %>%
  mutate(across(32:38, ~ replace(1== 'x', cur_column()))) %>%
  unite(NestStructure, 32:38, na.rm = TRUE, remove = TRUE)
lattice::bwplot(NestStructure ~ Nest_ht_max , data = traitsB) # boxplot 
# KEY:
# "NestStr_scrape"         1_0_0_0_0_0_0 
# "NestStr_platform"       0_1_0_0_0_0_0 
# "NestStr_cup"            0_0_1_0_0_0_0 
# "NestStr_dome"           0_0_0_1_0_0_0 
# "NestStr_dome_tunnel"    0_0_0_0_1_0_0 
# "NestStr_primary_cavity" 0_0_0_0_0_1_0 
# "NestStr_second_cavity"  0_0_0_0_0_0_1

# END OF SIDE QUEST:
# 

################################################################################
# Double check for missing data (as needed)
traits[!complete.cases(traits),] # View columns with missing data (meaning one or more database has an issue)
summary(duplicated(traits$English_Common_Name)) # All FALSE means no double entries

traitsB <- traits[!complete.cases(traits),] # list of species with missing data
length(traitsB$English_Common_Name) # 0 YAY!!!!!!!
MisNames <- traitsB$English_Common_Name
# MisNames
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

################################################################################
# Save dataframe for future use. 
write.csv(traits, paste0(main_wd, "/Data/BBS/BBS_4Yrs_SpCollapsed_SpListWithTraits_usableRoutes.csv"), row.names = F)
# traits <- read.csv("./Data/BBS/2023_CurratedData/Rt_and_Pt/BBS_4Yrs_SpCollapsed_SpListWithTraits_usableRoutes.csv")

################################################################################
# Now merge trait data with count data -----------------------------------------
################################################################################
# Routes -----------------------------------------------------------------------
traitsC <- traits%>%select(5:44) # Remove redundant columns
# df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_traits <- left_join(df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel, traitsC, by=join_by("scientificName"=="BBS_scientificName"))
df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_usable_traits <- left_join(df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_usable, traitsC, by=join_by("scientificName"=="BBS_scientificName"))
# length(unique(df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_usable_traits$RTENO)) # 249

# Remove nocturnal and pelagic species -----------------------------------------
df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_usable_traits_filter <- df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_usable_traits%>%filter(PelagicSpecialist== 0, Nocturnal==0)
# Test if average abundance and median abundance are correlated
cor(df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_usable_traits_filter$Ave_Abun, df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_usable_traits_filter$Med_Abun)
# 0.9938289 # VERY

# Save dataframe for future use. 
write.csv(df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_usable_traits_filter, "./Data/BBS/BBS_AveAbund_Route_ForestLiDAR4Yrs_sp_splevel_usable_traits_filter.csv", row.names = F)
# df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_usable_traits_filter <- read.csv("./Data/BBS/BBS_AveAbund_Route_ForestLiDAR4Yrs_sp_splevel_usable_traits_filter.csv")

################################################################################
# Calculate Species Richness -----------------------------
df_Route <- df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_usable_traits_filter # Route

# calculate species richness based on number of rows of species present (after having filtered out non-species level)
spRich_Routes_df <- df_Route%>%group_by(RTENO)%>%dplyr::summarize(species.richness = n()) %>%ungroup()%>%as.data.frame()

# Save as CSV for future use. 
write.csv(spRich_Routes_df, paste0(main_wd, "/Data/BBS/Diversity/spRich_Routes_usable_filter.csv") , row.names = F)


################################################################################
# Calculate Functional Diversity -----------------------------
################################################################################
#  df_Route <- read.csv(paste0(main_wd,"/Data/BBS/BBS_AveAbund_Route_ForestLiDAR4Yrs_sp_splevel_usable_traits_filter.csv"))
#  df_Route <- df_BBS_AveAbund_ForestLiDAR4Yrs_sp_splevel_usable_traits_filter # Route

# Pre Inputs -------------------------------------------------------------------
dataVersion <- c("Routes")
data <- df_Route

# Prep Abundance Data: -------
abund_data <- data%>%dplyr::select(RTENO, scientificName, Ave_Abun) # subset
abund_data <- abund_data%>% tidyr::pivot_wider(names_from =scientificName, values_from =Ave_Abun)%>%as.data.frame()
abund_data <- abund_data %>% remove_rownames %>% column_to_rownames(var="RTENO")# make sure row names correspond to plot numbers
# Prep Trait Data ------------
# Subset trait data to include one copy of traits per scientific name
trait_data <- data%>%select(scientificName, 18:34,37:56)
trait_data <- trait_data[!duplicated(trait_data$scientificName), ]
# Optional step (to add in an additional trait category for Nest Structure):
trait_data <- trait_data%>%mutate(NestStr_parasite=Parasite) # Add additional column 
trait_data2 <-trait_data%>% tibble::remove_rownames() %>%tibble::column_to_rownames(var="scientificName")

# Calculate gawdis matrix ------------------------------------------------------
#use gawdis for distance matrix calculation to improve the equal weighting of traits/trait groupings

# Designate trait groupings for gawdis (groups = different values)
# Trait groups: Diet (10), ForStrat (7), BodyMass, Beak, Hand-wing Index
Trait.groups = c(rep(1, 10), # Diet 
                 rep(2, 7),  # Foraging 
                 3,          # Body Mass
                 rep(4, 3),  # Beak
                 5,          # HWI
                 rep(6,8),   # Nest Site (including Parasite)
                 # rep(7,7)    # Nest Structure (without Parasite)
                 rep(7,8)    # Nest Structure (including Parasite)
)

#identify the trait groups that represent fuzzy coding or dummy variables - values matching the group values above.
fuzzy.groups = c(1, 2, 4,   # Diet, ForStrat, Beak
                 6, 7) # Nest Site, Nest Structure (Are these fuzzy too??)

# Calculate Gowers Distance Matrix 
gawdis.sp.sp <- gawdis(trait_data2, 
                       w.type = "optimized", 
                       groups = Trait.groups, 
                       fuzzy = fuzzy.groups, 
                       opti.maxiter = 300) # 300 is the default
# LEFT OFF HERE ----- (Try a non-optimized gowers distance)
#    test <- gawdis(trait_data2, 
#                           # w.type = "optimized", 
#                           groups = Trait.groups, 
#                           fuzzy = fuzzy.groups
#                           # opti.maxiter = 300
#                           )
#    
#    attr(test, "weight")
#    attr(gawdis.sp.sp,"correls")
#    attr(gawdis.sp.sp,"weights")
### ----

saveRDS(gawdis.sp.sp, file=paste0(main_wd,"Data/BBS/Diversity/","BBS_GowersDistance_",dataVersion,"_UsableFilter_WParasite.rds")) # save version with extra parasite column 
# gawdis.sp.sp <- readRDS( file=paste0(main_wd,"Data/BBS/Diversity/","BBS_GowersDistance_",dataVersion,"_UsableFilter_WParasite.rds")) # save version with extra parasite column 

# Functional Diversity Calculations -----------------------------------------
# Original way: FD package
# OLD: df_test3<-df_test2
abund_data2 <- suppressWarnings(mutate_all(abund_data, function(x) as.numeric(as.character(x))))
abund_data2 <- funrar::make_relative(as.matrix(abund_data2)) # make abundance relative (sums to 1 per row)

dbfd_output <- dbFD(gawdis.sp.sp, abund_data2, 
                    corr = "lingoes", 
                    #ord = c("podani", "metric"),
                    w.abun = T,
                    calc.FGR = F, 
                    calc.CWM = F, 
                    print.pco = F,
                    m=7)

# Save output
saveRDS(dbfd_output, file=paste0(main_wd,"Data/BBS/Diversity/","BBS_FD_",dataVersion,"_UsableFilter_WParasite.rds"))
# dbfd_output <- readRDS(file=paste0(main_wd,"Data/BBS/Diversity/","BBS_FD_",dataVersion,"_UsableFilter_WParasite.rds"))


# Run a second version without extra parasite column added ---------------------
Trait.groups2 = c(rep(1, 10), # Diet 
                  rep(2, 7),  # Foraging 
                  3,          # Body Mass
                  rep(4, 3),  # Beak
                  5,          # HWI
                  rep(6,8),   # Nest Site (including Parasite)
                  rep(7,7)    # Nest Structure (without Parasite)
                  # rep(7,8)    # Nest Structure (including Parasite)
)
# remove extra column 
trait_data3 <- trait_data2[1:37]

# ncol(trait_data3)
# length(Trait.groups2)
# Calculate Gowers Distance Matrix 
gawdis.sp.sp2 <- gawdis(trait_data3, 
                        w.type = "optimized", 
                        groups = Trait.groups2, 
                        fuzzy = fuzzy.groups, 
                        opti.maxiter = 300)#300 is the default

saveRDS(gawdis.sp.sp2, file=paste0(main_wd,"Data/BBS/Diversity/","BBS_GowersDistance_",dataVersion,"_UsableFilter_NOParasite.rds")) # Save version without extra parasite column

# Functional Diversity Calculations
dbfd_output2 <- dbFD(gawdis.sp.sp2, abund_data2, 
                     corr = "lingoes", 
                     #ord = c("podani", "metric"),
                     w.abun = T,
                     calc.FGR = F, 
                     calc.CWM = F, 
                     print.pco = F,
                     m=7)

# Save output
saveRDS(dbfd_output2, file=paste0(main_wd,"Data/BBS/Diversity/","BBS_FD_",dataVersion,"_UsableFilter_NoParasite.rds"))
# dbfd_output2 <- readRDS(file=paste0(main_wd,"Data/BBS/Diversity/","BBS_FD_",dataVersion,"_UsableFilter_NoParasite.rds"))

# Save values of interest for each community ----------------------------------
# With Parasite column added 
FEve <-c()
FDiv <-c()
FRic <-c()

FEve_temp <- dbfd_output$FEve
FDiv_temp <- dbfd_output$FDiv
FRic_temp <- dbfd_output$FRic

FEve <-rbind(FEve, FEven=FEve_temp)
FDiv <-rbind(FDiv, FDivergence=FDiv_temp)
FRic <-rbind(FRic, FRichness=FRic_temp)

FD <- rbind(FEve, FDiv, FRic)%>%as.data.frame() # merge into one dataframe 
FD_t <- data.table::transpose(FD) # Transpose rows and columns 

rownames(FD_t) <- colnames(FD) # redefine row names
colnames(FD_t) <- rownames(FD) # redefine column names 
FD_t <- tibble::rownames_to_column(FD_t, "RTENO")

df_Withparasite <- FD_t

# Without Parasite column added 
FEve2 <-c()
FDiv2 <-c()
FRic2 <-c()

FEve_temp <- dbfd_output2$FEve
FDiv_temp <- dbfd_output2$FDiv
FRic_temp <- dbfd_output2$FRic

FEve2 <-rbind(FEve2, FEven=FEve_temp)
FDiv2 <-rbind(FDiv2, FDivergence=FDiv_temp)
FRic2 <-rbind(FRic2, FRichness=FRic_temp)

FD2 <- rbind(FEve2, FDiv2, FRic2)%>%as.data.frame() # merge into one dataframe 
FD2_t <- data.table::transpose(FD2) # Transpose rows and columns 

rownames(FD2_t) <- colnames(FD2) # redefine row names
colnames(FD2_t) <- rownames(FD2) # redefine column names 
FD2_t <- tibble::rownames_to_column(FD2_t, "RTENO")

df_NOparasite <- FD2_t

# Export functional diversity metrics ------------------------------------------
write.csv(FD_t, paste0(main_wd, "Data/BBS/Diversity/","df_BBS_FD_",dataVersion,"_UsableFilter_WParasite.csv"), row.names = F)
write.csv(FD2_t, paste0(main_wd, "Data/BBS/Diversity/","df_BBS_FD_",dataVersion,"_UsableFilter_NOParasite.csv"), row.names = F)
# head(FD_t)
# head(FD2_t)

# Test to see if the two versions of FD are correlated or not 
test <- df_NOparasite%>%left_join(df_Withparasite, by = "RTENO")

cor(test$FRichness.x, test$FRichness.y) #  0.9376481 (Route)
cor(test$FEven.x, test$FEven.y) # 0.8473981 (Route)
cor(test$FDivergence.x, test$FDivergence.y) # 0.5483229 (Route)

################################################################################
# Constructing Null Assemblages for FRich corrections --------------------------
################################################################################
# Randomize via Independent swap null (holds row and column totals constant; richness and species occurrence frequencies across the gradient)

# Inputs: 
dataVersion <- c("Routes")

# list of species abundances per site (df_Route) 
data <- df_Route

# list of unique species (data.speciesU)
data.species <- dplyr::select(data, scientificName, AOU)
data.speciesU <- distinct(data.species)
data.speciesU <- data.speciesU %>% mutate_if(is.numeric, as.factor)
# List of unique sites (domainIDs):
# RTENOs <- unique(data$RTENO)

# Make sure WD is where you want it
# Null community generation -------------------------------------------------------------

# Run null assemblages ---------------------------------------------------------
for (i in 1:100){ # Do this 100 times 
  if(dataVersion=="Routes"){
    comm.mo.samp <- data%>%dplyr::select(RTENO, Ave_Abun,AOU)
  }
 # if(dataVersion=="StPoint"){
 #   comm.mo.samp <- data%>%dplyr::select(RTENO, #Ave_Abun, 
 #                                        Ave_Abun=Ave_Abun_StPt, # JUST FOR StPts
 #                                        AOU)
 # }
  comm.mo.mat <- sample2matrix(comm.mo.samp) # Convert to community data matrix.
  comm.mo.mat <- decostand(comm.mo.mat, method = "pa") # scale x to presence/absence scale (0/1).
  # Randomize Community # 
  comm.mo.mat.rdm <- randomizeMatrix(comm.mo.mat, null.model = "independentswap", iterations = 1000) # Randomize community data matrix with the independent swap algorithm (Gotelli 2000) maintaining species occurrence frequency and sample species richness
  comm.mo.samp.rdm <- matrix2sample(comm.mo.mat.rdm) # Convert to a Phylocom database-format community sample
  colnames(comm.mo.samp.rdm) <- c("RTENO.null", "Abundance.null", "AOU.null")
  
  comm.mo.samp.rdm.order <-comm.mo.samp.rdm[order(comm.mo.samp.rdm$RTENO.null),] #put RTENO in order of random community 
  # comm.mo.order <- comm.mo[order(comm.mo$plotID),] #put plotID in order of original community
  comm.mo.order <- data[order(data$RTENO),] #put plotID in order of original community
  comm.null.mo1 <- cbind(comm.mo.samp.rdm.order, comm.mo.order) # Combine random and non-random together
  
  if(dataVersion=="Routes"){
    comm.null.mo1 <- dplyr::select(comm.null.mo1, RTENO, Ave_Abun, AOU.null) # Basically, associate the new speciesID with the OLD Abundance to get a new species with the same abundance at each plot. Species richness should be the same for each site
  }
  
 # if(dataVersion=="StPoint"){
 #   comm.null.mo1 <- dplyr::select(comm.null.mo1, RTENO, Ave_Abun=Ave_Abun_StPt, AOU.null) # Basically, associate the new speciesID with the OLD Abundance to get a new species with the same abundance at each plot. Species richness should be the same for each site
 # }
  
  comm.null.mo.k <- inner_join(comm.null.mo1, data.speciesU, by = c("AOU.null" = "AOU")) ## 
  # Adds the scientific name to the data
  # data.speciesU has 258 species 
  
  # comm.null.mo = comm.null.mo.k %>% dplyr::select(1:4, scientificName, spId.null) #####
  # Slightly reorders the columns
  
  # comm.null.all <- rbind(comm.null.all, comm.null.mo)  # Add each domain to the list of all other domains to save and export at the end, once this loops through all the iterations. 
  #  }
  
  # saveRDS(comm.null.all, file=paste0(main_wd, "Data/BBS/Diversity/NullCommunites/","null_BBS_Routes_UsableFilter_IndSwap_",i,".rds"))
  saveRDS(comm.null.mo.k, file=paste0(main_wd, "Data/BBS/Diversity/NullCommunities/Communities/null_BBS_",dataVersion,"_UsableFilter_IndSwap_",i,".rds"))
  
}


################################################################################
# Step 2: For Loop. Load in 100 random communities and calculate indices for each 
# look at an example
traits <- read.csv(paste0(main_wd,"./Data/BBS/BBS_4Yrs_SpCollapsed_SpListWithTraits_usableRoutes.csv"))

FEve_null<-c()
FDiv_null<-c()
FRic_null<-c()

###
# If code breaks part way through, reload in finished files:
for(i in 1:100){
  dbfd_output <-readRDS(file=paste0(main_wd, "Data/BBS/Diversity/NullCommunites/FD/null_BBS_",dataVersion,"_UsableFilter_dbfd_output_",i,".rds"))
  FEve_null_temp <- dbfd_output$FEve
  FDiv_null_temp <- dbfd_output$FDiv
  FRic_null_temp <- dbfd_output$FRic
  
  # Have to start out pre for loop by creating FEve_null objects 
  FEve_null<-rbind(FEve_null, NullCommunity=FEve_null_temp) # Will save each Null community as a new row
  FDiv_null<-rbind(FDiv_null, NullCommunity=FDiv_null_temp)
  FRic_null<-rbind(FRic_null, NullCommunity=FRic_null_temp)
}
### 

# Loop through Null communities to create null FD metrics (100 communities)
for(i in 1:100){
  # for(i in 44:100){
  ##################################################################
  # n1 <-readRDS(file=paste0("null_distcorrect_rangefiltered_IndSwap_",i,".rds"))
  n1 <-readRDS(file=paste0(main_wd, "Data/BBS/Diversity/NullCommunities/Communities/null_BBS_", dataVersion,"_UsableFilter_IndSwap_",i,".rds") )
  ##################################################################
  # Take output of Null Model Creation and create dataframes with Trait data associated. 
  # data7<-right_join(n1, Elton2, by="scientificName") # Add Traits
  # data8<- data7[!is.na(data7$plotID),] # remove extra rows
  # data9<-right_join(data8, AVONET4, by="scientificName") # Add more Traits
  # data10<- data9[!is.na(data9$plotID),] # remove extra rows
  if(dataVersion=="Routes"){
    data9 <-right_join(n1, traits, by=c("scientificName" = "BBS_scientificName") )# Add Traits
  }
  if(dataVersion=="StPoint"){
    data9 <-right_join(n1, traits_StPt, by=c("scientificName" = "BBS_scientificName") )# Add Traits
  }
  
  data10 <- data9[!is.na(data9$RTENO),] # remove extra rows
  
  # Turn n1 into Correct data format for species abundances 
  # data11 <- dplyr::select(data10, plotID, scientificName, Abundance) # subset
  data11 <- dplyr::select(data10, RTENO, scientificName, Abundance=Ave_Abun) # subset
  data12 <- data11 %>% tidyr::pivot_wider(names_from =scientificName, values_from =Abundance)%>%as.data.frame()
  data12 <- data12%>%select(order(colnames(data12)))%>%as.data.frame() # Put columns in alphabetical order 
  
  ##################################################################
  # data13 <- left_join(plot_Key, data12, by="plotID") # use key to match the plot number and plotID
  # data13<-data13 %>% remove_rownames %>% column_to_rownames(var="plotNum")# make sure row names correspond to plot numbers
  data13 <- data12 %>% remove_rownames%>% column_to_rownames(var="RTENO")# make sure row names correspond to plot numbers
  # data13 <- data13%>%subset(select = -plotID) # remove extra column
  # colnames(data13)
  
  df_test3 <- suppressWarnings(mutate_all(data13, function(x) as.numeric(as.character(x))))
  df_test3 <- funrar::make_relative(as.matrix(df_test3)) # make abundance relative (sums to 1 per row)
  
  
  # Prep Trait Data --------------------------------------------------------------
  # Subset trait data to include one copy of traits per scientific name
  trait_data <- data10%>%dplyr::select(scientificName,9:25, 28:47)
  trait_data <-trait_data[!duplicated(trait_data$scientificName), ]
  
  # Optional step (to add in an additional trait category for Nest Strucutre):
  trait_data  <- trait_data%>%mutate(NestStr_parasite=Parasite) # Add additional column 
  trait_data2 <- trait_data%>% remove_rownames %>%tibble::column_to_rownames(var="scientificName")
  trait_data2 <- trait_data2[order(row.names(trait_data2)), ] # Alphabetical order by row (species)
  
  # nrow(trait_data2) # 342 species 
  # ncol(trait_data2) # 38 trait rows 
  
  # Calculate gawdis matrix ------------------------------------------------------
  #use gawdis for distance matrix calculation to improve the equal weighting of traits/trait groupings
  
  # Designate trait groupings for gawdis (groups = different values)
  # Trait groups: Diet (10), ForStrat (7), BodyMass, Beak, Hand-wing Index
  Trait.groups = c(rep(1, 10), # Diet 
                   rep(2, 7),  # Foraging 
                   3,          # Body Mass
                   rep(4, 3),  # Beak
                   5,          # HWI
                   rep(6,8),   # Nest Site (including Parasite)
                   # rep(7,7)    # Nest Structure (without Parasite)
                   rep(7,8)    # Nest Structure (including Parasite)
  )
  
  #identify the trait groups that represent fuzzy coding or dummy variables - values matching the group values above.
  fuzzy.groups = c(1, 2, 4,   # Diet, ForStrat, Beak
                   6, 7) # Nest Site, Nest Structure (Are these fuzzy too??)
  
  # Calculate gowers distance ----------------------------------------------------
  suppressWarnings(funcdist <- gawdis(trait_data2, 
                                      w.type = "optimized", 
                                      groups = Trait.groups, 
                                      fuzzy = fuzzy.groups, 
                                      opti.maxiter = 300) )#300 is the default
  
  #### Functional Diversity Calculations -----------------------------------------
  # Original way: FD package
  # OLD: df_test3<-df_test2
  dbfd_output <- dbFD(funcdist, df_test3, 
                      corr = "lingoes", 
                      #ord = c("podani", "metric"),
                      w.abun = T,
                      calc.FGR = F, 
                      calc.CWM = F, 
                      print.pco = F,
                      m=5)
  
  # Save output for each null community
  # saveRDS(dbfd_output, file=paste0("//Users/Author/Documents/Documents/PhD/Chapter1/Null_Models/FD/dbfd_output_chp1_Null_",i,".rds"))
  saveRDS(dbfd_output, file=paste0(main_wd, "Data/BBS/Diversity/NullCommunities/FD/null_BBS_",dataVersion,"_UsableFilter_dbfd_output_",i,".rds"))
  
  # Save values of interest for each community. 
  FEve_null_temp <- dbfd_output$FEve
  FDiv_null_temp <- dbfd_output$FDiv
  FRic_null_temp <- dbfd_output$FRic
  
  # Have to start out pre for loop by creating FEve_null objects 
  FEve_null<-rbind(FEve_null, NullCommunity=FEve_null_temp) # Will save each Null community as a new row
  FDiv_null<-rbind(FDiv_null, NullCommunity=FDiv_null_temp)
  FRic_null<-rbind(FRic_null, NullCommunity=FRic_null_temp)
}

# Save outputs -----------------------------------------------------------------
write.csv(as.data.frame(FEve_null), paste0(main_wd, "Data/BBS/Diversity/NullCommunities/BBS_UsableFilter_",dataVersion,"_","FEve_null.csv"), row.names = F)
write.csv(as.data.frame(FDiv_null), paste0(main_wd, "Data/BBS/Diversity/NullCommunities/BBS_UsableFilter_",dataVersion,"_","FDiv_null.csv"), row.names = F)
write.csv(as.data.frame(FRic_null), paste0(main_wd, "Data/BBS/Diversity/NullCommunities/BBS_UsableFilter_",dataVersion,"_","FRic_null.csv"), row.names = F)

saveRDS(FEve_null, file=paste0(main_wd, "Data/BBS/Diversity/NullCommunities/BBS_UsableFilter_",dataVersion,"_","FEve_null.rds"))
saveRDS(FDiv_null, file=paste0(main_wd, "Data/BBS/Diversity/NullCommunities/BBS_UsableFilter_",dataVersion,"_","FDiv_null.rds"))
saveRDS(FRic_null, file=paste0(main_wd, "Data/BBS/Diversity/NullCommunities/BBS_UsableFilter_",dataVersion,"_","FRic_null.rds"))


################################################################################
# Correct Original Data with Null models ---------------------------------------
################################################################################
# main_wd <- "/Users/Author/Documents/Documents/PhD/Chapter3/"
# dataVersion <- c("Routes")

# dbfd_output <- readRDS(file="/Users/Author/Documents/Documents/PhD/Chapter1/Functional/dbfd_output_chp1_super20000.rds")
# BBS_FD <- read.csv(paste0(main_wd, "Data/BBS/Diversity/","df_BBS_FD_Routes_UsableFilter_NOParasite.csv"))
BBS_FD <- read.csv(paste0(main_wd, "Data/BBS/Diversity/","df_BBS_FD_",dataVersion,"_UsableFilter_WParasite.csv"))
BBS_FD$FRic # Original


# FRic_null <- read.csv( paste0(main_wd, "Data/BBS/Diversity/NullCommunities/BBS_UsableFilter_",dataVersion,"_","FRic_null.csv"))
FRic_null # 100 Null community


################################################################################
test <- cbind(RTENO=c(BBS_FD$RTENO), FRich_original=c(BBS_FD$FRichness) )%>%as.data.frame()
# test <- cbind(RTENO=test$RTENO, FRich_original=test$FRich_original)%>%as.data.frame()
class(test)
head(test)
# Combine Original FRich and Null FRich values together 
try <- cbind(RTENO=BBS_FD$RTENO, FRich_original=BBS_FD$FRic, t(FRic_null))

###
#  Matrix of just values. 
## Rank observed value, calculate SES and p value
obs.null.output <- as.matrix(try[,2:(ncol(try))])

# RANKING 
#quantify the rank or the observed value in the null distribution for each community
test$obs.rank <- apply(obs.null.output, MARGIN = 1, rank)[1,] # Margin (1)=rows, (2)=columns

# Version B:
# obs.rank <- apply(obs.null.output, MARGIN = 1, rank)[1,] # Margin (1)=rows, (2)=columns
# obs.rank <-as.data.frame(obs.rank)
# rownames(obs.rank) <- gsub("^X", "", rownames(obs.rank)) # Get rid of the stupid X that appears AHHHHHH!!!
# obs.rank <- obs.rank%>%tibble::rownames_to_column("RTENO")%>%as.data.frame()
# obs.rank$RTENO<- as.numeric(obs.rank$RTENO) # make it numeric 
# test <- test%>%left_join(obs.rank, by="RTENO")


#### SES
#quantify the Standardized Effect Size;  SES = (observed - null mean) / null sd
# 448 rows, 100 columns
test$SES.FRic <- (obs.null.output[,1] - apply(obs.null.output[,2:(ncol(obs.null.output))], 1, mean)) / apply(obs.null.output[,2:(ncol(obs.null.output))], 1, sd)

# p Values
#calculate p values: 
# ncol(obs.null.output) # 101
test$FRic.p <- apply(cbind(obs.null.output[,1], obs.null.output[,2:(ncol(obs.null.output))]), MARGIN = 1, rank)[1,] / 101 

# Examine data as needed 
#  View(test)
#  head(test)
#  summary(test)
#  hist(test$FRich_original)
#  hist(test$obs.rank)
#  hist(test$SES.FRic)

# Save final SES values 
write.csv(as.data.frame(test), paste0(main_wd, "Data/BBS/Diversity/BBS_FRichSES_UsableFilter_",dataVersion,".csv"), row.names = F)

# Create Final FD --------------------------------------------------------------
CompleteFD <- BBS_FD[,1:3]%>%left_join(test, by="RTENO")
write.csv(CompleteFD, paste0(main_wd, "Data/BBS/Diversity/BBS_CompleteFD_UsableFilter_",dataVersion,".csv"), row.names = F)

# FD metrics are now complete (YAY)

################################################################################
# Calculate Shannon's Diversity/Simpson's Diversity ----------------------------
abund_data 
# vegan::diversity(c(temp$Understory, temp$Midstory, temp$SubCanopy, temp$Canopy), index = "shannon") , # Shannon Diversity

abund_data_zeros <- abund_data%>%as.data.frame()
abund_data_zeros[is.na(abund_data_zeros)] <- 0

# Calculate taxonomic evenness metrics 
simp <- diversity(abund_data_zeros, index = "simpson")%>%as.data.frame()
shan <- diversity(abund_data_zeros, index = "shannon")%>%as.data.frame()

# df_Route
Div_simp_shan <- data.frame(rownames(abund_data), Simpson=simp, Shannon=shan)
colnames(Div_simp_shan) <- c("RTENO","SimpsonDiv", "ShannonDiv")
rownames(Div_simp_shan) <- NULL
Div_simp_shan$RTENO<- as.numeric(Div_simp_shan$RTENO)


################################################################################
# Calculate Abundance of 13 representative species ------------------------------
# df_StPt <- df_BBS_AveAbund_StPt_ForestLiDAR4Yrs_sp_splevel_usable_traits_filter # Starting Point
unique(df_Route$English_Common_Name)
summary(abund_data)

# Count number of site that each species is present in
Species_Tally <- colSums(abund_data_zeros>0)
sort(Species_Tally)

# Select 3 Species:
# Turdus migratorius # Open Woodlands (mixed/generlist) # American Robin
# Vireo olivaceus # Forest specialist # Red-eyed Vireo # 80% canopy forager 
# Agelaius phoeniceus # Open/Wetland specialist # Red-winged Blackbird

# Filter out just the abundances for the 3 species of interest
Abun_Turdus_migratorius <- df_Route%>%select(RTENO, scientificName, Ave_Abun)%>%filter(scientificName=="Turdus migratorius")%>%select(RTENO, Ave_Abun)
colnames(Abun_Turdus_migratorius) <- c("RTENO","Abun_Turdus_migratorius")

Abun_Vireo_olivaceus <- df_Route%>%select(RTENO, scientificName, Ave_Abun)%>%filter(scientificName=="Vireo olivaceus")%>%select(RTENO, Ave_Abun)
colnames(Abun_Vireo_olivaceus) <- c("RTENO","Abun_Vireo_olivaceus")

Abun_Agelaius_phoeniceus <- df_Route%>%select(RTENO, scientificName, Ave_Abun)%>%filter(scientificName=="Agelaius phoeniceus")%>%select(RTENO, Ave_Abun)
colnames(Abun_Agelaius_phoeniceus) <- c("RTENO","Abun_Agelaius_phoeniceus")

# Add more species to the mix (7 more for a total of 10):
# Spizella passerina (chipping sparrow): 80% ground forager (seed/invert)
# Corvus brachyrhynchos (Common Crow): 80% ground forager (mixed diet)
# Sayornis phoebe (Eastern phoebe): 50% ground forager (insect/fruit)
# Thryothorus ludovicianus (carolina wren): 40% ground 40% understory, 20% midstory
# Geothlypis trichas (common yellow throat) 80% understory 20% mid (insect: 100%)
# Baeolophus bicolor (tufted titmouse): all height strata
# Poecile atricapillus (black capped chickadee): 

# Back up: 
# Cardinalis cardinalis (Norther Cardinal)
# Hylocichla mustelina (Wood Thrush)

Abun_Spizella_passerina <- df_Route%>%select(RTENO, scientificName, Ave_Abun)%>%filter(scientificName=="Spizella passerina")%>%select(RTENO, Ave_Abun)
colnames(Abun_Spizella_passerina) <- c("RTENO","Abun_Spizella_passerina")

Abun_Corvus_brachyrhynchos <- df_Route%>%select(RTENO, scientificName, Ave_Abun)%>%filter(scientificName=="Corvus brachyrhynchos")%>%select(RTENO, Ave_Abun)
colnames(Abun_Corvus_brachyrhynchos) <- c("RTENO","Abun_Corvus_brachyrhynchos")

Abun_Sayornis_phoebe <- df_Route%>%select(RTENO, scientificName, Ave_Abun)%>%filter(scientificName=="Sayornis phoebe")%>%select(RTENO, Ave_Abun)
colnames(Abun_Sayornis_phoebe) <- c("RTENO","Abun_Sayornis_phoebe")

Abun_Thryothorus_ludovicianus <- df_Route%>%select(RTENO, scientificName, Ave_Abun)%>%filter(scientificName=="Thryothorus ludovicianus")%>%select(RTENO, Ave_Abun)
colnames(Abun_Thryothorus_ludovicianus) <- c("RTENO","Abun_Thryothorus_ludovicianus")

Abun_Geothlypis_trichas <- df_Route%>%select(RTENO, scientificName, Ave_Abun)%>%filter(scientificName=="Geothlypis trichas")%>%select(RTENO, Ave_Abun)
colnames(Abun_Geothlypis_trichas) <- c("RTENO","Abun_Geothlypis_trichas")

Abun_Baeolophus_bicolor <- df_Route%>%select(RTENO, scientificName, Ave_Abun)%>%filter(scientificName=="Baeolophus bicolor")%>%select(RTENO, Ave_Abun)
colnames(Abun_Baeolophus_bicolor) <- c("RTENO","Abun_Baeolophus_bicolor")

Abun_Poecile_atricapillus <- df_Route%>%select(RTENO, scientificName, Ave_Abun)%>%filter(scientificName=="Poecile atricapillus")%>%select(RTENO, Ave_Abun)
colnames(Abun_Poecile_atricapillus) <- c("RTENO","Abun_Poecile_atricapillus")

Abun_Cardinalis_cardinalis <- df_Route%>%select(RTENO, scientificName, Ave_Abun)%>%filter(scientificName=="Cardinalis cardinalis")%>%select(RTENO, Ave_Abun)
colnames(Abun_Cardinalis_cardinalis) <- c("RTENO","Abun_Cardinalis_cardinalis")

Abun_Hylocichla_mustelina <- df_Route%>%select(RTENO, scientificName, Ave_Abun)%>%filter(scientificName=="Hylocichla mustelina")%>%select(RTENO, Ave_Abun)
colnames(Abun_Hylocichla_mustelina) <- c("RTENO","Abun_Hylocichla_mustelina")

Abun_Zenaida_macroura <- df_Route%>%select(RTENO, scientificName, Ave_Abun)%>%filter(scientificName=="Zenaida macroura")%>%select(RTENO, Ave_Abun)
colnames(Abun_Zenaida_macroura) <- c("RTENO","Abun_Zenaida_macroura")



#################################################################################
# Now that species are selected, identify any routes that falls outside an individual species range 
# Load in point coordinates ----------------------------------------------------
BBS_StPoint_Locations <-  read.csv(paste0(main_wd, "/Data/Locations/BBS_StPoint_Locations.csv") ) # 237 points plus lat long of starting points
# Create Points object from starting point locations 
BBS_StPoint_Locations_sf = st_as_sf(BBS_StPoint_Locations, coords = c("long", "lat"), 
                                    crs = "+proj=longlat +ellps=WGS84 +no_defs", agr = "constant")

# List of species to analyze ---------------------------------------------------
list_species <- c("Turdus_migratorius", "Vireo_olivaceus", "Agelaius_phoeniceus", # original 3 species 
                  "Spizella_passerina",
                  "Corvus_brachyrhynchos" ,
                  "Sayornis_phoebe",
                  "Thryothorus_ludovicianus" ,
                  "Geothlypis_trichas" ,
                  "Baeolophus_bicolor" ,
                  "Poecile_atricapillus",
                  "Cardinalis_cardinalis",
                  "Hylocichla_mustelina",
                  "Zenaida_macroura"
)
# length(list_species) # 12

# Create a list of all the species abundance tables so that they can be indexed by number not name down below 
list_speciesAbun <- list(Abun_Turdus_migratorius, Abun_Vireo_olivaceus, Abun_Agelaius_phoeniceus,Abun_Spizella_passerina,Abun_Corvus_brachyrhynchos,Abun_Sayornis_phoebe,Abun_Thryothorus_ludovicianus,Abun_Geothlypis_trichas,Abun_Baeolophus_bicolor,Abun_Poecile_atricapillus,Abun_Cardinalis_cardinalis,Abun_Hylocichla_mustelina, Abun_Zenaida_macroura)
# length(list_speciesAbun) # 12

# plot(sp_rangemap$geometry, add=T)
# plot(BBS_StPoint_Locations_sf$geometry, add=T)
# test <- output%>%filter(Abun_Poecile_atricapillus != "Out")
# points(output$long, output$lat, col=output$Abun_Poecile_atricapillus)


# i=12 # Testing purposes
rangemap_wd <- "/Users/Author/Documents/Documents/PhD/Chapter1/2017_DistModel_Final/SpeciesReprojectedShapefiles/"
output <- BBS_StPoint_Locations
# i=1 # testing 
for(i in 1:length(list_species) ){
  # if(list_species[i]=="Agelaius_phoeniceus"){ # There seems to be an issue with the shape file but the rangemap is the whole study area so we can skip this species for simplicity
  #   output <- left_join(output, list_speciesAbun[[i]], by='RTENO')
  # }else{
  
  # Load species rangemap
  # i=10
  sp_rangemap <-  st_read(paste0(rangemap_wd, list_species[i],"_reproject.shp") )
  # Set crs
  sp_rangemap <- st_transform(sp_rangemap, crs="+proj=longlat +ellps=WGS84 +no_defs")
  # plot(sp_rangemap$geometry)
  
  # Some rangemaps have issues. Attempt to fix any with non-valid geometry
  if( any(st_is_valid(sp_rangemap)=="FALSE") ){
    sp_rangemap <- st_make_valid(sp_rangemap)
    # test <- st_make_valid(sp_rangemap)
    # st_is_valid(test)
    # plot(test$geometry)
  }
  
  # Identify only points that overlap with Range map for a single species 
  OverlapPts = BBS_StPoint_Locations_sf[lengths(st_intersects(BBS_StPoint_Locations_sf, sp_rangemap))>0,]
  # plot(OverlapPts$geometry)
  OverlapPtsList <- OverlapPts$RTENO
  
  # Join locations to species abundance list 
  temp <- BBS_StPoint_Locations%>%left_join(list_speciesAbun[[i]], by="RTENO")
  orig_colnames <- colnames(temp)
  generic_colnames <- c("RTENO","lat","long","Abun" )
  colnames(temp) <- generic_colnames
  # Based on list of RTENOs that overlap with Rangemap, label with "Out" if a point falls outside of the range.
  temp2 <- temp%>%mutate(Abun = ifelse(temp$RTENO %in% OverlapPtsList, Abun, "Out") )
  
  # Now fix labels and save export:
  colnames(temp2) <- orig_colnames # adds back in the species specific label 
  temp2 <- temp2[,c(1,4)] # only need RTENO and abundance column
  # Add Abundance row to the export object. 
  output <- left_join(output, temp2, by='RTENO')
  # } # End of if/else statement 
} # End of for loop: list_species[i]

# View(output)
# Clean up output 
MultiSpeciesAbun <- output
# length(MultiSpeciesAbun$RTENO)

# Now change NAs to zeros so that sites that don't have species abundances are considered "true absences" 
MultiSpeciesAbun[is.na(MultiSpeciesAbun)] <- 0

write.csv(MultiSpeciesAbun, paste0(main_wd, "/Data/BBS/Diversity/BBS_MultiSpeciesAbun_237.csv"), row.names = F)

################################################################################
# Community weighted means for individual trait values -------------------------
################################################################################
# convert to matrix for CWM
trait_data2.matrix <- as.matrix(trait_data2)
# abund_data2.matrix <- as.matrix(abund_data2)
abund_data2.matrix <- as.data.frame(abund_data2)%>% select(order(colnames(abund_data2)))%>%as.matrix()

CWM <- functcomp(trait_data2.matrix, abund_data2.matrix, CWM.type = "dom") 
#if not weighting by species abundances, this is simply the mean value of a trait of the present species. Or the most common categorical state.
CWM <- tibble::rownames_to_column(CWM, "RTENO") # make Route Number as column 

# Export Community Weighted Trait Values 
write.csv(CWM, paste0(main_wd, "Data/Traits/Chp3_",dataVersion,"_CWM_237RTES.csv"), row.names = F)



################################################################################
# Aggregate All Diversity Metrics ----------------------------------------------
################################################################################
# Starting Points (Chapter 2)
spRich_Route_df <- read.csv( paste0(main_wd, "/Data/BBS/Diversity/spRich_Routes_usable_filter.csv") )# %>%select(2:3)

# Add SpRich and FD together
CompleteFD_SpRich <- spRich_Route_df%>%left_join(CompleteFD, by="RTENO")
# write.csv(CompleteFD_SpRich, paste0(main_wd, "Data/BBS/Diversity/BBS_CompleteBiodiversity_UsableFilter_",dataVersion,".csv"), row.names = F)

# Add in Simpsons and Shannon Diversity
CompleteFD_SpRich_SimpShan <- CompleteFD_SpRich%>%left_join(Div_simp_shan, by="RTENO")

#  # Add the 3 species abundances to the data frame 
#  CompleteFD_SpRich_SimpShan_3species <- CompleteFD_SpRich_SimpShan%>%left_join(Abun_Turdus_migratorius, by="RTENO")
#  CompleteFD_SpRich_SimpShan_3species <- CompleteFD_SpRich_SimpShan_3species%>%left_join(Abun_Vireo_olivaceus, by="RTENO")
#  CompleteFD_SpRich_SimpShan_3species <- CompleteFD_SpRich_SimpShan_3species%>%left_join(Abun_Agelaius_phoeniceus, by="RTENO")
#  # Now change NAs to zeros so that sites that don't have species abundances are considered "true absences" 
#  CompleteFD_SpRich_SimpShan_3species$Abun_Turdus_migratorius[is.na(CompleteFD_SpRich_SimpShan_3species$Abun_Turdus_migratorius)] <- 0
#  CompleteFD_SpRich_SimpShan_3species$Abun_Vireo_olivaceus[is.na(CompleteFD_SpRich_SimpShan_3species$Abun_Vireo_olivaceus)] <- 0
#  CompleteFD_SpRich_SimpShan_3species$Abun_Agelaius_phoeniceus[is.na(CompleteFD_SpRich_SimpShan_3species$Abun_Agelaius_phoeniceus)] <- 0
#  # View(CompleteFD_SpRich_SimpShan_3species)
#  
#  # write.csv(CompleteFD_SpRich_SimpShan_3species, paste0(main_wd, "Data/BBS/Diversity/BBS_CompleteBiodiversity_UsableFilter_",dataVersion,".csv"), row.names = F)


# UPDATE: Add in additional species --------------------------------------------
# Read in list of locations (predetermined by chapter 2 analysis)

# Add the additional species abundances to the data frame 
CompleteFD_SpRich_SimpShan_MultiSpecies <- CompleteFD_SpRich_SimpShan%>%left_join(MultiSpeciesAbun, by="RTENO")
# tail(CompleteFD_SpRich_SimpShan_MultiSpecies)

# Add the CWM Trait Values to the data frame -----------------------------------
CWM <- read.csv( paste0(main_wd, "Data/Traits/Chp3_",dataVersion,"_CWM_237RTES.csv"))

CompleteFD_SpRich_SimpShan_MultiSpecies_CWM <- CompleteFD_SpRich_SimpShan_MultiSpecies%>%left_join(CWM, by="RTENO")

# Export completed biodiversity dataframe --------------------------------------
write.csv(CompleteFD_SpRich_SimpShan_MultiSpecies_CWM, paste0(main_wd, "Data/BBS/Diversity/BBS_CompleteBiodiversity_UsableFilter_",dataVersion,".csv"), row.names = F)

