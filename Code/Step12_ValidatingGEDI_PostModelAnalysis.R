################################################################################
# Paper Title: Validating the Use of GEDI-Derived Habitat Structure in Biodiversity Studies
# 
# Step 12: Variance Explained, Model Fit, Make Plots
# R Version: 4.4.0
# Author: 
#
# Purpose: Examine Airborne vs GEDI model fits and Make plots of Airborne vs GEDI structure metrics by region
################################################################################
# Load packages ----------------------------------------------------------------
library(ggplot2)
library(tidyverse)
library(terra)
library(sp)
library(sf)
library(loo)
library(brms)
library(hrbrthemes)
library(car)
library(GGally)

################################################################################
# Load Data --------------------------------------------------------------------
main_wd <- "/Users/Author/Documents/Documents/PhD/Chapter3/"

df_models <- read.csv( paste0(main_wd, "Data/Combined/Chp3_model_data.csv") )

df <- df_models

# Scale Covariate Data 
# Set RTENO as factor:
df$RTENO.factor <- as.factor(df$RTENO)

# For the canopy foraging trait, convert 0 to small value so beta dist can be fit
df$ForStrat.canopy[df$ForStrat.canopy==0] <- .00001


# colnames(df)

# GEDI Structure Metrics:
df$vert_var_GEDI.s <- scale(df$vert_var_GEDI)
df$vert_shan_GEDI.s <- scale(df$vert_shan_GEDI)
df$UndLAI_GEDI_AreaCor.s <- scale(df$UndLAI_GEDI_AreaCor)
df$MidLAI_GEDI_AreaCor.s <- scale(df$MidLAI_GEDI_AreaCor)
df$SubLAI_GEDI_AreaCor.s <- scale(df$SubLAI_GEDI_AreaCor)
df$CanLAI_GEDI_AreaCor.s <- scale(df$CanLAI_GEDI_AreaCor)

# Airborne Structure Metrics:
df$vert_var_Air.s <- scale(df$vert_var_Air )
df$vert_shan_Air.s <- scale(df$vert_shan_Air )
df$Und_Air_AreaCor.s <- scale(df$Und_Air_AreaCor )
df$Mid_Air_AreaCor.s <- scale(df$Mid_Air_AreaCor )
df$Sub_Air_AreaCor.s <- scale(df$Sub_Air_AreaCor )
df$Can_Air_AreaCor.s <- scale(df$Can_Air_AreaCor )

# Forest Area:
df$Area_Forest_AreaCor.s <- scale(df$Area_Forest/df$Area)

# Climate/Enviro Metrics:
df$Latitude.s <- scale(df$lat)
df$Elevation.s <- scale(df$Elevation)

df$temp_range.s <- scale(df$temp_range)
df$temp_ave.s <- scale(df$temp_ave)
df$precip_total.s <- scale(df$precip_total)


# Load spatial data -----------------------------------------------------------

BBS_StPoint_Locations_sf <- st_read(paste0(main_wd,"/Data/Locations/Chp3_model_data_StPts.shp") )

Cont_US <- st_read("/Users/Author/Documents/Documents/GIS_General/Shapefiles/US_Boundaries/Continental_USA/Continental_USA.shp")
NEON_Domains <- st_read(paste0(main_wd,"/Data/Locations/NEON_Regions/NEON_Region_ContUS.shp") )
NEON_East <- st_read(paste0(main_wd,"/Data/Locations/NEON_Regions/NEON_Region_East_Dissolve.shp") ) # Dissolved version
NEON_Mid <- st_read(paste0(main_wd,"/Data/Locations/NEON_Regions/NEON_Region_Mid_Dissolve.shp") ) # Dissolved version
NEON_West <- st_read(paste0(main_wd,"/Data/Locations/NEON_Regions/NEON_Region_West.shp") )

# Reproject as needed
Cont_US <- st_transform(Cont_US, crs="+proj=longlat +ellps=WGS84 +no_defs")
NEON_Domains <- st_transform(NEON_Domains, crs="+proj=longlat +ellps=WGS84 +no_defs")
NEON_East <- st_transform(NEON_East, crs="+proj=longlat +ellps=WGS84 +no_defs")
NEON_Mid <- st_transform(NEON_Mid, crs="+proj=longlat +ellps=WGS84 +no_defs")
NEON_West <- st_transform(NEON_West, crs="+proj=longlat +ellps=WGS84 +no_defs")

BBS_StPoint_Locations_sf <- st_transform(BBS_StPoint_Locations_sf, crs="+proj=longlat +ellps=WGS84 +no_defs")

# Fix column names because shp files are... dumb 
colnames(BBS_StPoint_Locations_sf) <- c(colnames(df_models), "geometry")

# Remove excess rows:
BBS_StPoint_Locations_sf_B <- BBS_StPoint_Locations_sf%>%select(RTENO, lat, long, 
                                  vert_var_Air, vert_shan_Air,Und_Air_AreaCor, Mid_Air_AreaCor,Sub_Air_AreaCor,Can_Air_AreaCor, 
                                  vert_var_GEDI,vert_shan_GEDI,UndLAI_GEDI_AreaCor,MidLAI_GEDI_AreaCor,SubLAI_GEDI_AreaCor, CanLAI_GEDI_AreaCor,
                                  geometry)

list_metric_names_map <- c("Variance_Air", "Shannon_Air", "Understory_Air", "Midstory_Air",   "Subcanopy_Air",  "Canopy_Air",  
                           "Variance_GEDI",   "Shannon_GEDI",    "Understory_GEDI", "Midstory_GEDI",   "Subcanopy_GEDI",  "Canopy_GEDI"  )

colnames(BBS_StPoint_Locations_sf_B) <- c("RTENO", "lat", "long", 
                                          "Var_Air", "Sha_Air", "Und_Air", "Mid_Air",   "Sub_Air",  "Can_Air",  
                                          "Var_GEDI",   "Shan_GEDI",    "Und_GEDI", "Mid_GEDI",   "Sub_GEDI",  "Can_GEDI",
                                          "geometry") # make names more standarized 
# plot(BBS_StPoint_Locations_sf$geometry)


###############################################################################
# Map of regional correlations 
################################################################################
# Create list of overlapping points --------------------------------------------
OverlapPts_East = BBS_StPoint_Locations_sf[lengths(st_intersects(BBS_StPoint_Locations_sf, NEON_East))>0,]
OverlapPtsList_East <- OverlapPts_East$RTENO

OverlapPts_Mid = BBS_StPoint_Locations_sf[lengths(st_intersects(BBS_StPoint_Locations_sf, NEON_Mid))>0,]
OverlapPtsList_Mid <- OverlapPts_Mid$RTENO

OverlapPts_West = BBS_StPoint_Locations_sf[lengths(st_intersects(BBS_StPoint_Locations_sf, NEON_West))>0,]
OverlapPtsList_West <- OverlapPts_West$RTENO


# Add a column to df to ID which Routes are in which regions:
df_corr <- df%>%mutate(Region= ifelse(RTENO %in% OverlapPtsList_East, "East", ifelse(RTENO %in% OverlapPtsList_Mid, "Mid", "West") ))

colnames(df_corr)

df_corr2 <- df_corr%>%select("vert_var_Air",
                             "vert_shan_Air",
                             "Und_Air_AreaCor",
                             "Mid_Air_AreaCor",
                             "Sub_Air_AreaCor",
                             "Can_Air_AreaCor",
                             "vert_var_GEDI",
                             "vert_shan_GEDI",
                             "UndLAI_GEDI_AreaCor",
                             "MidLAI_GEDI_AreaCor",
                             "SubLAI_GEDI_AreaCor",
                             "CanLAI_GEDI_AreaCor",
                             "Region","RTENO",
                             # Climate/Enviro Metrics:
                             "Latitude.s",
                             "Elevation.s",
                             "temp_range.s",
                             "precip_total.s",
                             
                             # Forest Area
                             "Area_Forest_AreaCor.s"# ,
                             #"Area_Forest"
                             )



colnames(df_corr2) <- c("Var_ALS", "FHD_ALS",#"Shan_ALS",
                        "Und_ALS", "Mid_ALS", "Sub_ALS", "Can_ALS",
                        "Var_GEDI", "FHD_GEDI",# "Shan_GEDI",
                        "Und_GEDI", "Mid_GEDI", "Sub_GEDI", "Can_GEDI", "Region", "RTENO",
                        # Climate/Enviro Metrics:
                        "Latitude", 
                        "Elevation", 
                        "Temp_Range", 
                        "Precipitation", 
                        "ForestArea"
                        )

GGally::ggcorr(df_corr2[,c(
  "FHD_ALS","Und_ALS", "Mid_ALS", "Sub_ALS", "Can_ALS",
  "FHD_GEDI","Und_GEDI", "Mid_GEDI", "Sub_GEDI", "Can_GEDI",
  # Climate/Enviro Metrics:
  "Latitude", 
  "Elevation", 
  "Temp_Range", 
  "Precipitation", 
  "ForestArea"
  
)], label = TRUE, label_alpha = TRUE, nbreaks = 7, label_round = 2)

# for(i in 1:12){
#   png(filename=paste0(main_wd,"/Data/LiDAR/Plots/Boxplots/Chp3_metric_",colnames(df_corr2)[i],"_RegionalBoxplot.png") )
#   boxplot(df_corr2[,i] ~ df_corr$Region , 
#           col=c("yellow", "green", "grey30") , 
#           ylab=colnames(df_corr2)[i] , xlab="Region"
#   )
#   dev.off()
# }

################################################################################
# Create study-wide correlation matrix -----------------------------------------
ggcorr(df_corr2[, c(
  # Airborne Structure Metrics 
  "Var_ALS", 
  "FHD_ALS","Und_ALS", "Mid_ALS", "Sub_ALS", "Can_ALS",
  
  # GEDI Structure Metrics 
  # "Var_GEDI", "Shan_GEDI","Und_GEDI", "Mid_GEDI", "Sub_GEDI", "Can_GEDI"
  "Can_GEDI", "Sub_GEDI", "Mid_GEDI", "Und_GEDI", "FHD_GEDI"
  # "Var_GEDI", 

)], 
       geom = "blank", 
       label = TRUE, 
       hjust = 0.75,
       label_round = 2) +
       geom_point(size = 10, aes(color = coefficient > 0, 
                                 alpha = abs(coefficient) > 0.7)) +
       scale_alpha_manual(values = c("TRUE" = 0.25, 
                                     "FALSE" = 0)) +
       guides(color = FALSE, 
              alpha = FALSE)

# Save output
ggsave(
  # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
  paste0(main_wd, "/Figures/LiDAR/","CorrMatrix_chapter3_","All","_FigurePlot.png"),
  plot = last_plot(),
  width = 9, height = 9
)

################################################################################
# Create plots of Regional correlation matrices 
list_regions <- c("East","Mid","West")

# Loop through regions to compare correlations: 
for(i in 1:length(list_regions)){
  
  if(list_regions[i]=="East"){
    df_corr3 <- df_corr2%>%filter(RTENO %in% OverlapPtsList_East)
  }
  if(list_regions[i]=="Mid"){
    df_corr3 <- df_corr2%>%filter(RTENO %in% OverlapPtsList_Mid)
  }
  if(list_regions[i]=="West"){
    df_corr3 <- df_corr2%>%filter(RTENO %in% OverlapPtsList_West)
  }
  
  # Make correlation matrix:
  ggcorr(df_corr3[, c(
    # Airborne Structure Metrics 
    "Var_ALS", 
    "FHD_ALS","Und_ALS", "Mid_ALS", "Sub_ALS", "Can_ALS",
    
    # GEDI Structure Metrics 
    #"Var_GEDI", "Shan_GEDI","Und_GEDI", "Mid_GEDI", "Sub_GEDI", "Can_GEDI"
    #"Shan_GEDI","Und_GEDI", "Mid_GEDI", "Sub_GEDI", "Can_GEDI"
    "Can_GEDI", "Sub_GEDI", "Mid_GEDI", "Und_GEDI", "FHD_GEDI"
    # "Var_GEDI", 
    
  )], 
  geom = "blank", 
  label = TRUE, 
  hjust = 0.75,
  label_round = 2) +
    geom_point(size = 10, aes(color = coefficient > 0, 
                              alpha = abs(coefficient) > 0.695)) + # not 0.7 only for rounding purposes
    scale_alpha_manual(values = c("TRUE" = 0.25, 
                                  "FALSE" = 0)) +
    guides(color = FALSE, 
           alpha = FALSE)
  
  # Save output
  ggsave(
    # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
    paste0(main_wd, "/Figures/LiDAR/","CorrMatrix_chapter3_",list_regions[i],"_FigurePlot.png"),
    plot = last_plot(),
    width = 9, height = 9
  )
  
} # end of regional for loop (WEST, MID, EAST)

# Other option (not used in the end)
ggcorr(df_corr2[, c(
  # Airborne Structure Metrics 
  #"Var_ALS", 
  "FHD_ALS","Und_ALS", "Mid_ALS", "Sub_ALS", "Can_ALS",
  
  # GEDI Structure Metrics 
  # "Var_GEDI", "Shan_GEDI","Und_GEDI", "Mid_GEDI", "Sub_GEDI", "Can_GEDI"
  "Can_GEDI", "Sub_GEDI", "Mid_GEDI", "Und_GEDI", "FHD_GEDI"
  # "Var_GEDI", 
  
)], , label = TRUE, label_alpha = TRUE, nbreaks = 7, label_round = 2) 

# Save output
ggsave(
  # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
  paste0(main_wd, "/Figures/LiDAR/","CorrMatrix_chapter3_","All","_SupplimentalPlot.png"),
  plot = last_plot(),
  width = 9, height = 9
)


###############################################################################
# Model comparison: R^2  --------------------------------
################################################################################
All_model_list <- c( # Used to name export files # Must match the order of "Diversity_List"
  # Community diversity metrics:
  "spRich", 
  "SimpsonDiv", 
  "FRich",
  "FEven", 
  "FDiv",
  # Species:
  "Abun_Turdus_migratorius",  # 1
  "Abun_Vireo_olivaceus", # 2
  "Abun_Agelaius_phoeniceus", # 3
  "Abun_Spizella_passerina", # 4
  "Abun_Corvus_brachyrhynchos",  # 5
  "Abun_Sayornis_phoebe", # 6
  "Abun_Thryothorus_ludovicianus", # 7
  "Abun_Geothlypis_trichas", # 8
  "Abun_Baeolophus_bicolor", # 9
  "Abun_Poecile_atricapillus",  # 10
  "Abun_Cardinalis_cardinalis", # 11
  "Abun_Hylocichla_mustelina",  # 12
  "Abun_Zenaida_macroura", # 13
  # CWM Traits
  "Trait_ForStrat.canopy",
  "Trait_ForStrat.ground",
  "Trait_Diet.Inv",
  "Trait_Diet.Seed",
  "Trait_BodyMass.Value"
) 


Model_List <- c( # Don't change the order! 
  # GEDI Structure Metrics 
  "AIR_Und_AreaCor",
  "AIR_Mid_AreaCor",
  "AIR_Sub_AreaCor",
  "AIR_Can_AreaCor",
  "AIR_Var",
  "AIR_Shan",
  # Airborne Structure Metrics 
  "GEDI_Und_AreaCor",
  "GEDI_Mid_AreaCor",
  "GEDI_Sub_AreaCor",
  "GEDI_Can_AreaCor",
  # "GEDI_Var", # Removing this one
  "GEDI_Shan"
)



Output_R2 <- data.frame()

for(i in 1:length(All_model_list)){
  # for(i in 1:1){
  # for(i in 18:length(All_model_list) ){
  
  # Read in models from files ----------------
  model_Und_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[1],".rds" ))
  model_Mid_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[2],".rds" ))
  model_Sub_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[3],".rds" ))
  model_Can_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[4],".rds" ))
  model_vert_var_Air <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[5],".rds" ))
  model_vert_shan_Air <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[6],".rds" ))
  
  model_UndLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[7],".rds" ))
  model_MidLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[8],".rds" ))
  model_SubLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[9],".rds" ))
  model_CanLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[10],".rds" ))
  model_vert_var_GEDI <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[11],".rds" ))
  model_vert_shan_GEDI <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[12],".rds" ))
  
  # Look at R^2 -----
  R2_model_Und_Air_AreaCor <- bayes_R2(model_Und_Air_AreaCor)%>%as.data.frame()%>%mutate(Model="model_Und_Air_AreaCor")%>%mutate(Diversity=All_model_list[i])%>%mutate(Type="Air")%>%mutate(Metric=Model_List[1])
  R2_model_UndLAI_GEDI_AreaCor <- bayes_R2(model_UndLAI_GEDI_AreaCor)%>%as.data.frame()%>%mutate(Model="model_UndLAI_GEDI_AreaCor")%>%mutate(Diversity=All_model_list[i])%>%mutate(Type="GEDI")%>%mutate(Metric=Model_List[7])
  R2_model_Mid_Air_AreaCor <- bayes_R2(model_Mid_Air_AreaCor)%>%as.data.frame()%>%mutate(Model="model_Mid_Air_AreaCor")%>%mutate(Diversity=All_model_list[i])%>%mutate(Type="Air")%>%mutate(Metric=Model_List[2])
  R2_model_MidLAI_GEDI_AreaCor <- bayes_R2(model_MidLAI_GEDI_AreaCor)%>%as.data.frame()%>%mutate(Model="model_MidLAI_GEDI_AreaCor")%>%mutate(Diversity=All_model_list[i])%>%mutate(Type="GEDI")%>%mutate(Metric=Model_List[8])
  R2_model_Sub_Air_AreaCor <- bayes_R2(model_Sub_Air_AreaCor)%>%as.data.frame()%>%mutate(Model="model_Sub_Air_AreaCor")%>%mutate(Diversity=All_model_list[i])%>%mutate(Type="Air")%>%mutate(Metric=Model_List[3])
  R2_model_SubLAI_GEDI_AreaCor <- bayes_R2(model_SubLAI_GEDI_AreaCor)%>%as.data.frame()%>%mutate(Model="model_SubLAI_GEDI_AreaCor")%>%mutate(Diversity=All_model_list[i])%>%mutate(Type="GEDI")%>%mutate(Metric=Model_List[9])
  R2_model_Can_Air_AreaCor <- bayes_R2(model_Can_Air_AreaCor)%>%as.data.frame()%>%mutate(Model="model_Can_Air_AreaCor")%>%mutate(Diversity=All_model_list[i])%>%mutate(Type="Air")%>%mutate(Metric=Model_List[4])
  R2_model_CanLAI_GEDI_AreaCor <- bayes_R2(model_CanLAI_GEDI_AreaCor)%>%as.data.frame()%>%mutate(Model="model_CanLAI_GEDI_AreaCor")%>%mutate(Diversity=All_model_list[i])%>%mutate(Type="GEDI")%>%mutate(Metric=Model_List[10])
  R2_model_vert_var_Air <- bayes_R2(model_vert_var_Air)%>%as.data.frame()%>%mutate(Model="model_vert_var_Air")%>%mutate(Diversity=All_model_list[i])%>%mutate(Type="Air")%>%mutate(Metric=Model_List[5])
  R2_model_vert_var_GEDI <- bayes_R2(model_vert_var_GEDI)%>%as.data.frame()%>%mutate(Model="model_vert_var_GEDI")%>%mutate(Diversity=All_model_list[i])%>%mutate(Type="GEDI")%>%mutate(Metric=Model_List[11])
  R2_model_vert_shan_Air <- bayes_R2(model_vert_shan_Air)%>%as.data.frame()%>%mutate(Model="model_vert_shan_Air")%>%mutate(Diversity=All_model_list[i])%>%mutate(Type="Air")%>%mutate(Metric=Model_List[6])
  R2_model_vert_shan_GEDI <- bayes_R2(model_vert_shan_GEDI)%>%as.data.frame()%>%mutate(Model="model_vert_shan_GEDI")%>%mutate(Diversity=All_model_list[i])%>%mutate(Type="GEDI")%>%mutate(Metric=Model_List[12])
  
  # Combine into output df
  Output_R2_Single <- rbind(R2_model_Und_Air_AreaCor,R2_model_UndLAI_GEDI_AreaCor,R2_model_Mid_Air_AreaCor,R2_model_MidLAI_GEDI_AreaCor,R2_model_Sub_Air_AreaCor,R2_model_SubLAI_GEDI_AreaCor,R2_model_Can_Air_AreaCor,R2_model_CanLAI_GEDI_AreaCor,R2_model_vert_var_Air,R2_model_vert_var_GEDI,R2_model_vert_shan_Air,R2_model_vert_shan_GEDI)
  
  Output_R2_Single <- Output_R2_Single%>%select(Diversity, Metric, Type, Estimate,  Est.Error,  Q2.5,  Q97.5, Model)
  # Export model R2 comparison per response variable:
  write.csv(Output_R2_Single,paste0(main_wd, "/Data/Models/ModelOutputs/R2/Model_", All_model_list[i],"_chapter3","_R2.csv"), row.names = F)
  # Add single response varaiable to full output:
  Output_R2 <- rbind(Output_R2, Output_R2_Single)
  
} # End for loop R^2 

# Output_R2 <- Output_R2%>%select(Diversity, Metric, Type, Estimate,  Est.Error,  Q2.5,  Q97.5, Model)

write.csv(Output_R2, paste0(main_wd, "/Data/Models/ModelOutputs/R2/","Chapter3_AllModels","_R2.csv"), row.names = F)


################################################################################
# Plots of R^2 -----------------------------------------------------------------
################################################################################
df_R2 <- read.csv( paste0(main_wd, "/Data/Models/ModelOutputs/R2/","Chapter3_AllModels","_R2.csv") )
df_R2 <- df_R2%>%filter(Model != "model_vert_var_Air")%>%filter(Model != "model_vert_var_GEDI")

# df_R2_single <- df_R2%>%filter(Diversity=="spRich")
R2_list <- c("species", "community")

for(i in 1:2){ # Loop to make two plots of R2 valuess
  
if(i==1){
  df_plots <- df_R2%>%filter(Diversity %in% c("spRich","SimpsonDiv","FRich","FEven","FDiv", "Trait_ForStrat.canopy","Trait_ForStrat.ground","Trait_Diet.Inv", "Trait_Diet.Seed","Trait_BodyMass.Value" ) )
} # if statement #1

if(i==2){
df_plots <- df_R2%>%filter(Diversity %in% c("Abun_Turdus_migratorius" , "Abun_Vireo_olivaceus","Abun_Agelaius_phoeniceus", "Abun_Spizella_passerina", "Abun_Corvus_brachyrhynchos","Abun_Sayornis_phoebe",        "Abun_Thryothorus_ludovicianus","Abun_Geothlypis_trichas","Abun_Baeolophus_bicolor", "Abun_Poecile_atricapillus","Abun_Cardinalis_cardinalis","Abun_Hylocichla_mustelina","Abun_Zenaida_macroura"))
} # if statement #2
  
# pos <- position_nudge(y = ifelse(Output_R2$Type ==  "Air",   0.1, # 0.2,
#                                  ifelse(Output_R2$Type ==  "GEDI",   0.1, # 0.2,
#                                         0
#                                        )))

pos <- position_nudge(y = 
                        ifelse(df_R2$Model ==  "model_Can_Air_AreaCor",   0.825,#  0.6,
                        ifelse(df_R2$Model ==  "model_CanLAI_GEDI_AreaCor",  0.750,#  0.15,
                        ifelse(df_R2$Model ==  "model_Sub_Air_AreaCor",   0.675,#  0.675,
                        ifelse(df_R2$Model ==  "model_SubLAI_GEDI_AreaCor",  0.6  ,#  0.225,
                        ifelse(df_R2$Model ==  "model_Mid_Air_AreaCor",   0.525,#  0.750,
                        ifelse(df_R2$Model ==  "model_MidLAI_GEDI_AreaCor",  0.450,#  0.3, 
                        ifelse(df_R2$Model ==  "model_Und_Air_AreaCor",   0.375,#  0.825,
                        ifelse(df_R2$Model ==  "model_UndLAI_GEDI_AreaCor",  0.3  ,#  0.375,
                        ifelse(df_R2$Model ==  "model_vert_shan_Air",  0.225,#  0.450,
                        ifelse(df_R2$Model ==  "model_vert_shan_GEDI", 0.15 ,#  0,
                       #  ifelse(df_R2$Model ==  "model_vert_var_Air",   0.075,#  0.525,
                       #  ifelse(df_R2$Model ==  "model_vert_var_GEDI",  0 ,   #  0.075,
                               0.9
                        ))))))))))#))
)


# bar_size <- c(2, 10)
bar_size <- 2
# s=1 # Testing 

################################################################################
# Combined R2 plots -------------
################################################################################
  ggplot(df_plots, # df_R2, 
                 aes(x = Estimate, y =  Diversity , color = ifelse(Type =="Air",  '#44AA99', # '#FFC107', #'orange3',  # '#CC6666',
                                                            ifelse(Type =="GEDI", '#AA4499', # '#1E88E5', #'cyan3',  #'#66CC99', 
                                                                  'grey')   ) 
                     )
                 ) + scale_color_identity()+
  
  geom_linerange(aes(xmin = Q2.5, xmax = Q97.5), position = pos, 
                 size=bar_size[s]
                 # size=10
  )+ # adds internal confidence
  geom_linerange(aes(xmin = Q2.5, xmax = Q97.5), position = pos) + # adds outer confidence 
  #geom_point(position = pos, color="black", shape=combined_test$parameter) +
  
  geom_point(data=df_plots, #df_R2, 
             aes(shape=Model), 
             position = pos,
             color="black", size=2) +
  # Icons are in alphabetical order by name:
  scale_shape_manual(values = c( 5,   # Hollow Diamond       # Model: Air - Can # "model_Can_Air_AreaCor"
                                 18,  # Filled Diamond       # Model: GEDI - Can # "model_CanLAI_GEDI_AreaCor"
                                 1,   # Hollow Circle        # Model: Air - Mid # "model_Mid_Air_AreaCor"
                                 16,  # Filled Circle        # Model: GEDI - Mid # "model_MidLAI_GEDI_AreaCor"
                                 2,   # Hollow Triangle      # Model: Air - Sub # "model_Sub_Air_AreaCor"
                                 17,  # Filled Triangle      # Model: GEDI - Sub # "model_SubLAI_GEDI_AreaCor"
                                 0,   # Hollow Square        # Model: Air - Und # "model_Und_Air_AreaCor"
                                 15,  # Filled Square        # Model: GEDI - Und # "model_UndLAI_GEDI_AreaCor"
                                 9,   # Diamond with Plus    # Model: Air - shan # "model_vert_shan_Air"
                                 12#,  # Square with Plus     # Model: GEDI - shan # "model_vert_shan_GEDI"
                                 # 25,  # Down Hollow Triangle # Model: Air - var # "model_vert_var_Air"
                                 # 14   # Square with Triangle # Model: GEDI - var # "model_vert_var_GEDI"
  ) )+ ggplot2::theme_classic()+
  # ggtitle("Functional Diversity: ") +
  xlab("R^2 Estimate") + ylab("Diversity Metric") +
  # geom_vline(xintercept = 0)+
  theme(panel.grid.major.y = element_line(color = "grey23",
                                          size = 0.5,
                                          linetype = 3),
        axis.text = element_text(face=1.5,vjust=-2.5),
        axis.text.y=element_blank() # Removed y axes because names were messing up standardized plotting 
        
  )


ggsave(
  # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
  paste0(main_wd, "/Figures/ModelCompare/Chp3_ModelCompare_R2_",R2_list[i],".png"),
  plot = last_plot(),
  width = 5, height = 9
)


} # for loop[i]: R2 plotting 



################################################################################
# Predict Diversity using models -----------------------------------------------
################################################################################
library(Metrics)

output_RMSE_MAE <- data.frame()

# for(i in 1:length(All_model_list)){
for(i in 6:length(All_model_list)){
  # for(i in 1:1){
  # for(i in 18:length(All_model_list) ){
  df2 <- df
  
  # df%>%select(RTENO,Abun_Vireo_olivaceus)
  
  df_diversity <- df%>%select(RTENO, species.richness, SimpsonDiv, SES.FRic, FEven, FDivergence, 12:24,ForStrat.canopy, ForStrat.ground,  Diet.Inv, Diet.Seed,BodyMass.Value) # needs to match order of All_model_list
  
  # Filter number of locations for species abundance models: 
  if( All_model_list[i] %in% c(All_model_list[6:18]) ){ # if it is a species abundance, need to filer out rows that are out of range
    df_diversity <- df_diversity%>%filter( df_diversity[,i+1] != "Out")
    df_diversity[,i+1] <- df_diversity[,i+1]%>%as.numeric()
    
    # Filter the full dataset 
    df2 <- df2%>%filter(df2[,i+6] != "Out" )
    # colnames(df2)
    df2[,i+6] <- df2[,i+6]%>%as.numeric()
    df2$RTENO.factor <- df2$RTENO%>%as.factor() # you have to redo the factor levels with only the remaining columns 
    
  }
  
  # Read in models from files ----------------
  model_Und_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[1],".rds" ))
  model_Mid_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[2],".rds" ))
  model_Sub_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[3],".rds" ))
  model_Can_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[4],".rds" ))
  model_vert_var_Air <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[5],".rds" ))
  model_vert_shan_Air <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[6],".rds" ))
  
  model_UndLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[7],".rds" ))
  model_MidLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[8],".rds" ))
  model_SubLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[9],".rds" ))
  model_CanLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[10],".rds" ))
  model_vert_var_GEDI <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[11],".rds" ))
  model_vert_shan_GEDI <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[12],".rds" ))
  
  
  # Predict diversity using models ------------
  p_Und_Air <- predict(model_Und_Air_AreaCor, df2, interval="prediction")%>%as.data.frame()
  p_Mid_Air <- predict(model_Mid_Air_AreaCor, df2, interval="prediction")%>%as.data.frame()
  p_Sub_Air <- predict(model_Sub_Air_AreaCor, df2, interval="prediction")%>%as.data.frame()
  p_Can_Air <- predict(model_Can_Air_AreaCor, df2, interval="prediction")%>%as.data.frame()
  p_Var_Air <- predict(model_vert_var_Air, df2, interval="prediction")%>%as.data.frame()
  p_Shan_Air <- predict(model_vert_shan_Air, df2, interval="prediction")%>%as.data.frame()
  
  p_Und_GEDI <- predict(model_UndLAI_GEDI_AreaCor, df2, interval="prediction")%>%as.data.frame()
  p_Mid_GEDI <- predict(model_MidLAI_GEDI_AreaCor, df2, interval="prediction")%>%as.data.frame()
  p_Sub_GEDI <- predict(model_SubLAI_GEDI_AreaCor, df2, interval="prediction")%>%as.data.frame()
  p_Can_GEDI <- predict(model_CanLAI_GEDI_AreaCor, df2, interval="prediction")%>%as.data.frame()
  p_Var_GEDI <- predict(model_vert_var_GEDI, df2, interval="prediction")%>%as.data.frame()
  p_Shan_GEDI <- predict(model_vert_shan_GEDI, df2, interval="prediction")%>%as.data.frame()
  
  # Calculate RMSE and MAE 
  Actual <- df_diversity%>%select(names(df_diversity)[i+1] )%>%as.matrix%>%as.numeric()
  # RMSE:
  RMSE_Und_Air <-  rmse(Actual, p_Und_Air$Estimate  )
  RMSE_Mid_Air <-  rmse(Actual, p_Mid_Air$Estimate  )
  RMSE_Sub_Air <-  rmse(Actual, p_Sub_Air$Estimate  )
  RMSE_Can_Air <-  rmse(Actual, p_Can_Air$Estimate  )
  RMSE_Var_Air <-  rmse(Actual, p_Var_Air$Estimate  )
  RMSE_Shan_Air <-  rmse(Actual, p_Shan_Air$Estimate )

  RMSE_Und_GEDI <-  rmse(Actual, p_Und_GEDI$Estimate )
  RMSE_Mid_GEDI <-  rmse(Actual, p_Mid_GEDI$Estimate )
  RMSE_Sub_GEDI <-  rmse(Actual, p_Sub_GEDI$Estimate )
  RMSE_Can_GEDI <-  rmse(Actual, p_Can_GEDI$Estimate )
  RMSE_Var_GEDI <-  rmse(Actual, p_Var_GEDI$Estimate )
  RMSE_Shan_GEDI <-  rmse(Actual, p_Shan_GEDI$Estimate)
  # MAE:
  MAE_Und_Air <-  mdae(Actual, p_Und_Air$Estimate  )
  MAE_Mid_Air <-  mdae(Actual, p_Mid_Air$Estimate  )
  MAE_Sub_Air <-  mdae(Actual, p_Sub_Air$Estimate  )
  MAE_Can_Air <-  mdae(Actual, p_Can_Air$Estimate  )
  MAE_Var_Air <-  mdae(Actual, p_Var_Air$Estimate  )
  MAE_Shan_Air <- mdae(Actual, p_Shan_Air$Estimate )
  
  MAE_Und_GEDI <-  mdae(Actual, p_Und_GEDI$Estimate )
  MAE_Mid_GEDI <-  mdae(Actual, p_Mid_GEDI$Estimate )
  MAE_Sub_GEDI <-  mdae(Actual, p_Sub_GEDI$Estimate )
  MAE_Can_GEDI <-  mdae(Actual, p_Can_GEDI$Estimate )
  MAE_Var_GEDI <-  mdae(Actual, p_Var_GEDI$Estimate )
  MAE_Shan_GEDI <- mdae(Actual, p_Shan_GEDI$Estimate)
  
  output_single <- rbind( c(RMSE_Und_Air, RMSE_Und_GEDI, MAE_Und_Air, MAE_Und_GEDI, All_model_list[i]), 
                   c(RMSE_Mid_Air, RMSE_Mid_GEDI, MAE_Mid_Air, MAE_Mid_GEDI, All_model_list[i]),
                   c(RMSE_Sub_Air, RMSE_Sub_GEDI, MAE_Sub_Air, MAE_Sub_GEDI, All_model_list[i]),
                   c(RMSE_Can_Air, RMSE_Can_GEDI, MAE_Can_Air, MAE_Can_GEDI, All_model_list[i]),
                   c(RMSE_Var_Air, RMSE_Var_GEDI, MAE_Var_Air, MAE_Var_GEDI, All_model_list[i]),
                   c(RMSE_Shan_Air, RMSE_Shan_GEDI, MAE_Shan_Air, MAE_Shan_GEDI, All_model_list[i])
         )
  
  output_single <- output_single%>%as.data.frame()
  
  colnames(output_single) <- c("Air_RMSE", "GEDI_RMSE", "Air_MAE","GEDI_MAE","Diversity")
  rownames(output_single) <- c("Und", "Mid", "Sub", "Can", "Var", "Shan")
  
  output_single <- tibble::rownames_to_column(output_single, "Metric")
  
  
  output_single$RMSE_results = ifelse(output_single$Air_RMSE > output_single$GEDI_RMSE, 'GEDI', 
                        ifelse(output_single$Air_RMSE < output_single$GEDI_RMSE, 'Air', 'None')) 
  
  output_single$MAE_results = ifelse(output_single$Air_MAE > output_single$GEDI_MAE, 'GEDI', 
                                      ifelse(output_single$Air_MAE < output_single$GEDI_MAE, 'Air', 'None')) 
  
  
  # Combine single Diversity response variables to full output
  output_RMSE_MAE <- rbind(output, output_single)
  
}

write.csv(output_RMSE_MAE, paste0(main_wd, "/Data/Models/ModelOutputs/RMSE_MAE/","Chapter3_AllModels","_RMSE_MAE.csv"), row.names = F)

################################################################################
# Plots of RMSE/MAE -----------------------------------------------------------------
################################################################################
df_RMSE_MAE <- read.csv( paste0(main_wd, "/Data/Models/ModelOutputs/RMSE_MAE/","Chapter3_AllModels","_RMSE_MAE.csv") )
df_RMSE_MAE <- df_RMSE_MAE%>%filter(Metric != "Var")
# colnames(df_RMSE_MAE)

R2_list <- c("species", "community")
RMSE_MAE_list <- c("RMSE", "MAE")
# duplicated(df_RMSE_MAE )

for(k in 1:2){

  if(RMSE_MAE_list[k]=="RMSE"){
    RMSE_plot <- df_RMSE_MAE%>%select(Diversity, Metric, Air_RMSE, GEDI_RMSE)%>%pivot_longer( cols = c(Air_RMSE ,  GEDI_RMSE), 
                                                                                              names_to ="Type",
                                                                                              values_to = "Estimate")%>%mutate(Model= paste0(Metric,"_",Type))%>%as.data.frame()
  }
 
   if(RMSE_MAE_list[k]=="MAE"){
    RMSE_plot <- df_RMSE_MAE%>%select(Diversity, Metric, Air_MAE, GEDI_MAE)%>%pivot_longer( cols = c(Air_MAE ,  GEDI_MAE), 
                                                                                              names_to ="Type",
                                                                                              values_to = "Estimate")%>%mutate(Model= paste0(Metric,"_",Type))%>%as.data.frame()
  }
  
  # RMSE_plot2$Diversity
  # test <- RMSE_plot2%>%filter(Diversity=="Abun_Turdus_migratorius")
  #  RMSE_plot2%>%filter(Diversity=="Abun_Turdus_migratorius")
  # table(RMSE_plot2$Diversity)
  
  
for(i in 1:2){ # Loop to make two plots of R2 valuess


if(i==1){
  RMSE_plot2 <- RMSE_plot%>%filter(Diversity %in% c("Abun_Turdus_migratorius" , "Abun_Vireo_olivaceus","Abun_Agelaius_phoeniceus", "Abun_Spizella_passerina", "Abun_Corvus_brachyrhynchos",
                                                    "Abun_Sayornis_phoebe","Abun_Thryothorus_ludovicianus","Abun_Geothlypis_trichas","Abun_Baeolophus_bicolor", "Abun_Poecile_atricapillus",
                                                    "Abun_Cardinalis_cardinalis","Abun_Hylocichla_mustelina","Abun_Zenaida_macroura"))
} # if statement #1

if(i==2){
  RMSE_plot2 <- RMSE_plot%>%filter(Diversity %in% c("spRich","SimpsonDiv","FRich","FEven","FDiv", 
                                                    "Trait_ForStrat.canopy","Trait_ForStrat.ground","Trait_Diet.Inv", "Trait_Diet.Seed","Trait_BodyMass.Value" ) )
} # if statement #2


pos <- position_nudge(y = 
                        ifelse(RMSE_plot$Model ==  "Can_Air_RMSE"  | RMSE_plot$Model =="Can_Air_MAE"  ,  0.825,#  0.6,
                        ifelse(RMSE_plot$Model ==  "Can_GEDI_RMSE" | RMSE_plot$Model =="Can_GEDI_MAE" ,  0.750,#  0.15,
                        ifelse(RMSE_plot$Model ==  "Sub_Air_RMSE"  | RMSE_plot$Model =="Sub_Air_MAE"  ,  0.675,#  0.675,
                        ifelse(RMSE_plot$Model ==  "Sub_GEDI_RMSE" | RMSE_plot$Model =="Sub_GEDI_MAE" ,  0.6  ,#  0.225,
                        ifelse(RMSE_plot$Model ==  "Mid_Air_RMSE"  | RMSE_plot$Model =="Mid_Air_MAE"  ,  0.525,#  0.750,
                        ifelse(RMSE_plot$Model ==  "Mid_GEDI_RMSE" | RMSE_plot$Model =="Mid_GEDI_MAE" ,  0.450,#  0.3, 
                        ifelse(RMSE_plot$Model ==  "Und_Air_RMSE"  | RMSE_plot$Model =="Und_Air_MAE"  ,  0.375,#  0.825,
                        ifelse(RMSE_plot$Model ==  "Und_GEDI_RMSE" | RMSE_plot$Model =="Und_GEDI_MAE" ,  0.3  ,#  0.375,
                        ifelse(RMSE_plot$Model ==  "Shan_Air_RMSE" | RMSE_plot$Model =="Shan_Air_MAE" ,  0.225,#  0.450,
                        ifelse(RMSE_plot$Model ==  "Shan_GEDI_RMSE"| RMSE_plot$Model =="Shan_GEDI_MAE",  0.15 ,#  0,
                       # ifelse(RMSE_plot$Model ==  "Var_Air_RMSE"  | RMSE_plot$Model =="Var_Air_MAE"  ,  0.075,#  0.525,
                       # ifelse(RMSE_plot$Model ==  "Var_GEDI_RMSE" | RMSE_plot$Model =="Var_GEDI_MAE" ,  0 ,   #  0.075,
                               0.9
                        ))))))))))#))
)


RMSE_plot2%>%ggplot(
  aes(x =  Estimate, 
      y =  Diversity , 
      # color = ifelse(Type =="Air_RMSE",  '#44AA99', # '#FFC107', #'orange3',  # '#CC6666',
      #         ifelse(Type =="GEDI_RMSE", '#AA4499', # '#1E88E5', #'cyan3',  #'#66CC99', 
      #                                                                   'grey')   
      #         ) 
      )
        )+
  geom_point(#data=RMSE_plot2, #df_R2, 
             aes(shape= Model
                 ), 
             position = pos,
             #color="black", 
             color = ifelse(RMSE_plot2$Type =="Air_RMSE" | RMSE_plot2$Type == "Air_MAE",  '#44AA99', # '#FFC107', #'orange3',  # '#CC6666',
                     ifelse(RMSE_plot2$Type =="GEDI_RMSE"| RMSE_plot2$Type == "GEDI_MAE", '#AA4499', # '#1E88E5', #'cyan3',  #'#66CC99', 
                                   'grey')   
             ),
             size=2)+ 
  # Icons are in alphabetical order by name:
  #  [1] "Can_Air_RMSE"   "Can_GEDI_RMSE"  "Mid_Air_RMSE"   "Mid_GEDI_RMSE"  "Shan_Air_RMSE"  "Shan_GEDI_RMSE" "Sub_Air_RMSE"   "Sub_GEDI_RMSE"  "Und_Air_RMSE"   "Und_GEDI_RMSE"  "Var_Air_RMSE"  "Var_GEDI_RMSE" 
  scale_shape_manual(values = c( 5,   # Hollow Diamond       # Model: Air - Can # "model_Can_Air_AreaCor"
                                 18,  # Filled Diamond       # Model: GEDI - Can # "model_CanLAI_GEDI_AreaCor"
                                 1,   # Hollow Circle        # Model: Air - Mid # "model_Mid_Air_AreaCor"
                                 16,  # Filled Circle        # Model: GEDI - Mid # "model_MidLAI_GEDI_AreaCor"
                                 
                                 9,   # Diamond with Plus    # Model: Air - shan # "model_vert_shan_Air"
                                 12,  # Square with Plus     # Model: GEDI - shan # "model_vert_shan_GEDI"
                                 2,   # Hollow Triangle      # Model: Air - Sub # "model_Sub_Air_AreaCor"
                                 17,  # Filled Triangle      # Model: GEDI - Sub # "model_SubLAI_GEDI_AreaCor"
                                 
                                 0,   # Hollow Square        # Model: Air - Und # "model_Und_Air_AreaCor"
                                 15#,  # Filled Square        # Model: GEDI - Und # "model_UndLAI_GEDI_AreaCor"
                                 
                               #   25,  # Down Hollow Triangle # Model: Air - var # "model_vert_var_Air"
                               #   14   # Square with Triangle # Model: GEDI - var # "model_vert_var_GEDI"
  ) )+
  
  ggplot2::theme_classic()+
  # ggtitle("Functional Diversity: ") +
  xlab(paste0(RMSE_MAE_list[k]," Estimate") )+ 
  ylab("Diversity Metric") +
  # geom_vline(xintercept = 0)+
  theme(panel.grid.major.y = element_line(color = "grey23",
                                            size = 0.5,
                                            linetype = 3),
          axis.text = element_text(face=1.5,vjust=-2.5),
          axis.text.y = element_blank() # Removed y axes because names were messing up standardized plotting 
          
    )
  
  ggsave(
    # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
    paste0(main_wd, "/Figures/ModelCompare/Chp3_ModelCompare_",RMSE_MAE_list[k],"_",R2_list[i],".png"),
    plot = last_plot(),
    width = 5, height = 9
  )
  
  
} # for loop[i]: RMSE plots


} # for loop [k]: RMSE/MAE plots 




################################################################################
# Model comparison: Leave one out (loo compare) --------------------------------
################################################################################
Output_LOO <- data.frame()

Model_List <- c( # Don't change the order! 
  # GEDI Structure Metrics 
  "AIR_Und_AreaCor",
  "AIR_Mid_AreaCor",
  "AIR_Sub_AreaCor",
  "AIR_Can_AreaCor",
  "AIR_Var", # Removing this one
  "AIR_Shan",
  # Airborne Structure Metrics 
  "GEDI_Und_AreaCor",
  "GEDI_Mid_AreaCor",
  "GEDI_Sub_AreaCor",
  "GEDI_Can_AreaCor",
  "GEDI_Var", # Removing this one
  "GEDI_Shan"
)

for(i in 1:length(All_model_list) ){
  # for(i in 1:1){
  # for(i in 18:length(All_model_list) ){
  
  # Read in models from files ----------------
  model_Und_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[1],".rds" ))
  model_Mid_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[2],".rds" ))
  model_Sub_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[3],".rds" ))
  model_Can_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[4],".rds" ))
  model_vert_var_Air <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[5],".rds" ))
  model_vert_shan_Air <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[6],".rds" ))
  model_UndLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[7],".rds" ))
  model_MidLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[8],".rds" ))
  model_SubLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[9],".rds" ))
  model_CanLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[10],".rds" ))
  model_vert_var_GEDI <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[11],".rds" ))
  model_vert_shan_GEDI <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[12],".rds" ))
  
  
  # Conduct a LOO for each model 
  ### 
  # loo_model_Und <- loo(model_Und_Air_AreaCor, model_UndLAI_GEDI_AreaCor, compare = TRUE, moment_match = TRUE)
  
  # loo_model_Und_Air_AreaCor <- loo_subsample(model_Und_Air_AreaCor)
  
  # mmloo1 <- loo_moment_match(model_Und_Air_AreaCor, loo = loo_model_Und_Air_AreaCor)
  ###
  
  loo_model_Und_Air_AreaCor <- loo(model_Und_Air_AreaCor)
  loo_model_UndLAI_GEDI_AreaCor <- loo(model_UndLAI_GEDI_AreaCor) # , moment_match = TRUE)
  
  loo_model_Mid_Air_AreaCor <- loo(model_Mid_Air_AreaCor) #, moment_match = TRUE)
  loo_model_MidLAI_GEDI_AreaCor <- loo(model_MidLAI_GEDI_AreaCor)#, moment_match = TRUE)
  
  loo_model_Sub_Air_AreaCor <- loo(model_Sub_Air_AreaCor)#, moment_match = TRUE)
  loo_model_SubLAI_GEDI_AreaCor <- loo(model_SubLAI_GEDI_AreaCor)#, moment_match = TRUE)
  
  loo_model_Can_Air_AreaCor <- loo(model_Can_Air_AreaCor)#, moment_match = TRUE)
  loo_model_CanLAI_GEDI_AreaCor <- loo(model_CanLAI_GEDI_AreaCor)#, moment_match = TRUE)
  
  loo_model_vert_var_Air <- loo(model_vert_var_Air)#, moment_match = TRUE)
  loo_model_vert_var_GEDI <- loo(model_vert_var_GEDI)#, moment_match = TRUE)
  
  loo_model_vert_shan_Air <- loo(model_vert_shan_Air)#, moment_match = TRUE)
  loo_model_vert_shan_GEDI <- loo(model_vert_shan_GEDI)#, moment_match = TRUE)
  
  # Loo Compare
  loo_compare_Und <- loo_compare(loo_model_Und_Air_AreaCor, loo_model_UndLAI_GEDI_AreaCor)
  loo_compare_Mid <- loo_compare(loo_model_Mid_Air_AreaCor, loo_model_MidLAI_GEDI_AreaCor)
  loo_compare_Sub <- loo_compare(loo_model_Sub_Air_AreaCor, loo_model_SubLAI_GEDI_AreaCor)
  loo_compare_Can <- loo_compare(loo_model_Can_Air_AreaCor, loo_model_CanLAI_GEDI_AreaCor)
  loo_compare_Var <- loo_compare(loo_model_vert_var_Air, loo_model_vert_var_GEDI)
  loo_compare_Sha <- loo_compare(loo_model_vert_shan_Air, loo_model_vert_shan_GEDI)
  
  # Create new columns 
  loo_compare_Und_B <-loo_compare_Und%>%as.data.frame()%>%mutate(DiffRange_pos = elpd_diff+se_diff)%>%mutate(DiffRange_neg = elpd_diff-se_diff)%>%mutate(Metric = "Und")
  loo_compare_Mid_B <-loo_compare_Mid%>%as.data.frame()%>%mutate(DiffRange_pos = elpd_diff+se_diff)%>%mutate(DiffRange_neg = elpd_diff-se_diff)%>%mutate(Metric = "Mid")
  loo_compare_Sub_B <-loo_compare_Sub%>%as.data.frame()%>%mutate(DiffRange_pos = elpd_diff+se_diff)%>%mutate(DiffRange_neg = elpd_diff-se_diff)%>%mutate(Metric = "Sub")
  loo_compare_Can_B <-loo_compare_Can%>%as.data.frame()%>%mutate(DiffRange_pos = elpd_diff+se_diff)%>%mutate(DiffRange_neg = elpd_diff-se_diff)%>%mutate(Metric = "Can")
  loo_compare_Var_B <-loo_compare_Var%>%as.data.frame()%>%mutate(DiffRange_pos = elpd_diff+se_diff)%>%mutate(DiffRange_neg = elpd_diff-se_diff)%>%mutate(Metric = "Var")
  loo_compare_Sha_B <-loo_compare_Sha%>%as.data.frame()%>%mutate(DiffRange_pos = elpd_diff+se_diff)%>%mutate(DiffRange_neg = elpd_diff-se_diff)%>%mutate(Metric = "Shan")
  
  loo_compare_Und_B <- tibble::rownames_to_column(loo_compare_Und_B, "Model")
  loo_compare_Mid_B <- tibble::rownames_to_column(loo_compare_Mid_B, "Model")
  loo_compare_Sub_B <- tibble::rownames_to_column(loo_compare_Sub_B, "Model")
  loo_compare_Can_B <- tibble::rownames_to_column(loo_compare_Can_B, "Model")
  loo_compare_Var_B <- tibble::rownames_to_column(loo_compare_Var_B, "Model")
  loo_compare_Sha_B <- tibble::rownames_to_column(loo_compare_Sha_B, "Model")
  
  # Combine into one df:
  test <- rbind(loo_compare_Und_B,loo_compare_Mid_B,loo_compare_Sub_B,loo_compare_Can_B,loo_compare_Var_B,loo_compare_Sha_B)
  # Get names of models for loop
  list_model_names <- test$Model
  # Output df for LOO
  LOO_df <- data.frame()
  
  for(k in 1:length(list_model_names) ){
    # Select just one model at a time:
    test2 <- test%>%filter(Model==list_model_names[k])
    
    # Check to see which model is best fit (elpd_diff = 0):
    if(test2$elpd_diff==0 & str_detect(test2$Model, "Air")){
      test3 <- test2%>%mutate(BestFit = "Air")
    } # if statement: Air
    if(test2$elpd_diff==0 & str_detect(test2$Model, "GEDI") ){
      test3 <- test2%>%mutate(BestFit = "GEDI")
    } # if statment: GEDI
    
    # When the model is NOT best fitting, the other one is chosen:
    if(test2$elpd_diff!=0 & str_detect(test2$Model, "Air")){
      test3 <- test2%>%mutate(BestFit = "GEDI")
    }
    if(test2$elpd_diff!=0 & str_detect(test2$Model, "GEDI")){
      test3 <- test2%>%mutate(BestFit = "Air")
    }
    
    # Combine per loop run into output:
    LOO_df <- rbind(LOO_df, test3)
    
  } # for loop[k]: list_model_names
  
  
  # Check to see if the standard error range crosses zero
  if(nrow(LOO_df%>%subset( DiffRange_neg < 0 & DiffRange_pos > 0) )>0 ){ # select any rows that cross zero and see if there are any
    
    # ID specific models
    LOO_df2 <- LOO_df%>%subset( DiffRange_neg < 0 & DiffRange_pos > 0) # select any rows that cross zero
    
    # Create list of any models that cross zero:
    list_LOO_zero_equivalent <- LOO_df2$Model
    # list_LOO_zero_equivalent <- c("model_vert_var_Air")
    
    LOO_df_zero <- LOO_df%>%filter(Model %in% unique(list_LOO_zero_equivalent) )%>%mutate(ZeroOverlap = "Yes") # filter the original list 
    LOO_df_NonZero <- LOO_df%>%filter(!(Model %in% unique(list_LOO_zero_equivalent) ) )%>%mutate(ZeroOverlap = "No") # filter the original list 
    
    # Recombine data
    LOO_df2 <- rbind(LOO_df_zero, LOO_df_NonZero)
    
  }else{
    LOO_df2 <- LOO_df%>%mutate(ZeroOverlap = "No")
  }
  
  # Aggregate into single df
  LOO_df3 <- LOO_df2%>%mutate(Diversity = All_model_list[i])%>%select(Diversity, Model, Metric, BestFit, elpd_diff, se_diff, DiffRange_pos, DiffRange_neg, ZeroOverlap,se_elpd_loo, p_loo, se_p_loo, looic, se_looic)
  
  # Export model LOO comparison per response variable:
  write.csv(LOO_df3,paste0(main_wd, "/Data/Models/ModelOutputs/LOO/Model_", All_model_list[i],"_chapter3","_LOO_Compare.csv"), row.names = F)
  
  # Combine single df to final output
  Output_LOO <- rbind(Output_LOO, LOO_df3) 
  
}

write.csv(Output_LOO, paste0(main_wd, "/Data/Models/ModelOutputs/LOO/","Chapter3_AllModels","_LOO.csv"), row.names = F)

################################################################################
# Plots of LOO -----------------------------------------------------------------
################################################################################
df_LOO <- read.csv( paste0(main_wd, "/Data/Models/ModelOutputs/LOO/","Chapter3_AllModels","_LOO.csv"))
tofind <- paste(c("Air","GEDI"), collapse="|")
LOO_plot <- df_LOO%>%as.data.frame()%>%mutate(Type= str_extract_all(df_LOO$Model, tofind, simplify=T) )

LOO_plot <- LOO_plot%>%filter(Metric != "Var")

# LOO_test <- LOO_plot%>%mutate(Result = paste0(BestFit, "_", ZeroOverlap))%>%filter(elpd_diff != 0)
# table(LOO_test$Result) 


# %>%select(Diversity, Model, Metric, elpd_diff, DiffRange_pos, DiffRange_neg, ZeroOverlap)
R2_list <- c("species", "community")

for(i in 1:2){ # Loop to make two plots of LOO valuess
  
  
  if(i==1){
    LOO_plot2 <- LOO_plot%>%filter(Diversity %in% c("Abun_Turdus_migratorius" , "Abun_Vireo_olivaceus","Abun_Agelaius_phoeniceus", "Abun_Spizella_passerina", "Abun_Corvus_brachyrhynchos",
                                                      "Abun_Sayornis_phoebe","Abun_Thryothorus_ludovicianus","Abun_Geothlypis_trichas","Abun_Baeolophus_bicolor", "Abun_Poecile_atricapillus",
                                                      "Abun_Cardinalis_cardinalis","Abun_Hylocichla_mustelina","Abun_Zenaida_macroura"))
  } # if statement #1
  
  if(i==2){
    LOO_plot2 <- LOO_plot%>%filter(Diversity %in% c("spRich","SimpsonDiv","FRich","FEven","FDiv", 
                                                      "Trait_ForStrat.canopy","Trait_ForStrat.ground","Trait_Diet.Inv", "Trait_Diet.Seed","Trait_BodyMass.Value" ) )
  } # if statement #2

################################################################################
# Combined LOO plots ---------------------------------------------------------------
################################################################################
pos <- position_nudge(y = 
                        ifelse(LOO_plot2$Model ==  "model_Can_Air_AreaCor",   0.825,#  0.6,
                        ifelse(LOO_plot2$Model ==  "model_CanLAI_GEDI_AreaCor",  0.750,#  0.15,
                        ifelse(LOO_plot2$Model ==  "model_Sub_Air_AreaCor",   0.675,#  0.675,
                        ifelse(LOO_plot2$Model ==  "model_SubLAI_GEDI_AreaCor",  0.6  ,#  0.225,
                        ifelse(LOO_plot2$Model ==  "model_Mid_Air_AreaCor",   0.525,#  0.750,
                        ifelse(LOO_plot2$Model ==  "model_MidLAI_GEDI_AreaCor",  0.450,#  0.3, 
                        ifelse(LOO_plot2$Model ==  "model_Und_Air_AreaCor",   0.375,#  0.825,
                        ifelse(LOO_plot2$Model ==  "model_UndLAI_GEDI_AreaCor",  0.3  ,#  0.375,
                        ifelse(LOO_plot2$Model ==  "model_vert_shan_Air",  0.225,#  0.450,
                        ifelse(LOO_plot2$Model ==  "model_vert_shan_GEDI", 0.15 ,#  0,
                       # ifelse(LOO_plot2$Model ==  "model_vert_var_Air",   0.075,#  0.525,
                       # ifelse(LOO_plot2$Model ==  "model_vert_var_GEDI",  0 ,   #  0.075,
                               0.9
                        ))))))))))#))
)


# bar_size <- c(2, 10)
bar_size <- 2
s=1 # Testing 


ggplot(LOO_plot2, # df_R2, 
       aes(x = elpd_diff, 
           y =  Diversity , 
           color = ifelse(ZeroOverlap == "Yes", 'grey',
                      ifelse(Type =="Air",  '#44AA99', # '#FFC107', #'orange3',  # '#CC6666',
                         ifelse(Type =="GEDI", '#AA4499', # '#1E88E5', #'cyan3',  #'#66CC99', 
                         'grey') ) )
       ) #aes
) + scale_color_identity()+
  
  geom_linerange(aes(xmin = DiffRange_neg, xmax = DiffRange_pos), position = pos, 
                 size=bar_size[s]
                 # size=10
  )+ # adds internal confidence
  # geom_linerange(aes(xmin = DiffRange_neg, xmax = DiffRange_pos), position = pos) + # adds outer confidence 
  #geom_point(position = pos, color="black", shape=combined_test$parameter) +
  
  geom_point(data=LOO_plot2, #df_R2, 
             aes(shape=Model), 
             position = pos,
             color="black", size=2) +
  # Icons are in alphabetical order by name:
  scale_shape_manual(values = c( 5,   # Hollow Diamond       # Model: Air - Can # "model_Can_Air_AreaCor"
                                 18,  # Filled Diamond       # Model: GEDI - Can # "model_CanLAI_GEDI_AreaCor"
                                 1,   # Hollow Circle        # Model: Air - Mid # "model_Mid_Air_AreaCor"
                                 16,  # Filled Circle        # Model: GEDI - Mid # "model_MidLAI_GEDI_AreaCor"
                                 2,   # Hollow Triangle      # Model: Air - Sub # "model_Sub_Air_AreaCor"
                                 17,  # Filled Triangle      # Model: GEDI - Sub # "model_SubLAI_GEDI_AreaCor"
                                 0,   # Hollow Square        # Model: Air - Und # "model_Und_Air_AreaCor"
                                 15,  # Filled Square        # Model: GEDI - Und # "model_UndLAI_GEDI_AreaCor"
                                 9,   # Diamond with Plus    # Model: Air - shan # "model_vert_shan_Air"
                                 12#,  # Square with Plus     # Model: GEDI - shan # "model_vert_shan_GEDI"
                                # 25,  # Down Hollow Triangle # Model: Air - var # "model_vert_var_Air"
                                # 14   # Square with Triangle # Model: GEDI - var # "model_vert_var_GEDI"
  ) )+ ggplot2::theme_classic()+
  # ggtitle("Functional Diversity: ") +
  xlab("LOO Estimate") + ylab("Diversity Metric") +
  # geom_vline(xintercept = 0)+
  theme(panel.grid.major.y = element_line(color = "grey23",
                                          size = 0.5,
                                          linetype = 3),
        axis.text = element_text(face=1.5,vjust=-2.5),
        axis.text.y=element_blank() # Removed y axes because names were messing up standardized plotting 
        
  )


ggsave(
  # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
  paste0(main_wd, "/Figures/ModelCompare/Chp3_ModelCompare_LOO_",R2_list[i],".png"),
  plot = last_plot(),
  width = 5, height = 9
)

} # for loop[i]: LOO

# End of LOO plots ------




################################################################################
# New Version of Model parameter plots 
################################################################################
All_model_list <- c(# Community diversity metrics:
  "spRich", "SimpsonDiv", "FRich","FEven", "FDiv",
  # Species:
  "Abun_Turdus_migratorius",  # 1
  "Abun_Vireo_olivaceus", # 2
  "Abun_Agelaius_phoeniceus", # 3
  "Abun_Spizella_passerina", # 4
  "Abun_Corvus_brachyrhynchos",  # 5
  "Abun_Sayornis_phoebe", # 6
  "Abun_Thryothorus_ludovicianus", # 7
  "Abun_Geothlypis_trichas", # 8
  "Abun_Baeolophus_bicolor", # 9
  "Abun_Poecile_atricapillus",  # 10
  "Abun_Cardinalis_cardinalis", # 11
  "Abun_Hylocichla_mustelina",  # 12
  "Abun_Zenaida_macroura", # 13
  # CWM Traits
  "Trait_ForStrat.canopy",
  "Trait_ForStrat.ground",
  "Trait_Diet.Inv",
  "Trait_Diet.Seed",
  "Trait_BodyMass.Value"
)

# All_model_list <- c(  #"Trait_ForStrat.canopy",
#                       "Trait_ForStrat.ground",
#                       "Trait_Diet.Inv",
#                       "Trait_Diet.Seed",
#                       "Trait_BodyMass.Value")

Model_List <- c( # Don't change the order! 
  # GEDI Structure Metrics 
  "AIR_Und_AreaCor",
  "AIR_Mid_AreaCor",
  "AIR_Sub_AreaCor",
  "AIR_Can_AreaCor",
  "AIR_Var",
  "AIR_Shan",
  # Airborne Structure Metrics 
  "GEDI_Und_AreaCor",
  "GEDI_Mid_AreaCor",
  "GEDI_Sub_AreaCor",
  "GEDI_Can_AreaCor",
  "GEDI_Var",
  "GEDI_Shan"
)

# model_names <- c("Abun_Turdus_migratorius_chapter2")
bar_size <- c(2, 10)

# Loop through data to make mulitple plots (multi size) ------------------------
for(m in 1:length(All_model_list) ){
  model_Und_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[1],".rds" ))
  model_Mid_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[2],".rds" ))
  model_Sub_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[3],".rds" ))
  model_Can_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[4],".rds" ))
  # model_vert_var_Air <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[5],".rds" ))
  model_vert_shan_Air <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[6],".rds" ))
  model_UndLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[7],".rds" ))
  model_MidLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[8],".rds" ))
  model_SubLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[9],".rds" ))
  model_CanLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[10],".rds" ))
  # model_vert_var_GEDI <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[11],".rds" ))
  model_vert_shan_GEDI <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[12],".rds" ))
  
  # Generalized ----
  combined <- rbind(#mcmc_intervals_data(FRic_chapter1_full,prob=0.8,prob_outer = 0.95),
    mcmc_intervals_data(model_Und_Air_AreaCor, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_Mid_Air_AreaCor, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_Sub_Air_AreaCor, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_Can_Air_AreaCor, prob=0.8, prob_outer = 0.95),
    # mcmc_intervals_data(model_vert_var_Air, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_vert_shan_Air, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_UndLAI_GEDI_AreaCor, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_MidLAI_GEDI_AreaCor, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_SubLAI_GEDI_AreaCor, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_CanLAI_GEDI_AreaCor, prob=0.8, prob_outer = 0.95),
    # mcmc_intervals_data(model_vert_var_GEDI, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_vert_shan_GEDI, prob=0.8, prob_outer = 0.95)
  )
  
  combined$model <- rep(c(# "Model: ED", "Model: CWED", "Model: SWED_30m60m", "Model: SWED_30m60m90m120m"
    "Model: Air - Und",
    "Model: Air - Mid",
    "Model: Air - Sub",
    "Model: Air - Can",
    #"Model: Air - var",
    "Model: Air - shan",
    "Model: GEDI - Und",
    "Model: GEDI - Mid",
    "Model: GEDI - Sub",
    "Model: GEDI - Can",
    #"Model: GEDI - var",
    "Model: GEDI - shan"), 
    c(# nrow(mcmc_intervals_data(model_ED)),
      nrow(mcmc_intervals_data(model_Und_Air_AreaCor)),
      nrow(mcmc_intervals_data(model_Mid_Air_AreaCor)),
      nrow(mcmc_intervals_data(model_Sub_Air_AreaCor)),
      nrow(mcmc_intervals_data(model_Can_Air_AreaCor)),
      #nrow(mcmc_intervals_data(model_vert_var_Air)),
      nrow(mcmc_intervals_data(model_vert_shan_Air)),
      nrow(mcmc_intervals_data(model_UndLAI_GEDI_AreaCor)),
      nrow(mcmc_intervals_data(model_MidLAI_GEDI_AreaCor)),
      nrow(mcmc_intervals_data(model_SubLAI_GEDI_AreaCor)),
      nrow(mcmc_intervals_data(model_CanLAI_GEDI_AreaCor)),
      #nrow(mcmc_intervals_data(model_vert_var_GEDI)),
      nrow(mcmc_intervals_data(model_vert_shan_GEDI))
    ) 
  )
  
  # Now keep only parameters of interest and reorder as needed ------------------
  combined_test <- combined%>%filter(
    # Structure Metrics 
      # combined$parameter== "b_vert_var_GEDI.s"|       # 8    # Astrix 
      combined$parameter== "b_vert_shan_GEDI.s"|      # 16,  # Filled Circle
      combined$parameter== "b_UndLAI_GEDI_AreaCor.s"| # 25,  # Down Hollow Triangle
      combined$parameter== "b_MidLAI_GEDI_AreaCor.s"| # 1,   # Hollow Circle
      combined$parameter== "b_SubLAI_GEDI_AreaCor.s"| # 14,  # Square with Triangle
      combined$parameter== "b_CanLAI_GEDI_AreaCor.s"| # 9,   # Diamond with Plus
      
      # combined$parameter== "b_vert_var_Air.s"|    #  15,  # Filled Square
      combined$parameter== "b_vert_shan_Air.s"|   #  2,   # Hollow Triangle 
      combined$parameter== "b_Und_Air_AreaCor.s"| #  0,   # Hollow Square
      combined$parameter== "b_Mid_Air_AreaCor.s"| #  18,  # Filled Diamond
      combined$parameter== "b_Sub_Air_AreaCor.s"| #  17,  # Filled Triangle
      combined$parameter== "b_Can_Air_AreaCor.s"| #  5,   # Hollow Diamond
      # Forest Area:
      combined$parameter== "b_Area_Forest_AreaCor.s"|
      # Climate/Enviro Metrics:
      combined$parameter== "b_Latitude.s"|
      combined$parameter== "b_Elevation.s"|
      combined$parameter== "b_temp_range.s"|
      combined$parameter== "b_precip_total.s"
  )
  
  # seq(from=0,to=2,by=0.075)
  # Adjust Thickness of plots ---------
  for(s in 1:length(bar_size)){
    
    if(bar_size[s]==2){
      pos <- position_nudge(y = 
                              ifelse(combined_test$model ==  "Model: Air - Can",   0.825,#  0.6,
                              ifelse(combined_test$model ==  "Model: GEDI - Can",  0.750,#  0.15,
                              ifelse(combined_test$model ==  "Model: Air - Sub",   0.675,#  0.675,
                              ifelse(combined_test$model ==  "Model: GEDI - Sub",  0.6  ,#  0.225,
                              ifelse(combined_test$model ==  "Model: Air - Mid",   0.525,#  0.750,
                              ifelse(combined_test$model ==  "Model: GEDI - Mid",  0.450,#  0.3, 
                              ifelse(combined_test$model ==  "Model: Air - Und",   0.375,#  0.825,
                              ifelse(combined_test$model ==  "Model: GEDI - Und",  0.3  ,#  0.375,
                              ifelse(combined_test$model ==  "Model: Air - shan",  0.225,#  0.450,
                              ifelse(combined_test$model ==  "Model: GEDI - shan", 0.15 ,#  0,
                              #ifelse(combined_test$model ==  "Model: Air - var",   0.075,#  0.525,
                              #ifelse(combined_test$model ==  "Model: GEDI - var",  0 ,   #  0.075,
                                     0.9
                              ))))))))))#))
      )
    }
    
    if(bar_size[s]==10){
      pos <- position_nudge(y = ifelse(combined_test$model ==  "Model: Air - Und",   0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: Air - Mid",   0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: Air - Sub",   0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: Air - Can",   0.4, # 0.2,
                                #ifelse(combined_test$model ==  "Model: Air - var",   0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: Air - shan",  0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: GEDI - Und",  0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: GEDI - Mid",  0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: GEDI - Sub",  0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: GEDI - Can",  0.4, # 0.2,
                                #ifelse(combined_test$model ==  "Model: GEDI - var",  0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: GEDI - shan", 0.4, # 0.2,
                                       0.2
                                ))))))))))#))
      )
    }
    
    # Combined plots -------------
    Figure <- ggplot(combined_test, 
                     aes(x = m, y = parameter, color = ifelse(ll < 0 & hh < 0, '#FFC107', #'orange3',  # '#CC6666',
                                                              ifelse(ll > 0 & hh > 0,  '#1E88E5', #'cyan3',  #'#66CC99', 
                                                                     'grey'
                                                              )   ) )) +scale_color_identity()+
      
      geom_linerange(aes(xmin = l, xmax = h), position = pos, 
                     size=bar_size[s]
                     # size=10
      )+ # adds internal confidence
      geom_linerange(aes(xmin = ll, xmax = hh), position = pos)+ # adds outer confidence 
      #geom_point(position = pos, color="black", shape=combined_test$parameter) +
      
      geom_point(data=combined_test, 
                 aes(shape=model), 
                 position = pos,
                 color="black", size=2) +
      # Icons are in alphabetical order by name:
      scale_shape_manual(values = c( 5,   # Hollow Diamond       # Model: Air - Can
                                     1,   # Hollow Circle        # Model: Air -Mid
                                     9,   # Diamond with Plus    # Model: Air - shan
                                     2,   # Hollow Triangle      # Model: Air - Sub
                                     0,   # Hollow Square        # Model: Air - Und
                                     #25,  # Down Hollow Triangle # Model: Air - var
                                     18,  # Filled Diamond       # Model: GEDI - Can
                                     16,  # Filled Circle        # Model: GEDI - Mid
                                     12,  # Square with Plus     # Model: GEDI - shan
                                     17,  # Filled Triangle      # Model: GEDI - Sub
                                     15#,  # Filled Square        # Model: GEDI - Und
                                     #14   # Square with Triangle # Model: GEDI - var
      ) )+
      
      ggplot2::theme_classic()+
      # ggtitle("Functional Diversity: ") +
      xlab("Parameter Estimate") + ylab("Parameter Name")
    
    Figure + scale_y_discrete(
      limits = c(
        # Grouped by LiDAR Type:
        #  "b_vert_var_GEDI.s",
        #  "b_vert_shan_GEDI.s",
        #  "b_UndLAI_GEDI_AreaCor.s",
        #  "b_MidLAI_GEDI_AreaCor.s",
        #  "b_SubLAI_GEDI_AreaCor.s",
        #  "b_CanLAI_GEDI_AreaCor.s",
        #
        #  "b_vert_var_Air.s",
        #  "b_vert_shan_Air.s",
        #  "b_Und_Air_AreaCor.s",
        #  "b_Mid_Air_AreaCor.s",
        #  "b_Sub_Air_AreaCor.s",
        #  "b_Can_Air_AreaCor.s",
        #
        #  "b_Area_Forest_AreaCor.s",
        # 
        #  "b_Latitude.s",
        #  "b_Elevation.s",
        #  "b_temp_range.s",
        #  "b_precip_total.s"
        
        # Paired Metrics Version:
        
        #"b_vert_var_GEDI.s",
        #"b_vert_var_Air.s",
        
        "b_vert_shan_GEDI.s",
        "b_vert_shan_Air.s",
        
        "b_UndLAI_GEDI_AreaCor.s",
        "b_Und_Air_AreaCor.s",
        
        "b_MidLAI_GEDI_AreaCor.s",
        "b_Mid_Air_AreaCor.s",
        
        "b_SubLAI_GEDI_AreaCor.s",
        "b_Sub_Air_AreaCor.s",
        
        "b_CanLAI_GEDI_AreaCor.s",
        "b_Can_Air_AreaCor.s",
        
        "b_Area_Forest_AreaCor.s",
        
        "b_precip_total.s",
        "b_temp_range.s",
        "b_Elevation.s",
        "b_Latitude.s"
      ),
      labels=c( 
        # Grouped by LiDAR Type:
        # "Var (GEDI)",
        # "Shan (GEDI)",
        # "Und (GEDI)",
        # "Mid (GEDI)",
        # "Sub (GEDI)",
        # "Can (GEDI)",
        # 
        # "Var (Air)",
        # "Shan (Air)",
        # "Und (Air)",
        # "Mid (Air)",
        # "Sub (Air)",
        # "Can (Air)",
        # 
        # "Forest Area",
        # 
        # "Latitude",
        # "Elevation",
        # "Temperature Range",
        # "Precipitation"
        
        # Paired Metrics Version:
       # "Var (GEDI)",
       # "Var (Air)",
        
        "Shan (GEDI)",
        "Shan (Air)",
        
        "Und (GEDI)",
        "Und (Air)",
        
        "Mid (GEDI)",
        "Mid (Air)",
        
        "Sub (GEDI)",
        "Sub (Air)",
        
        "Can (GEDI)",
        "Can (Air)",
        
        "Forest Area",
        
        "Precipitation",
        "Temperature Range",
        "Elevation",
        "Latitude"
        
      )
    ) +
      geom_vline(xintercept = 0)+
      theme(panel.grid.major.y = element_line(color = "grey23",
                                              size = 0.5,
                                              linetype = 3),
            axis.text = element_text(face=1.5,vjust=-2.5)
      )
    
    # Save Figure Output -------------------------------------------------------
    if(bar_size[s]==10){
      ggsave(
        # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
        paste0(main_wd, "/Data/Models/ModelOutputs/Model_", All_model_list[m],"_chapter3","_ParameterPlot.png"),
        plot = last_plot(),
        width = 7, height = 8
      )
    } # Save: large size 
    
    if(bar_size[s]==2){
      ggsave(
        # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
        paste0(main_wd, "/Data/Models/ModelOutputs/Model_", All_model_list[m],"_chapter3","_ParameterPlot_small.png"),
        plot = last_plot(),
        width = 7, height = 8
      )
    } # Save: small size 
  } # for loop [s]: bar size 
  
  print(paste0("Plot:   ", All_model_list[m],"     Done!" ) )
} # for [m]: model_names


################################################################################
# SUPPLEMENTAL PLOTS (NOT USED)
################################################################################
# Make plots of points per structural metric and other metrics of interest -----
# Supplemental plots, not used in final paper
################################################################################
for(i in 1:12 ){
  
  #p1<-  
  ggplot(Cont_US ) +
    geom_sf(fill = "grey90") +
    geom_sf(data = NEON_East, color = "black", fill = "grey50")+
    geom_sf(data = NEON_Mid, color = "black", fill = "grey")+
    geom_sf(# aes(color = BBS_StPoint_Locations_sf Hand.wing.Index),
      aes_string(color= names(BBS_StPoint_Locations_sf_B)[i+3] # +3 because 4th column is the first metrics of interest 
      ),
      size = 2.5,
      data = BBS_StPoint_Locations_sf_B # Subset columns 
    ) +
    # labs(fill = list_metric_names_map[i])+
    scale_color_viridis_c() +
    coord_sf()+
    theme(panel.background = element_rect(fill = NA),
          legend.position="inside",
          legend.justification = c("left", "bottom"),
          legend.box.background = element_rect(),
          legend.box.margin = margin(2, 2, 2, 2)
    )# +
  # ggplot2::theme_classic()
  
  
  
  ggsave(
    # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
    paste0(main_wd, "/Data/LiDAR/Plots/Geographic/StructureMetricPlot_", list_metric_names_map[i],"_Map_chapter3",".png"),
    plot = last_plot(),
    width = 9, height = 5
  )
  
  
}

################################################################################
# Plot data Distributions:  ----------------------------------------------------
# Ultimately just used for data exploration (can skip)
################################################################################
list_Air_metrics <- c(  "vert_var_Air.s",
                        "vert_shan_Air.s",
                        "Und_Air_AreaCor.s",
                        "Mid_Air_AreaCor.s",
                        "Sub_Air_AreaCor.s",
                        "Can_Air_AreaCor.s")

list_GEDI_metrics <- c(  "vert_var_GEDI.s",
                         "vert_shan_GEDI.s",
                         "UndLAI_GEDI_AreaCor.s",
                         "MidLAI_GEDI_AreaCor.s",
                         "SubLAI_GEDI_AreaCor.s",
                         "CanLAI_GEDI_AreaCor.s")

list_metric_names <- c("Variance", "Shannon", "Understory", "Midstory", "Subcanopy", "Canopy")



for(i in 1:length(list_metric_names) ){
  # Filter out one metric at a time to plot
  test_Air <- df%>%select(RTENO, lat, long, list_Air_metrics[i])%>%mutate(Type="Air")
  colnames(test_Air) <- c("RTENO", "lat", "long", "Structure", "Type")
  test_GEDI <- df%>%select(RTENO, lat, long, list_GEDI_metrics[i])%>%mutate(Type="GEDI")
  colnames(test_GEDI) <- c("RTENO", "lat", "long", "Structure", "Type")
  # Combine Air and GEDI together
  df_test <- rbind(test_Air ,test_GEDI)
  
  # Plot
  p1 <- df_test %>%
    ggplot( aes(x=Structure, fill=Type)) +
    geom_histogram( color="#e9ecef", alpha=0.6, position = 'identity', binwidth = 0.25
    ) +
    scale_fill_manual(values=c("#69b3a2", "#404080")) +
    #theme_ipsum() +
    ggplot2::theme_classic()+
    theme(panel.grid.major.y = element_line(color = 'grey',#"red",
                                            size = 0.5,
                                            linetype = 2))+
    labs(fill="")+
    xlab(paste0("Structure Metric: ", list_metric_names[i] ) )+ ylab("Count")+
    ggtitle(paste0("Plot of ", list_metric_names[i]) )
  # Save output
  
  ggsave(
    # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
    paste0(main_wd, "/Data/LiDAR/Plots/Bar/StructureMetricPlot_", list_metric_names[i],"_chapter3","_Global_BarPlot.png"),
    plot = last_plot(),
    width = 9, height = 5
  )
  
  p2 <- ggplot(data=df_test, aes(x=Structure, group=Type, fill=Type)) +
    geom_density(adjust=1.5, alpha=.4) +
    scale_fill_manual(values=c("#69b3a2", "#404080")) +
    # theme_ipsum()+
    ggplot2::theme_classic()+
    theme(panel.grid.major.y = element_line(color = 'grey',#"red",
                                            size = 0.5,
                                            linetype = 2))+
    labs(fill="")+
    xlab(paste0("Structure Metric: ", list_metric_names[i] ) )+ ylab("Count") +
    ggtitle(paste0("Plot of ", list_metric_names[i]) )+
    # scale_x_continuous(limits=c(-7,7)  )
    xlim(-5.5, 5.5)
  
  ggsave(
    # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
    paste0(main_wd, "/Data/LiDAR/Plots/Density/StructureMetricPlot_", list_metric_names[i],"_chapter3","_Global_DensityPlot.png"),
    plot = last_plot(),
    width = 9, height = 5
  )
  
  # Identify only points that overlap with Regional Domains 
  df_test_East <- df_test%>%filter(RTENO %in% c(OverlapPtsList_East))
  df_test_Mid <- df_test%>%filter(RTENO %in% c(OverlapPtsList_Mid))
  df_test_West <- df_test%>%filter(RTENO %in% c(OverlapPtsList_West))
  
  list_regions <- c("East", "Central", "West")
  
  for(k in 1:length(list_regions)){
    
    if(list_regions[k]=="East"){
      df_region <- df_test_East
    }
    if(list_regions[k]=="Central"){
      df_region <- df_test_Mid
    }
    if(list_regions[k]=="West"){
      df_region <- df_test_West
    }
    
    
    p3 <- df_region %>%
      ggplot( aes(x=Structure, fill=Type)) +
      geom_histogram( color="#e9ecef", alpha=0.6, position = 'identity', binwidth = 0.25
      ) +
      scale_fill_manual(values=c("#69b3a2", "#404080")) +
      #theme_ipsum() +
      ggplot2::theme_classic()+
      theme(panel.grid.major.y = element_line(color = 'grey',#"red",
                                              size = 0.5,
                                              linetype = 2))+
      labs(fill="")+
      xlab(paste0("Structure Metric: ", list_metric_names[i] ) )+ ylab("Count")+
      ggtitle(paste0("Plot of ",list_regions[k]," ", list_metric_names[i]) )
    # Save output
    ggsave(
      # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
      paste0(main_wd, "/Data/LiDAR/Plots/Bar/StructureMetricPlot_", list_metric_names[i],"_chapter3_",list_regions[k],"_BarPlot.png"),
      plot = last_plot(),
      width = 9, height = 5
    )
    
    p4 <- ggplot(data=df_region, aes(x=Structure, group=Type, fill=Type)) +
      geom_density(adjust=1.5, alpha=.4) +
      scale_fill_manual(values=c("#69b3a2", "#404080")) +
      # theme_ipsum()+
      ggplot2::theme_classic()+
      theme(panel.grid.major.y = element_line(color = 'grey',#"red",
                                              size = 0.5,
                                              linetype = 2))+
      labs(fill="")+
      xlab(paste0("Structure Metric: ", list_metric_names[i] ) )+ ylab("Count") +
      ggtitle(paste0("Plot of ",list_regions[k]," ", list_metric_names[i]) )+
      # scale_x_continuous(limits=c(-7,7)  )
      xlim(-5.5, 5.5)
    
    ggsave(
      # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
      paste0(main_wd, "/Data/LiDAR/Plots/Density/StructureMetricPlot_", list_metric_names[i],"_chapter3_",list_regions[k],"_DensityPlot.png"),
      plot = last_plot(),
      width = 9, height = 5
    )
    
    
  }# for loop[k]: number of regions 
  
  list_regions <- NA # Reset just in case
  
}


