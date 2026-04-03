################################################################################
# Paper Title: Validating the Use of GEDI-Derived Habitat Structure in Biodiversity Studies
# 
# Step 11: Run Models
# R Version: 4.4.0
#
# Input:
# Chp3_model_data.csv
# 
# Output:
#
# Purpose: Running Models 
################################################################################
# Load packages ----------------------------------------------------------------
library(ggplot2)
library(cowplot)
library(bayestestR)
library(bayesplot)
library(rstan)
# library(brmstools)
library(brms)
library(tidybayes)
library(tidyverse)
library(dplyr)

################################################################################
# Load Data --------------------------------------------------------------------
main_wd <- "/Users/Author/Documents/Documents/PhD/Chapter3/"

df_models <- read.csv( paste0(main_wd, "Data/Combined/Chp3_model_data.csv") )

################################################################################
# Prep Model Data and Priors: --------------------------------------------------
################################################################################
df <- df_models

# Set RTENO as factor:
df$RTENO.factor <- as.factor(df$RTENO)

# For the canopy foraging trait, convert 0 to small value so beta dist can be fit
df$ForStrat.canopy[df$ForStrat.canopy==0] <- .00001


# Scale Covariate Data ---------------------------------------------------------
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

# Test for Correlations of Independent Variables  ------------------------------
GGally::ggcorr(df[,c(
  # Airborne Structure Metrics 
  "vert_var_Air.s",
  "vert_shan_Air.s",
  "Und_Air_AreaCor.s",
  "Mid_Air_AreaCor.s",
  "Sub_Air_AreaCor.s",
  "Can_Air_AreaCor.s",
  
  # Climate/Enviro Metrics:
  "Latitude.s",
  "Elevation.s",
  "temp_range.s",
  "temp_ave.s",
  "precip_total.s",
  
  # GEDI Structure Metrics 
  "vert_var_GEDI.s",
  "vert_shan_GEDI.s",
  "UndLAI_GEDI_AreaCor.s",
  "MidLAI_GEDI_AreaCor.s",
  "SubLAI_GEDI_AreaCor.s",
  "CanLAI_GEDI_AreaCor.s",
  
  # Forest Area
  "Area_Forest_AreaCor.s"# ,
  #"Area_Forest"
  
)], label = TRUE, label_alpha = TRUE, nbreaks = 7, label_round = 2)


################################################################################
# Get Priors ----
get_prior(species.richness ~ 
            # Structure Metrics 
            vert_var_GEDI.s+
            vert_shan_GEDI.s+
            UndLAI_GEDI_AreaCor.s+
            MidLAI_GEDI_AreaCor.s+
            SubLAI_GEDI_AreaCor.s+
            CanLAI_GEDI_AreaCor.s+
            
            vert_var_Air.s +
            vert_shan_Air.s +
            Und_Air_AreaCor.s +
            Mid_Air_AreaCor.s +
            Sub_Air_AreaCor.s +
            Can_Air_AreaCor.s +
            
            # Forest Area:
            Area_Forest_AreaCor.s +
            
            # Climate/Enviro Metrics:
            Latitude.s +
            Elevation.s +
            
            temp_range.s+
            temp_ave.s+
            precip_total.s+
            
            (1|RTENO.factor),
          
          data = df,
          family = poisson())

# Start of Priors --------------------------------------------------------------
# Generalized Priors ----
prior_Generalized <- c(
                       # Covariates
                       prior(normal(0,2), class = 'b'), # All covariates 
                       
                       # Intercept
                       # prior(student_t(3, 0, 2.5), class = 'Intercept') # Degrees Freedom, Mean, SD
                       prior(student_t(30, 0, 1), class = 'Intercept')
                       )

# Generalize Hurdle Model priors ----
prior_Generalized_hu <- c(prior_Generalized,
                          prior(beta(1, 1), class = 'hu'),
                          prior(student_t(30, 0, 1), class = 'sd', coef='Intercept', group='RTENO.factor'),
                          prior(student_t(30, 0, 1), class = 'sd', group='RTENO.factor'),
                          # prior(gamma(2,1), class = 'shape')
                          prior(gamma(1.5,0.5), class = 'shape')
                          )

################################################################################
# Specify Models: --------------------------------------------------------------
################################################################################


################################################################################
# CWM Trait Models ---------------------------------------
# colnames(CWM)
# colnames(df)

# Trait_ID <- colnames(CWM[2:length(colnames(CWM)) ])
# Trait_ID <- colnames(CWM[2:39])
# Trait_ID <- c("ForStrat.ground","ForStrat.canopy") # ForStrat.understory
# Trait_ID <- c("Diet.Inv","Diet.Seed","BodyMass.Value") # ForStrat.understory
CommunityDiv_ID <- colnames(df[c(2,8,6,3,4) ])
Species_ID <- colnames(df[c(12:24) ])
# Trait_ID <- colnames(df[25:62])
Trait_ID <- c("ForStrat.canopy", "ForStrat.ground","Diet.Inv", "Diet.Seed", "BodyMass.Value")
# i=1 # Testing 

Diversity_List <- c(CommunityDiv_ID, Species_ID, Trait_ID)
# length(Diversity_List) #23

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
  "GEDI_Var",
  "GEDI_Shan"
)
# length(Model_List) #12

# 276 models in total (23*12)

# If some but not all run, remove already run from list:
# Diversity_List <- Diversity_List[19:length(Diversity_List)]
# All_model_list <- All_model_list[19:length(All_model_list)] # 15 remaining

# Loop through Model_List:------------------------------------------------------
for(i in 1:length(Diversity_List) ){ # List of all response variables (23)
#for(i in 1:4 ){ # Run shorter amount 
#for(i in 1:1 ){ # Test
  
  # Select Data for individual response variable:
  df_temp <- df%>%select(RTENO, Diversity_List[i])
  colnames(df_temp) <- c("RTENO", "Diversity") # rename column so it's standarized for the formulation
  
  # Add single Diversity response variable back to main dataframe (now with new name)
  df2 <- df%>%left_join(df_temp, by="RTENO")
  
  # Rescale Foraging and Diet traits so that they can be used in beta distributions:
  if(Diversity_List[i]=="ForStrat.canopy"|| Diversity_List[i]== "ForStrat.ground"|| Diversity_List[i]=="Diet.Inv" || Diversity_List[i]=="Diet.Seed"){ # Rescale % to be from 0 to 1 so that beta can work
    df2[,"Diversity"] <- df2[,"Diversity"]/100
  }
  
  # Hurdle_gamma Models --------------------------------------------------------
  if(Diversity_List[i] %in% Species_ID ){
    
    # Remove Routes that fall outside of species range:
    df2 <- df2%>%filter(Diversity!="Out")
    df2$Diversity <- as.numeric(df2$Diversity)
    
    # "AIR_Und_AreaCor"
    model_Und_Air_AreaCor <- brm(Diversity ~  
                             # Forest Area
                             Area_Forest_AreaCor.s + # Forest Area (NLCD)
                            
                             # Structure Metrics 
                             Und_Air_AreaCor.s+ # Understory Amount 
                             
                             # Climate Covariates
                             Latitude.s+# Latitude
                             Elevation.s + # Elevation 
                             temp_range.s+ # Temperature Range
                             # temp_ave.s + # Temperature Average (Highly Correlated with latitude)
                             precip_total.s+ # Total Average Precipitation
                             
                             # Random effects
                             (1|RTENO.factor),
                           hu ~ 1, # hurdle model 
                           
                           data = df2,    
                           family = 'hurdle_gamma',# 'beta', # 'binomial', #'gamma',
                           file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[1] ), # DiversityCategory_List[i] removed since already in name
                           iter= 10000,
                           cores = 4,
                           # prior=prior_ED,
                           prior= prior_Generalized_hu, # prior_Air_Und_hu,
                           control = list(adapt_delta = 0.999,
                                          max_treedepth = 20),
                           save_pars = save_pars(all = TRUE),
                           file_refit = 'always')
    
    # "AIR_Mid_AreaCor"   
    model_Mid_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                                    Mid_Air_AreaCor.s,  # Update
                                   # prior= prior_Air_Mid_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[2] ) # DiversityCategory_List[i] removed since already in name
                                   )

    # "AIR_Sub_AreaCor"   
    model_Sub_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                                    Sub_Air_AreaCor.s, # Update
                                   # prior= prior_Air_Sub_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[3] ) # DiversityCategory_List[i] removed since already in name
                                   )
    # "AIR_Can_AreaCor"
    model_Can_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                                    Can_Air_AreaCor.s, # Update
                                   # prior= prior_Air_Can_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[4] ) # DiversityCategory_List[i] removed since already in name
                                   )
    # "AIR_Var_AreaCor"
    model_vert_var_Air <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                                    vert_var_Air.s, # Update
                                   # prior= prior_Air_Var_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[5] ) # DiversityCategory_List[i] removed since already in name
                                   )
    # "AIR_Shan_AreaCor"
    model_vert_shan_Air <- update(model_Und_Air_AreaCor, # Keep 
                                  formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                                   vert_shan_Air.s, # Update
                                  # prior= prior_Air_Var_hu, # Update
                                  newdata=df2,
                                  file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[6] ) # DiversityCategory_List[i] removed since already in name
                                  )
    
    # "GEDI_Und_AreaCor"  
    model_UndLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                  formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                                   UndLAI_GEDI_AreaCor.s, # Update
                                  # prior= prior_Air_Var_hu, # Update
                                  newdata=df2,
                                  file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[7] ) # DiversityCategory_List[i] removed since already in name
                                  )
    
    # "GEDI_Mid_AreaCor" 
    model_MidLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                                         MidLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[8] ) # DiversityCategory_List[i] removed since already in name
                                        )
    
    # "GEDI_Sub_AreaCor"  
    model_SubLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                                         SubLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[9] ) # DiversityCategory_List[i] removed since already in name
                                        )
    
    # "GEDI_Can_AreaCor"  
    model_CanLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                                         CanLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[10] ) # DiversityCategory_List[i] removed since already in name
                                        )
    
    # "GEDI_Var_AreaCor"  
    model_vert_var_GEDI <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                                         vert_var_GEDI.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[11] ) # DiversityCategory_List[i] removed since already in name
                                  )
    
    # "GEDI_Shan_AreaCor"
    model_vert_shan_GEDI <- update(model_Und_Air_AreaCor, # Keep 
                                  formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                                   vert_shan_GEDI.s, # Update
                                  # prior= prior_Air_Var_hu, # Update
                                  newdata=df2,
                                  file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[12] ) # DiversityCategory_List[i] removed since already in name
                                  )
  } # End if statement: Hurdle Gamma (Abundances)
  
  # Poisson Models --------------------------------------------------------
  if(Diversity_List[i]== "species.richness" ){
    # i=1 # Testing
    # "AIR_Und_AreaCor"
    model_Und_Air_AreaCor <- brm(Diversity ~  
                                   # Forest Area
                                   Area_Forest_AreaCor.s + # Forest Area (NLCD)
                                   
                                   # Structure Metrics 
                                   Und_Air_AreaCor.s+ # Understory Amount 
                                   
                                   # Climate Covariates
                                   Latitude.s+# Latitude
                                   Elevation.s + # Elevation 
                                   temp_range.s+ # Temperature Range
                                   # temp_ave.s + # Temperature Average (Highly Correlated with latitude)
                                   precip_total.s+ # Total Average Precipitation
                                   
                                   # Random effects
                                   (1|RTENO.factor),
                                 # hu ~ 1, # hurdle model 
                                 
                                 data = df2,    
                                 family = 'poisson', # 'hurdle_gamma',# 'beta', # 'binomial', #'gamma','poisson',
                                 file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[1] ),
                                 iter= 10000,
                                 cores = 4,
                                 # prior=prior_ED,
                                 prior= prior_Generalized, # prior_Generalized_hu, # prior_Air_Und_hu,
                                 control = list(adapt_delta = 0.999,
                                                max_treedepth = 20),
                                 save_pars = save_pars(all = TRUE),
                                 file_refit = 'always')
    
    # "AIR_Mid_AreaCor"   
    model_Mid_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     Mid_Air_AreaCor.s,  # Update
                                   # prior= prior_Air_Mid_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[2] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "AIR_Sub_AreaCor"   
    model_Sub_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     Sub_Air_AreaCor.s, # Update
                                   # prior= prior_Air_Sub_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[3] ) # DiversityCategory_List[i] removed since already in name
    )
    # "AIR_Can_AreaCor"
    model_Can_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     Can_Air_AreaCor.s, # Update
                                   # prior= prior_Air_Can_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[4] ) # DiversityCategory_List[i] removed since already in name
    )
    # "AIR_Var_AreaCor"
    model_vert_var_Air <-update(model_Und_Air_AreaCor, # Keep 
                                formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                  vert_var_Air.s, # Update
                                # prior= prior_Air_Var_hu, # Update
                                newdata=df2,
                                file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[5] ) # DiversityCategory_List[i] removed since already in name
    )
    # "AIR_Shan_AreaCor"
    model_vert_shan_Air <- update(model_Und_Air_AreaCor, # Keep 
                                  formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                    vert_shan_Air.s, # Update
                                  # prior= prior_Air_Var_hu, # Update
                                  newdata=df2,
                                  file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[6] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Und_AreaCor"  
    model_UndLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          UndLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[7] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Mid_AreaCor" 
    model_MidLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          MidLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[8] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Sub_AreaCor"  
    model_SubLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          SubLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[9] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Can_AreaCor"  
    model_CanLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          CanLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[10] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Var_AreaCor"  
    model_vert_var_GEDI <- update(model_Und_Air_AreaCor, # Keep 
                                  formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                    vert_var_GEDI.s, # Update
                                  # prior= prior_Air_Var_hu, # Update
                                  newdata=df2,
                                  file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[11] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Shan_AreaCor"
    model_vert_shan_GEDI <- update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     vert_shan_GEDI.s, # Update
                                   # prior= prior_Air_Var_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[12] ) # DiversityCategory_List[i] removed since already in name
    )
  } # End if statement: Poisson (SpRich)
  
  # Beta Models --------------------------------------------------------
  if(Diversity_List[i]== "SimpsonDiv" || Diversity_List[i]=="FEven" || Diversity_List[i]== "FDivergence"|| Diversity_List[i]== "Diet.Inv" || Diversity_List[i]== "Diet.Seed"|| Diversity_List[i]== "ForStrat.ground"|| Diversity_List[i]=="ForStrat.canopy"){
    # i=1 # Testing
    # "AIR_Und_AreaCor"
    model_Und_Air_AreaCor <- brm(Diversity ~  
                                   # Forest Area
                                   Area_Forest_AreaCor.s + # Forest Area (NLCD)
                                   
                                   # Structure Metrics 
                                   Und_Air_AreaCor.s+ # Understory Amount 
                                   
                                   # Climate Covariates
                                   Latitude.s+# Latitude
                                   Elevation.s + # Elevation 
                                   temp_range.s+ # Temperature Range
                                   # temp_ave.s + # Temperature Average (Highly Correlated with latitude)
                                   precip_total.s+ # Total Average Precipitation
                                   
                                   # Random effects
                                   (1|RTENO.factor),
                                 # hu ~ 1, # hurdle model 
                                 
                                 data = df2,    
                                 family = 'beta', # 'hurdle_gamma',# 'beta', # 'binomial', #'gamma','poisson',
                                 file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[1] ),
                                 iter= 10000,
                                 cores = 4,
                                 # prior=prior_ED,
                                 prior= prior_Generalized, # prior_Generalized_hu, # prior_Air_Und_hu,
                                 control = list(adapt_delta = 0.999,
                                                max_treedepth = 20),
                                 save_pars = save_pars(all = TRUE),
                                 file_refit = 'always')
    
    # "AIR_Mid_AreaCor"   
    model_Mid_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     Mid_Air_AreaCor.s,  # Update
                                   # prior= prior_Air_Mid_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[2] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "AIR_Sub_AreaCor"   
    model_Sub_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     Sub_Air_AreaCor.s, # Update
                                   # prior= prior_Air_Sub_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[3] ) # DiversityCategory_List[i] removed since already in name
    )
    # "AIR_Can_AreaCor"
    model_Can_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     Can_Air_AreaCor.s, # Update
                                   # prior= prior_Air_Can_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[4] ) # DiversityCategory_List[i] removed since already in name
    )
    # "AIR_Var_AreaCor"
    model_vert_var_Air <-update(model_Und_Air_AreaCor, # Keep 
                                formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                  vert_var_Air.s, # Update
                                # prior= prior_Air_Var_hu, # Update
                                newdata=df2,
                                file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[5] ) # DiversityCategory_List[i] removed since already in name
    )
    # "AIR_Shan_AreaCor"
    model_vert_shan_Air <- update(model_Und_Air_AreaCor, # Keep 
                                  formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                    vert_shan_Air.s, # Update
                                  # prior= prior_Air_Var_hu, # Update
                                  newdata=df2,
                                  file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[6] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Und_AreaCor"  
    model_UndLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          UndLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[7] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Mid_AreaCor" 
    model_MidLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          MidLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[8] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Sub_AreaCor"  
    model_SubLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          SubLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[9] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Can_AreaCor"  
    model_CanLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          CanLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[10] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Var_AreaCor"  
    model_vert_var_GEDI <- update(model_Und_Air_AreaCor, # Keep 
                                  formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                    vert_var_GEDI.s, # Update
                                  # prior= prior_Air_Var_hu, # Update
                                  newdata=df2,
                                  file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[11] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Shan_AreaCor"
    model_vert_shan_GEDI <- update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     vert_shan_GEDI.s, # Update
                                   # prior= prior_Air_Var_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[12] ) # DiversityCategory_List[i] removed since already in name
    )
  } # End if statement: Beta (Simpsons, FRven, GDiv, Diet (x2), Foraging(x2) )
  
  # Gaussian Models --------------------------------------------------------
  if(Diversity_List[i]== "SES.FRic" ){
    # "AIR_Und_AreaCor"
    model_Und_Air_AreaCor <- brm(Diversity ~  
                                   # Forest Area
                                   Area_Forest_AreaCor.s + # Forest Area (NLCD)
                                   
                                   # Structure Metrics 
                                   Und_Air_AreaCor.s+ # Understory Amount 
                                   
                                   # Climate Covariates
                                   Latitude.s+# Latitude
                                   Elevation.s + # Elevation 
                                   temp_range.s+ # Temperature Range
                                   # temp_ave.s + # Temperature Average (Highly Correlated with latitude)
                                   precip_total.s+ # Total Average Precipitation
                                   
                                   # Random effects
                                   (1|RTENO.factor),
                                 # hu ~ 1, # hurdle model 
                                 
                                 data = df2,    
                                 family = 'gaussian', # 'hurdle_gamma',# 'beta', # 'binomial', #'gamma','poisson',
                                 file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[1] ),
                                 iter= 10000,
                                 cores = 4,
                                 # prior=prior_ED,
                                 prior= prior_Generalized, # prior_Generalized_hu, # prior_Air_Und_hu,
                                 control = list(adapt_delta = 0.999,
                                                max_treedepth = 20),
                                 save_pars = save_pars(all = TRUE),
                                 file_refit = 'always')
    
    # "AIR_Mid_AreaCor"   
    model_Mid_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     Mid_Air_AreaCor.s,  # Update
                                   # prior= prior_Air_Mid_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[2] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "AIR_Sub_AreaCor"   
    model_Sub_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     Sub_Air_AreaCor.s, # Update
                                   # prior= prior_Air_Sub_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[3] ) # DiversityCategory_List[i] removed since already in name
    )
    # "AIR_Can_AreaCor"
    model_Can_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     Can_Air_AreaCor.s, # Update
                                   # prior= prior_Air_Can_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[4] ) # DiversityCategory_List[i] removed since already in name
    )
    # "AIR_Var_AreaCor"
    model_vert_var_Air <-update(model_Und_Air_AreaCor, # Keep 
                                formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                  vert_var_Air.s, # Update
                                # prior= prior_Air_Var_hu, # Update
                                newdata=df2,
                                file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[5] ) # DiversityCategory_List[i] removed since already in name
    )
    # "AIR_Shan_AreaCor"
    model_vert_shan_Air <- update(model_Und_Air_AreaCor, # Keep 
                                  formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                    vert_shan_Air.s, # Update
                                  # prior= prior_Air_Var_hu, # Update
                                  newdata=df2,
                                  file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[6] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Und_AreaCor"  
    model_UndLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          UndLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[7] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Mid_AreaCor" 
    model_MidLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          MidLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[8] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Sub_AreaCor"  
    model_SubLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          SubLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[9] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Can_AreaCor"  
    model_CanLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          CanLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[10] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Var_AreaCor"  
    model_vert_var_GEDI <- update(model_Und_Air_AreaCor, # Keep 
                                  formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                    vert_var_GEDI.s, # Update
                                  # prior= prior_Air_Var_hu, # Update
                                  newdata=df2,
                                  file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[11] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Shan_AreaCor"
    model_vert_shan_GEDI <- update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     vert_shan_GEDI.s, # Update
                                   # prior= prior_Air_Var_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[12] ) # DiversityCategory_List[i] removed since already in name
    )
  } # End if statement: Gaussian (FRich)
  
  # Gaussian Models --------------------------------------------------------
  if(Diversity_List[i]== "BodyMass.Value" ){
    # "AIR_Und_AreaCor"
    model_Und_Air_AreaCor <- brm(Diversity ~  
                                   # Forest Area
                                   Area_Forest_AreaCor.s + # Forest Area (NLCD)
                                   
                                   # Structure Metrics 
                                   Und_Air_AreaCor.s+ # Understory Amount 
                                   
                                   # Climate Covariates
                                   Latitude.s+# Latitude
                                   Elevation.s + # Elevation 
                                   temp_range.s+ # Temperature Range
                                   # temp_ave.s + # Temperature Average (Highly Correlated with latitude)
                                   precip_total.s+ # Total Average Precipitation
                                   
                                   # Random effects
                                   (1|RTENO.factor),
                                 # hu ~ 1, # hurdle model 
                                 
                                 data = df2,    
                                 family = 'gamma', # 'gaussian', # 'hurdle_gamma',# 'beta', # 'binomial', #'gamma','poisson',
                                 file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[1] ),
                                 iter= 10000,
                                 cores = 4,
                                 # prior=prior_ED,
                                 prior= prior_Generalized, # prior_Generalized_hu, # prior_Air_Und_hu,
                                 control = list(adapt_delta = 0.999,
                                                max_treedepth = 20),
                                 save_pars = save_pars(all = TRUE),
                                 file_refit = 'always')
    
    # "AIR_Mid_AreaCor"  
    model_Mid_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     Mid_Air_AreaCor.s,  # Update
                                   # prior= prior_Air_Mid_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[2] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "AIR_Sub_AreaCor" 
    model_Sub_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     Sub_Air_AreaCor.s, # Update
                                   # prior= prior_Air_Sub_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[3] ) # DiversityCategory_List[i] removed since already in name
    )
    # "AIR_Can_AreaCor"
    model_Can_Air_AreaCor <-update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     Can_Air_AreaCor.s, # Update
                                   # prior= prior_Air_Can_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[4] ) # DiversityCategory_List[i] removed since already in name
    )
    # "AIR_Var_AreaCor"
    model_vert_var_Air <-update(model_Und_Air_AreaCor, # Keep 
                                formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                  vert_var_Air.s, # Update
                                # prior= prior_Air_Var_hu, # Update
                                newdata=df2,
                                file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[5] ) # DiversityCategory_List[i] removed since already in name
    )
    # "AIR_Shan_AreaCor"
    model_vert_shan_Air <- update(model_Und_Air_AreaCor, # Keep 
                                  formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                    vert_shan_Air.s, # Update
                                  # prior= prior_Air_Var_hu, # Update
                                  newdata=df2,
                                  file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[6] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Und_AreaCor"
    model_UndLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          UndLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[7] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Mid_AreaCor" 
    model_MidLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          MidLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[8] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Sub_AreaCor"
    model_SubLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          SubLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[9] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Can_AreaCor"  
    model_CanLAI_GEDI_AreaCor <- update(model_Und_Air_AreaCor, # Keep 
                                        formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                          CanLAI_GEDI_AreaCor.s, # Update
                                        # prior= prior_Air_Var_hu, # Update
                                        newdata=df2,
                                        file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[10] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Var_AreaCor"  
    model_vert_var_GEDI <- update(model_Und_Air_AreaCor, # Keep 
                                  formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                    vert_var_GEDI.s, # Update
                                  # prior= prior_Air_Var_hu, # Update
                                  newdata=df2,
                                  file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[11] ) # DiversityCategory_List[i] removed since already in name
    )
    
    # "GEDI_Shan_AreaCor"
    model_vert_shan_GEDI <- update(model_Und_Air_AreaCor, # Keep 
                                   formula. = ~ . - Und_Air_AreaCor.s + # Keep
                                     vert_shan_GEDI.s, # Update
                                   # prior= prior_Air_Var_hu, # Update
                                   newdata=df2,
                                   file=paste0("Data/Models/Current/",All_model_list[i],"_chapter3_",Model_List[12] ) # DiversityCategory_List[i] removed since already in name
    )
  } # End if statement: Gamma (Body Mass)
  # End of model generation 
  
  
  # Export Parameter Estimates -------------------------------------------------
  ParEst_model_Und_Air_AreaCor <- describe_posterior(model_Und_Air_AreaCor, rope_ci = 1)%>%as.data.frame()%>%select(1:6,11,12)
  write.csv(ParEst_model_Und_Air_AreaCor, paste0(main_wd,"Data/Models/Current/ParameterEstimates/", All_model_list[i], "_chapter3_",Model_List[1],"_ParameterEstimates",".csv"), row.names = F)
  ParEst_model_Mid_Air_AreaCor <- describe_posterior(model_Mid_Air_AreaCor, rope_ci = 1)%>%as.data.frame()%>%select(1:6,11,12)
  write.csv(ParEst_model_Mid_Air_AreaCor, paste0(main_wd,"Data/Models/Current/ParameterEstimates/", All_model_list[i], "_chapter3_",Model_List[2],"_ParameterEstimates",".csv"), row.names = F)
  ParEst_model_Sub_Air_AreaCor <- describe_posterior(model_Sub_Air_AreaCor, rope_ci = 1)%>%as.data.frame()%>%select(1:6,11,12)
  write.csv(ParEst_model_Sub_Air_AreaCor, paste0(main_wd,"Data/Models/Current/ParameterEstimates/", All_model_list[i], "_chapter3_",Model_List[3],"_ParameterEstimates",".csv"), row.names = F)
  ParEst_model_Can_Air_AreaCor <- describe_posterior(model_Can_Air_AreaCor, rope_ci = 1)%>%as.data.frame()%>%select(1:6,11,12)
  write.csv(ParEst_model_Can_Air_AreaCor, paste0(main_wd,"Data/Models/Current/ParameterEstimates/", All_model_list[i], "_chapter3_",Model_List[4],"_ParameterEstimates",".csv"), row.names = F)
  ParEst_model_vert_var_Air <- describe_posterior(model_vert_var_Air, rope_ci = 1)%>%as.data.frame()%>%select(1:6,11,12)
  write.csv(ParEst_model_vert_var_Air, paste0(main_wd,"Data/Models/Current/ParameterEstimates/", All_model_list[i], "_chapter3_",Model_List[5],"_ParameterEstimates",".csv"), row.names = F)
  ParEst_model_vert_shan_Air <- describe_posterior(model_vert_shan_Air, rope_ci = 1)%>%as.data.frame()%>%select(1:6,11,12)
  write.csv(ParEst_model_vert_shan_Air, paste0(main_wd,"Data/Models/Current/ParameterEstimates/", All_model_list[i], "_chapter3_",Model_List[6],"_ParameterEstimates",".csv"), row.names = F)
  ParEst_model_UndLAI_GEDI_AreaCor <- describe_posterior(model_UndLAI_GEDI_AreaCor, rope_ci = 1)%>%as.data.frame()%>%select(1:6,11,12)
  write.csv(ParEst_model_UndLAI_GEDI_AreaCor, paste0(main_wd,"Data/Models/Current/ParameterEstimates/", All_model_list[i], "_chapter3_",Model_List[7],"_ParameterEstimates",".csv"), row.names = F)
  ParEst_model_MidLAI_GEDI_AreaCor <- describe_posterior(model_MidLAI_GEDI_AreaCor, rope_ci = 1)%>%as.data.frame()%>%select(1:6,11,12)
  write.csv(ParEst_model_MidLAI_GEDI_AreaCor, paste0(main_wd,"Data/Models/Current/ParameterEstimates/", All_model_list[i], "_chapter3_",Model_List[8],"_ParameterEstimates",".csv"), row.names = F)
  ParEst_model_SubLAI_GEDI_AreaCor <- describe_posterior(model_SubLAI_GEDI_AreaCor, rope_ci = 1)%>%as.data.frame()%>%select(1:6,11,12)
  write.csv(ParEst_model_SubLAI_GEDI_AreaCor, paste0(main_wd,"Data/Models/Current/ParameterEstimates/", All_model_list[i], "_chapter3_",Model_List[9],"_ParameterEstimates",".csv"), row.names = F)
  ParEst_model_CanLAI_GEDI_AreaCor <- describe_posterior(model_CanLAI_GEDI_AreaCor, rope_ci = 1)%>%as.data.frame()%>%select(1:6,11,12)
  write.csv(ParEst_model_CanLAI_GEDI_AreaCor, paste0(main_wd,"Data/Models/Current/ParameterEstimates/", All_model_list[i], "_chapter3_",Model_List[10],"_ParameterEstimates",".csv"), row.names = F)
  ParEst_model_vert_var_GEDI <- describe_posterior(model_vert_var_GEDI, rope_ci = 1)%>%as.data.frame()%>%select(1:6,11,12)
  write.csv(ParEst_model_vert_var_GEDI, paste0(main_wd,"Data/Models/Current/ParameterEstimates/", All_model_list[i], "_chapter3_",Model_List[11],"_ParameterEstimates",".csv"), row.names = F)
  ParEst_model_vert_shan_GEDI <- describe_posterior(model_vert_shan_GEDI, rope_ci = 1)%>%as.data.frame()%>%select(1:6,11,12)
  write.csv(ParEst_model_vert_shan_GEDI, paste0(main_wd,"Data/Models/Current/ParameterEstimates/", All_model_list[i], "_chapter3_",Model_List[12],"_ParameterEstimates",".csv"), row.names = F)
  
} # end of for loop[i]:

#    model_Und_Air_AreaCor
#    model_Mid_Air_AreaCor
#    model_Sub_Air_AreaCor
#    model_Can_Air_AreaCor
#    model_vert_var_Air
#    model_vert_shan_Air
#    model_UndLAI_GEDI_AreaCor
#    model_MidLAI_GEDI_AreaCor
#    model_SubLAI_GEDI_AreaCor
#    model_CanLAI_GEDI_AreaCor
#    model_vert_var_GEDI
#    model_vert_shan_GEDI


################################################################################
# Plotting ---------------------------------------------------------------------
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

# model_names <- c("Abun_Turdus_migratorius_chapter2")
bar_size <- c(2, 10)

# Loop through data to make mulitple plots (multi size) ------------------------
for(m in 1:length(All_model_list) ){
  model_Und_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[1],".rds" ))
  model_Mid_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[2],".rds" ))
  model_Sub_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[3],".rds" ))
  model_Can_Air_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[4],".rds" ))
  model_vert_var_Air <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[5],".rds" ))
  model_vert_shan_Air <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[6],".rds" ))
  model_UndLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[7],".rds" ))
  model_MidLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[8],".rds" ))
  model_SubLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[9],".rds" ))
  model_CanLAI_GEDI_AreaCor <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[10],".rds" ))
  model_vert_var_GEDI <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[11],".rds" ))
  model_vert_shan_GEDI <- readRDS(file=paste0(main_wd,"Data/Models/Current/",All_model_list[m],"_chapter3_",Model_List[12],".rds" ))
  
  # Generalized ----
  combined <- rbind(#mcmc_intervals_data(FRic_chapter1_full,prob=0.8,prob_outer = 0.95),
    mcmc_intervals_data(model_Und_Air_AreaCor, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_Mid_Air_AreaCor, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_Sub_Air_AreaCor, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_Can_Air_AreaCor, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_vert_var_Air, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_vert_shan_Air, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_UndLAI_GEDI_AreaCor, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_MidLAI_GEDI_AreaCor, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_SubLAI_GEDI_AreaCor, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_CanLAI_GEDI_AreaCor, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_vert_var_GEDI, prob=0.8, prob_outer = 0.95),
    mcmc_intervals_data(model_vert_shan_GEDI, prob=0.8, prob_outer = 0.95)
  )
  
  combined$model <- rep(c(# "Model: ED", "Model: CWED", "Model: SWED_30m60m", "Model: SWED_30m60m90m120m"
    "Model: Air - Und",
    "Model: Air - Mid",
    "Model: Air - Sub",
    "Model: Air - Can",
    "Model: Air - var",
    "Model: Air - shan",
    "Model: GEDI - Und",
    "Model: GEDI - Mid",
    "Model: GEDI - Sub",
    "Model: GEDI - Can",
    "Model: GEDI - var",
    "Model: GEDI - shan"), 
    c(# nrow(mcmc_intervals_data(model_ED)),
      nrow(mcmc_intervals_data(model_Und_Air_AreaCor)),
      nrow(mcmc_intervals_data(model_Mid_Air_AreaCor)),
      nrow(mcmc_intervals_data(model_Sub_Air_AreaCor)),
      nrow(mcmc_intervals_data(model_Can_Air_AreaCor)),
      nrow(mcmc_intervals_data(model_vert_var_Air)),
      nrow(mcmc_intervals_data(model_vert_shan_Air)),
      nrow(mcmc_intervals_data(model_UndLAI_GEDI_AreaCor)),
      nrow(mcmc_intervals_data(model_MidLAI_GEDI_AreaCor)),
      nrow(mcmc_intervals_data(model_SubLAI_GEDI_AreaCor)),
      nrow(mcmc_intervals_data(model_CanLAI_GEDI_AreaCor)),
      nrow(mcmc_intervals_data(model_vert_var_GEDI)),
      nrow(mcmc_intervals_data(model_vert_shan_GEDI))
    ) 
  )
  
  # Now keep only parameters of interest and reorder as needed ------------------
  combined_test <- combined%>%filter(
      # Structure Metrics 
      combined$parameter== "b_vert_var_GEDI.s"|       # 8    # Astrix 
      combined$parameter== "b_vert_shan_GEDI.s"|      # 16,  # Filled Circle
      combined$parameter== "b_UndLAI_GEDI_AreaCor.s"| # 25,  # Down Hollow Triangle
      combined$parameter== "b_MidLAI_GEDI_AreaCor.s"| # 1,   # Hollow Circle
      combined$parameter== "b_SubLAI_GEDI_AreaCor.s"| # 14,  # Square with Triangle
      combined$parameter== "b_CanLAI_GEDI_AreaCor.s"| # 9,   # Diamond with Plus
      
      combined$parameter== "b_vert_var_Air.s"|    #  15,  # Filled Square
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
                                ifelse(combined_test$model ==  "Model: Air - var",   0.075,#  0.525,
                                ifelse(combined_test$model ==  "Model: GEDI - var",  0 ,   #  0.075,
                                0.9
                                                     ))))))))))))
      )
    }
    if(bar_size[s]==10){
      pos <- position_nudge(y = ifelse(combined_test$model ==  "Model: Air - Und",   0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: Air - Mid",   0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: Air - Sub",   0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: Air - Can",   0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: Air - var",   0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: Air - shan",  0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: GEDI - Und",  0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: GEDI - Mid",  0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: GEDI - Sub",  0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: GEDI - Can",  0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: GEDI - var",  0.4, # 0.2,
                                ifelse(combined_test$model ==  "Model: GEDI - shan", 0.4, # 0.2,
                                0.2
                                ))))))))))))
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
                                     25,  # Down Hollow Triangle # Model: Air - var
                                     18,  # Filled Diamond       # Model: GEDI - Can
                                     16,  # Filled Circle        # Model: GEDI - Mid
                                     12,  # Square with Plus     # Model: GEDI - shan
                                     17,  # Filled Triangle      # Model: GEDI - Sub
                                     15,  # Filled Square        # Model: GEDI - Und
                                     14   # Square with Triangle # Model: GEDI - var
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
           "b_vert_var_GEDI.s",
           "b_vert_var_Air.s",
           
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
        "Var (GEDI)",
        "Var (Air)",
        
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
# Create diagnostic plots for all models ---------------------------------------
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



# Loop through each model ------------------------------------------------------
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
  
  # Plot prior predictive plots ---------------
  model_Und_Air_AreaCor_2d <- pp_check( model_Und_Air_AreaCor, type = 'stat_2d', ndraws = 500)
  model_Mid_Air_AreaCor_2d <- pp_check( model_Mid_Air_AreaCor, type = 'stat_2d', ndraws = 500)
  model_Sub_Air_AreaCor_2d <- pp_check( model_Sub_Air_AreaCor , type = 'stat_2d', ndraws = 500)
  model_Can_Air_AreaCor_2d <- pp_check( model_Can_Air_AreaCor, type = 'stat_2d', ndraws = 500)
  model_vert_var_Air_2d <- pp_check( model_vert_var_Air, type = 'stat_2d', ndraws = 500)
  model_vert_shan_Air_2d <- pp_check( model_vert_shan_Air, type = 'stat_2d', ndraws = 500)
  model_UndLAI_GEDI_AreaCor_2d <- pp_check( model_UndLAI_GEDI_AreaCor, type = 'stat_2d', ndraws = 500)
  model_MidLAI_GEDI_AreaCor_2d <- pp_check( model_MidLAI_GEDI_AreaCor, type = 'stat_2d', ndraws = 500)
  model_SubLAI_GEDI_AreaCor_2d <- pp_check( model_SubLAI_GEDI_AreaCor, type = 'stat_2d', ndraws = 500)
  model_CanLAI_GEDI_AreaCor_2d <- pp_check( model_CanLAI_GEDI_AreaCor, type = 'stat_2d', ndraws = 500)
  model_vert_var_GEDI_2d <- pp_check( model_vert_var_GEDI, type = 'stat_2d', ndraws = 500)
  model_vert_shan_GEDI_2d <- pp_check( model_vert_shan_GEDI, type = 'stat_2d', ndraws = 500)
  
  model_Und_Air_AreaCor_plot <- pp_check( model_Und_Air_AreaCor, type = 'dens_overlay', ndraws = 500)
  model_Mid_Air_AreaCor_plot <- pp_check( model_Mid_Air_AreaCor, type = 'dens_overlay', ndraws = 500)
  model_Sub_Air_AreaCor_plot <- pp_check( model_Sub_Air_AreaCor , type = 'dens_overlay', ndraws = 500)
  model_Can_Air_AreaCor_plot <- pp_check( model_Can_Air_AreaCor, type = 'dens_overlay', ndraws = 500)
  model_vert_var_Air_plot <- pp_check( model_vert_var_Air, type = 'dens_overlay', ndraws = 500)
  model_vert_shan_Air_plot <- pp_check( model_vert_shan_Air, type = 'dens_overlay', ndraws = 500)
  model_UndLAI_GEDI_AreaCor_plot <- pp_check( model_UndLAI_GEDI_AreaCor, type = 'dens_overlay', ndraws = 500)
  model_MidLAI_GEDI_AreaCor_plot <- pp_check( model_MidLAI_GEDI_AreaCor, type = 'dens_overlay', ndraws = 500)
  model_SubLAI_GEDI_AreaCor_plot <- pp_check( model_SubLAI_GEDI_AreaCor, type = 'dens_overlay', ndraws = 500)
  model_CanLAI_GEDI_AreaCor_plot <- pp_check( model_CanLAI_GEDI_AreaCor, type = 'dens_overlay', ndraws = 500)
  model_vert_var_GEDI_plot <- pp_check( model_vert_var_GEDI, type = 'dens_overlay', ndraws = 500)
  model_vert_shan_GEDI_plot <- pp_check( model_vert_shan_GEDI, type = 'dens_overlay', ndraws = 500)
  
  # Make one composite plot ---------------
  plot_2d <- ggpubr::ggarrange(model_Can_Air_AreaCor_2d,
                            model_CanLAI_GEDI_AreaCor_2d,
                            model_Sub_Air_AreaCor_2d,
                            model_SubLAI_GEDI_AreaCor_2d,
                            model_Mid_Air_AreaCor_2d,
                            model_MidLAI_GEDI_AreaCor_2d,
                            model_Und_Air_AreaCor_2d,
                            model_UndLAI_GEDI_AreaCor_2d,
                            model_vert_var_Air_2d,
                            model_vert_var_GEDI_2d,
                            model_vert_shan_Air_2d,
                            model_vert_shan_GEDI_2d,
                            labels = c("Can_Air",
                                       "Can_GEDI",
                                       "Sub_Air",
                                       "Sub_GEDI",
                                       "Mid_Air",
                                       "Mid_GEDI",
                                       "Und_Air",
                                       "Und_GEDI",
                                       "var_Air",
                                       "var_GEDI",
                                       "shan_Air",
                                       "shan_GEDI"),
                            ncol = 2, nrow = 6, 
                            align = 'h'# ,
                            #hjust = -2
                            #vjust = 1
  )
  
  ggpubr::annotate_figure(plot_2d, top = ggpubr::text_grob(paste0(All_model_list[i]), 
                                                        # color = "red", 
                                                        face = "bold", size = 20))
  
  # Save output ---------------
  ggsave(
    # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
    paste0(main_wd, "/Data/Models/PP_plots/PP_Check_Model_", All_model_list[i],"_ParameterPlot_2d.png"),
    plot = last_plot(),
    width = 7, height = 8
  )
  # Make one composite plot ---------------
  plot_dens <- ggpubr::ggarrange(model_Can_Air_AreaCor_plot,
                               model_CanLAI_GEDI_AreaCor_plot,
                               model_Sub_Air_AreaCor_plot,
                               model_SubLAI_GEDI_AreaCor_plot,
                               model_Mid_Air_AreaCor_plot,
                               model_MidLAI_GEDI_AreaCor_plot,
                               model_Und_Air_AreaCor_plot,
                               model_UndLAI_GEDI_AreaCor_plot,
                               model_vert_var_Air_plot,
                               model_vert_var_GEDI_plot,
                               model_vert_shan_Air_plot,
                               model_vert_shan_GEDI_plot,
                               labels = c("Can_Air",
                                          "Can_GEDI",
                                          "Sub_Air",
                                          "Sub_GEDI",
                                          "Mid_Air",
                                          "Mid_GEDI",
                                          "Und_Air",
                                          "Und_GEDI",
                                          "var_Air",
                                          "var_GEDI",
                                          "shan_Air",
                                          "shan_GEDI"),
                               ncol = 2, nrow = 6, 
                               align = 'h'# ,
                               #hjust = -2
                               #vjust = 1
  )
  
  ggpubr::annotate_figure(plot_dens, top = ggpubr::text_grob(paste0(All_model_list[i]), 
                                                           # color = "red", 
                                                           face = "bold", size = 20))
  # Save output ---------------
  ggsave(
    # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
    paste0(main_wd, "/Data/Models/PP_plots/PP_Check_Model_", All_model_list[i],"_ParameterPlot_dens.png"),
    plot = last_plot(),
    width = 7, height = 8
  )
  
  
  # pp_check(model_ED, type = 'loo_pit', ndraws = 500)
  # pp_check(model_CWED, type = 'loo_pit', ndraws = 500)
  # pp_check(model_SWED_60m, type = 'loo_pit', ndraws = 500)
  # pp_check(model_SWED_120m, type = 'loo_pit', ndraws = 500)
  
  # 
  models <- list(model_Und_Air_AreaCor,
                 model_Mid_Air_AreaCor,
                 model_Sub_Air_AreaCor,
                 model_Can_Air_AreaCor,
                 model_vert_var_Air,
                 model_vert_shan_Air,
                 model_UndLAI_GEDI_AreaCor,
                 model_MidLAI_GEDI_AreaCor,
                 model_SubLAI_GEDI_AreaCor,
                 model_CanLAI_GEDI_AreaCor,
                 model_vert_var_GEDI,
                 model_vert_shan_GEDI)
  
  model_versions <- c("Und_Air",
                      "Mid_Air",
                      "Sub_Air",
                      "Can_Air",
                      "var_Air",
                      "shan_Air",
                      "Und_GEDI",
                      "Mid_GEDI",
                      "Sub_GEDI",
                      "Can_GEDI",
                      "var_GEDI",
                      "shan_GEDI")
  
  for(k in 1:length(model_versions) ){
    # Select single model plot
    mcmc_model <- plot(models[[k]] )
    
    # Output Model MCMC Chains 
    ggsave(
      # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
      paste0(main_wd, "/Data/Models/PP_plots/Chains/", All_model_list[i],model_versions[k],"_MCMC_Chains_Plot1.png"),
      plot = mcmc_model[[1]],
      width = 7, height = 8
    )
    
    ggsave(
      # "/Users/Author/Documents/Documents/PhD/Chapter1/Plots/MainModel_ParameterEstimateOutputs_Update_August2023/FRich.png",
      paste0(main_wd, "/Data/Models/PP_plots/Chains/", All_model_list[i],model_versions[k],"_MCMC_Chains_Plot2.png"),
      plot = mcmc_model[[2]],
      width = 7, height = 8
    )
  } # End of for loop[k]: model_versions (export MCMC chain plots for all model types)
  
  print(paste0("Diagnostic Plot:   ", All_model_list[i],"     Done!" ) )
} # End of for loop[i]: All_model_list (make pp plots)




