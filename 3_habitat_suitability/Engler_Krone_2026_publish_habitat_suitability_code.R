
#' This code reproduces the analyses and results from the paper
#' Living on the edge: GPS tracking reveals foraging and breeding patterns of an aerial top predator in urban environments"
#' by Engler & Krone 2026 (currently under review in 'Ecology and Evolution', 20 November 2025).
#' 
#' R script 3: Habitat suitability analysis
#'  
#' @reference
#' Engler, M.; Krone, O.: 
#' Living on the edge: GPS tracking reveals foraging and breeding patterns of an aerial top predator in urban environments  
#' reference to come

# packages included
library("tidyverse")
library("sf")
library("mapview")
library("raster")
library("sfheaders")
library("readxl")
library("dismo")
library("corrplot")
library("ggspatial")
library("igraph")

# options
options(scipen=999)
set.seed(234) 

# set folder path
folder_path <- "your_folder_path" # "C:/Users/..."

# 1) load nest data -----------------------------------------------------------------------------------------------------------------

## note by the authors on the available data set and code:
## the raw data set used for this part of the analysis contains the exact coordinates of nest sites of the studied Common Buzzard 
## population in Berlin (Germany). Nest location data represent a very sensitive source of information of an in this case strictly protected bird 
## species, which must not be made publicly available for reasons of species protection at all cost. For that reason, we are not able to share
## the raw data used to produce the results of the associated paper. As a consequence, the results presented under 3.5 of the associated 
## research paper cannot be reproduced by reviewers or interested colleagues. In order to still facilitate transparency on our workflow in 
## the best way possible, we provide the main code used to produce all results for the habitat suitability analysis. In addition, we provide an 
## anonymised version of the nest data containing the nest id, the habitat type and the associated coordinates (longitude, latitude). We decreased 
## the spatial resolution of all coordinates to the third digit, i.e. they are available at a resolution of 2km. Thus, each set of coordinates 
## refers to the center coordinates of 2x2 km raster cells, in which the respective nest site was located in. Although reviewers and interested 
## researchers will not be able to reproduce the results of this part of the analysis, the available data and code still offers transparency on
## the workflow and our methodological approach. 

nest_data <- read.csv(file.path(folder_path,"Engler_Krone_2026_publish_nest_data.csv"))

predictors <- stack(file.path(folder_path,"Engler_Krone_2026_predictors_maxent.grd"))

# 2) Distribution of breeding sites -------------------------------------------------------------------------------------------------

## total number of nest sites
nrow(nest_data) #225

## number of nest sites by habitat type
nest_data |> summarise(n = n(), .by = as.factor("habitat_type")) |> mutate(prop = round(n/sum(n),2))        

# 3) sample background points in study area -----------------------------------------------------------------------------------------

## transform nest data to sf object
nest_data_proj <- 
  nest_data |> 
  st_as_sf(crs = "+proj=utm +zone=33 ellps=WGS84", coords = c("Longitude","Latitude"))

mapview(nest_data_proj)

## number of random points per nest location
n_random_nests <- 10

## study_area <- polygon of study area

# generate random nests
random_nests <- st_sample(study_area, size = ceiling(nrow(nest_data) * n_random_nests), type = "random", exact = T, progress = T)

random_nests_proj <- 
  st_sf(location_id=1:length(random_nests), geom = random_nests) |> 
  mutate(location_number = row_number()) |> 
  rename("geometry" = geom) 

maxent_data <- 
  bind_rows(
    nest_data_proj |> mutate(class = "used") |> dplyr::select(class, location_number:geometry), 
    data.frame(random_nests_proj) |> mutate(class = "random") |> dplyr::select(class, location_number:geometry)) |> 
  mutate(class = as.factor(class)) |> 
  st_transform(crs = "+proj=utm +zone=33 ellps=WGS84")

# 4) Extract raster values of predictors -----------------------------------------------------------------------------------------

maxent_data_final <- cbind(maxent_data, raster::extract(predictors, maxent_data))

# 5) preparation of maxent model data --------------------------------------------------------------------------------------------

maxent_data_final_df <-
cbind(maxent_data_final,
     sf_to_df(maxent_data_final) |> dplyr::select(x,y)|> 
     as_tibble() |> 
     setNames(c("lon","lat"))) |> 
     st_drop_geometry()

## store presence (true nest locations) and pseudo absence (random nest locations) point separately
pres <- maxent_data_final_df |> filter(class =="used")   |> dplyr::select(lon, lat) 
back <- maxent_data_final_df |> filter(class =="random") |> dplyr::select(lon, lat)

## split data sets into training and testing (10-fold, 10%)

## presence data
k <- 10
group_pres <- kfold(pres, k)
pres_train <- pres[group_pres != 1, ]
pres_test <- pres[group_pres == 1, ]

## background data
group_back <- kfold(back, k)
back_train <- back[group_back != 1, ]
back_test <- back[group_back == 1, ]

## predictors
corrplot.mixed(cor(maxent_data_final_df |> dplyr::select(treecover_50:imperv_1000), method='spearman'),
               tl.pos='lt', tl.cex=0.6, number.cex=0.8, addCoefasPercent=F)

## final predictors after accounting for correlation between predictors
predictors_maxent <- 
  dropLayer(predictors,c('treecover_200',
                         'imperv_50', 'imperv_200',
                         'popden_200', 'popden_1000',
                         'humanimpact_50','humanimpact_200')) 

predictors_maxent
# habitat_type
# treecover_50
# popden_50
# humanimpact_1000
# imperv_1000

# 4) Maxent models ------------------------------------------------------------------------------------------------------------------

## Note: we run several Maxent models with varying features (LQPH, hinge, hinge+product) and beta-multiplier values (1:5).
## We compare these models via AUC and choose the model with the lowest AUC for predictions

# 10-fold internal cross validation
k <- 10

# LQPH_1 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_LQPH_1 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_LQPH_1 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                  args=c('autofeature=false', 'linear=true', 'quadratic=true','product=true', 'threshold=false','hinge=true',
                         'betamultiplier=1', 'maximumiterations=2500'))
  evaluation_model_LQPH_1[[i]] <- evaluate(p=pres_test, a=back_test, model = model_LQPH_1, predictors_maxent)}

# LQPH_2 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_LQPH_2 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_LQPH_2 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                         args=c('autofeature=false', 'linear=true', 'quadratic=true','product=true', 'threshold=false','hinge=true',
                                'betamultiplier=2', 'maximumiterations=2500'))
  evaluation_model_LQPH_2[[i]] <- evaluate(p=pres_test, a=back_test, model = model_LQPH_2, predictors_maxent)}

# LQPH_3 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_LQPH_3 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_LQPH_3 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                         args=c('autofeature=false', 'linear=true', 'quadratic=true','product=true', 'threshold=false','hinge=true',
                                'betamultiplier=3', 'maximumiterations=2500'))
  evaluation_model_LQPH_3[[i]] <- evaluate(p=pres_test, a=back_test, model = model_LQPH_3, predictors_maxent)}

# LQPH_4 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_LQPH_4 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_LQPH_4 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                         args=c('autofeature=false', 'linear=true', 'quadratic=true','product=true', 'threshold=false','hinge=true',
                                'betamultiplier=4', 'maximumiterations=2500'))
  evaluation_model_LQPH_4[[i]] <- evaluate(p=pres_test, a=back_test, model = model_LQPH_4, predictors_maxent)}

# LQPH_5 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_LQPH_5 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_LQPH_5 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                         args=c('autofeature=false', 'linear=true', 'quadratic=true','product=true', 'threshold=false','hinge=true',
                                'betamultiplier=5', 'maximumiterations=2500'))
  evaluation_model_LQPH_5[[i]] <- evaluate(p=pres_test, a=back_test, model = model_LQPH_5, predictors_maxent)}

#####################################################################################################################################

# hinge_1 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_hinge_1 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_hinge_1 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                          args=c('autofeature=false', 'linear=false', 'quadratic=false','product=false', 'threshold=false','hinge=true',
                                 'betamultiplier=1', 'maximumiterations=2500'))
  evaluation_model_hinge_1[[i]] <- evaluate(p=pres_test, a=back_test, model = model_hinge_1, predictors_maxent)}

# hinge_2 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_hinge_2 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_hinge_2 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                          args=c('autofeature=false', 'linear=false', 'quadratic=false','product=false', 'threshold=false','hinge=true',
                                 'betamultiplier=2', 'maximumiterations=2500'))
  evaluation_model_hinge_2[[i]] <- evaluate(p=pres_test, a=back_test, model = model_hinge_2, predictors_maxent)}

# hinge_3 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_hinge_3 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_hinge_3 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                          args=c('autofeature=false', 'linear=false', 'quadratic=false','product=false', 'threshold=false','hinge=true',
                                 'betamultiplier=3', 'maximumiterations=2500'))
  evaluation_model_hinge_3[[i]] <- evaluate(p=pres_test, a=back_test, model = model_hinge_3, predictors_maxent)}

# hinge_4 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_hinge_4 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_hinge_4 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                          args=c('autofeature=false', 'linear=false', 'quadratic=false','product=false', 'threshold=false','hinge=true',
                                 'betamultiplier=4', 'maximumiterations=2500'))
  evaluation_model_hinge_4[[i]] <- evaluate(p=pres_test, a=back_test, model = model_hinge_4, predictors_maxent)}

# hinge_5 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_hinge_5 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_hinge_5 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                          args=c('autofeature=false', 'linear=false', 'quadratic=false','product=false', 'threshold=false','hinge=true',
                                 'betamultiplier=5', 'maximumiterations=2500'))
  evaluation_model_hinge_5[[i]] <- evaluate(p=pres_test, a=back_test, model = model_hinge_5, predictors_maxent)}

#####################################################################################################################################

# hinge_product_1 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_hinge_product_1 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_hinge_product_1 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                          args=c('autofeature=false', 'linear=false', 'quadratic=false','product=true', 'threshold=false','hinge=true',
                                 'betamultiplier=1', 'maximumiterations=2500'))
  evaluation_model_hinge_product_1[[i]] <- evaluate(p=pres_test, a=back_test, model = model_hinge_product_1, predictors_maxent)}

# hinge_product_2 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_hinge_product_2 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_hinge_product_2 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                                  args=c('autofeature=false', 'linear=false', 'quadratic=false','product=true', 'threshold=false','hinge=true',
                                         'betamultiplier=2', 'maximumiterations=2500'))
  evaluation_model_hinge_product_2[[i]] <- evaluate(p=pres_test, a=back_test, model = model_hinge_product_2, predictors_maxent)}

# hinge_product_3 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_hinge_product_3 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_hinge_product_3 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                                  args=c('autofeature=false', 'linear=false', 'quadratic=false','product=true', 'threshold=false','hinge=true',
                                         'betamultiplier=3', 'maximumiterations=2500'))
  evaluation_model_hinge_product_3[[i]] <- evaluate(p=pres_test, a=back_test, model = model_hinge_product_3, predictors_maxent)}

# hinge_product_4 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_hinge_product_4 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_hinge_product_4 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                                  args=c('autofeature=false', 'linear=false', 'quadratic=false','product=true', 'threshold=false','hinge=true',
                                         'betamultiplier=4', 'maximumiterations=2500'))
  evaluation_model_hinge_product_4[[i]] <- evaluate(p=pres_test, a=back_test, model = model_hinge_product_4, predictors_maxent)}

# hinge_product_5 ----------------------------------------------------------------------------------------------------------------------------
evaluation_model_hinge_product_5 <- list()
for (i in 1:k) {
  pres_train <- pres[group_pres != i,]
  pres_test <- pres[group_pres == i,]
  back_train <- back[group_back != i,]
  back_test <- back[group_back == i,]
  model_hinge_product_5 <- maxent(predictors_maxent, p = pres_train, a= back_train, removeDuplicates=TRUE, factors = 'habitat_type', 
                                  args=c('autofeature=false', 'linear=false', 'quadratic=false','product=true', 'threshold=false','hinge=true',
                                         'betamultiplier=5', 'maximumiterations=2500'))
  evaluation_model_hinge_product_5[[i]] <- evaluate(p=pres_test, a=back_test, model = model_hinge_product_5, predictors_maxent)}

# LQPH with beta = 1 is best model
AUC_maxent_models <-
data.frame(model = c(rep("LQPH",5),rep("hinge",5), rep("hinge+product",5)),
           beta_mult = rep(seq(1,5,1),3),
           mean_AUC = c(mean(sapply(evaluation_model_LQPH_1, function(x){x@auc})),
                        mean(sapply(evaluation_model_LQPH_2, function(x){x@auc})),
                        mean(sapply(evaluation_model_LQPH_3, function(x){x@auc})),
                        mean(sapply(evaluation_model_LQPH_4, function(x){x@auc})),
                        mean(sapply(evaluation_model_LQPH_5, function(x){x@auc})),
                        mean(sapply(evaluation_model_hinge_1, function(x){x@auc})),
                        mean(sapply(evaluation_model_hinge_2, function(x){x@auc})),
                        mean(sapply(evaluation_model_hinge_3, function(x){x@auc})),
                        mean(sapply(evaluation_model_hinge_4, function(x){x@auc})),
                        mean(sapply(evaluation_model_hinge_5, function(x){x@auc})),
                        mean(sapply(evaluation_model_hinge_product_1, function(x){x@auc})),
                        mean(sapply(evaluation_model_hinge_product_2, function(x){x@auc})),
                        mean(sapply(evaluation_model_hinge_product_3, function(x){x@auc})),
                        mean(sapply(evaluation_model_hinge_product_4, function(x){x@auc})),
                        mean(sapply(evaluation_model_hinge_product_5, function(x){x@auc})))) |> 
  mutate(mean_AUC = round(mean_AUC, 3),
         delta_AUC = round(max(mean_AUC) - mean_AUC,3))

## model with highest AUC
paste0(AUC_maxent_models$model[which.max(AUC_maxent_models$mean_AUC)],"_", AUC_maxent_models$beta_mult[which.max(AUC_maxent_models$mean_AUC)])

best_model <- model_LQPH_1

## variable contribution
dismo::plot(best_model)

# 5) Figure S8 --------------------------------------------------------------------------------------------------------------------------------

dismo::response(best_model) 

# max sss threshold
max_sss <- sapply(evaluation_model_LQPH_1, function(x){threshold(x)['spec_sens'] } )
max_sss_threshold <- mean(matrix(unlist(max_sss), nrow=length(max_sss), byrow=TRUE))
max_sss_threshold

# 6) Breeding habitat suitability output ------------------------------------------------------------------------------------------------------

# continuous breeding habitat suitability
maxent_pred <- dismo::predict(predictors_maxent, best_model)

# binary output of breeding habitat suitability 
maxent_bin <- maxent_pred > max_sss_threshold


## Final note by the authors:
## The code above aims to provide transparency regarding the main steps of the workflow to model habitat suitability, but can not be used to 
## reproduce the results of this research due to sensitive raw data. In multiple subsequent steps, both the continuous as well as the binary model output
## of the predicted breeding habitat suitability were used to produce Fig. 7a and Fig. 7b and summarise area related metrics across habitat types. 
## Since these steps mainly include the final visualisation and require various additional base layers, we refrain from providing additional code.
## Interested readers and/or fellow researchers may contact the authors for additional code, if required.

