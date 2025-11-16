
#' This code reproduces the analyses and results from the paper
#' Living on the edge: GPS tracking reveals foraging and breeding patterns of an aerial top predator in urban environments"
#' by Engler & Krone 202x (currently under review in 'Ecology and Evolution', 20 November 2025).
#' 
#' R script 1: Estimation and visualisation of core foraging ranges (CFRs)
#'  
#' @reference
#' Engler, M.; Krone, O.: 
#' Living on the edge: GPS tracking reveals foraging and breeding patterns of an aerial top predator in urban environments  
#' reference to come
#' 

## packages included
library("tidyverse")
library("ggspatial")
library("ctmm")
library("openxlsx")
library("raster")

# options
options(scipen=999)
set.seed(234)

# set folder path
folder_path <- "your_folder_path" # "C:/Users/..."

# 1) load movement data ------------------------------------------------------------------------------------------------------------------

## note by the authors on the available data set:
## the following data set contains GPS positions of 22 Common Buzzards collected during natal dispersal. Since the raw data 
## includes GPS positions during the nestling stage and excursive phase, it contains sensitive information on the natal nest locations
## of the studied population. For reasons of species protection, we thus cannot make the raw data publicly available. Instead, we provide
## pre-processed data according to the methods described under 2.2 (GPS tracking) of the related research paper, which includes the final
## data set used for all subsequent steps of the analyses. This way, we aim to facilitate transparency on our methodological approach in the
## best way possible.

buzzard_akde_data <- 
  read.csv(file.path(folder_path,"Engler_Krone_2026_publish_wakdec_data.csv")) |> 
  mutate(datetime = as.POSIXct(datetime, "%Y-%m-%d %H:%M:%OS"),
         date = as.POSIXct(date, "%Y-%m-%d")) |> 
  mutate_if(is.character, as.factor) 

# 2) Data set summary -------------------------------------------------------------------------------------------------------------------

## number of individuals
length(unique(buzzard_akde_data$ring_number)) #22

## number of GPS positions
nrow(buzzard_akde_data) #120431

## summary of movement data (Table s1)

summary_buzzards <- 
  buzzard_akde_data |>  
  group_by(ring_number) |> 
  summarize(sex = unique(sex),
            fixes_total = n(),
            tracking_days_total = length(unique(date)), by = "ring_number",
            tracking_seasons = round(as.numeric(max(date)-min(date))/365)) |> 
  mutate(tracking_seasons = ifelse(tracking_seasons == 0,1,tracking_seasons)) |> 
  dplyr::select(-by)


# 3) wAKDEc estimation -------------------------------------------------------------------------------------------------------

## coerce GPS relocations into telemetry object
KT2761 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT2761") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT2761), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT2761 <- ctmm.guess(KT2761, interactive = FALSE)

fit_weighted_pHREML_KT2761 <- ctmm.select(KT2761, guess_weighted_KT2761, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT2761)

UD_weighted_KT2761 <- akde(KT2761, fit_weighted_pHREML_KT2761, weights = T, debias = T) # wakdec (area corrected for overestimation)

## save wAKDEc as SpatialPolygonsDataframe
KT2761_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT2761,level=0.95, level.UD=0.50) 
KT2761_wakdec$level <- "50"
KT2761_wakdec$ring_number <- "KT2761"


# KT2762 -------------------------------------------------------------------------------------------------------------------
KT2762 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT2762") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT2762), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT2762 <- ctmm.guess(KT2762, interactive = FALSE)

fit_weighted_pHREML_KT2762 <- ctmm.select(KT2762, guess_weighted_KT2762, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT2762)

UD_weighted_KT2762 <- akde(KT2762, fit_weighted_pHREML_KT2762, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT2762_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT2762,level=0.95, level.UD=0.50) 
KT2762_wakdec$level <- "50"
KT2762_wakdec$ring_number <- "KT2762"


# KT2763 -------------------------------------------------------------------------------------------------------------------
KT2763 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT2763") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT2763), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT2763 <- ctmm.guess(KT2763, interactive = FALSE)

fit_weighted_pHREML_KT2763 <- ctmm.select(KT2763, guess_weighted_KT2763, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT2763)

UD_weighted_KT2763 <- akde(KT2763, fit_weighted_pHREML_KT2763, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT2763_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT2763,level=0.95, level.UD=0.50) 
KT2763_wakdec$level <- "50"
KT2763_wakdec$ring_number <- "KT2763"


# KT2766 -------------------------------------------------------------------------------------------------------------------
KT2766 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT2766") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT2766), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT2766 <- ctmm.guess(KT2766, interactive = FALSE)

fit_weighted_pHREML_KT2766 <- ctmm.select(KT2766, guess_weighted_KT2766, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT2766)

UD_weighted_KT2766 <- akde(KT2766, fit_weighted_pHREML_KT2766, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT2766_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT2766,level=0.95, level.UD=0.50) 
KT2766_wakdec$level <- "50"
KT2766_wakdec$ring_number <- "KT2766"


# KT2767 -------------------------------------------------------------------------------------------------------------------
KT2767 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT2767") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT2767), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT2767 <- ctmm.guess(KT2767, interactive = FALSE)

fit_weighted_pHREML_KT2767 <- ctmm.select(KT2767, guess_weighted_KT2767, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT2767)

UD_weighted_KT2767 <- akde(KT2767, fit_weighted_pHREML_KT2767, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT2767_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT2767,level=0.95, level.UD=0.50) 
KT2767_wakdec$level <- "50"
KT2767_wakdec$ring_number <- "KT2767"


# KT2772 -------------------------------------------------------------------------------------------------------------------
KT2772 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT2772") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT2772), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT2772 <- ctmm.guess(KT2772, interactive = FALSE)

fit_weighted_pHREML_KT2772 <- ctmm.select(KT2772, guess_weighted_KT2772, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT2772)

UD_weighted_KT2772 <- akde(KT2772, fit_weighted_pHREML_KT2772, weights = F, debias = T) # wakdec (area corrected for overestimation)

KT2772_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT2772,level=0.95, level.UD=0.50) 
KT2772_wakdec$level <- "50"
KT2772_wakdec$ring_number <- "KT2772"

# KT2773 -------------------------------------------------------------------------------------------------------------------
KT2773 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT2773") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT2773), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT2773 <- ctmm.guess(KT2773, interactive = FALSE)

fit_weighted_pHREML_KT2773 <- ctmm.select(KT2773, guess_weighted_KT2773, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT2773)

UD_weighted_KT2773 <- akde(KT2773, fit_weighted_pHREML_KT2773, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT2773_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT2773,level=0.95, level.UD=0.50) 
KT2773_wakdec$level <- "50"
KT2773_wakdec$ring_number <- "KT2773"


# KT2774 -------------------------------------------------------------------------------------------------------------------
KT2774 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT2774") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT2774), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT2774 <- ctmm.guess(KT2774, interactive = FALSE)

fit_weighted_pHREML_KT2774 <- ctmm.select(KT2774, guess_weighted_KT2774, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT2774)

UD_weighted_KT2774 <- akde(KT2774, fit_weighted_pHREML_KT2774, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT2774_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT2774,level=0.95, level.UD=0.50) 
KT2774_wakdec$level <- "50"
KT2774_wakdec$ring_number <- "KT2774"


# KT2782 -------------------------------------------------------------------------------------------------------------------
KT2782 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT2782") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT2782), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT2782 <- ctmm.guess(KT2782, interactive = FALSE)

fit_weighted_pHREML_KT2782 <- ctmm.select(KT2782, guess_weighted_KT2782, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT2782)

UD_weighted_KT2782 <- akde(KT2782, fit_weighted_pHREML_KT2782, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT2782_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT2782,level=0.95, level.UD=0.50) 
KT2782_wakdec$level <- "50"
KT2782_wakdec$ring_number <- "KT2782"


# KT2784 -------------------------------------------------------------------------------------------------------------------
KT2784 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT2784") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT2784), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT2784 <- ctmm.guess(KT2784, interactive = FALSE)

fit_weighted_pHREML_KT2784 <- ctmm.select(KT2784, guess_weighted_KT2784, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT2784)

UD_weighted_KT2784 <- akde(KT2784, fit_weighted_pHREML_KT2784, weights = F, debias = T) # wakdec (area corrected for overestimation)

KT2784_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT2784,level=0.95, level.UD=0.50) 
KT2784_wakdec$level <- "50"
KT2784_wakdec$ring_number <- "KT2784"


# KT2787 -------------------------------------------------------------------------------------------------------------------
KT2787 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT2787") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT2787), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT2787 <- ctmm.guess(KT2787, interactive = FALSE)

fit_weighted_pHREML_KT2787 <- ctmm.select(KT2787, guess_weighted_KT2787, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT2787)

UD_weighted_KT2787 <- akde(KT2787, fit_weighted_pHREML_KT2787, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT2787_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT2787,level=0.95, level.UD=0.50) 
KT2787_wakdec$level <- "50"
KT2787_wakdec$ring_number <- "KT2787"


# KT2792 -------------------------------------------------------------------------------------------------------------------
KT2792 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT2792") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT2792), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT2792 <- ctmm.guess(KT2792, interactive = FALSE)

fit_weighted_pHREML_KT2792 <- ctmm.select(KT2792, guess_weighted_KT2792, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT2792)

UD_weighted_KT2792 <- akde(KT2792, fit_weighted_pHREML_KT2792, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT2792_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT2792,level=0.95, level.UD=0.50) 
KT2792_wakdec$level <- "50"
KT2792_wakdec$ring_number <- "KT2792"


# KT2797 -------------------------------------------------------------------------------------------------------------------
KT2797 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT2797") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT2797), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT2797 <- ctmm.guess(KT2797, interactive = FALSE)

fit_weighted_pHREML_KT2797 <- ctmm.select(KT2797, guess_weighted_KT2797, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT2797)

UD_weighted_KT2797 <- akde(KT2797, fit_weighted_pHREML_KT2797, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT2797_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT2797,level=0.95, level.UD=0.50) 
KT2797_wakdec$level <- "50"
KT2797_wakdec$ring_number <- "KT2797"


# KT2799 -------------------------------------------------------------------------------------------------------------------
KT2799 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT2799") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT2799), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT2799 <- ctmm.guess(KT2799, interactive = FALSE)

fit_weighted_pHREML_KT2799 <- ctmm.select(KT2799, guess_weighted_KT2799, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT2799)

UD_weighted_KT2799 <- akde(KT2799, fit_weighted_pHREML_KT2799, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT2799_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT2799,level=0.95, level.UD=0.50) 
KT2799_wakdec$level <- "50"
KT2799_wakdec$ring_number <- "KT2799"


# KT3369 -------------------------------------------------------------------------------------------------------------------
KT3369 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT3369") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT3369), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT3369 <- ctmm.guess(KT3369, interactive = FALSE)

fit_weighted_pHREML_KT3369 <- ctmm.select(KT3369, guess_weighted_KT3369, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT3369)

UD_weighted_KT3369 <- akde(KT3369, fit_weighted_pHREML_KT3369, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT3369_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT3369,level=0.95, level.UD=0.50) 
KT3369_wakdec$level <- "50"
KT3369_wakdec$ring_number <- "KT3369"


# KT3371 -------------------------------------------------------------------------------------------------------------------
KT3371 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT3371") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT3371), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT3371 <- ctmm.guess(KT3371, interactive = FALSE)

fit_weighted_pHREML_KT3371 <- ctmm.select(KT3371, guess_weighted_KT3371, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT3371)

UD_weighted_KT3371 <- akde(KT3371, fit_weighted_pHREML_KT3371, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT3371_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT3371,level=0.95, level.UD=0.50) 
KT3371_wakdec$level <- "50"
KT3371_wakdec$ring_number <- "KT3371"


# KT3372 -------------------------------------------------------------------------------------------------------------------
KT3372 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT3372") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT3372), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT3372 <- ctmm.guess(KT3372, interactive = FALSE)

fit_weighted_pHREML_KT3372 <- ctmm.select(KT3372, guess_weighted_KT3372, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT3372)

UD_weighted_KT3372 <- akde(KT3372, fit_weighted_pHREML_KT3372, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT3372_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT3372,level=0.95, level.UD=0.50) 
KT3372_wakdec$level <- "50"
KT3372_wakdec$ring_number <- "KT3372"


# KT3375 -------------------------------------------------------------------------------------------------------------------
KT3375 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT3375") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT3375), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT3375 <- ctmm.guess(KT3375, interactive = FALSE)

fit_weighted_pHREML_KT3375 <- ctmm.select(KT3375, guess_weighted_KT3375, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT3375)

UD_weighted_KT3375 <- akde(KT3375, fit_weighted_pHREML_KT3375, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT3375_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT3375,level=0.95, level.UD=0.50) 
KT3375_wakdec$level <- "50"
KT3375_wakdec$ring_number <- "KT3375"


# KT3388 -------------------------------------------------------------------------------------------------------------------
KT3388 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT3388") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT3388), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT3388 <- ctmm.guess(KT3388, interactive = FALSE)

fit_weighted_pHREML_KT3388 <- ctmm.select(KT3388, guess_weighted_KT3388, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT3388)

UD_weighted_KT3388 <- akde(KT3388, fit_weighted_pHREML_KT3388, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT3388_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT3388,level=0.95, level.UD=0.50) 
KT3388_wakdec$level <- "50"
KT3388_wakdec$ring_number <- "KT3388"


# KT3389 -------------------------------------------------------------------------------------------------------------------
KT3389 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT3389") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT3389), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT3389 <- ctmm.guess(KT3389, interactive = FALSE)

fit_weighted_pHREML_KT3389 <- ctmm.select(KT3389, guess_weighted_KT3389, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT3389)

UD_weighted_KT3389 <- akde(KT3389, fit_weighted_pHREML_KT3389, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT3389_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT3389,level=0.95, level.UD=0.50) 
KT3389_wakdec$level <- "50"
KT3389_wakdec$ring_number <- "KT3389"


# KT3398 -------------------------------------------------------------------------------------------------------------------
KT3398 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT3398") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT3398), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT3398 <- ctmm.guess(KT3398, interactive = FALSE)

fit_weighted_pHREML_KT3398 <- ctmm.select(KT3398, guess_weighted_KT3398, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT3398)

UD_weighted_KT3398 <- akde(KT3398, fit_weighted_pHREML_KT3398, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT3398_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT3398,level=0.95, level.UD=0.50) 
KT3398_wakdec$level <- "50"
KT3398_wakdec$ring_number <- "KT3398"


# KT3859 -------------------------------------------------------------------------------------------------------------------
KT3859 <- as.telemetry(buzzard_akde_data |> filter(ring_number == "KT3859") |> dplyr::select(ring_number, datetime, Latitude, Longitude)  |> droplevels())

# plot variogram
plot(variogram(KT3859), level = 0.95, fraction = 1)

## Calculate an autocorrelated kernel density estimate
guess_weighted_KT3859 <- ctmm.guess(KT3859, interactive = FALSE)

fit_weighted_pHREML_KT3859 <- ctmm.select(KT3859, guess_weighted_KT3859, verbose = TRUE, method = "pHREML") #ca.30min
summary(fit_weighted_pHREML_KT3859)

UD_weighted_KT3859 <- akde(KT3859, fit_weighted_pHREML_KT3859, weights = T, debias = T) # wakdec (area corrected for overestimation)

KT3859_wakdec <- SpatialPolygonsDataFrame.UD(UD_weighted_KT3859,level=0.95, level.UD=0.50) 
KT3859_wakdec$level <- "50"
KT3859_wakdec$ring_number <- "KT3859"


# 4) merge results of wAKDEc estimations ----------------------------------------------------------------------------------------------

wakdec_combined <- 
  rbind(
  KT2761_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT2762_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT2763_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT2766_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT2767_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT2772_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT2773_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT2774_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT2782_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT2784_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT2787_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT2792_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT2797_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT2799_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT3369_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT3371_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT3372_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT3375_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT3388_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT3389_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT3398_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84"),
  KT3859_wakdec |> st_as_sf(crs = 4326, coords = c("Longitude","Latitude")) |> st_transform(crs = "+proj=utm +zone=33 ellps=WGS84")) |> 
  tibble::remove_rownames() |> 
  mutate_if(is.character,as.factor) |> 
  mutate(estimate = ifelse(grepl("low",name),'low',ifelse(grepl("est",name), 'est', 'high')),
         area_sqkm = round(as.numeric(st_area(geometry)/1000000),2)) |> 
  filter(level %in% c(50, 95)) |> 
  dplyr::select(ring_number, level, estimate, area_sqkm, geometry)

# 1) Table S2 movement models of wAKDEc estimation ------------------------------------------------------------------------------------------------------

table_movement_models <- 
  data.frame(rbind(
  cbind(rep("KT2761", length(fit_weighted_pHREML_KT2761)), summary(fit_weighted_pHREML_KT2761)),
  cbind(rep("KT2762", length(fit_weighted_pHREML_KT2762)), summary(fit_weighted_pHREML_KT2762)),
  cbind(rep("KT2763", length(fit_weighted_pHREML_KT2763)), summary(fit_weighted_pHREML_KT2763)),
  cbind(rep("KT2766", length(fit_weighted_pHREML_KT2766)), summary(fit_weighted_pHREML_KT2766)),
  cbind(rep("KT2767", length(fit_weighted_pHREML_KT2767)), summary(fit_weighted_pHREML_KT2767)),
  cbind(rep("KT2772", length(fit_weighted_pHREML_KT2772)), summary(fit_weighted_pHREML_KT2772)),
  cbind(rep("KT2773", length(fit_weighted_pHREML_KT2773)), summary(fit_weighted_pHREML_KT2773)),
  cbind(rep("KT2774", length(fit_weighted_pHREML_KT2774)), summary(fit_weighted_pHREML_KT2774)),
  cbind(rep("KT2782", length(fit_weighted_pHREML_KT2782)), summary(fit_weighted_pHREML_KT2782)),
  cbind(rep("KT2784", length(fit_weighted_pHREML_KT2784)), summary(fit_weighted_pHREML_KT2784)),
  cbind(rep("KT2787", length(fit_weighted_pHREML_KT2787)), summary(fit_weighted_pHREML_KT2787)),
  cbind(rep("KT2792", length(fit_weighted_pHREML_KT2792)), summary(fit_weighted_pHREML_KT2792)),
  cbind(rep("KT2797", length(fit_weighted_pHREML_KT2797)), summary(fit_weighted_pHREML_KT2797)),
  cbind(rep("KT2799", length(fit_weighted_pHREML_KT2799)), summary(fit_weighted_pHREML_KT2799)),
  cbind(rep("KT3369", length(fit_weighted_pHREML_KT3369)), summary(fit_weighted_pHREML_KT3369)),
  cbind(rep("KT3371", length(fit_weighted_pHREML_KT3371)), summary(fit_weighted_pHREML_KT3371)),
  cbind(rep("KT3372", length(fit_weighted_pHREML_KT3372)), summary(fit_weighted_pHREML_KT3372)),
  cbind(rep("KT3375", length(fit_weighted_pHREML_KT3375)), summary(fit_weighted_pHREML_KT3375)),
  cbind(rep("KT3388", length(fit_weighted_pHREML_KT3388)), summary(fit_weighted_pHREML_KT3388)),
  cbind(rep("KT3389", length(fit_weighted_pHREML_KT3389)), summary(fit_weighted_pHREML_KT3389)),
  cbind(rep("KT3398", length(fit_weighted_pHREML_KT3398)), summary(fit_weighted_pHREML_KT3398)),
  cbind(rep("KT3859", length(fit_weighted_pHREML_KT3859)), summary(fit_weighted_pHREML_KT3859))))

table_movement_models <- 
  cbind(row.names(table_movement_models), table_movement_models) |> 
  rename(ring_number = V1,
         movement_model  = "row.names(table_movement_models)",
         dAICc = "ΔAICc",
         dRMSPE_m = "ΔRMSPE..m.",
         DOF_area = DOF.area.) |> 
  mutate(dAICc = round(as.numeric(dAICc),1),
         dRMSPE_m = round(as.numeric(dRMSPE_m),1),
         DOF_area = round(as.numeric(DOF_area),1),
         movement_model = gsub('[0-9.]', '', movement_model)) |> 
  tibble::remove_rownames() |> 
  dplyr::select(ring_number, movement_model, dAICc:DOF_area)


# 5) Summary of 50% core foraging ranges --------------------------------------------------------------------------------------------------

wakdec_combined |> 
  st_drop_geometry() |> 
  dplyr::filter(estimate == "est") |>
  summarise(n = n(),
            min_area = round(min(area_sqkm),2),
            max_area = round(max(area_sqkm),2),
            mean_area = round(mean(area_sqkm),2),
            sd = round(sd(area_sqkm),2),
            se = round(sd/sqrt(n),2),
            lower_CI = mean_area - qnorm(0.975) * sd(area_sqkm) / sqrt(n),
            uper_CI  = mean_area + qnorm(0.975) * sd(area_sqkm) / sqrt(n))

# Figure 3a wAKDEc estimates --------------------------------------------------------------------------------------------------------------

plota <-
wakdec_combined |> 
  st_drop_geometry() |> 
  tidyr::pivot_wider(names_from = estimate, values_from = area_sqkm) |> 
ggplot(aes(x = est, y = reorder(ring_number, est), xmin = low, xmax = high))+
  geom_linerange(colour = "grey", linewidth = 0.5)+
  geom_point(colour = "black", size = 2, shape = 19)+
  theme(axis.text.y = element_text(size = 9),
        axis.title.x = element_text(size = 11),
        axis.title.y = element_text(size = 11),
        panel.grid = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.x = element_blank(),
        plot.margin = unit(c(.5, .5, .5, .5), "cm"),
        panel.background = element_rect(colour = "black", fill = NA),
        plot.caption = element_text(hjust = 0),
        legend.position = "none",
        legend.key = element_blank()) +
  scale_y_discrete(name = "Individual ID")+
  scale_x_continuous(limits = c(0,75), breaks = seq(0,70,10),
                     name = "Area [km²]", expand = c(0, 0))


# Figure 3b: map of 50% core foraging areas ----------------------------------------------------------------------------------------------
plotb <-
ggplot()+ 
  geom_sf(data = wakdec_combined |> filter(estimate == "est" & level == "50"), aes(fill = ring_number), colour = NA, linewidth = 0.25, alpha = 0.5)+
  theme_void()+
  theme(plot.margin = unit(c(0,0,0,0), "cm"))+
  scale_fill_manual(values=as.vector(pals::polychrome(n = 22)))+
  guides(fill = F) +
  annotation_scale(location = "bl", width_hint = 0.35, height = unit(0.15, "cm"), pad_x = unit(1, "cm"), pad_y = unit(1.5, "cm"))

## note: base layers of the city boundaries of the study region and human population density not included

# Figure 3: 50% core foraging areas -----------------------------------------------------------------------------------------------------

cowplot::plot_grid(plota, plotb, labels = "auto", rel_widths = c(1,2.5), nrow = 1) #pdf 12 x 5
