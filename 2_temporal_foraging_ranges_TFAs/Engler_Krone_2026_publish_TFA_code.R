
#' This code reproduces the analyses and results from the paper
#' Living on the edge: GPS tracking reveals foraging and breeding patterns of an aerial top predator in urban environments"
#' by Engler & Krone 2026 (currently under review in 'Ecology and Evolution', 20 November 2025).
#' 
#' R script 2: Composition of Temporal foraging areas (TFAs)
#'  
#' @reference
#' Engler, M.; Krone, O.: 
#' Living on the edge: GPS tracking reveals foraging and breeding patterns of an aerial top predator in urban environments  
#' reference to come


# packages included
library("tidyverse")
library("spaMM")
library("DHARMa")

## options
options(scipen=999)
set.seed(234)

# set folder path
folder_path <- "your_folder_path" # "C:/Users/..."

# 1) load temporal foraging area (TFA) data frame ---------------------------------------------------------------------------------------------------

## note by the authors on the available data set:
## the following data set contains all relevant information and pre-extracted variables addressing the composition of TFAs (n = 82). Some of these 
## TFAs were continued to be occupied and were even used for nest building by the tracked Common Buzzards The  raw GPS positions associated with each
## TFA thus contain sensitive information on current foraging sites and breeding locations of a strictly protected bird species. For reasons of species 
## protection, we decided to make the shared code and associated data only publicly available in its current aggregated form. The following code can 
##  be used to reproduce all model results and figures presented under 3.2 and 3.3 of the associated research paper.

tfa_summary <- read.csv(file.path(folder_path,"Engler_Krone_2026_publish_TFA_data.csv"))

# 2) general TFA characteristics --------------------------------------------------------------------------------------------------------------------
 
## total number of TFAs
nrow(tfa_summary) #82
 
## number of individuals
length(unique(tfa_summary$ring_number)) #22
 
## number of TFAs per habitat type 
 tfa_summary |> summarise(n = n(), .by = habitat_type) |> mutate(prop = round(n/sum(n),2))
 
# 3) model 1:  timespan ~ human population density ------------------------------------------------------------------------------------------------

 ## overall timespan metrics
 tfa_summary |> 
   summarise(timespan_mean_sd = paste0(round(mean(time_range95),1)," ± ",round(sd(time_range95),1)),
             timespan_range = paste0(round(min(time_range95),1)," - ",round(max(time_range95),1)))
 
## model
model_timespan_popden <- fitme(time_range95 ~ mean_popden + (1|ring_number), data = tfa_summary, family =  poisson(link = "log"), method = "PQL/L")

## inspect model assumptions
simulateResiduals(model_timespan_popden, plot = TRUE) ## KS test for heteroscedasticity irrelevant for poisson or negbin models
summary(model_timespan_popden, details = T)
testOverdispersion(model_timespan_popden)
 
## test significance of fixed effect
boot_model_timespan <- anova(model_timespan_popden, update(model_timespan_popden, . ~ . - mean_popden), boot.repl = 999)
boot_model_timespan
 
## model predictions
predictions_timespan <- spaMM::pdep_effects(model_timespan_popden, "mean_popden", length.out = 100) |> 
   mutate(mean_popden = focal_var,
          pred_timespan = pointp)
 
# Figure 4a: timespan ~ human population density ------------------------------------------------------------------------------------------------

plot_a <-
 ggplot(predictions_timespan, aes(x = mean_popden, y = pred_timespan)) +
   geom_ribbon(aes(ymin = low, ymax = up), fill = "darkorange3", alpha = 0.1) +
   geom_line(colour = "darkorange4", size =1.3) +
   geom_point(data = tfa_summary, mapping = aes(mean_popden, time_range95), colour = "black", alpha = 0.5)+
   theme(legend.position = "none",
         axis.title.y = element_text(),
         axis.title.x = element_text(),
         axis.text.x=element_text(),
         axis.text.y = element_text(),
         panel.grid.major.y = element_blank(),#element_line( size=.01, colour = "gray"),
         panel.grid.minor.y = element_blank(),
         panel.grid.major.x = element_blank(),
         panel.grid.minor.x = element_blank(),
         panel.background = element_blank(),
         axis.line = element_line(colour = "black"),
         plot.margin = unit(c(0.5,0.5,0.5,0.5), "cm"))+
   scale_y_continuous(breaks = seq(0,700,100), name = "Timespan of occupation [days]", expand = c(0.01,0))+
   scale_x_continuous(breaks = seq(0,170, 25), name = "Human population density [in/ha]", expand = c(0.01, 0))+
   coord_cartesian(xlim=c(0,170), ylim=c(0,700))
 
 
# 4) model 2: TFA area ~ human population density ------------------------------------------------------------------------------------------------

## overall area metrics
tfa_summary |> 
  summarise(area_mean_sd = paste0(round(mean(area_ha),1)," ± ",round(sd(area_ha),1)),
            area_range = paste0(round(min(area_ha),1)," - ",round(max(area_ha),1)))

## model data
model_data_area <- tfa_summary |> mutate(area_ha = log(area_ha), mean_popden = log(mean_popden+0.001))

## model 
model_area_popden <- fitme(area_ha ~ mean_popden + (1|ring_number), data = model_data_area, family =  gaussian(), method = "PQL/L")

## inspect model assumptions
simulateResiduals(model_area_popden, plot = TRUE)
summary(model_area_popden, details = T)

## test significance of fixed effect
boot_model_area <- anova(model_area_popden, update(model_area_popden, . ~ . - mean_popden), boot.repl = 999)
boot_model_area

## model predictions
predictions_area <- spaMM::pdep_effects(model_area_popden, "mean_popden", length.out = 100) |> 
  mutate(mean_popden = exp(focal_var),
         low = exp(low),
         up = exp(up),
         pred_area= exp(pointp))

# Figure 4b: TFA area ~ human population density ------------------------------------------------------------------------------------------------
plot_b <-
ggplot(predictions_area, aes(x = mean_popden, y = pred_area)) +
  geom_ribbon(aes(ymin = low, ymax = up), fill = "cyan4", alpha = 0.1) +
  geom_line(colour = "cyan4", size =1.3) +
  geom_point(data = model_data_area, mapping = aes(exp(mean_popden), exp(area_ha)), colour = "black", alpha = 0.5)+
  #geom_segment(x= 0, y= 0.5, xend =30, yend =0.5, linetype = "dashed")+ #0.5 average traffic
  #geom_segment(x= 30, y= 0, xend =30, yend =0.5, linetype = "dashed")+ #0.5 average traffic
  theme(legend.position = "none",
        axis.title.y = element_text(),
        axis.title.x = element_text(),
        axis.text.x=element_text(),
        axis.text.y = element_text(),
        panel.grid.major.y = element_blank(),#element_line( size=.01, colour = "gray"),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        plot.margin = unit(c(0.5,0.5,0.5,0.5), "cm"))+
  scale_y_continuous(breaks = seq(0,50,10), name = "TFA area [ha]", expand = c(0.01,0))+
  scale_x_continuous(breaks = seq(0,170, 25), name = "Human population density [in/ha]", expand = c(0.01, 0))+
  coord_cartesian(xlim=c(0,170), ylim=c(0,55))


# Figure 4c: Individual-level proportion of TFAs per habitat type ---------------------------------------------------------

plot_c <-
  tfa_summary |> 
  group_by(ring_number, habitat_type) |> 
  summarise(n = n()) |> ungroup(habitat_type) |> 
  mutate(n_total = sum(n),
         prop = n/n_total,
         n_habitats = n()) |> 
  filter(ring_number != "<NA>") |> droplevels() |> 
  arrange(n_habitats, habitat_type, n) |> ungroup() |> 
  mutate(order = row_number()) |> 
  ggplot(aes(reorder(ring_number, order), prop, fill = habitat_type))+
  geom_col(colour = "black")+
  geom_text(aes(label = n_total, y = 1.03)) +
  scale_fill_manual(values = c("forestgreen", "lightgrey", "azure1", "skyblue", "deepskyblue", "peachpuff2", "coral3", "red4"),
                    labels= c("city forest", "high-/ railways", "allotments", "cemetries", "city parks",
                              "depots", "recreation areas", "residential areas"), name = "Habitat type")+
  scale_y_continuous(breaks = c(seq(0,1,0.2)), limits = c(0,1.05), name = "Individual-wise proportion", expand = c(0,0))+
  scale_x_discrete(name = "Individual ID")+
  guides()+
  theme(axis.text.x = element_text(angle = 35, vjust = 1, hjust = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "right",
        plot.margin = unit(c(10,5,5,5), "mm"))


# Figure 4: TFA metrics ----------------------------------------------------------------------------------------------------------------

cowplot::plot_grid(cowplot::plot_grid(plot_a, plot_b, rel_widths = c(1,1)), plot_c, ncol = 1, labels = "auto")# 11x8


# Table 3: TFA metrics ----------------------------------------------------------------------------------------------------------------

table_3 <-
  tfa_summary |> group_by(habitat_type) |> 
  summarise(sample_size = n(),
            time_mean_sd = paste0(round(mean(time_range95),0)," ± ",round(sd(time_range95),0)),
            time_range = paste0(round(min(time_range95),0)," - ",round(max(time_range95),0)),
            area_mean_sd = paste0(round(mean(area_ha),0)," ± ",round(sd(area_ha),0)),
            area_range = paste0(round(min(area_ha),0)," - ",round(max(area_ha),0)))
       
## openxlsx::write.xlsx(table_3, 'table_3.xlsx')
## write.table(table_3, file = "table_3", sep = ",", quote = FALSE, row.names = F)


# 5) Composition of temporal foraging areas -------------------------------------------------------------------------------------------------------------------

## rat presence or promoting features in recreation and residential areas
tfa_summary |> 
  filter(habitat_type %in% c("recreational", "residential")) |>
  summarise(true = ifelse(sum(ind_rats+bird_feeding+food_sale+veg_growing_compost+public_waste, na.rm = T)>0,1,0), .by = "tfa_id") |> 
  summarise(n_true = sum(true), prop_true = round(sum(true)/length(true),2))

## rat promoting features in city parks
tfa_summary |>
  filter(habitat_type == "city_park") |> 
  mutate(features_true = ifelse(bird_feeding+food_sale+veg_growing_compost+public_waste >0,1,0)) |> 
  summarise(n_features = sum(features_true, na.rm = T), prop_features = round(n_features/length(features_true),2),
            n_voles = sum(ind_voles, na.rm = T), prop_voles = round(n_voles/length(ind_voles),2))

## pest control at all TFAs
tfa_summary |> summarise(n_pest = sum(pest_control, na.rm = T), prop_pest = round(n_pest/length(pest_control),2))

## pest control in residential areas
tfa_summary |>
  filter(habitat_type == "residential") |> ungroup() |> 
  summarise(n_pest = sum(pest_control, na.rm = T), prop_pest = round(n_pest/length(pest_control),2))


# Figure 6: Environmental composition of TFAs -------------------------------------------------------------------------------------------------------------------

tfa_summary |> 
  dplyr::select(habitat_type, ind_voles, ind_rats, pest_control, rat_prom_features) |> 
  tidyr::pivot_longer(cols = ind_voles:rat_prom_features,
                      names_to = "variable", 
                      values_to = "value") |>
  group_by(habitat_type, variable) |> 
  summarise(total =n(),
            n = sum(value, na.rm = T)) |> 
  mutate(percent = 100*round(n/total,2)) |> 
  #prop_cat = cut(prop, breaks = c(0, 0.2 ,0.7, 1), labels = c("low", "medium", "high"))) |> 
  mutate(habitat_type = forcats::fct_relevel(habitat_type, "forest","highway_railways", "allotments", "cemetry", "city_park", "depot", "recreational", "residential"),
         variable = forcats::fct_relevel(variable, "ind_voles", "rat_prom_features", "ind_rats", "pest_control")) |> 
ggplot(aes(habitat_type, variable, fill = percent, label = percent))+
  geom_tile(colour = "black")+
  geom_text(size = 2.5)+
  scale_fill_stepsn(colors = c("white", "antiquewhite", "peachpuff2", "coral3", "darkred"), 
                    breaks = c(0,20,40,59,79,100),
                    labels = c(0,20,40,60,80,100),
                    n.breaks = 6, limits = c(0,100), name = "% of TFAs by habitat type")+
  scale_x_discrete(name = "", expand = c(0,0),
                   labels= c("city forest", "high-/ railways", "allotments", "cemetries", "city parks",
                             "depots", "recreation areas", "residential areas"))+
  scale_y_discrete(name = "", expand = c(0,0),
                   labels= c("indication for\npresence of voles", "features promoting\npresence of rats",
                             "indication for\npresence of rats", "active\npest control"))+
  theme(legend.position = "top",
        axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1)) #6x5

