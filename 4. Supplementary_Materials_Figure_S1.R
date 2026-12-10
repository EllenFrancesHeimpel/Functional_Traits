#Code for manuscript: Functional traits reflect enviornmental filtering by 
#Gilbertiodendron dewevrei (Fabaceae) in monodominant forests of the western
#Congo basin 

#This script covers code for Supplementary Materials figure S1

#--------------------------------------------------------------------------
# 1. Set up 
#--------------------------------------------------------------------------

library(dplyr);library(ggplot2);library(janitor);library(tidyr);library(purrr)

##Load trait and boundary data 
boundary <- read.csv("boundary_data_cleaned.csv")
traits_data <- read.csv("traits_data_cleaned.csv")

#--------------------------------------------------------------------------
# 2. Association categories along boundaries (Figure S1)
#--------------------------------------------------------------------------

# Update classification for G. dewevrei
traits <- traits_data %>%
  mutate(Classification = ifelse(Species == "Gilbertiodendron dewevrei", "Gilbertiodendron", Classification)) %>%
  mutate(Classification = as.factor(Classification))

#Asign each tree to a dbh bin 
boundary <- boundary %>%
  mutate(dbh_bin = case_when(
    Diameter..cm. >= 1 & Diameter..cm. < 10 ~ "1-10",
    Diameter..cm. >= 10 & Diameter..cm. <= 70 ~ "10-70",
    Diameter..cm. > 70 ~ ">70",
    TRUE ~ NA_character_
  ))

#Add wood density and caluclate AGB 

boundary <- boundary %>%
  left_join(traits %>% dplyr::select(Species, WD), by = "Species")

overall_mean_WD <- mean(boundary$WD, na.rm = TRUE)

# Replace NA WD values with overall mean
boundary$WD[is.na(boundary$WD)] <- overall_mean_WD

##Using Feldpaush
calculate_AGB <- function(WSG, D) {
  AGB <- exp(0.046 + 1.156 * log(WSG) + 1.123 * log(D) + 0.436 * (log(D))^2 - 0.045 * (log(D))^3)
  return(AGB)
}
boundary$AGB <- calculate_AGB(boundary$WD, boundary$Diameter..cm.)

#-------- Total biomass per species per transect section, per hectare-----------

process_transect_biomass <- function(Transect_ID) {
  
  transect_data_filtered <- boundary %>%
    filter(transect_id == Transect_ID)
  
  transect_data_filtered <- transect_data_filtered %>%
    mutate(
      Area_m2 = case_when(dbh_bin == "1-10" ~ 80, dbh_bin == "10-70" ~ 400,
        dbh_bin == ">70" ~ 800
      )
    )
  
  agb_per_species_per_section <-
    transect_data_filtered %>% group_by(bin, Species, dbh_bin) %>%
    summarise(Area_m2 = first(Area_m2), Total_AGB = sum(AGB, na.rm = TRUE),
      .groups = "drop") %>%
    mutate(AGB_per_ha = Total_AGB * (10000 / Area_m2)) %>%
    group_by(bin, Species) %>%
    summarise(Total_AGB_per_ha = sum(AGB_per_ha, na.rm = TRUE),
      .groups = "drop")
  
  agb_per_species_per_section <-
    agb_per_species_per_section %>%
    left_join(traits %>% dplyr::select(Species, Classification),
      by = "Species"
    )
  
  biomass_summary <- agb_per_species_per_section %>% group_by(bin,
      Classification) %>% summarise( Class_AGB = sum( Total_AGB_per_ha,
        na.rm = TRUE), .groups = "drop")
  
  total_biomass <- agb_per_species_per_section %>% group_by(bin) %>%
    summarise(Total_AGB = sum(Total_AGB_per_ha, na.rm = TRUE
      ),.groups = "drop")
  
  biomass_prop <- biomass_summary %>% left_join(
      total_biomass, by = "bin") %>%
    mutate(Proportion = Class_AGB / Total_AGB) %>%
    dplyr::select(bin, Classification, Proportion)
  
  biomass_prop$Transect_ID <- Transect_ID
  
  biomass_prop
  
}

ids <- unique(boundary$transect_id)

results_list <- lapply(ids,process_transect_biomass)

all_transects_results <- bind_rows(results_list)

all_transects_results <- all_transects_results %>%
  mutate(bin = factor(bin, levels = c("-20-0", "0-20","20-40","40-60","60-80",
        "80-100")),
    Midpoint = case_when(
      bin == "-20-0" ~ -10,
      bin == "0-20" ~ 10,
      bin == "20-40" ~ 30,
      bin == "40-60" ~ 50,
      bin == "60-80" ~ 70,
      bin == "80-100" ~ 90
    )
  ) %>%
  drop_na(
    Midpoint,
    Classification
  )

# ------- Abundance proportions -----------------------------------------------
process_transect_abundance <- function(Transect_ID) {
  
  transect_data_filtered <- boundary %>%
    filter(transect_id == Transect_ID)
  
  transect_data_filtered <- transect_data_filtered %>%
    mutate(
      Area_m2 = case_when(
        dbh_bin == "1-10" ~ 80,
        dbh_bin == "10-70" ~ 400,
        dbh_bin == ">70" ~ 800
      )
    )
  
  abundance_per_species <- transect_data_filtered %>%
    group_by(bin, Species, dbh_bin) %>%
    summarise(Area_m2 = first(Area_m2),
      Count = n(), .groups = "drop") %>%
    mutate(Count_per_ha = Count * (10000 / Area_m2)
    ) %>% group_by(bin, Species) %>%
    summarise(Total_Count_per_ha = sum(Count_per_ha, na.rm = TRUE
        ),.groups = "drop")
  
  abundance_per_species <- abundance_per_species %>% 
    left_join(traits %>% dplyr::select(Species, Classification),
      by = "Species")
  
  abundance_summary <-
    abundance_per_species %>%
    group_by(bin, Classification
    ) %>% summarise(Class_Abundance =
        sum(Total_Count_per_ha, na.rm = TRUE),
      .groups = "drop"
    )
  
  total_abundance <-
    abundance_per_species %>%
    group_by(bin) %>% summarise(
      Total_Abundance = sum(Total_Count_per_ha, na.rm = TRUE),
      .groups = "drop"
    )
  
  abundance_prop <- abundance_summary %>%
    left_join(total_abundance, by = "bin") %>%
    mutate(Proportion = Class_Abundance / Total_Abundance) %>%
    dplyr::select(bin, Classification, Proportion)
  
  abundance_prop$Transect_ID <- Transect_ID
  
  abundance_prop
  
}

abundance_results_list <- lapply(ids,process_transect_abundance)

all_abundance_results <- bind_rows(abundance_results_list)

all_abundance_results <- all_abundance_results %>%
  mutate(bin = factor(bin,
      levels = c(
        "-20-0",
        "0-20",
        "20-40",
        "40-60",
        "60-80",
        "80-100"
      )
    ),
    Midpoint = case_when(
      bin == "-20-0" ~ -10,
      bin == "0-20" ~ 10,
      bin == "20-40" ~ 30,
      bin == "40-60" ~ 50,
      bin == "60-80" ~ 70,
      bin == "80-100" ~ 90
    )
  ) %>%
  drop_na(Midpoint,Classification)


#----- Plot formatting -------------------------------------------------------

shape_mapping <- c(Associate = 15, Generalist = 16, Avoider = 17,
                   Gilbertiodendron = 18)

color_mapping <- c(Associate = "#85A267", Generalist = "#D8A748",
  Avoider = "#B48888", Gilbertiodendron = "black")

biomass_plot_data <- all_transects_results %>%
  filter(Classification %in% names(color_mapping)
  ) %>% mutate(Classification = factor(Classification,
      levels = names(color_mapping)),
    Metric = "Biomass (per ha)")

abundance_plot_data <- all_abundance_results %>%
  filter(Classification %in% names(color_mapping)) %>%
  mutate(Classification = factor(Classification,
      levels = names(color_mapping)),
    Metric = "Number of Individuals (per ha)")

combined_data <- bind_rows(biomass_plot_data, abundance_plot_data)


# --------------- Final figure ---------------------------------------------
p <- ggplot(combined_data, aes(x = Midpoint,y = Proportion,colour = Classification,
    shape = Classification)) +  geom_point(size = 1.5) + 
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6) +
  geom_smooth(method = "loess", span = 0.75, se = FALSE, linewidth = 1) +
  facet_wrap(~Metric, scales = "free_y") +
  labs(x = "Position along the transect (m)", y = "Proportion of community") +
  scale_x_continuous(breaks = c(-10, 10, 30, 50, 70, 90),
    labels = c("-20-0","0-20","20-40","40-60","60-80","80-100")) + 
  scale_shape_manual(values = shape_mapping) +
  scale_colour_manual(values = color_mapping) +
  theme_minimal() + 
  theme(text = element_text(size = 10),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.text = element_text(size = 10),
    legend.title = element_blank(),
    legend.position = "bottom",
    strip.text = element_text(size = 12),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.grid = element_blank()
  )

p

