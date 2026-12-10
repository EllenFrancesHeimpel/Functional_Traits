#Code for manuscript: Functional traits reflect enviornmental filtering by 
#Gilbertiodendron dewevrei (Fabaceae) in monodominant forests of the western
#Congo basin 

#This script covers code for transect analysis (figures 4 and 5)

# ------------------------------------------------------
# 1. Set - Up
#-------------------------------------------------------
library(BIOMASS); library(tidyverse); library(readr); library(janitor); library(FD); library(ggplot2); library(tibble)
library(betareg);library(broom); library(purrr); library(patchwork)

##Load trait and boundary data 
boundary <- read.csv("boundary_data_cleaned.csv")
traits <- read.csv("traits_data_cleaned.csv")

#Make missing values NA
traits[traits == ""] <- NA


#Function to prepare transect results
prepare_transect_results <- function(df){
   df %>%
    mutate(
      Row_Name = gsub("\\.\\.\\..*$", "", rownames(.)),
      Midpoint = case_when(
        Row_Name == "-20-0" ~ -10,
        Row_Name == "0-20" ~ 10,
        Row_Name == "20-40" ~ 30,
        Row_Name == "40-60" ~ 50,
        Row_Name == "60-80" ~ 70,
        Row_Name == "80-100" ~ 90,
        TRUE ~ NA_real_
      ),
      log_Seed_Volume = log10(Seed_Volume),
      log_Leaf_Area = log10(Leaf_Area)
    )
}

all_traits <- c(
  "Dispersal_gravity",
  "Dispersal_vertebrate",
  "Dispersal_wind",
  "Guild_NPLD",
  "Guild_Pioneer",
  "Guild_ST",
  "Mycorrhiza_AM",
  "Mycorrhiza_EcM",
  "WD",
  "log_Seed_Volume",
  "log_Leaf_Area",
  "Max_DBH",
  "Growth_Rate"
)

# ------------------------------------------------------
# 2. Traits along transect analysis
#-------------------------------------------------------

#Asign each tree to a dbh bin - needed for caluclating agb per ha 
boundary <- boundary %>%
  mutate(dbh_bin = case_when(
    Diameter..cm. >= 1 & Diameter..cm. < 10 ~ "1-10",
    Diameter..cm. >= 10 & Diameter..cm. <= 70 ~ "10-70",
    Diameter..cm. > 70 ~ ">70",
    TRUE ~ NA_character_
  ))

# --------------Calculate AGB for each tree ------------

#merge with trait data (so can get wood density)
boundary <- boundary %>%
  left_join(traits %>% dplyr::select(Species, WD), by = "Species")

# Calculate overall mean WD (excluding NAs)
overall_mean_WD <- mean(boundary$WD, na.rm = TRUE)

# Replace NA WD values with overall mean
boundary$WD[is.na(boundary$WD)] <- overall_mean_WD

## CALCULATE AGB for each tree using Feldpaush
calculate_AGB <- function(WSG, D) {
  AGB <- exp(0.046 + 1.156 * log(WSG) + 1.123 * log(D) + 0.436 * (log(D))^2 - 0.045 * (log(D))^3)
  return(AGB)
}
boundary$AGB <- calculate_AGB(boundary$WD, boundary$Diameter..cm.)
head(boundary)

# -------------- Function to calculate total biomass per species
# per transect section, per hectare, and then calcualte cwms/ proportions 
# for each trait Calculate AGB for each tree -----------------------------

process_transect_per_ha <- function(Transect_ID, boundary) {
  transect_data_filtered <- boundary %>%
    filter(transect_id == Transect_ID)
  
  # Assign area based on DBH bin - different sampling widths were used for different sized trees
  transect_data_filtered <- transect_data_filtered %>%
    mutate(Area_m2 = case_when(
      dbh_bin == "1-10" ~ 20 * 4,      # 80 m²
      dbh_bin == "10-70" ~ 20 * 20,    # 400 m²
      dbh_bin == ">70" ~ 20 * 40       # 800 m²
    ),
    ScaleFactor = 10000 / Area_m2)  # to get per hectare
  
  # caluclate AGB per species per transect section
  agb_per_species_per_section <- transect_data_filtered %>%
    group_by(bin, Species, dbh_bin) %>%
    summarise(
      Area_m2 = first(case_when(
        dbh_bin == "1-10" ~ 20 * 4,      # 80 m²
        dbh_bin == "10-70" ~ 20 * 20,    # 400 m²
        dbh_bin == ">70" ~ 20 * 40,      # 800 m²
        TRUE ~ NA_real_
      )),
      Total_AGB = sum(AGB, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(AGB_per_ha = Total_AGB * (10000 / Area_m2)) %>%
    group_by(bin, Species) %>%
    summarise(
      Total_AGB_per_ha = sum(AGB_per_ha, na.rm = TRUE),
      .groups = "drop"
    )
  #make agb species matrix
  agb_matrix <- agb_per_species_per_section %>%
    pivot_wider(
      names_from = Species,
      values_from = Total_AGB_per_ha,
      values_fill = list(Total_AGB_per_ha = 0)
    ) %>%
    column_to_rownames(var = "bin") %>%
    as.matrix()
  
  # Get matching trait data
  trait_final <- traits %>%
    filter(Species %in% colnames(agb_matrix)) %>%
    dplyr::select(Species, Dispersal, Guild, Mycorrhiza, WD, Seed_Volume, Leaf_Area, Max_DBH, Growth_Rate)
  numeric_traits <- c("WD", "Seed_Volume", "Leaf_Area", "Max_DBH", "Growth_Rate")
  trait_final[numeric_traits] <- lapply(trait_final[numeric_traits], as.numeric)
  rownames(trait_final) <- trait_final$Species
  common_species <- intersect(colnames(agb_matrix), rownames(trait_final))
  trait_final <- trait_final[common_species, , drop = FALSE]
  head(agb_matrix)
  trait_final <- trait_final[,-1]
  #trait_final <- as.matrix(trait_final)
  #clean_matrix 
  agb_matrix <- apply(agb_matrix, c(1, 2), function(x) as.numeric(trimws(x)))
  agb_matrix <- agb_matrix[, common_species, drop = FALSE]
  
  head(agb_matrix)
  head(trait_final)
  # Run functcomp - to get community weighted mean trait values, and proportions with categorical traits
  cwm <- functcomp(trait_final, agb_matrix, CWM.type = "all")
  cwm <- as.data.frame(cwm)
  cwm$Transect <- Transect_ID
  return(cwm)
  
}

#Test with one transect
process_transect_per_ha("GDT_1", boundary)

#Get a list of all transect ids
ids <- unique(boundary$transect_id)

#Apply function to all transects and combine results into a list
results_list <- lapply(ids, process_transect_per_ha, boundary = boundary)

#combine all results into one dataframe
all_transects_results <- bind_rows(results_list)

#prepare results in correct format 
all_transects_results <-
  prepare_transect_results(all_transects_results)


#Log transform seed volumne and leaf area 
all_transects_results$log_Seed_Volume <- log10(all_transects_results$Seed_Volume)
all_transects_results$log_Leaf_Area <- log10(all_transects_results$Leaf_Area)

# Reshape the data to long format
long_data_w_Gd <- all_transects_results %>%
  pivot_longer(cols = all_of(all_traits),
               names_to = "Trait", 
               values_to = "Value")


# -------------- Repeat excluding Gd from the analysis ------------

#REMOVE ALL GILBERTIODENDRON FROM ANALYSIS
boundary_f <- boundary %>% filter (Species != "Gilbertiodendron dewevrei")
head(boundary_f)

results_list_f <- lapply(ids, process_transect_per_ha, boundary = boundary_f)

#combine all results into one dataframe and prepare in correct format
all_transects_results_f <-
  bind_rows(results_list_f) %>%
  prepare_transect_results()

#log transform seed volume and leaf area
all_transects_results_f$log_Seed_Volume <- log10(all_transects_results_f$Seed_Volume)
all_transects_results_f$log_Leaf_Area <- log10(all_transects_results_f$Leaf_Area)


# Reshape the data to long format
long_data_without_Gd <- all_transects_results_f %>%
  pivot_longer(cols = all_of(all_traits),
               names_to = "Trait", 
               values_to = "Value")

# Add a column to differentiate between the two datasets
long_data_w_Gd$Group <- "With Gd"  # Add group label to full data
long_data_without_Gd$Group <- "Without Gd"  # Add group label to data excluding species

# Combine the two datasets
combined_data <- rbind(long_data_w_Gd, long_data_without_Gd)
combined_data <- combined_data %>% dplyr::select(c("Transect", "Midpoint", "Trait", "Value", "Group"))

# -------------- Beta regression on combined data ------------

#define categorical traits
cat_traits <- c("Guild_ST", "Guild_NPLD", "Guild_Pioneer", 
                "Mycorrhiza_AM", "Mycorrhiza_EcM", 
                "Dispersal_gravity", "Dispersal_vertebrate", "Dispersal_wind")

#filter data for these traits
combined_data_cat <- combined_data %>% filter(Trait %in% cat_traits)


# Prepare storage for results and predictions
results_all <- list()
beta_preds_all <- list()

#Run loop to run beta regression on each trait, with and without Gd
for (Trait in cat_traits) {
  for (Grp in c("With Gd", "Without Gd")) {
    
    # Subset data
    trait_data <- combined_data_cat %>%
      filter(Trait == !!Trait, Group == !!Grp)
    
    n_obs <- nrow(trait_data)
    
    # 0/1 correction for beta regression
    trait_data <- trait_data %>%
      mutate(prop_AGB = (Value * (n_obs - 1) + 0.5) / n_obs)
    
    # Fit beta regression
    model <- betareg(prop_AGB ~ Midpoint, data = trait_data)
    
    # Store results
    tidy_res <- broom::tidy(model) %>%
      filter(term == "Midpoint") %>%
      mutate(Trait = Trait,
             Group = Grp) %>%
      dplyr::select(Trait, Group, estimate, std.error, statistic, p.value)
    
    results_all[[paste(Trait, Grp, sep = "_")]] <- tidy_res
    
    # Generate predictions for plotting
    pred_df <- trait_data %>%
      dplyr::select(Midpoint) %>%
      distinct() %>%
      arrange(Midpoint) %>%
      mutate(pred_prop = predict(model, newdata = ., type = "response"),
             Trait = Trait,
             Group = Grp)
    
    beta_preds_all[[paste(Trait, Grp, sep = "_")]] <- pred_df
  }
}

# Combine results
final_results <- bind_rows(results_all)
beta_preds <- bind_rows(beta_preds_all)

# prepare p-values for plot - do for both groups in this script
x_min <- min(combined_data_cat$Midpoint, na.rm = TRUE)
x_max <- max(combined_data_cat$Midpoint, na.rm = TRUE)
x_range <- x_max - x_min

# Prepare p-values for plot (for BOTH groups)
pvalues_plot <- final_results %>%
  mutate(
    label = ifelse(p.value < 0.001, "p < 0.001",
                   paste0("p = ", round(p.value, 3))),
    # Green (With Gd) on LEFT, Yellow (Without Gd) on RIGHT — both kept inside panel
    x = ifelse(Group == "With Gd",
               x_min + 0.30 * x_range,   # 15% in from left edge
               x_max - 0.05 * x_range),  # 5% in from right edge
    y = 1.08
  )


# Plot categorical traits with beta regression 
plot_cat <- ggplot(combined_data_cat, aes(x = Midpoint, y = Value, color = Group, shape = Group)) +
  geom_point(size = 1.2, na.rm = TRUE) +
  geom_line(
    data = beta_preds,
    aes(x = Midpoint, y = pred_prop, color = Group, group = interaction(Group, Trait)),
    linewidth = 1
  ) +
  labs(x = "Position along the transect (m)", y = "Proportion of community AGB with Trait") +
  scale_x_continuous(
    breaks = c(-10, 10, 30, 50, 70, 90),
    labels = c("-20-0", "0-20", "20-40", "40-60", "60-80", "80-100")
  ) +
  facet_wrap(~Trait, scales = "fixed", ncol = 3) +
  scale_y_continuous(
    limits = c(-0.15, 1.15),
    breaks = seq(0, 1, by = 0.25),
    expand = expansion(mult = c(0, 0))
  ) +
  theme_minimal() +
  theme(
    text = element_text(size = 10),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10),
    legend.text = element_text(size = 10),
    legend.title = element_blank(),
    legend.position = "bottom",
    strip.text = element_text(size = 10),
    panel.grid = element_blank(),
    strip.background = element_rect(color = "black", fill = "white", linewidth = 0.5),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    panel.spacing.x = unit(1.5, "lines")
  ) +
  # Set desired colors (yellow left, green right)
  scale_color_manual(values = c("Without Gd" = "#D8A748", "With Gd" = "#226E37"), labels = c(
    "With Gd" = "Tree community including G. dewevrei",
    "Without Gd" = "Tree community excluding G. dewevrei"
  )) + guides(shape = "none") +
  # Add p-value text annotations
  geom_text(
    data = pvalues_plot,
    aes(x = x, y = y, label = label, color = Group),
    inherit.aes = FALSE,
    fontface = "bold",
    hjust = 1
  )


plot_cat


# --------------Linear models for continuous traits ------------

# Define continuous traits
cont_traits <- c("log_Seed_Volume", "log_Leaf_Area", "Max_DBH", "Growth_Rate", "WD")

#filter data to these traits
combined_data_cont <- combined_data %>% filter(Trait %in% cont_traits)

# Initialize lists to store models, p-values and predictions
continuous_models <- list()
pvalues_cont <- tibble()
continuous_preds <- tibble()

# Loop to run linear model on each trait and group combination
for(trait in cont_traits) {
  for(grp in c("With Gd", "Without Gd")) {
    
    # Subset data
    data_subset <- combined_data_cont %>%
      filter(Trait == trait, Group == grp)
    
    # Fit linear model
    model <- lm(Value ~ Midpoint, data = data_subset)
    
    # Store model
    continuous_models[[paste(trait, grp, sep = "_")]] <- model
    
    # Extract p-value for Midpoint
    tidy_model <- broom::tidy(model)
    pval <- tidy_model %>%
      filter(term == "Midpoint") %>%
      pull(p.value)
    
    # Add to p-values tibble
    pvalues_cont <- bind_rows(pvalues_cont,
                              tibble(
                                Trait_Label = trait,
                                Group = grp,
                                p.value = pval
                              ))
    
    # Generate predicted values for plotting
    pred_df <- data_subset %>%
      dplyr::select(Midpoint) %>%
      distinct() %>%
      arrange(Midpoint) %>%
      mutate(
        pred = predict(model, newdata = ., type = "response"),
        Trait_Label = trait,
        Group = grp
      )
    
    # Add to predictions tibble
    continuous_preds <- bind_rows(continuous_preds, pred_df)
  }
}

#Change axis labels - to make better plot
combined_data_cont <- combined_data_cont %>%
  mutate(Trait_Label = case_when(
    Trait == "WD" ~ "Wood Density (g/cm³)",
    Trait == "log_Seed_Volume" ~ "Log Seed Volume (log mm³)",
    Trait == "log_Leaf_Area" ~ "Log Leaf Area (log cm²)",
    Trait == "Max_DBH" ~ "Maximum DBH (cm)",
    Trait == "Growth_Rate" ~ "Growth Rate (cm/year)",
    TRUE ~ Trait
  ))

pvalues_cont <- pvalues_cont %>%
  mutate(Trait_Label = case_when(
    Trait_Label == "WD" ~ "Wood Density (g/cm³)",
    Trait_Label == "log_Seed_Volume" ~ "Log Seed Volume (log mm³)",
    Trait_Label == "log_Leaf_Area" ~ "Log Leaf Area (log cm²)",
    Trait_Label == "Max_DBH" ~ "Maximum DBH (cm)",
    Trait_Label == "Growth_Rate" ~ "Growth Rate (cm/year)",
    TRUE ~ Trait_Label
  ))

continuous_preds <- continuous_preds %>%
  mutate(Trait_Label = case_when(
    Trait_Label == "WD" ~ "Wood Density (g/cm³)",
    Trait_Label == "log_Seed_Volume" ~ "Log Seed Volume (log mm³)",
    Trait_Label == "log_Leaf_Area" ~ "Log Leaf Area (log cm²)",
    Trait_Label == "Max_DBH" ~ "Maximum DBH (cm)",
    Trait_Label == "Growth_Rate" ~ "Growth Rate (cm/year)",
    TRUE ~ Trait_Label
  ))


#prepare p values for plot
# Compute x-range to position text inside panels
x_min <- min(combined_data_cont$Midpoint, na.rm = TRUE)
x_max <- max(combined_data_cont$Midpoint, na.rm = TRUE)
x_range <- x_max - x_min

# Join max y for each facet and prepare both groups' p-values
pvalues_cont_plot <- pvalues_cont %>%
  left_join(
    combined_data_cont %>%
      group_by(Trait_Label) %>%
      summarise(max_y = max(Value, na.rm = TRUE)),
    by = "Trait_Label"
  ) %>%
  mutate(
    label = ifelse(p.value < 0.001,
                   "p < 0.001",
                   paste0("p = ", round(p.value, 3))),
    # Place green (With Gd) on left, yellow (Without Gd) on right
    x = ifelse(Group == "With Gd",
               x_min + 0.15 * x_range,    # left side, 15 % in
               x_max - 0.05 * x_range),   # right side, 5 % in
    y = max_y * 1.05                     # slightly above data
  )


# Plot continous variables with linear models
plot_cont <- ggplot(combined_data_cont, aes(x = Midpoint, y = Value, color = Group, shape = Group)) + 
  geom_point(size = 1.2, na.rm = TRUE) + 
  geom_line(data = continuous_preds, aes(x = Midpoint, y = pred, color = Group, group = interaction(Group, Trait_Label)), linewidth = 1) +
  labs(x = "Position along the transect (m)", y = "CWM Trait Value") +
  scale_x_continuous(
    breaks = c(-10, 10, 30, 50, 70, 90),
    labels = c("-20-0", "0-20", "20-40", "40-60", "60-80", "80-100")
  )  + 
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  facet_wrap(~Trait_Label, scales = "free_y", ncol = 3) +
  theme_minimal() +
  theme(
    text = element_text(size = 10),
    axis.title = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 9),
    legend.text = element_text(size = 10),
    legend.title = element_blank(),
    legend.position = "bottom",
    strip.text = element_text(size = 10),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(color = "black", fill = "white", linewidth = 0.5),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
  ) +
  scale_color_manual(values = c("With Gd" = "#226E37", "Without Gd"  = "#D8A748"),
                     labels = c(
                       "With Gd" = "Tree community including G. dewevrei",
                       "Without Gd" = "Tree community excluding G. dewevrei"
                     )
  ) + guides(shape = "none") +
  geom_text(
    data = pvalues_cont_plot,
    aes(x = x, y = y, label = label, color = Group),
    inherit.aes = FALSE,
    fontface = "bold",
    hjust = ifelse(pvalues_cont_plot$Group == "With Gd", 0, 1),  # left/outward alignment
    vjust = 0
  )

plot_cont


# --------------Combine plots together ------------
plot_cat <- plot_cat + theme(legend.position = "none")

combined_plot <- plot_cat / plot_cont + 
  plot_layout(heights = c(3, 2)) + 
  plot_annotation(tag_levels = "A")

combined_plot

#ggsave("traits_along_transects_double_p_values_2.png", plot = combined_plot, width = 8.5, height = 10, units = "in", dpi = 300)

