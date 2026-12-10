#Code for manuscript: Functional traits reflect enviornmental filtering by 
#Gilbertiodendron dewevrei (Fabaceae) in monodominant forests of the western
#Congo basin 

#This script covers code for functional diveristy metrics (Figure 5)

# ------------------------------------------------------
# 1. Set - Up
#-------------------------------------------------------
library(dplyr); library(FD); library(ggplot2); library(tidyr);library(purrr)

##Load trait and boundary data 
boundary <- read.csv("boundary_data_cleaned.csv")
traits <- read.csv("traits_data_cleaned.csv")

#Function to caluclate AGB
calculate_AGB <- function(WSG, D) {
  exp(
    0.046 +
      1.156 * log(WSG) +
      1.123 * log(D) +
      0.436 * log(D)^2 -
      0.045 * log(D)^3
  )
}

# ------------------------------------------------------
# 2. Functional diversity
#-------------------------------------------------------
library(dplyr); library(FD); library(ggplot2); library(tidyr);library(purrr)

#filter transect data to species list
df <- boundary %>% filter(Species %in% traits$Species)

#----- Create function to calculate Functional Diversity Metrics --------------

calculate_fd <- function(boundary_data,
                         traits_data,
                         condition_name) {
  
  df <- boundary_data %>%
    filter(Species %in% traits_data$Species)
  # Add DBH bins
  df <- df %>%
    mutate(
      dbh_bin = case_when(
        Diameter..cm. >= 1 &
          Diameter..cm. < 10 ~ "1-10",
        
        Diameter..cm. >= 10 &
          Diameter..cm. <= 70 ~ "10-70",
        
        Diameter..cm. > 70 ~ ">70",
        
        TRUE ~ NA_character_
      )
    )
  #Add wood density
  df <- df %>%
    left_join(
      dplyr::select(traits_data, Species, WD),
      by = "Species"
    )
  #Fill in missing WD
  overall_mean_WD <- mean(df$WD, na.rm = TRUE)
  
  df$WD[is.na(df$WD)] <- overall_mean_WD
  #Calculate Biomass
  df$AGB <- calculate_AGB(
    df$WD,
    df$Diameter..cm.
  )
  #Build abundance matrix
  abundance_matrix <- df %>%
    group_by(
      transect_id,
      bin,
      Species
    ) %>%
    summarise(
      AGB = sum(AGB),
      .groups = "drop"
    ) %>%
    pivot_wider(
      names_from = Species,
      values_from = AGB,
      values_fill = 0
    ) %>%
    arrange(transect_id, bin)
  
  id <- paste(
    abundance_matrix$transect_id,
    abundance_matrix$bin,
    sep = "_"
  )
  
  abundance_matrix <- abundance_matrix[, -(1:2)]
  
  abundance_matrix <- abundance_matrix %>%
    dplyr::select(order(names(.)))
  
  t <- traits_data %>%
    arrange(Species)
  
  common_species <- intersect(
    t$Species,
    colnames(abundance_matrix)
  )
  
  t <- t %>%
    filter(Species %in% common_species) %>%
    arrange(Species)
  
  abundance_matrix <- abundance_matrix %>%
    dplyr::select(all_of(common_species))
  
  a <- as.matrix(abundance_matrix)
  
  rownames(t) <- t$Species
  
  t <- t %>%
    dplyr::select(-Species)
  #convert categorical traits
  t$Classification <- factor(t$Classification)
  t$Dispersal <- factor(t$Dispersal)
  t$Guild <- factor(t$Guild)
  t$Mycorrhiza <- factor(t$Mycorrhiza)
  #Remove absent species
  species_present <-
    names(colSums(a)[colSums(a) > 0])
  
  t <- t[
    rownames(t) %in% species_present,
  ]
  
  a <- a[, species_present]
  #FD calculation
  fd_obj <- dbFD(
    t,
    a,
    corr = "cailliez"
  )
  #Extract metrics
  fd <- as.data.frame(
    fd_obj[c(
      "FDiv",
      "FRic",
      "FEve",
      "FDis"
    )]
  )
  
  fd$id <- id
  
  fd$midpoint <-
    as.numeric(
      gsub(
        ".*_(-?\\d+)-(-?\\d+)",
        "\\1",
        fd$id
      )
    ) +
    (
      as.numeric(
        gsub(
          ".*_(-?\\d+)-(-?\\d+)",
          "\\2",
          fd$id
        )
      ) -
        as.numeric(
          gsub(
            ".*_(-?\\d+)-(-?\\d+)",
            "\\1",
            fd$id
          )
        )
    ) / 2
  
  fd %>%
    pivot_longer(
      cols = c(
        FDiv,
        FRic,
        FEve,
        FDis
      ),
      names_to = "Metric",
      values_to = "Value"
    ) %>%
    mutate(
      Condition = condition_name
    )
  
}

#------ Calucate FD with and without Gd------------------------------

fd_long_with <- calculate_fd(
  boundary,
  traits,
  "With Gd"
)

fd_long_without <- calculate_fd(
  boundary %>%
    filter(
      Species !=
        "Gilbertiodendron dewevrei"
    ),
  traits,
  "Without Gd"
)

fd_combined <- bind_rows(
  fd_long_with,
  fd_long_without
)
#------ Linear models ------------------------------

lm_results <- fd_combined %>%
  group_by(Metric, Condition) %>%
  summarise(
    model = list(lm(Value ~ midpoint, data = pick(everything()))), 
    .groups = "drop"
  ) %>%
  mutate(
    p_value = map_dbl(model, ~ summary(.)$coefficients[2, 4]),
    p_text = paste0("p = ", signif(p_value, 3))
  )

lm_results <- lm_results %>%
  mutate(
    x_pos = ifelse(Condition == "With Gd", 10, 60),  # Nudge left and right
    y_pos = Inf  # still placing at the top
  )

#------ Plot -----------------------------

fd <- ggplot(fd_filtered, aes(x = midpoint, y = Value, color = Condition)) + 
  geom_point(na.rm = TRUE, size = 1, alpha = 0.7, position = position_jitter(width = 0.5, height = 0)) +  
  geom_smooth(method = "lm", se = FALSE, na.rm = TRUE) +  
  facet_wrap(~Metric, scales = "free_y", ncol = 2) +
  labs(
    x = "Position along the transect (m)", 
    y = "Functional Diversity Metric",
    color = "Condition"
  )  + scale_color_manual(values = c("With Gd" = "#226E37", "Without Gd"  = "#D8A748"),
                          labels = c(
                            "With Gd" = "Tree community including G. dewevrei",
                            "Without Gd" = "Tree community excluding G. dewevrei"
                          )
  ) + guides(shape = "none") +
  scale_x_continuous(
    breaks = c(-10, 10, 30, 50, 70, 90),
    labels = c("-20-0", "0-20", "20-40", "40-60", "60-80", "80-100")
  ) + scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_minimal() +
  theme(
    text = element_text(size = 10),               # Apply font size globally
    axis.title = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 9),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 10),
    legend.position = "bottom",
    strip.text = element_text(size = 12),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  ) +
  geom_text(
    data = lm_results_filtered,
    aes(x = x_pos, y = y_pos, label = p_text, color = Condition),
    vjust = 1.5, size = 4, inherit.aes = FALSE, show.legend = FALSE) + 
  guides(color = guide_legend(override.aes = list(shape = 16, linetype = 1, size = 1.5)))

fd