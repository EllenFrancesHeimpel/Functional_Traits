#Code for manuscript: Functional traits reflect enviornmental filtering by 
#Gilbertiodendron dewevrei (Fabaceae) in monodominant forests of the western
#Congo basin 

#This script covers code for associate, generalist and avoider (species-based)
#analysis (Figures 2 and 3)

# ------------------------------------------------------
# 1. Set - Up
#-------------------------------------------------------
library(dplyr); library(ggplot2); library(ggpubr);library(emmeans); library(multcomp)
library(multcompView); library(vegan);library(cluster);library(tidyr); library(ggrepel)

traits_data <- read.csv("Traits_classification_elephant_excluded_2.csv")

traits_data <- traits_data %>%
  filter(Species != "Gilbertiodendron dewevrei") %>%
  mutate(
    log_Seed_Volume = log(Seed_Volume),
    log_Leaf_Area = log(Leaf_Area),
    Classification = factor(
      Classification,
      levels = c("Associate","Generalist","Avoider")
    )
  ) %>%
  dplyr::select(-EOO)

#set manuscript theme
theme_manuscript <- theme_minimal() +
  theme(
    text = element_text(size = 10),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10),
    legend.text = element_text(size = 10),
    legend.title = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.3
    )
  )

class_cols <- c(
  Associate = "#226E37",
  Generalist = "#D8A748",
  Avoider = "#a23333"
)

# ------------------------------------------------------
# 2. Associate, Generalist, Avoider trait comparisons
#-------------------------------------------------------

# ------------------------------------------------------
# 2a.  Continous traits
#-------------------------------------------------------
continuous_traits <- c("WD", "log_Seed_Volume", "log_Leaf_Area", "Max_DBH", "Growth_Rate")

# Function to create plots while removing NAs for each trait individually

#create vector for y labels first 
trait_labels <- c(
  WD = "Wood Density (g/cm³)",
  log_Seed_Volume = "Log Seed Volume (log mm³)",
  log_Leaf_Area = "Log Leaf Area (log cm²)",
  Max_DBH = "Maximum DBH (cm)",
  Growth_Rate = "Growth Rate (cm/year)"
)
 
# Create df of aov and Tukey values
tukey_letters_df <- do.call(
  rbind,
  lapply(continuous_traits, function(trait) {
    
    df <- traits_data[!is.na(traits_data[[trait]]), ]
    
    model <- aov(
      as.formula(paste(trait, "~ Classification")),
      data = df
    )
    
    tuk <- TukeyHSD(model, "Classification")
    
    pvals <- tuk$Classification[, "p adj"]
    names(pvals) <- rownames(tuk$Classification)
    
    letters <- multcompView::multcompLetters(pvals)$Letters
    letters <- letters[levels(traits_data$Classification)]
    
    data.frame(
      trait = trait,
      Classification = names(letters),
      .group = letters,
      row.names = NULL
    )
  })
)

# Creat function for plotting continuous traits for diff association categories

make_trait_plot <- function(trait) {
  
  filtered_data <- traits_data %>%
    filter(!is.na(.data[[trait]]))
  
  ymax <- max(filtered_data[[trait]], na.rm = TRUE)
  
  # Pull Tukey letters for this trait
  letters_df <- tukey_letters_df %>%
    filter(trait == !!trait)
  
  # Compute y positions for letters
  letter_positions <- filtered_data %>%
    group_by(Classification) %>%
    summarise(y = max(.data[[trait]], na.rm = TRUE)) %>%
    left_join(letters_df, by = "Classification") %>%
    mutate(y = 1.1 * ymax)
  
  ggplot(filtered_data, aes(x = Classification, y = .data[[trait]], fill = Classification)) +
    geom_boxplot(alpha = 0.7) +
    
    geom_text(
      data = letter_positions,
      aes(x = Classification, y = y, label = .group),
      inherit.aes = FALSE,
      size = 4
    ) +
    
    theme_minimal() +
    theme(
      legend.position = "none",
      legend.text = element_text(size = 10),
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 10),
      axis.text.x = element_blank(),
      axis.text.y = element_text(size = 10),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
      plot.margin = margin(30, 10, 10, 10)
    ) +
    scale_fill_manual(values = c("#85A267","#D8A748","#B48888")) +
    labs(y = trait_labels[[trait]], fill = NULL) +
    coord_cartesian(clip = "off", ylim = c(NA, ymax * 1.2))
}

#Plot continuous traits 

plots <- lapply(continuous_traits, make_trait_plot)

ggarrange(plotlist = plots, ncol = 2, nrow = 3, common.legend = TRUE, legend = "bottom", 
          label.x = 0.5, label.y = 1.05, font.label = list(size = 10), 
          hjust = 0.5, vjust = 0.5)

# ------------------------------------------------------
# 2b. Categorical traits
#-------------------------------------------------------
# Convert relevant columns to factors
traits_data <- traits_data %>%
  mutate(
    Dispersal = factor(Dispersal),
    Guild = factor(Guild),
    Mycorrhiza = factor(Mycorrhiza)
  )

#create function to plot catagorical traits as bar plots
make_barplot <- function(data,
                         trait,
                         trait_cols,
                         y_label) {
  
  data %>%
    filter(
      !is.na(.data[[trait]]),
      .data[[trait]] != "",
      .data[[trait]] != " "
    ) %>%
    ggplot(
      aes(
        x = Classification,
        fill = .data[[trait]]
      )
    ) +
    geom_bar(position = "fill", alpha = 0.7) +
    scale_fill_manual(values = trait_cols) +
    labs(
      y = y_label,
      x = NULL,
      fill = NULL
    ) +
    theme_manuscript +
    theme(
      legend.position = "right",
      plot.margin = margin(30, 10, 10, 10)
    )
}

plot_dispersal <- make_barplot(traits_data, "Dispersal", c(
    elephant = "#E6D8A5",
    gravity = "#A8CF8C",
    vertebrate = "#CA6641",
    wind = "#6879D0"
  ),
  "Proportion of Dispersal"
)

plot_mycorrhiza <- make_barplot(traits_data, "Mycorrhiza", c(
    AM = "#E6D8A5",
    EcM = "#A8CF8C",
    `non-mycorrhizal` = "#CA6641"
  ),
  "Proportion of Mycorrhiza"
)

plot_guild <- make_barplot(traits_data, "Guild", c(
    NPLD = "#E6D8A5",
    Pioneer = "#A8CF8C",
    ST = "#CA6641"
  ),
  "Proportion of Light Requirement Guild"
)

# Join all plots together
# First, make sure the categorical plots have their own legends
plot_dispersal <- plot_dispersal + theme(legend.position = "right") 
plot_mycorrhiza <- plot_mycorrhiza + theme(legend.position = "right") 
plot_guild <- plot_guild + theme(legend.position = "right") 

# Combine continuous and categorical plots into one list
all_plots <- c(plots, list(plot_dispersal, plot_mycorrhiza, plot_guild))

# Now arrange them into a grid with a common legend for the first 6 plots and individual legends for the last 3
##trying to add in labels:
# Vector of labels
plot_labels <- c("A", "B", "C", "D", "E", "F", "G", "H")

# Arrange plots with labels in top-left, slightly nudged
AGA <- ggarrange(plotlist = all_plots, 
                 ncol = 2, nrow = 4, 
                 common.legend = FALSE, 
                 legend = "bottom",
                 labels = plot_labels,
                 label.x = 0.08,   # slightly right from left edge
                 label.y = 0.95,   # slightly below top edge
                 hjust = 0,        # left-aligned
                 vjust = 1,        # top-aligned
                 font.label = list(size = 12))

AGA


# ------------------------------------------------------
# 3.  PcoA
#-------------------------------------------------------

# Select only the trait columns for PCoA (without the 'Species' column)
t <- traits_data %>%
  dplyr::select(Species, Growth_Rate, Max_DBH, WD, Seed_Volume, Leaf_Area, Dispersal, Guild, Mycorrhiza)

# Convert categorical variables to factors for Gower's distance
t <- t %>%
  mutate(
    Dispersal = factor(Dispersal),
    Guild = factor(Guild),
    Mycorrhiza = factor(Mycorrhiza)
  )

t[t == ""] <- NA

# Compute Gower's distance matrix (excluding Species and Classification)
gower_dist <- daisy(t[, -c(1, 10)], metric = "gower") 

# Perform PCoA
pcoa_result <- cmdscale(gower_dist, eig = TRUE, k = 2)

# Create dataframe with PCoA results
pcoa_data <- data.frame(pcoa_result$points)
colnames(pcoa_data) <- c("PC1", "PC2")
pcoa_data$Species <- t$Species
pcoa_data$Classification <- traits_data$Classification  # Add classification for grouping

# Fit trait vectors using envfit()
traits_numeric <- t %>%
  dplyr::select(Growth_Rate, Max_DBH, WD, Seed_Volume, Leaf_Area)  # Select only numeric traits

envfit_result <- envfit(pcoa_result, traits_numeric, permutations = 999, na.rm = TRUE)

# Extract trait vector coordinates and scale them for visualization
arrow_data <- as.data.frame(scores(envfit_result, display = "vectors"))  # Extract scores
arrow_data$Trait <- rownames(arrow_data)  # Add trait names
arrow_data

# Compute centroids for categorical traits
categorical_traits <- t %>%
  dplyr::select(Species, Dispersal, Guild, Mycorrhiza) %>%
  left_join(pcoa_data, by = "Species")  # Merge PCoA coordinates

centroid_data <- categorical_traits %>%
  pivot_longer(cols = c(Dispersal, Guild, Mycorrhiza), names_to = "Trait", values_to = "Category") %>%
  group_by(Trait, Category) %>%
  summarise(PC1 = mean(PC1, na.rm = TRUE), PC2 = mean(PC2, na.rm = TRUE), .groups = "drop")  # Compute centroids
centroid_data <- centroid_data %>% filter(!is.na(Category))


# Calculate variance explained by each axis
variance_explained <- round(100 * pcoa_result$eig / sum(pcoa_result$eig), 1)

#Plot PcoA
PcoA <- ggplot(pcoa_data, aes(x = PC1, y = PC2, color = Classification)) +
  geom_point(size = 1.5) +  # Species points
  scale_color_manual(values = c("Associate" = "#226E37",  "Generalist" = "#D8A748", "Avoider" = "#a23333")) +
  stat_ellipse(aes(group = Classification), type = "t", linetype = 1) +  # Labels for categorical arrows
  theme_minimal() +
  labs(x = paste0("PC1 (", variance_explained[1], "%)"), 
       y = paste0("PC2 (", variance_explained[2], "%)")) +  # Add variance explained to axis labels
  theme(legend.position = "bottom")+
  theme_minimal() +
  theme(
    text = element_text(size = 10),  # base size for everything
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10),
    legend.text = element_text(size = 10),
    legend.title = element_blank(),
    legend.position = "right",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )
#Add text labels on top
PcoA <- PcoA + geom_segment(data = arrow_data, aes(x = 0, y = 0, xend = Dim1, yend = Dim2),
                            arrow = arrow(length = unit(0.2, "cm")), color = "black", linewidth = 0.5) +  # Numerical trait arrows
  geom_text(data = arrow_data, aes(x = Dim1, y = Dim2, label = Trait), 
            color = "black", hjust = 0.5, vjust = -0.5, size = 3) +  # Labels for numerical arrows
  geom_segment(data = centroid_data, aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.2, "cm")), color = "#654029", linewidth = 0.5, linetype = "dashed") +  # Categorical trait arrows
  geom_text_repel(data = centroid_data, aes(x = PC1, y = PC2, label = Category), 
                  color = "#654029", hjust = 0.5, vjust = 0.5, size = 3)
PcoA <- PcoA +
  coord_cartesian(clip = "off")


##Beta dispersion test 

# Run beta dispersion by Classification
beta_disp <- betadisper(gower_dist,
                        group = traits_data$Classification,
                        type = "centroid",
                        add = TRUE)
# View results
beta_disp

anova(beta_disp)
permutest(beta_disp, permutations = 990)
TukeyHSD(beta_disp)

