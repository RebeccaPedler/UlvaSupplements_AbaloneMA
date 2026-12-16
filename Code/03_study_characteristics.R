# Project: Feeding behaviour, growth performance and nutrient utilisation of abalone with dietary Ulva sp. supplementation: A meta-analysis 

## Step 3: Data checking and summarising. 

## Working with the raw data for meta-analysis - main data set.

## Install packages and repos
install.packages(c("tidyr", "tidyverse", "rnaturalearth", "rnaturalearthdata", "sf", "ggplot2", "grid", "dplyr", "patchwork", "here", "ragg", "systemfonts"))

devtools::install_github("davidsjoberg/ggsankey")

## Load required libraries
library(dplyr)
library(tidyr)
library(tidyverse)
library(rnaturalearth)   
library(rnaturalearthdata)
library(sf)             
library(ggplot2)
library(grid)
library(patchwork)
library(here)
library(ggsankey)
library(ragg)
library(systemfonts)

# Load fonts for plotting
windowsFonts(`Times New Roman` = windowsFont("Times New Roman"))

## Load data
mydata <- read_csv(here("Data", "ulva_meta_analysis_raw_data.csv"))
dim(mydata)
names(mydata)

## Load data
mydata <- read_csv(here("Data", "ulva_meta_analysis_raw_data.csv"))
dim(mydata)
names(mydata)

## Add another column to assign short citation for each study
citations <- data.frame(
  study_ID = c("S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008","S009", "S010", "S011"),
  short_citation = c(
    "Bansemer et al. (2016)",
    "Lange et al. (2014)",
    "Stone et al. (2022)",
    "Francis et al. (2021)",
    "Mwangudza (2024)",
    "Falade (2023)",
    "Bates et al. (2017)",
    "Chi et al. (2018)",
    "Angell et al. (2012)",
    "Searle et al. (2025)", 
    "Duong et al. (2021)" 
  ))

mydata <- dplyr::left_join(mydata, citations, by = "study_ID")
dim(mydata)

## Add long outcome names
mydata <- mydata %>%
  mutate(
    outcome_long = case_when(
      outcome == "FI"  ~ "Feed intake",
      outcome == "BG"  ~ "Biomass gain",
      outcome == "CF"  ~ "Condition factor",
      outcome == "FW"  ~ "Final weight",
      outcome == "FSL" ~ "Final shell length",
      outcome == "SG"  ~ "Shell gain",
      outcome == "SGR" ~ "Specific growth rate",
      outcome == "WG"  ~ "Weight gain",
      outcome == "EER" ~ "Energy efficiency ratio",
      outcome == "ED"  ~ "Energy deposition",
      outcome == "FCR" ~ "Feed conversion ratio",
      outcome == "PER" ~ "Protein efficiency ratio",
      outcome == "PD"  ~ "Protein deposition",
      outcome == "LG"  ~ "Length gain",
      outcome == "I"   ~ "Ingested feed energy", 
      outcome == "Pg"  ~ "Somatic feed energy", 
      outcome == "S"   ~ "Shell growth energy",
      outcome == "Ab"  ~ "Absorbed feed energy",
      TRUE ~ outcome
    )
  )


##### Study Characteristics

# Get unique study IDs
# mydata$study_ID
length(unique(mydata$study_ID)) #11

## Rename experiment_ID to ES_ID
mydata <- mydata %>%
  rename(ES_ID = experiment_ID)

# Number of ES_ID
length(unique(mydata$ES_ID))

## Sanity checks of identifiers 
# cohort_ID (each cohort_ID should only have 1 unique control_mean)
unique(mydata$cohort_ID) #(each cohort_ID should only have 1 unique control_mean)
cohort_ID_sanitycheck <- mydata %>%
  group_by(cohort_ID) %>%
  summarise(
    n_unique_control_mean = n_distinct(control_mean)
  )
print(cohort_ID_sanitycheck, n = 114)

# control_mean (each control_mean should only have 1 unique cohort_ID
control_mean_sanitycheck <- mydata %>%
  group_by(control_mean, study_ID) %>%
  summarise(n_cohort = n_distinct(cohort_ID), .groups = "drop")
print(control_mean_sanitycheck, n = 114)

# ES_ID (each ES_ID should only have 1 unique study_ID)
ES_ID_sanitycheck <- mydata %>%
  group_by(ES_ID) %>%
  summarise(
    n_unique_study_ID = n_distinct(study_ID)
  )
print(ES_ID_sanitycheck, n = 217)

## Number of ES_ID (observations) per study
mydata %>%
  group_by(study_ID) %>%
  summarise(
    n_experiments = n_distinct(ES_ID),
    .groups = "drop"
  ) %>%
  summarise(
    min    = min(n_experiments),
    max    = max(n_experiments),
    mean   = mean(n_experiments),
    median = median(n_experiments)
  )

## Count number of ES_ID (observations) per outcome
mydata %>%
  group_by(outcome_long) %>%
  summarise(
    count = n(),      
    .groups = "drop"
  )

## Count number of unique study_ID (observations) per outcome category
mydata %>%
  group_by(outcome_category) %>%
  summarise(
    n_studies = n_distinct(study_ID),        
    .groups = "drop"
  )

## Count number of ES_ID (observations) per outcome category
mydata %>%
  group_by(outcome_category) %>%
  summarise(
    count = n(),        
    .groups = "drop"
  )

# Fix water temperature for S002.8 (control mean of 4.76 matches 22 C, not the 26 C challenge)
mydata <- mydata %>%
  mutate(water_temperature = ifelse(ES_ID == "S002.8", "22", water_temperature))

## Count number of ES_ID (observations) per species
mydata %>%
  group_by(species) %>%
  summarise(
    count = n(),        # number of times each combo appears
    .groups = "drop"
  )

# Fix species names in mydata - replace word "Haliotis" with "H.":
mydata <- mydata %>%
  mutate(
    species = gsub("Haliotis", "H.", species)
  ) %>%
  mutate(
    species = gsub(" x ", "_x_", species)
  )

## Check consistency of categorisation of outcomes:
table(mydata$outcome_long, mydata$outcome_category) #Final weight categorised both as growth performance and feeding behaviour - need to fix this.

## Fix outcome category for "Final weight" to be "growth performance"
mydata <- mydata %>%
  mutate(outcome_category = ifelse(outcome_long == "Final weight", "growth performance", outcome_category)
  )

## Create bubble plot of species vs outcome
# Count number of records per species–outcome combination
bubble_data <- mydata %>%
  group_by(species, outcome_long, outcome_category) %>%
  summarise(
    count = n(),
    .groups = "drop"
  )

# Replace _ in species names
bubble_data$species <- gsub("_x_", " x ", bubble_data$species)

# Check unique species names
unique(bubble_data$species)

# Explicitly order species factor levels
species_order <- c(
  "H. laevigata",
  "H. laevigata × H. rubra",
  "H. discus hannai",
  "H. midae",  
  "H. laevigata and H. laevigata × H. rubra",
  "H. asinina"
)

bubble_data <- bubble_data %>%
  mutate(
    species = factor(species, levels = species_order)
  )

# Check species names 
unique(bubble_data$species)

# Replace _ in species names
bubble_data$species <- gsub("_x_", " x ", bubble_data$species)

# Check unique species names
unique(bubble_data$species)

# Explicitly order species factor levels
species_order <- c(
  "H. laevigata",
  "H. laevigata × H. rubra",
  "H. discus hannai",
  "H. midae",  
  "H. laevigata and H. laevigata × H. rubra",
  "H. asinina"
)

bubble_data <- bubble_data %>%
  mutate(
    species = factor(species, levels = species_order)
  )

# Check species names 
unique(bubble_data$species)

# Replace " × " and " and " with line breaks for multi-line labels
bubble_data <- bubble_data %>%
  mutate(
    species_label = gsub(" \u00d7 ", "\n\u00d7\n", species, fixed = TRUE),
    species_label = gsub(" and ", "\n and \n", species_label, fixed = TRUE),
    species_label = gsub("H. discus hannai", "H. discus\nhannai", species_label, fixed = TRUE)
  )

# Build bubble plot
bubble_plot_species <- ggplot(
  bubble_data,
  aes(
    x = species,
    y = fct_rev(fct_infreq(outcome_long))
  )
) +
  geom_point(
    aes(size = count, fill = outcome_category),
    shape = 21,
    color = "black",
    alpha = 0.9
  ) +
  scale_size_continuous(
    range = c(3, 15),
    breaks = c(2, 5, 10),
    name = "Number of Observations"
  ) +
  scale_fill_manual(
    values = c(
      "growth performance" = "steelblue",
      "nutrient utilisation" = "grey70",
      "feeding behaviour" = "white"
    )
  ) +
  scale_x_discrete(labels = function(x) bubble_data$species_label[match(x, bubble_data$species)]) +
  labs(
    x = "Species",
    y = "Outcome",
    size = "Number of Observations",
    fill = "Outcome Category"
  ) +
  guides(
    size = guide_legend(override.aes = list(size = 14)),
    fill = guide_legend(override.aes = list(size = 14))
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(
      angle = 0,        
      hjust = 0.5,            
      vjust = 1,       
      face = "italic",
      margin = margin(t = 10),   
      size = 14  
    ),
    axis.text.y = element_text(size = 14),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.ticks.length = unit(0.25, "cm"),
    axis.ticks = element_line(color = "black"),
    axis.line = element_line(color = "black"),
    panel.border = element_blank(),
    legend.position = "right",
    text = element_text(family = "Times New Roman"),
    legend.title    = element_text(size = 14),    
    legend.text     = element_text(size = 12),    
    legend.key.size = unit(1, "cm"),                  
    legend.spacing.y = unit(0.4, "cm")            
  ) +
  coord_cartesian(clip = "off") +
  labs(tag = "A)") +
  theme(plot.tag = element_text(face = "bold", size = 16))

# Show the plot
bubble_plot_species

# Save plot
ggsave(here("Figures", "bubble_plot_species.png"), width = 12, height = 9, units = "in")

## Recode country names to match rnaturalearth conventions
mydata <- mydata %>%
  mutate(country_standardised = case_when(
    country == "Australia"     ~ "Australia",
    country == "China"         ~ "China",
    country == "Hawaii"        ~ "United States of America",  # Hawaii is part of USA
    country == "Indonesia"     ~ "Indonesia",
    country == "Ireland"       ~ "Ireland",
    country == "Japan"         ~ "Japan",
    country == "Korea"         ~ "South Korea",               # or "Republic of Korea"
    country == "New Zealand"   ~ "New Zealand",
    country == "South Africa"  ~ "South Africa",
    country == "Taiwan"        ~ "Taiwan",                    # not always present in shapefile
    TRUE                       ~ country                      # default: keep original
  ))

## Summarise data by country
country_summary <- mydata %>%
  group_by(country_standardised) %>%
  summarise(
    observation_count = n(),                                  # count all rows
    percentage = 100 * observation_count / nrow(mydata),      # proportion of total rows
    .groups = "drop"
  ) %>%
  rename(name = country_standardised)
print(country_summary)

## Get world map shapefile for plotting and remove Antarctica:
world <- ne_countries(scale = "medium", returnclass = "sf")
world <- world %>% filter(name != "Antarctica") 
## Join country summary with world shapefile:
world_data <- world %>%
  left_join(country_summary, by = "name")

## Plot heat map of frequency by country:
world_map <- ggplot(world_data) +
  geom_sf(aes(fill = observation_count)) +
  scale_fill_gradient(
    low = "#deebf7",
    high = "#08306b",
    na.value = "grey90",
    name = "Number of\nComparisons"
  ) +
  labs(caption = "Grey areas = no studies", tag = "B)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.title.align = 0,
    panel.grid = element_blank(),
    text          = element_text(family = "Times New Roman", size = 14),
    axis.text     = element_text(size = 14),   
    legend.text   = element_text(size = 12),   
    legend.title  = element_text(face = "bold", margin = margin(r = 10), size = 12),
    plot.caption  = element_text(size = 12),   
    plot.subtitle = element_text(face = "italic", size = 14),
    plot.tag      = element_text(face = "bold", size = 14)
  )

# Display map
world_map

# Save map
ggsave(here("Figures","world_map.png"), width = 10, height = 5, units = "in")

### Summarise number and percentage of unique studies per publication year
# table(mydata$study_ID, mydata$publication_year)
publication_summary <- mydata %>%
  distinct(study_ID, publication_year) %>%
  group_by(publication_year) %>%
  summarise(unique_study_count = n()) %>%
  mutate(
    percentage = 100 * unique_study_count / 11,
    label_percent = paste0(round(percentage, 1), "%"),
    label_count = unique_study_count
  )
print(publication_summary)

## Create bubble plot of publication type-year
# Summarise number of unique studies per publication-year combo
bubble_data_publication <- mydata %>%
  distinct(study_ID, publication_year, publication_type, journal) %>%
  group_by(journal, publication_year, publication_type) %>%
  summarise(unique_study_count = n(), .groups = "drop")

# Change journal names to shortened versions
bubble_data_publication <- bubble_data_publication %>%
  mutate(
    journal = recode(
      journal,
      "Journal of Shellfish Research" = "J Shellfish Res",
      "Journal of Applied Phycology" = "J Appl Phycol"
    )
  )

# Plot
journal_year <- ggplot(
  bubble_data_publication,
  aes(
    y = journal,
    x = as.factor(publication_year)
  )
  ) +
  geom_point(
    aes(
      size = unique_study_count,
      colour = publication_type
    ),
    alpha = 0.7
    ) +
    scale_colour_manual(
    values = c(
      "Primary literature"   = "steelblue",
      "Grey literature" = "grey60"
    )
  ) +
  scale_size_continuous(range = c(3, 15)) +
  guides(size = "none") + 
  scale_x_discrete(limits = as.character(2011:2025)) +
  labs(
    y = "Journal",
    x = "Publication year",
    colour = "Publication type"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
    axis.text.y = element_text(size = 14),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black", size = 0.3),
    axis.ticks.length = unit(0.2, "cm"),
    text = element_text(family = "Times New Roman")
  ) 

journal_year  # Print plot
ggsave(here("Figures","journal_year.png"), width = 13, height = 11, units = "in")   

### Check study validity metrics (study-level variables)

## Simple frequency tables for each validity metric:
table(mydata$study_ID, mydata$random_assignment) #5/11 yes, 6/11 no
table(mydata$study_ID, mydata$blind_measurement) #all no
table(mydata$study_ID, mydata$protocol_registration) #all no
table(mydata$study_ID, mydata$raw_data_availability) #all no
table(mydata$study_ID, mydata$raw_data_availability)  #all no
table(mydata$study_ID, mydata$funding_disclosed)  #all yes
table(mydata$study_ID, mydata$funding_potential_COI)  #8/11 yes, 3/11 no
table(mydata$study_ID, mydata$COI_disclosed)  #3/11 have COI statement, with 1 COI disclosed
table(mydata$study_ID, mydata$publication_type) #3/11 Grey literature, 8/11 Primary literature

## Simple frequency tables for each study design characteristics for numbers of effect sizes and numbers of studies per moderator value:

table(mydata$study_ID, mydata$study_duration_days)  #4-2733 days, 2 studies have 2 durations
#colSums(table(mydata$study_ID, mydata$study_duration_days) != 0) # counts of studies per moderator value

table(mydata$study_ID, mydata$initial_size_g)  #0.54 - 94.73g, 2 studies have 2-3 initial sizes
#colSums(table(mydata$study_ID, mydata$initial_size_g) != 0) # counts of studies per moderator value

table(mydata$study_ID, mydata$water_temperature) #12-26.5C, 7 studies have 2-3 temperatures, one study has 3 ranges of temperatures (S003)
#colSums(table(mydata$study_ID, mydata$water_temperature) != 0) # counts of studies per moderator value

table(mydata$study_ID, mydata$experimental_system) # 7 Laboratory; 4 Land-based farm
#colSums(table(mydata$study_ID, mydata$experimental_system) != 0) # counts of studies per moderator value

table(mydata$study_ID, mydata$experimental_unit) # 2 Basket, cage and/or net; 2 Raceway; 7 Tank-based
#colSums(table(mydata$study_ID, mydata$experimental_unit) != 0) # counts of studies per moderator value

table(mydata$study_ID, mydata$intervention_species) # 6 studies report "Ulva sp.", 5 give species name - each a different one - not good for analyses
#colSums(table(mydata$study_ID, mydata$intervention_species) != 0)  # counts of studies per moderator value

table(mydata$study_ID, mydata$intervention_preparation)  # 9 studies use meal, 1 liquid fermented, 1 protein extract - not good for analyses
#colSums(table(mydata$study_ID, mydata$intervention_preparation) != 0)  # counts of studies per moderator value

table(mydata$study_ID, mydata$intervention_dose)  #0.25-30 dose levels, 5 studies have multiple dose levels
#colSums(table(mydata$study_ID, mydata$intervention_dose) != 0)  #counts of studies per moderator value

table(mydata$study_ID, mydata$feeding_conditions)  # 10 studies treated daily, 1 study treated Once
#colSums(table(mydata$study_ID, mydata$feeding_conditions) != 0)  # counts of studies per moderator value

table(mydata$study_ID, mydata$study_conditions)  # 11 studies have Basal conditions, 2 challenge (both Basal and Challenge)
#colSums(table(mydata$study_ID, mydata$study_conditions) != 0)  # counts of studies per moderator value

table(mydata$study_ID, mydata$challenge_category) # 2 studies have both basal conditions (NA) and Thermal challenge
#colSums(table(mydata$study_ID, mydata$challenge_category) != 0) # counts of studies per moderator value

table(mydata$study_ID, mydata$units) #mix of unites.; au = arbitrary units
#colSums(table(mydata$study_ID, mydata$units) != 0) # counts of studies per moderator value

table(mydata$study_ID, mydata$proportional_data) #all No - needs more checking!
#colSums(table(mydata$study_ID, mydata$proportional_data) != 0) # counts of studies per moderator value

table(mydata$study_ID, mydata$control_n_description) #1 study at indiv. abalone-level (1ES), 10 at Tank-level, 1 at chamber level
#colSums(table(mydata$study_ID, mydata$control_n_description) != 0) # counts of studies per moderator value

table(mydata$study_ID, mydata$control_n)  #3-5 tanks sample sizes; some studies have different sample sizes for different outcomes
#colSums(table(mydata$study_ID, mydata$control_n) != 0)  # counts of studies per moderator value

table(mydata$study_ID, mydata$treatment_n)  #3-5 tanks sample sizes; some studies have different sample sizes for different outcomes
#colSums(table(mydata$study_ID, mydata$treatment_n) != 0)  # counts of studies per moderator value

table(mydata$study_ID, mydata$outcome_long)  # many outcomes just in 1 study
#colSums(table(mydata$study_ID, mydata$outcome_long) != 0)  # counts of studies per moderator value

table(mydata$study_ID, mydata$outcome_category)  # 5-9 studies per outcome category, but some have very few observations; some studies have only 1 outcome category
#colSums(table(mydata$study_ID, mydata$outcome_category) != 0)  # counts of studies per moderator value


## Some two-way tables to look at the overlaps at the observations level (examples - check distribution of other moderators as needed):
table(mydata$study_duration_days, mydata$outcome_category)
table(mydata$water_temperature, mydata$outcome_category)
table(mydata$intervention_dose, mydata$outcome_category)
table(mydata$experimental_system, mydata$outcome_category)
table(mydata$experimental_unit, mydata$outcome_category)

### Create Sankey plot to investigate moderator overlap and/or potential collinearity 
 
# The Sankey plot uses the ggsankey package (Sjoberg, github.com/davidsjoberg/ggsankey), loaded above.
## Create bins for continious numerical data and order ascending
mydata_alluvial <- mydata %>%
  mutate(
    dose_cat = cut(
      intervention_dose,
      breaks = c(0, 2.5, 5, 10, 20, 30, Inf),
      labels = c("≤2.5%", "2.5–5%", "5–10%", "10-20%", "20-30%", ">30%"),
      right = TRUE
    ),
    
    duration_cat = cut(
      study_duration_days,
      breaks = c(0, 30, 60, 120, 180, Inf),
      labels = c("≤30 d", "30-60 d", "60–120 d", "120–180 d", ">180 d"),
      right = TRUE
    ),
    
    size_cat = cut(
      initial_size_g,
      breaks = c(0, 1, 10, 50, Inf),
      labels = c("≤1 g", "1–10 g", "10–50 g", ">50 g"),
      right = TRUE
    ))
 
# Makes labels ascending order
    mydata_allsuvial <- mydata_alluvial %>%
    mutate(
    dose_cat = factor(dose_cat, levels = c("≤2.5%", "2.5–5%", "5–10%", "10-20%", "20-30%", ">30%")),
    duration_cat = factor(duration_cat, levels = c("≤30 d", "30-60 d", "60–120 d", "120–180 d", ">180 d")),
    size_cat = factor(size_cat, levels = c("≤1 g", "1–10 g", "10–50 g", ">50 g")))
 
## Prepare species names 
# Check names 
unique(mydata_alluvial$species)
 
 # Replace 'Haliotis ' with 'H. '
mydata_alluvial <- mydata_alluvial %>%
  mutate(species = str_replace(species, "^Haliotis ", "H. "))
 
# Remove underscores from species names
mydata_alluvial <- mydata_alluvial %>%
  mutate(species = gsub("_x_", " \u00d7 ", species))
 
### Create Plot     
# pre-process
mydata_alluvial <- mydata_alluvial %>%
  dplyr::select(experimental_system,  study_conditions, intervention_preparation, species, dose_cat, duration_cat, size_cat) #select columns for the plot
 
# Create long object
sankey_long <- make_long(
  mydata_alluvial,
  experimental_system,
  study_conditions,
  intervention_preparation,
  species,
  dose_cat,
  duration_cat,
  size_cat
)
 
str(sankey_long)

# Define levels for each node and order 
node_levels <- c(
  # Experimental system
  sort(unique(mydata_alluvial$experimental_system)),
  # Study conditions
  sort(unique(mydata_alluvial$study_conditions)),
  # Preparation
  sort(unique(mydata_alluvial$intervention_preparation)),
  # Species (leave as-is)
  sort(unique(mydata_alluvial$species)),
  # Dose (descending order)
  ">30%", "20-30%", "10-20%", "5–10%", "2.5–5%", "≤2.5%",
  # Duration (descending order)
  ">180 d", "120–180 d", "60–120 d", "30-60 d", "≤30 d",
  # Size (descending order)
  ">50 g", "10–50 g", "1–10 g", "≤1 g"
)

sankey_long <- sankey_long %>%
  mutate(
    node = factor(node, levels = node_levels),
    next_node = factor(next_node, levels = node_levels)
  )

# build a markdown-formatted label column so species names and "Ulva" render in italics

sankey_long$node_label <- as.character(sankey_long$node)
sankey_long$node_label <- gsub(">", "&gt;", sankey_long$node_label, fixed = TRUE)
sankey_long$node_label <- gsub("(H\\. [a-z]+(_x_H\\. [a-z]+)?)", "*\\1*", sankey_long$node_label)
sankey_long$node_label <- gsub("(Ulva)", "*\\1*", sankey_long$node_label)

geom_sankey_richlabel <- function(mapping = NULL, data = NULL, position = "identity",
                                   na.rm = FALSE, show.legend = NA, space = NULL,
                                   type = "sankey", width = 0.1, inherit.aes = TRUE, ...) {
  label.aes <- list(...)
  ggplot2::layer(
    stat = ggsankey:::StatSankeyText, data = data, mapping = mapping,
    geom = ggtext::GeomRichText, position = position, show.legend = show.legend,
    inherit.aes = inherit.aes,
    params = purrr::flatten(list(na.rm = na.rm, width = width, space = space, type = type, label.aes))
  )
}

# Create plot
sankey_plot <- ggplot(
  sankey_long,
  aes(x = x, next_x = next_x, node = node, next_node = next_node,
      fill = factor(node), label = node_label)
) +
  geom_sankey(flow.alpha = 0.8, node.color = "transparent") +
  geom_sankey_richlabel(
    size = 6,
    family = "Times New Roman",
    colour = "black",
    fill = "white",
    alpha = 1,
    label.color = NA,
    label.padding = grid::unit(rep(2, 4), "pt")
  ) +
  theme_sankey(base_size = 14, base_family = "Times New Roman") +
  labs(x = NULL) +
  theme(
    legend.position = "none",
    text = element_text(family = "Times New Roman"),
    plot.title = element_text(hjust = 0.5),
    axis.text.x.top = ggtext::element_markdown(
      family = "Times New Roman",
      colour = "black",
      size = 16
    )
  ) +
  scale_x_discrete(
  labels = c(
    "Study<br>location",
    "Study<br>conditions",
    "<i>Ulva</i><br>preparation",
    "Species",
    "<i>Ulva</i> inclusion level<br>(%)",
    "Study duration<br>(days)",
    "Initial abalone<br>size (g)"
  ),
  position = "top"
)

# View plot 
sankey_plot
                   
# Save plot
ggsave(here("Figures","Sankey_plot.png"), width = 18, height = 8, units = "in")

## Check and fix proportional_data column based on units:
## In mydata$units raplace "au" with "arbitrary unts":
mydata <- mydata %>%  mutate(units = ifelse(units == "au", "arbitrary units", units)  )

## Two way table to match units to proportional_data:
table(mydata$units, mydata$proportional_data) #FIX: %, %BW/day, g/100g BW/day, g/kg abalone/day - are any a true % = proportions (range 0-1)?

## Show records with units == "%":
mydata %>% filter(units %in% c("%")) %>% View() #"Energy deposition" and "Protein deposition"  are true %, but weight gain is >100% in some cases - so data are proportional (not true %)
## Show records with units == "%BW/day":
mydata %>% filter(units %in% c("%BW/day")) %>% View() #growth or feed intake - not true %
## Show records with units == "g/100g BW/day":
mydata %>% filter(units %in% c("g/100g BW/day")) %>% View() #feed intake - not true %
## Show records with units == "g/kg abalone/day":
mydata %>% filter(units %in% c("g/kg abalone/day")) %>% View() #feed intake - not true %

## Fix proportional_data column to "Yes" if units == "%") AND (outcome_long == "Energy deposition" or "Protein deposition"):
mydata <- mydata %>%
  mutate(proportional_data = ifelse(
    units == c("%") & outcome_long %in% c("Energy deposition", "Protein deposition"),
    "Yes",
    proportional_data
  ))

## Two way table to match units to proportional_data:
table(mydata$units, mydata$proportional_data) #FIX: %, %BW/day, g/100g BW/day, g/kg abalone/day - are any a true % = proportions (range 0-1)?

# ## Summarise study design characteristics
# vars_characteristics <- c("study_duration_days", "initial_size_g", "water_temperature")
# summary_stats_characteristics <- data.frame(
#   variable = vars_characteristics,
#   median = sapply(mydata[vars_characteristics], median, na.rm = TRUE),
#   min = sapply(mydata[vars_characteristics], min, na.rm = TRUE),
#   max = sapply(mydata[vars_characteristics], max, na.rm = TRUE)
# )
# summary_stats_characteristics

### Summarise and check values relevant for effect sizes

## Check for any missing means, SDs, SEs,  or sample sizes:
mydata %>%  filter(is.na(treatment_mean) | is.na(control_mean)) %>% dim() # No missing means found
mydata %>%  filter(is.na(treatment_SD) | is.na(control_SD)) %>% dim()   # No missing SDs found
mydata %>%  filter(is.na(treatment_SE) | is.na(control_SE)) %>% dim()   # 72 missing SEs found
mydata %>%  filter(is.na(treatment_n) | is.na(control_n)) %>% dim()    # No missing sample sizes found

## Fill in misssing SE from SD and n:
mydata <- mydata %>%
  mutate(
    treatment_SE = ifelse(is.na(treatment_SE), treatment_SD / sqrt(treatment_n), treatment_SE),
    control_SE
    = ifelse(is.na(control_SE), control_SD / sqrt(control_n), control_SE)
  )

## Check again for any missing SEs:
mydata %>%  filter(is.na(treatment_SE) | is.na(control_SE)) %>% dim()   # No missing SEs found now

## Check for any zero means or SDs that would cause issues with effect size calculations:
mydata %>%  filter(treatment_mean == 0 | control_mean == 0) %>% dim() # No zero means found
mydata %>%  filter(treatment_SD == 0 | control_SD == 0) %>% dim()   # 4 zero SDs found: S004.11, S004.22, S004.23, S004.35 - problematic for ES calculations

#Calculate 

### CV
# Note: Coefficient of Variation (CV = \(\sigma /\mu \)).
# Bibiological data usually display a CV between 0.05 (5%) and 0.5 (50%), so need to check for atypical values

## Calculate treatment CV - treatment_SD to treatment_mean ratio:

mydata <- mydata %>%
  mutate(control_CV = control_SD / control_mean) %>%
  mutate(treatment_CV = treatment_SD / treatment_mean)

## get the ranges of CV:
range(mydata$control_CV)
range(mydata$treatment_CV)

## make histograms of CV:
ggplot(mydata, aes(x = control_CV)) +
  geom_histogram(binwidth = 0.01, fill = "steelblue", color = "black") +
  labs(
    title = "Distribution of Treatment Mean to SD Ratio (CV)",
    x = "CV",
    y = "Frequency"
  ) +
  theme_minimal()

ggplot(mydata, aes(x = treatment_CV)) +
  geom_histogram(binwidth = 0.01, fill = "steelblue", color = "black") +
  labs(
    title = "Distribution of Treatment Mean to SD Ratio (CV)",
    x = "CV",
    y = "Frequency"
  ) +
  theme_minimal()

## Show rows with CV == 0:
mydata %>% filter(treatment_CV == 0 | control_CV == 0) %>% View() # 4 rows with zero SDs (all S004, mostly arbitrary=y units) - CHECK MANUALLY! (and substitute)
# mydata %>% filter(study_ID == "S004") %>% View() # see all records from S004

## Replace zero SDs with 0.02 and SEs with 0.01 (smallest non-zero values from the same study and measurement units) to avoid issues in ES calculations:
mydata <- mydata %>%
  mutate(
    treatment_SD = ifelse(treatment_SD == 0, 0.02, treatment_SD),
    treatment_SE = ifelse(treatment_SE == 0, 0.01, treatment_SE),
    control_SD = ifelse(control_SD == 0, 0.02, control_SD),
    control_SE = ifelse(control_SE == 0, 0.01, control_SE)
  )

# Recalculate CV and rerun checks 
mydata <- mydata %>%
  mutate(control_CV = control_SD / control_mean) %>%
  mutate(treatment_CV = treatment_SD / treatment_mean)

## get the ranges of CV:
range(mydata$control_CV)
range(mydata$treatment_CV)

## Show rows with CV == 0:
mydata %>% filter(treatment_CV == 0 | control_CV == 0) %>% View() # 4 rows with zero SDs (all S004, mostly arbitrary=y units) - CHECK MANUALLY! (and substitute)

## Show rows with CV < 0.005 (141 has <0.05):
mydata %>% filter(treatment_CV < 0.005 | control_CV < 0.005) %>% View() # 14 rows with low SDs (including 4 with 0) - CHECK MANUALLY and fix SDs, SEs here using R code, if needed!

## Show rows with CV > 0.5:
mydata %>% filter(treatment_CV > 0.5 | control_CV > 0.5) %>% View() # 9 rows with high SDs - CHECK MANUALLY and fix SDs, SEs here using R code,  if needed!

# ES_ID where CV > 0.5 manually checked in original publication
# S006.3, S011.10, S011.11, S012.12, S002.13, S002.14 checked in article - true reported value

# ES_ID where CV < 0.005 manually checked in original publication
# S001.6, S004.11, S004.23, S004.35, S006.23, S006.26 - true reported value
# SE for ES_ID = S001.16, S001.18 and S001.26 entered as 0.007, true SE from article is 0.07
# S004.22 control_SE and treatment_SE entered wrong way around
# S008.2, S008.8, S008.14 CONTROL_SE entered as 0.01, true SE is 0.07
# S004.27 control_mean and control_SE data entered into treatment_mean and treatment_SE

## Let's fix errors
mydata <- mydata %>%
      mutate(
        # Fix incorrect control_SE
        control_SE = case_when(
          ES_ID %in% c("S001.16", "S001.18", "S001.26") ~ 0.07,
          ES_ID %in% c("S008.2", "S008.8", "S008.14") ~ 0.07,
          ES_ID == "S004.22"                          ~ 0.10,
          TRUE ~ control_SE
        ),

        # Fix incorrect treatment_mean
        treatment_mean = case_when(
          ES_ID == "S004.27" ~ 99.0,
          TRUE ~ treatment_mean
        ),

        #Fix incorrect treatment_SE
        treatment_SE = case_when(
          ES_ID == "S004.27" ~ 0.70,
          ES_ID == "S004.22" ~ 0.0922,
          TRUE ~ treatment_SE
        )
      )

## Recalculate SD and CV for ammended ES_ID
# Define amended ES_IDs 
amended_ES <- c(
  "S001.16", "S001.18", "S001.26",
  "S008.2", "S008.8", "S008.14",
  "S004.27", "S004.22"
)

mydata <- mydata %>%
  mutate(
# control_SD
    control_SD = if_else(
      ES_ID %in% amended_ES,
      control_SE * sqrt(control_n),
      control_SD
    ),
# treatment_SD
    treatment_SD = if_else(
      ES_ID %in% amended_ES,
      treatment_SE * sqrt(treatment_n),
      treatment_SD
    ),
# control_CV
    control_CV = if_else(
      ES_ID %in% amended_ES,
      control_SD / control_mean,
      control_CV
    ),
# treatment_CV
    treatment_CV = if_else(
      ES_ID %in% amended_ES,
      treatment_SD / treatment_mean,
      treatment_CV
    )
  )

## Now reperform CV < 0.005 checks
## Show rows with CV < 0.005:
mydata %>% filter(treatment_CV < 0.005 | control_CV < 0.005) %>% View() # S001.18, S004.22, S004.27 still < 0.005 despite ammending

# Arcsine transform proportional data (protein deposition and energy deposition)
mydata <- mydata %>%
  mutate(
    treatment_mean_prop = if_else(outcome_long %in% c("Protein deposition", "Energy deposition"),
                                  treatment_mean / 100, treatment_mean),
    control_mean_prop   = if_else(outcome_long %in% c("Protein deposition", "Energy deposition"),
                                  control_mean / 100, control_mean),
    treatment_SD_prop   = if_else(outcome_long %in% c("Protein deposition", "Energy deposition"),
                                  treatment_SD / 100, treatment_SD),
    control_SD_prop     = if_else(outcome_long %in% c("Protein deposition", "Energy deposition"),
                                  control_SD / 100, control_SD),

    treatment_mean = if_else(outcome_long %in% c("Protein deposition", "Energy deposition"),
                             asin(sqrt(treatment_mean_prop)), treatment_mean),
    control_mean = if_else(outcome_long %in% c("Protein deposition", "Energy deposition"),
                           asin(sqrt(control_mean_prop)), control_mean),

    treatment_SD = if_else(outcome_long %in% c("Protein deposition", "Energy deposition"),
                           sqrt((treatment_SD_prop^2) / 
                                  (4 * treatment_mean_prop * (1 - treatment_mean_prop))),
                           treatment_SD),
    control_SD = if_else(outcome_long %in% c("Protein deposition", "Energy deposition"),
                         sqrt((control_SD_prop^2) / 
                                (4 * control_mean_prop * (1 - control_mean_prop))),
                         control_SD)
  ) %>%
  select(-treatment_mean_prop, -control_mean_prop, -treatment_SD_prop, -control_SD_prop)

# Check data again to see if transformation successful
mydata %>%
  dplyr::filter(outcome_long %in% c("Protein deposition", "Energy deposition")) %>%
  dplyr::select(outcome_long, treatment_mean, treatment_SD, control_mean, control_SD)


# Check data again to see if transformation successful
mydata %>%
  dplyr::filter(outcome_long %in% c("Protein deposition", "Energy deposition")) %>%
  dplyr::select(outcome_long, treatment_mean, treatment_SD, control_mean, control_SD)

### Save cleaned data for meta-analysis
write_csv(mydata, here("Data", "cleaned_data_for_meta_analysis.csv"))

# Record session information for reproducibility
sessionInfo()

# R version 4.6.2 (2026-10-29 ucrt)
# Platform: x86_64-w64-mingw32/x64
# Running under: Windows 11 x64 (build 26200)

# Matrix products: default
# LAPACK version 3.12.1

# locale:
# [1] LC_COLLATE=English_Australia.utf8  LC_CTYPE=English_Australia.utf8    LC_MONETARY=English_Australia.utf8 LC_NUMERIC=C                       LC_TIME=English_Australia.utf8    

# time zone: Australia/Adelaide
# tzcode source: internal

# attached base packages:
# [1] grid      stats     graphics  grDevices utils     datasets  methods   base     

# other attached packages:
# [1] systemfonts_1.3.2       ragg_1.5.2              ggsankey_0.0.99999      patchwork_1.3.2         sf_1.1-4                rnaturalearthdata_1.0.0 rnaturalearth_1.2.0    
# [8] lubridate_1.9.5         forcats_1.0.1           stringr_1.6.0           purrr_1.2.2             readr_2.2.0             tibble_3.3.1            ggplot2_4.0.5          
# [15] tidyverse_2.0.0         tidyr_1.3.2             dplyr_1.2.1             here_1.0.2             

# loaded via a namespace (and not attached):
# [1] gtable_0.3.6       xfun_0.57          devtools_2.5.1     remotes_2.5.0      tzdb_0.5.0         vctrs_0.7.3        tools_4.6.2        generics_0.1.4     parallel_4.6.2    
# [10] curl_7.1.0         proxy_0.4-29       pkgconfig_2.0.3    KernSmooth_2.23-27 RColorBrewer_1.1-3 S7_0.2.2           lifecycle_1.0.5    compiler_4.6.2     farver_2.1.2      
# [19] textshaping_1.0.5  litedown_0.9       usethis_3.2.1      class_7.3-24       pillar_1.11.1      crayon_1.5.3       ellipsis_0.3.3     classInt_0.4-11    cachem_1.1.0      
# [28] sessioninfo_1.2.3  commonmark_2.0.0   tidyselect_1.2.1   stringi_1.8.7      labeling_0.4.3     rprojroot_2.1.1    fastmap_1.2.0      cli_3.6.6          magrittr_2.0.5    
# [37] utf8_1.2.6         pkgbuild_1.4.8     e1071_1.7-17       withr_3.0.2        scales_1.4.0       bit64_4.8.0        timechange_0.4.0   ggtext_0.2.0       bit_4.6.0         
# [46] otel_0.2.0         hms_1.1.4          memoise_2.0.1      markdown_2.0       rlang_1.2.0        gridtext_0.1.6     Rcpp_1.1.1-1.1     glue_1.8.1         DBI_1.3.0         
# [55] xml2_1.5.2         pkgload_1.5.2      vroom_1.7.1        R6_2.6.1           fs_2.1.0           units_1.0-1       


### End of script ###

### NEXT ###: Use cleaned data from the output file *"cleaned_data_for_meta_analysis.csv"* to calculate effect sizes (lnRR).
