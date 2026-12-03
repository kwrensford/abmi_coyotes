#Alberta HF exploration
library(tidyverse)
library(ggfortify)
library(ggrepel)
library(corrplot)

#load in covariates
covars<-read.csv("data/ehscovars.csv")

covars <- covars %>%
  mutate(region = case_when(
    region == "Shield/Boreal" ~ "Boreal/Shield",
    TRUE ~ region
  ))

covars_hf <- covars

covars_hf <- covars_hf %>%
  select(UrbanIndustrial_buf:Canals_buf)

# Remove variables with no variation
covars_hf <- covars_hf[, sapply(covars_hf, sd, na.rm = TRUE) > 0]

covars_hf_scaled <- scale(covars_hf)

covars_hf_scaled <- as.data.frame(covars_hf_scaled)

hf_cor <- cor(covars_hf_scaled, use = "pairwise.complete.obs")

#Covariance matrix
corrplot(hf_cor, method = "color", order = "hclust")

corrplot(
  hf_cor,
  method = "color",
  order = "hclust",
  tl.cex = 0.6
)

hist(covars_hf$SeismicLineWide_buf)

#Assign broader disturbance category
disturbance_groups <- list(
  
  Urban = c(
    "UrbanIndustrial_buf",
    "UrbanResidence_buf",
    "RuralResidentialIndustrial_buf"
  ),
  
  Industrial = c(
    "IndustrialSiteRural_buf",
    "WellSite_buf",
    "MineSite_buf"
  ),
  
  Linear = c(
    "Pipeline_buf",
    "TransmissionLine_buf",
    "SeismicLineNarrow_buf",
    "SeismicLineWide_buf",
    "RoadHardSurface_buf",
    "RailHardSurface_buf",
    "RoadTrailVegetated_buf",
    "RoadVegetatedVerge_buf",
    "RailVegetatedVerge_buf"
  ),
  
  Agriculture = c(
    "CultivationCrop_buf",
    "CultivationAbandoned_buf",
    "CultivationRoughPasture_buf",
    "CultivationTamePasture_buf",
    "HighDensityLivestockOperation_buf"
  ),
  
  ModifiedWater = c(
    "MunicipalWaterSewage_buf",
    "Reservoirs_buf",
    "Canals_buf",
    "BorrowpitsDugoutsSumps_buf"
  )
)

#Principal Components Analysis
pca_hf <- prcomp(
  na.omit(covars_hf_scaled),
  scale. = TRUE
)

summary(pca_hf)

pca_linear <- prcomp(
  na.omit(covars_hf_scaled)[, disturbance_groups$Linear],
  scale. = TRUE
)


summary(pca_linear)
biplot(pca_linear)

pca_ag <- prcomp(
  na.omit(covars_hf_scaled)[, disturbance_groups$Agriculture],
  scale. = TRUE
)

summary(pca_ag)
biplot(pca_ag)

pca_hf <- prcomp(
  na.omit(covars_hf_scaled),
  scale. = TRUE
)

summary(pca_hf)

biplot(pca_hf)

covars_hf_groups

#Visualize disturbance type by region


covars_hf$region <- covars$region

covars_hf_groups <- covars_hf %>%
  mutate(
    Urban = UrbanIndustrial_buf +
      UrbanResidence_buf +
      RuralResidentialIndustrial_buf,
    
    Energy = WellSite_buf +
      Pipeline_buf +
      TransmissionLine_buf +
      IndustrialSiteRural_buf,
    
    Linear = RoadHardSurface_buf +
      RoadTrailVegetated_buf +
      RoadVegetatedVerge_buf +
      RailHardSurface_buf +
      RailVegetatedVerge_buf +
      SeismicLineNarrow_buf +
      SeismicLineWide_buf,
    
    Agriculture = CultivationCrop_buf +
      CultivationAbandoned_buf +
      CultivationRoughPasture_buf +
      CultivationTamePasture_buf +
      HighDensityLivestockOperation_buf
  )

region_summary <- covars_hf_groups %>%
  group_by(region) %>%
  summarize(
    Urban = mean(Urban, na.rm = TRUE),
    Energy = mean(Energy, na.rm = TRUE),
    Linear = mean(Linear, na.rm = TRUE),
    Agriculture = mean(Agriculture, na.rm = TRUE)
  ) %>%
  pivot_longer(
    -region,
    names_to = "Disturbance",
    values_to = "Value"
  )

ggplot(region_summary,
       aes(region, Value, fill = Disturbance)) +
  geom_col(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  ylab("Relative disturbance composition")

#Region breakdowd of disturbances
hf_lookup <- tibble::tribble(
  ~variable, ~group,
  
  "RoadHardSurface_buf", "Transportation",
  "RoadTrailVegetated_buf", "Transportation",
  "RoadVegetatedVerge_buf", "Transportation",
  "RailHardSurface_buf", "Transportation",
  "RailVegetatedVerge_buf", "Transportation",
  
  "Pipeline_buf", "Energy",
  "TransmissionLine_buf", "Energy",
  "WellSite_buf", "Energy",
  "SeismicLineNarrow_buf", "Energy",
  "SeismicLineWide_buf", "Energy",
  
  "CultivationCrop_buf", "Agriculture",
  "CultivationTamePasture_buf", "Agriculture",
  "CultivationRoughPasture_buf", "Agriculture",
  "CultivationAbandoned_buf", "Agriculture",
  "HighDensityLivestockOperation_buf", "Agriculture",
  
  "UrbanIndustrial_buf", "Urban",
  "UrbanResidence_buf", "Urban",
  "RuralResidentialIndustrial_buf", "Urban"
)


hf_summary <- covars_hf %>%
  group_by(region) %>%
  summarize(
    across(
      UrbanIndustrial_buf:Canals_buf,
      ~mean(.x, na.rm = TRUE)
    )
  ) %>%
  pivot_longer(
    -region,
    names_to = "variable",
    values_to = "value"
  ) %>%
  left_join(hf_lookup, by = "variable")

hf_summary <- hf_summary %>%
  group_by(region) %>%
  mutate(
    prop = value / sum(value)
  )

var_order <- hf_lookup %>%
  arrange(group) %>%
  pull(variable)

hf_summary$variable <- factor(
  hf_summary$variable,
  levels = var_order
)

hf_cols <- c(
  
  # Urban
  UrbanIndustrial_buf = "#e66101",
  UrbanResidence_buf = "#fdb863",
  RuralResidentialIndustrial_buf = "#fee0b6",
  
  # Industrial
  IndustrialSiteRural_buf = "#8c510a",
  MineSite_buf = "#bf812d",
  WellSite_buf = "#dfc27d",
  
  # Energy
  Pipeline_buf = "#762a83",
  TransmissionLine_buf = "#9970ab",
  SeismicLineNarrow_buf = "#c2a5cf",
  SeismicLineWide_buf = "#e7d4e8",
  
  # Transportation
  RoadHardSurface_buf = "#1b7837",
  RailHardSurface_buf = "#5aae61",
  RoadTrailVegetated_buf = "#a6dba0",
  RoadVegetatedVerge_buf = "#d9f0d3",
  RailVegetatedVerge_buf = "#edf8e9",
  
  # Agriculture
  CultivationCrop_buf = "#2166ac",
  CultivationAbandoned_buf = "#4393c3",
  CultivationRoughPasture_buf = "#92c5de",
  CultivationTamePasture_buf = "#d1e5f0",
  HighDensityLivestockOperation_buf = "#f7fbff",
  
  # Water
  BorrowpitsDugoutsSumps_buf = "#01665e",
  MunicipalWaterSewage_buf = "#5ab4ac",
  Reservoirs_buf = "#80cdc1",
  Canals_buf = "#c7eae5"
)

ggplot(
  hf_summary,
  aes(
    x = region,
    y = prop,
    fill = variable
  )
) +
  geom_col(width = 0.8) +
  scale_fill_manual(values = hf_cols) +
  scale_y_continuous(
    labels = scales::percent_format()
  ) +
  labs(
    y = "Relative composition of human footprint",
    x = NULL,
    fill = "Footprint Type"
  ) +
  theme_bw()

#Visualize variation in covariates
covars_hf_scaled %>%
  select(UrbanIndustrial_buf:Canals_buf) %>%
  pivot_longer(
    everything(),
    names_to = "covariate",
    values_to = "value"
  ) %>%
  ggplot(aes(value)) +
  geom_histogram(bins = 30) +
  facet_wrap(~covariate, scales = "free")

#Boxplots by region
covars_hf %>%
  pivot_longer(
    UrbanIndustrial_buf:Canals_buf,
    names_to = "covariate",
    values_to = "value"
  ) %>%
  ggplot(
    aes(
      region,
      value,
      fill = region
    )
  ) +
  geom_boxplot() +
  facet_wrap(
    ~covariate,
    scales = "free_y"
  )

#Histograms per region
covars_hf %>%
  pivot_longer(
    UrbanIndustrial_buf:Canals_buf,
    names_to = "covariate",
    values_to = "value"
  ) %>%
  ggplot(
    aes(x = value)
  ) +
  geom_histogram(
    bins = 30,
    fill = "grey40"
  ) +
  facet_grid(
    region ~ covariate,
    scales = "free_x"
  ) +
  theme_bw()


covars_hf %>%
  pivot_longer(
    UrbanIndustrial_buf:Canals_buf,
    names_to = "covariate",
    values_to = "value"
  ) %>%
  ggplot(
    aes(
      x = log1p(value),
      fill = region
    )
  ) +
  geom_histogram(
    alpha = 0.6,
    bins = 30,
    position = "identity"
  ) +
  facet_wrap(
    ~covariate,
    scales = "free",
    ncol = 5
  ) +
  theme_bw()

#Density plot by region
covars_hf %>%
  pivot_longer(
    UrbanIndustrial_buf:Canals_buf,
    names_to = "covariate",
    values_to = "value"
  ) %>%
  ggplot(
    aes(
      x = log1p(value),
      fill = region
    )
  ) +
  geom_density(alpha = 0.5) +
  facet_wrap(
    ~covariate,
    scales = "free",
    ncol = 5
  ) +
  theme_bw()

covars_hf %>%
  pivot_longer(
    UrbanIndustrial_buf:Canals_buf,
    names_to = "covariate",
    values_to = "value"
  ) %>%
  ggplot(
    aes(x = log1p(value))
  ) +
  geom_histogram(bins = 30) +
  facet_grid(
    region ~ covariate,
    scales = "free"
  )

hf_prev <- covars_hf %>%
  summarize(
    across(
      UrbanIndustrial_buf:Canals_buf,
      ~mean(. > 0, na.rm = TRUE)
    )
  ) %>%
  pivot_longer(
    everything(),
    names_to = "variable",
    values_to = "prevalence"
  )

ggplot(
  hf_prev,
  aes(
    reorder(variable, prevalence),
    prevalence
  )
) +
  geom_col() +
  coord_flip()

hf_prev_region <- covars_hf %>%
  pivot_longer(
    UrbanIndustrial_buf:Canals_buf,
    names_to = "variable",
    values_to = "value"
  ) %>%
  group_by(region, variable) %>%
  summarize(
    prevalence = mean(value > 0, na.rm = TRUE),
    .groups = "drop"
  )

library(tidytext)

hf_prev_region %>%
  ggplot(
    aes(
      x = prevalence,
      y = reorder_within(
        variable,
        prevalence,
        region
      )
    )
  ) +
  geom_col(fill = "steelblue") +
  scale_y_reordered() +
  facet_wrap(~region, scales = "free_y") +
  scale_x_continuous(
    labels = scales::percent
  ) +
  labs(
    x = "Percent of sites with disturbance present",
    y = NULL
  ) +
  theme_bw()

#Comparison to CHFI
covars_chfi <- read.csv("data/covars.csv")

hist(covars_chfi$hf)
hist(covars_hf$SeismicLineWide_buf)
hist(covars_hf$CultivationCrop_buf)
hist(covars_hf$RoadHardSurface_buf)