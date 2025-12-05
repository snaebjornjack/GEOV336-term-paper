# load libraries

library(tidyverse)
library(readxl)
library(rioja)
library(riojaPlot)
library(janitor)
library(vegan)
library(ape)
library(dplyr)
library(geomtextpath)
library(ggfortify)
library(gridExtra)
library(ggpmisc)
library(zoo)

# Data import and wrangling ----

# import XRF data from ITRAX file
VETP_XRF <- read_excel("data/XRF_VETP-2-25_2of2_with_crl_values.xlsx") |> janitor::clean_names()

# import MS data
VETP_MS <- read_excel("data/VETP-02-25_MS.xlsx") |> janitor::clean_names()

VETP_MS <- VETP_MS |> select(
  depth_cm = core_depth_cm,
  mag_sus_SIx10_5 = mag_sus_s_ix10_5)

# import LOI data

# VETP_LOI <- read_excel("data/LOI-VETP-25-02.xls") |> janitor::clean_names()

# VETP_LOI <- VETP_LOI |> select(depth, loss_on_ignition_percent)

# now we seperate the dataframe into two sections
# one relating to the measurements, and another relating to chronology

# measurement data
xrf.data <- VETP_XRF |> 
  select(-depth_cm, -ends_with("_clr"), -fe_ti) |> 
  rename(Fe = fe_inc_coh, 
         Ti = ti_inc_coh,
         Ca = ca_inc_coh,
         K = k_inc_coh,
         Si = si_inc_coh)
xrf.data

ms.data <- VETP_MS |> select(-1)
ms.data
# loi.data <- VETP_LOI |> select(-1)

# chronology (depth)
xrf.depth <- VETP_XRF |> select(1)
ms.depth <- VETP_MS |> select(1)
# loi.depth <- VETP_LOI |> select(1)

# Combine and interpolate data frame ----

# give both data frames an id, based on row number
xrf.depth.id <- xrf.depth |> 
  mutate(id = row_number(), .before = 1)


# join them together
xrf.complete <- xrf.data |> 
  mutate(id = row_number(), .before = 1) |> 
  left_join(xrf.depth.id) |>
  left_join(VETP_MS) |> 
  select(-1) 
  
# interpolate MS values
xrf.ms.data <- zoo(xrf.complete)
xrf.ms.interpolated <- na.approx(xrf.ms.data) |> 
  as.tibble() |> 
  rename(MS = mag_sus_SIx10_5) # interpolates all NAs from the dataframe

# we have our dataframe
xrf.ms.interpolated
  

# Centered-Log-Ratio Transformation of XRF data ----

# In order to for our data to be processed in the principal component analysis

# isolate xrf data
preprocessed_data <- xrf.ms.interpolated[-1062,] |> 
  select(-depth_cm, -Si) |> # remove Si because we're not interested in Si
  mutate(MS = log(1 + exp(1)^MS)) # a log transform of MS by adding Eulers number

preprocessed_data_with_depth <- xrf.ms.interpolated[-1062,] |> 
  select(-Si) |>
  mutate(MS = log(MS + exp(1))) 

preprocessed_data
# create a transform function

clr_transform <- function(df) { # centered log ratio transformation takes in a dataframe
  df_clr <- df # make sure theres a new df so that I don't use changed numbers in the calculation
  for (i in seq_along(df)) { # for each variable
    for (j in 1:nrow(df)) { # in each row
      df_clr[j,i] <- log(df[j,i] / (prod(df[j,]) ^ (1 / ncol(df))))
    }
  }
  return(df_clr)
}

# create a new cls transformed dataframe
xrf.clr <- clr_transform(preprocessed_data)
xrf.clr


# Principal Component Analysis ----

pca_result <- prcomp(xrf.clr)
summary(pca_result)

## Plot PCA ----

pc1 <- autoplot(pca_result, data = xrf.clr, 
                colour = xrf.complete$unit, alpha = 0, 
                loadings = TRUE, 
                arrow = arrow(),
                loadings.label = TRUE, x = 1, y = 2,
                xlim = c(-0.15, 0.15),
                ylim = c(-0.15, 0.15)) +
  theme_minimal()

pc2 <- autoplot(pca_result, data = xrf.clr, 
                colour = xrf.complete$unit, alpha = 0, 
                loadings = TRUE, 
                arrow = arrow(type = "closed"),
                loadings.label = TRUE, x = 2, y = 3,
                xlim = c(-0.15, 0.15),
                ylim = c(-0.15, 0.15)) +
  theme_minimal()

grid.arrange(pc1, pc2, nrow = 1) 

# Cluster Analysis (Not used anymore) ----

number_clusters = 100

# do a cluster analysis of XRF data
clust <- chclust(dist(sqrt(xrf.clr)))

# add 10 unit names. Say I had to cluster into 10 zones to capture apparent drop in Organic Matter. 
xrf.depth <- xrf.depth[-1062,] # always have to remove last line that is NA
xrf.depth$unit <- cutree(clust, k=number_clusters)

units <- xrf.depth |> group_by(unit) |> 
  summarise(
    cm = mean(depth_cm)
    ) |> 
  mutate(
    name = 1:number_clusters # name <- paste("Unit", c("A", "B", "C", "D", "E", "F", "G", "H", "I", "J"))
    ) |> 
  select(-unit)






# statistical analysis of conditions for cryptotephra ----

# Low Inc/Coh
# High MS
# Peaks in Fe, Ti, Ca, K

# First we can see if any of the clusters we created contains 
# negative corrolation between Inc/Coh and MS

cryptotephra_finder <- VETP_XRF |> 
  left_join(preprocessed_data_with_depth) |> 
  select(1:6, 19) |> 
  rename(Fe = fe_inc_coh, Ti = ti_inc_coh, Ca = ca_inc_coh, K = k_inc_coh) |> 
  relocate(inc_coh, .before = last_col()) |> 
  left_join(xrf.depth)

cryptotephra_finder <- cryptotephra_finder[-1062,]

# Here is where I would look

clust_100_paired <- cryptotephra_finder |> 
  select(inc_coh, MS, unit) |> 
  mutate(unit_copy = unit+0.5, .after = last_col()) |> 
   pivot_longer(
    cols = 3:4,
    values_to = "unit"
  ) |> arrange(unit) |> 
  mutate(
    pair = if_else(name == "unit", 
                   paste(unit - 1, unit, sep = "-"), 
                   paste(unit - 0.5, unit + 0.5, sep = "-")
                   ),
    unit_copy =  floor(unit),
    unit = unit_copy
    ) |> 
  select(-name, -unit_copy) |> 
  filter(!is.na(pair), !is.na(MS))

# this is how the slope changes through the units in 100 clusters

slopes_100 <- clust_100_paired |> 
  group_by(pair) |> 
  summarise(
    unit = unit,
    n = n(),
    slope = coef(lm(MS ~ inc_coh))["inc_coh"],  # Extract the slope
    r2 = summary(lm(MS ~ inc_coh))$r.squared,   # Extract R^2
    p_value = summary(lm(MS ~ inc_coh))$coefficients["inc_coh", "Pr(>|t|)"]  # Extract p-value for slope
  ) 

slopes_100 |>
  arrange(unit) |> 
  ggplot() +
  geom_line(aes(slope, unit, colour = "black"), orientation = "y") +
  geom_line(aes(r2, unit, colour = "red"), orientation = "y") +
  scale_y_reverse() +
  scale_x_continuous(
    "slope (red)", 
    sec.axis = sec_axis(~ ., name = "R^2 (blue)")
  ) +
  labs(
    title = "Inc/Coh vs. Mag. Sus. in 100 clustered units"
  )

# here we can se where there is definitely a dip with 100 clusters
# promising 27-28, 46-47, 55-56 would warrent looking deeper into

top_scores <- slopes_100 |> 
  filter(r2 > 0.5, slope < 0, n > 10) |> distinct(pair, r2, n)

top_scores

clust_100_paired |>
  filter(pair %in% top_scores$pair) |> 
  ggplot(aes(inc_coh, MS)) +
  geom_point() +
  stat_poly_line() +
  stat_poly_eq(use_label("eq")) +
  stat_poly_eq(label.y = 0.9, use_label("R2", "n")) +
  facet_wrap(~pair, scale = "free") +
  labs(dictionary = c(inc_coh  = "Inc / Coh"))


top_scores

myzones <- cryptotephra_finder |> filter(unit %in% c(42, 43, 47, 48, 48, 49)) |> select(unit, depth_cm) |> 
  group_by(unit) |> 
  summarise(
    min_depth = min(depth_cm),
    max_depth = max(depth_cm)
  )

myzones

# XRF stratigraphic plot ----

# next we need good names for each column to be plotted.

# get column names
colnames(xrf.clr)

xrf.ms.data <- VETP_XRF |> 
  left_join(preprocessed_data_with_depth) |> 
  select(2:6, 19) |> 
  rename(Fe = fe_inc_coh, Ti = ti_inc_coh, Ca = ca_inc_coh, K = k_inc_coh) |> 
  relocate(inc_coh, .before = last_col())


# write a list of labels

xrf_new_names <- c("Fe", "Ti", "Ca",	"K", "Inc/Coh",	"MS")

# give each column a colour.
cols <- c("red", "orange", "steelblue", "darkgray", "purple", "black")

# plot using riojaPlot

# Plot XRF data
rp1 <- riojaPlot(xrf.ms.data[-1062,], xrf.depth, groups=groups,
                 yvar.name = "depth_cm", 
                 xlabels = xrf_new_names,
                 ylabel = "Depth (cm)",
                 ymin = 0,
                 ymax = 60,
                 plot.bar = FALSE,
                 plot.poly = FALSE,
                 plot.line = TRUE,
                 col.line = cols,
                 plot.symb = FALSE,
                 symb.cex = 0.3,
                 col.symb = cols,
                 xRight = 0.7) |> 
  
  # Add cluster zones
  addRPZoneNames(units, xRight=0.8, cex=0.6) |> 
  addRPClustZone(clust, nZone=number_clusters, xRight=0.8, col="gray90", alpha = 0.01) |> 
  addRPClust(clust, xLeft=0.8, xRight = 1, xvar.)

# unit 42-43 n: 19  r2: 0.605 -- promising
addRPZone(rp1, 25, 25.9, col="blue", alpha = 0.1, xRight=0.8)

# unit 47-48 n: 34  r2: 0.692 
addRPZone(rp1, 27.4, 29.1, col="blue", alpha = 0.1, xRight=0.8)

# unit 48-49 n: 20  r2: 0.729   
addRPZone(rp1, 29.1, 29.8, col="blue", alpha = 0.1, xRight=0.8)

