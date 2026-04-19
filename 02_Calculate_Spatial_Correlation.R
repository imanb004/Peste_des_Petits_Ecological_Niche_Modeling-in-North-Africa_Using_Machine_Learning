library(raster)

# Load the final continuous predictive suitability maps
rf_map <- raster("../Outputs/PPR_NorthAfrica_Risk_RandomForest.tif")
xgb_map <- raster("../Outputs/PPR_NorthAfrica_Risk_XGBoost.tif")

# Calculate the pixel-wise spatial concordance (Pearson correlation)
correlation <- cor(values(rf_map), values(xgb_map), use = "complete.obs")

cat("Spatial Consistency (Pearson r):", round(correlation, 4), "\n")
