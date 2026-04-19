# PPR Ecological Niche Modeling in North Africa
# Workflow: outbreak assembly, thinning, predictor processing,
# correlation filtering, Boruta selection, spatial cross-validation,
# model fitting, ensemble prediction, and interpretation.

rm(list = ls())

# -------------------------------------------------------------------------
# 1. Package setup
# -------------------------------------------------------------------------
required_pkgs <- c(
  "sf", "sp", "raster", "spThin", "caret", "randomForest", "xgboost",
  "kernlab", "Boruta", "dplyr", "ggplot2", "ggcorrplot", "pdp", "iml",
  "hstats", "gridExtra", "cowplot", "doParallel", "lattice",
  "dismo", "blockCV"
)

to_install <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]
if (length(to_install) > 0) install.packages(to_install)

invisible(lapply(required_pkgs, library, character.only = TRUE))

registerDoParallel(cores = max(1, parallel::detectCores() - 2))
set.seed(123)

# -------------------------------------------------------------------------
# 2. Project paths
# -------------------------------------------------------------------------
if (!dir.exists("../Data")) {
  stop("Run this script from the Code/ directory. It requires a sibling '../Data/' directory.")
}
if (!dir.exists("../Outputs")) dir.create("../Outputs", recursive = TRUE)

input_dir  <- "../Data"
output_dir <- "../Outputs"

merged_outbreak_file <- file.path(input_dir, "PPR_Outbreaks_Merged_Final.csv")
fao_file             <- file.path(input_dir, "FAO_Raw_Outbreaks.csv")
wahis_file           <- file.path(input_dir, "WAHIS_Raw_Outbreaks.csv")
shp_path             <- file.path(input_dir, "worldregions", "worldregions.shp")
raster_base          <- file.path(input_dir, "All rasters")

# -------------------------------------------------------------------------
# 3. Helper functions
# -------------------------------------------------------------------------
pretty_name <- function(x) gsub("\\.", " ", x)

MatthewsCorrelationCoefficient <- function(confusionMat) {
  TN <- as.numeric(confusionMat[1, 1])
  FN <- as.numeric(confusionMat[1, 2])
  FP <- as.numeric(confusionMat[2, 1])
  TP <- as.numeric(confusionMat[2, 2])

  num  <- (TP * TN) - (FP * FN)
  den1 <- (TP + FP) * (TP + FN)
  den2 <- (TN + FP) * (TN + FN)

  if (den1 == 0 || den2 == 0) return(0)
  num / sqrt(den1 * den2)
}

EstimateErrorRateCV <- function(model) {
  oof  <- model$pred
  best <- model$bestTune

  if (model$method == "rf") {
    oof <- oof[oof$mtry == best$mtry, ]
  } else if (model$method == "xgbTree") {
    oof <- oof[
      oof$nrounds == best$nrounds &
        oof$max_depth == best$max_depth &
        oof$eta == best$eta &
        oof$gamma == best$gamma &
        oof$colsample_bytree == best$colsample_bytree &
        oof$min_child_weight == best$min_child_weight &
        oof$subsample == best$subsample,
    ]
  } else if (model$method == "svmRadial") {
    oof <- oof[oof$sigma == best$sigma & oof$C == best$C, ]
  }

  pred_val <- factor(oof$pred, levels = c("Negative", "Positive"))
  obs_val  <- factor(oof$obs,  levels = c("Negative", "Positive"))

  cm  <- caret::confusionMatrix(data = pred_val, reference = obs_val, positive = "Positive")
  mcc <- MatthewsCorrelationCoefficient(cm$table)
  auc <- max(model$results$ROC, na.rm = TRUE)

  list(cm = cm, mcc = mcc, auc = auc)
}

get_varimp_df <- function(model) {
  imp <- caret::varImp(model)$importance
  if ("Overall" %in% names(imp)) {
    imp$Importance <- imp$Overall
  } else {
    imp$Importance <- imp[, 1]
  }
  imp$Feature <- rownames(imp)
  imp <- imp[, c("Feature", "Importance"), drop = FALSE]
  imp[order(imp$Importance, decreasing = TRUE), ]
}

build_ice_plot <- function(model, feature_name, train_data_model, model_name) {
  x_train <- train_data_model[, setdiff(names(train_data_model), "Class"), drop = FALSE]

  cice <- pdp::partial(
    model,
    pred.var = feature_name,
    center = TRUE,
    ice = TRUE,
    which.class = "Positive",
    prob = TRUE,
    train = x_train
  )

  autoplot(cice, rug = TRUE, train = x_train, alpha = 0.1) +
    theme_bw() +
    ylab("c-ICE") +
    ggtitle(paste0(pretty_name(feature_name), " (", model_name, ")")) +
    stat_summary(fun = mean, geom = "line", color = "red", linewidth = 1.1)
}

generate_interpretation <- function(model, model_name, train_data_model, output_dir) {
  imp_df <- get_varimp_df(model)

  write.csv(
    imp_df,
    file.path(output_dir, paste0("PPR_Variable_Importance_", model_name, ".csv")),
    row.names = FALSE
  )

  p_imp <- ggplot(head(imp_df, 10), aes(x = reorder(Feature, Importance), y = Importance)) +
    geom_col() +
    coord_flip() +
    theme_bw() +
    scale_x_discrete(labels = function(x) pretty_name(x)) +
    labs(x = NULL, y = "Importance", title = model_name)

  top2 <- head(imp_df$Feature, 2)
  p_ice1 <- build_ice_plot(model, top2[1], train_data_model, model_name)
  p_ice2 <- build_ice_plot(model, top2[2], train_data_model, model_name)

  png(file.path(output_dir, paste0("PPR_Interpretation_", model_name, ".png")), width = 1400, height = 450)
  print(cowplot::plot_grid(p_imp, p_ice1, p_ice2, nrow = 1))
  dev.off()

  list(importance = p_imp, ice1 = p_ice1, ice2 = p_ice2)
}

run_shapley_pair <- function(model_obj, model_name, X_inter, train_data_model, output_dir) {
  probs <- predict(model_obj, newdata = train_data_model, type = "prob")[, "Positive"]
  idx_high <- which.max(probs)
  idx_low  <- which.min(probs)

  instance_high <- X_inter[idx_high, , drop = FALSE]
  instance_low  <- X_inter[idx_low, , drop = FALSE]

  mod_iml <- iml::Predictor$new(
    model_obj,
    data = X_inter,
    y = train_data_model$Class,
    type = "prob",
    class = "Positive"
  )

  shap_high <- iml::Shapley$new(mod_iml, x.interest = instance_high)
  png(file.path(output_dir, paste0("PPR_Shapley_HighRisk_", model_name, ".png")), width = 900, height = 650)
  print(plot(shap_high) + theme_bw() + ggtitle(paste0("Shapley: High suitability (", model_name, ")")))
  dev.off()

  shap_low <- iml::Shapley$new(mod_iml, x.interest = instance_low)
  png(file.path(output_dir, paste0("PPR_Shapley_LowRisk_", model_name, ".png")), width = 900, height = 650)
  print(plot(shap_low) + theme_bw() + ggtitle(paste0("Shapley: Low suitability (", model_name, ")")))
  dev.off()
}

# -------------------------------------------------------------------------
# 4. Study extent and raster template
# -------------------------------------------------------------------------
e <- extent(-27.16835, 68.72683, 11.58756, 44.85507)
param <- raster(nrow = 1440, ncol = 2400, ext = e)

prepare_raster <- function(path, fact = 4) {
  if (!file.exists(path)) return(NULL)

  r <- raster(path)

  # Livestock production systems are categorical.
  # GLC-SHARE land-cover layers are fractional cover rasters and are treated
  # as continuous predictors.
  is_categorical <- grepl("glps_gleam", path)

  tryCatch({
    r_crop <- crop(r, e)

    if (is_categorical) {
      resample(r_crop, param, method = "ngb")
    } else {
      r_agg <- aggregate(r_crop, fact = fact, fun = mean, na.rm = TRUE)
      resample(r_agg, param, method = "bilinear")
    }
  }, error = function(e) NULL)
}

# -------------------------------------------------------------------------
# 5. Outbreak data assembly
# -------------------------------------------------------------------------
if (!file.exists(merged_outbreak_file)) {
  if (!file.exists(fao_file) || !file.exists(wahis_file)) {
    stop("Merged outbreak file not found, and raw FAO/WAHIS files are also missing.")
  }

  fao_raw   <- read.csv(fao_file, stringsAsFactors = FALSE)
  wahis_raw <- read.csv(wahis_file, stringsAsFactors = FALSE)

  fao_clean <- fao_raw %>%
    dplyr::rename(
      latitude = latitude,
      longitude = longitude,
      observation_date = observation.date
    ) %>%
    dplyr::select(latitude, longitude, observation_date) %>%
    mutate(Source = "FAO")

  wahis_clean <- wahis_raw %>%
    dplyr::rename(
      latitude = latitude,
      longitude = longitude,
      observation_date = startDate
    ) %>%
    dplyr::select(latitude, longitude, observation_date) %>%
    mutate(Source = "WAHIS")

  ppr_merged <- dplyr::bind_rows(fao_clean, wahis_clean) %>%
    filter(!is.na(longitude), !is.na(latitude)) %>%
    distinct()

  write.csv(ppr_merged, merged_outbreak_file, row.names = FALSE)
}

ppr_data <- read.csv(merged_outbreak_file, stringsAsFactors = FALSE)

ppr_raw <- ppr_data %>%
  distinct(longitude, latitude, .keep_all = TRUE) %>%
  filter(!is.na(longitude), !is.na(latitude))

# -------------------------------------------------------------------------
# 6. Spatial thinning
# -------------------------------------------------------------------------
thin_input <- ppr_raw
thin_input$Species <- "PPR"

thinned_list <- spThin::thin(
  loc.data = thin_input,
  lat.col = "latitude",
  long.col = "longitude",
  spec.col = "Species",
  thin.par = 10,
  reps = 1,
  locs.thinned.list.return = TRUE,
  write.files = FALSE,
  verbose = TRUE
)

if (!is.null(thinned_list) && length(thinned_list) > 0) {
  ppr_clean_df <- as.data.frame(thinned_list[[1]])
  colnames(ppr_clean_df) <- c("longitude", "latitude")
} else {
  ppr_clean_df <- ppr_raw[, c("longitude", "latitude")]
}

saveRDS(ppr_clean_df, file.path(output_dir, "ppr_clean_thinned.rds"))

ppr_clean_sp <- ppr_clean_df
coordinates(ppr_clean_sp) <- ~longitude + latitude
proj4string(ppr_clean_sp) <- CRS("+proj=longlat +datum=WGS84")

# -------------------------------------------------------------------------
# 7. North Africa boundary
# -------------------------------------------------------------------------
if (!file.exists(shp_path)) stop("Boundary shapefile not found: ", shp_path)

world_poly <- raster::shapefile(shp_path)

if ("region" %in% names(world_poly)) {
  region_poly <- world_poly[world_poly$region == "Northern Africa", ]
} else if ("level2_nam" %in% names(world_poly)) {
  region_poly <- world_poly[world_poly$level2_nam == "Northern Africa", ]
} else {
  stop("Northern Africa field not found in boundary shapefile.")
}

# -------------------------------------------------------------------------
# 8. Environmental predictors
# -------------------------------------------------------------------------
rasters_list <- c(
  file.path(raster_base, "wc2.1_2.5m_bio_1.tif"),
  file.path(raster_base, "wc2.1_2.5m_bio_2.tif"),
  file.path(raster_base, "wc2.1_2.5m_bio_3.tif"),
  file.path(raster_base, "wc2.1_2.5m_bio_4.tif"),
  file.path(raster_base, "wc2.1_2.5m_bio_5.tif"),
  file.path(raster_base, "wc2.1_2.5m_bio_6.tif"),
  file.path(raster_base, "wc2.1_2.5m_bio_7.tif"),
  file.path(raster_base, "wc2.1_2.5m_bio_10.tif"),
  file.path(raster_base, "wc2.1_2.5m_bio_11.tif"),
  file.path(raster_base, "wc2.1_2.5m_bio_12.tif"),
  file.path(raster_base, "wc2.1_2.5m_bio_13.tif"),
  file.path(raster_base, "wc2.1_2.5m_bio_14.tif"),
  file.path(raster_base, "wc2.1_2.5m_bio_15.tif"),
  file.path(raster_base, "wc2.1_2.5m_bio_16.tif"),
  file.path(raster_base, "wc2.1_2.5m_bio_17.tif"),
  file.path(raster_base, "glc_shv10_03.Tif"),
  file.path(raster_base, "glc_shv10_02.Tif"),
  file.path(raster_base, "glc_shv10_01.Tif"),
  file.path(raster_base, "wc2.1_5m_elev.tif"),
  file.path(raster_base, "5_Gt_2010_Da.tif"),
  file.path(raster_base, "5_Sh_2010_Da.tif"),
  file.path(raster_base, "meanwind.tif"),
  file.path(raster_base, "glps_gleam_61113_10km.tif"),
  file.path(raster_base, "pop_dens2015_2.tif"),
  file.path(raster_base, "GRIP4_density_total", "grip4_total_dens_m_km2.asc")
)

raster_names_raw <- c(
  "Annual Mean Temperature",
  "Mean Diurnal Range",
  "Isothermality",
  "Temperature Seasonality",
  "Maximum Temperature of Warmest Month",
  "Minimum Temperature of Coldest Month",
  "Temperature Annual Range",
  "Mean Temperature of Warmest Quarter",
  "Mean Temperature of Coldest Quarter",
  "Annual Precipitation",
  "Precipitation of Wettest Month",
  "Precipitation of Driest Month",
  "Precipitation Seasonality",
  "Precipitation of Wettest Quarter",
  "Precipitation of Driest Quarter",
  "Grass Land",
  "Crop Land",
  "Artificial Surfaces",
  "Elevation",
  "Goat Density",
  "Sheep Density",
  "Wind Speed",
  "Livestock Production Systems",
  "Population Density",
  "Road Density"
)

raster_layers <- lapply(rasters_list, prepare_raster)
valid_indices <- vapply(raster_layers, function(x) !is.null(x), logical(1))

env_predictors <- stack(raster_layers[valid_indices])
raster_names_clean <- make.names(raster_names_raw[valid_indices])
names(env_predictors) <- raster_names_clean

predictor_lookup <- data.frame(
  Feature = raster_names_clean,
  Label = raster_names_raw[valid_indices]
)
write.csv(
  predictor_lookup,
  file.path(output_dir, "PPR_Predictor_Name_Lookup.csv"),
  row.names = FALSE
)

# -------------------------------------------------------------------------
# 9. Presence-background modeling dataset
# -------------------------------------------------------------------------
presence_vals <- raster::extract(env_predictors, ppr_clean_sp)
presence_df <- data.frame(presence_vals)
presence_df$Class <- "Positive"
presence_df$longitude <- ppr_clean_df$longitude
presence_df$latitude  <- ppr_clean_df$latitude

# Critical filter: extraction only leaves predictors valid inside the raster grid (North Africa). Drop global ocean/other continent NAs *before* counting.
presence_df <- presence_df[complete.cases(presence_df), ]

# -------------------------------------------------------------------------
# Note regarding preliminary testing mentioned in the manuscript:
# Preliminary tests evaluating 1:2 and 1:3 presence-background ratios 
# were conducted by varying the 'bg_ratio' parameter below. The final 
# pipeline presented here uses 1:1, which provided the most balanced 
# discriminatory performance. Readers can replicate the preliminary
# tests by changing bg_ratio to 2 or 3.
# -------------------------------------------------------------------------
# Main manuscript setting: 1:1 presence-background ratio
bg_ratio <- 1

set.seed(123)
bg_n <- nrow(presence_df) * bg_ratio

bg_cells <- dismo::randomPoints(
  env_predictors,
  n = bg_n * 2,
  p = coordinates(ppr_clean_sp),
  excludep = TRUE
)
bg_vals <- raster::extract(env_predictors, bg_cells)

bg_df <- data.frame(bg_vals)
bg_df$longitude <- bg_cells[, 1]
bg_df$latitude  <- bg_cells[, 2]
bg_df <- bg_df[complete.cases(bg_df), ]

# Truncate perfectly to math ratio constraint
bg_df <- head(bg_df, bg_n)
bg_df$Class <- "Negative"

data_all <- rbind(presence_df, bg_df)
data_all$Class <- factor(data_all$Class, levels = c("Negative", "Positive"))

saveRDS(data_all, file.path(output_dir, "ppr_modeling_data_all.rds"))

# -------------------------------------------------------------------------
# 10. Correlation filtering and Boruta
# -------------------------------------------------------------------------
exclude_cols <- c("Class", "longitude", "latitude")
CorDataNum <- data_all[, !(names(data_all) %in% exclude_cols)]
CorDataNum <- dplyr::select_if(CorDataNum, is.numeric)

n_initial <- ncol(CorDataNum)

correlationMatrix <- cor(CorDataNum)
hc <- findCorrelation(correlationMatrix, cutoff = 0.7)

if (length(hc) > 0) {
  reduced_Data <- CorDataNum[, -hc, drop = FALSE]
} else {
  reduced_Data <- CorDataNum
}

n_post_corr <- ncol(reduced_Data)

data_filtered <- cbind(
  Class = data_all$Class,
  longitude = data_all$longitude,
  latitude = data_all$latitude,
  reduced_Data
)

set.seed(123)
boruta_result <- Boruta(
  Class ~ .,
  data = data_filtered[, !(names(data_filtered) %in% c("longitude", "latitude"))],
  doTrace = 0,
  maxRuns = 500
)

saveRDS(boruta_result, file.path(output_dir, "boruta_result.rds"))

png(file.path(output_dir, "PPR_Boruta_Importance.png"), width = 1200, height = 800)
par(mar = c(12, 5, 4, 2) + 0.1)
plot(boruta_result, xlab = "", xaxt = "n", main = "Boruta Feature Importance")
lz <- lapply(seq_len(ncol(boruta_result$ImpHistory)), function(i) {
  boruta_result$ImpHistory[is.finite(boruta_result$ImpHistory[, i]), i]
})
names(lz) <- colnames(boruta_result$ImpHistory)
Labels <- sort(sapply(lz, median))
axis(
  side = 1,
  las = 2,
  labels = sapply(names(Labels), pretty_name),
  at = seq_len(ncol(boruta_result$ImpHistory)),
  cex.axis = 0.8
)
dev.off()

final_vars <- getSelectedAttributes(boruta_result, withTentative = FALSE)
if (length(final_vars) == 0) stop("Boruta did not return any confirmed predictors.")

n_final <- length(final_vars)

predictor_summary <- data.frame(
  Stage = c("Initial", "Post-Correlation", "Final (Boruta)"),
  Count = c(n_initial, n_post_corr, n_final)
)
write.csv(
  predictor_summary,
  file.path(output_dir, "PPR_Predictor_Reduction_Summary.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(Feature = final_vars),
  file.path(output_dir, "PPR_Boruta_Confirmed_Features.csv"),
  row.names = FALSE
)

data_boruta <- data_filtered[, c("Class", "longitude", "latitude", final_vars)]
train_data_model <- data_boruta[, !(names(data_boruta) %in% c("longitude", "latitude"))]

# -------------------------------------------------------------------------
# 11. Spatial cross-validation
# -------------------------------------------------------------------------
data_sf <- st_as_sf(data_boruta, coords = c("longitude", "latitude"), crs = 4326)

set.seed(123)
sb <- blockCV::cv_spatial(
  x = data_sf,
  k = 5,
  selection = "random",
  iteration = 50,
  biomod2 = FALSE
)

spatial_folds <- lapply(sb$folds_list, function(f) {
  if ("train" %in% names(f)) {
    as.integer(f$train)
  } else {
    as.integer(f[[1]])
  }
})

ctrl <- trainControl(
  method = "cv",
  index = spatial_folds,
  savePredictions = "final",
  classProbs = TRUE,
  summaryFunction = twoClassSummary,
  allowParallel = TRUE
)

# -------------------------------------------------------------------------
# 12. Model fitting and prediction
# -------------------------------------------------------------------------
train_and_map_region <- function(method, name) {
  set.seed(123)

  if (method == "rf") {
    tune_grid <- expand.grid(mtry = 2:min(5, length(final_vars)))
    model <- caret::train(
      Class ~ .,
      data = train_data_model,
      method = "rf",
      trControl = ctrl,
      tuneGrid = tune_grid,
      metric = "ROC"
    )
  } else if (method == "xgbTree") {
    model <- caret::train(
      Class ~ .,
      data = train_data_model,
      method = "xgbTree",
      trControl = ctrl,
      metric = "ROC",
      verbosity = 0
    )
  } else if (method == "svmRadial") {
    model <- caret::train(
      Class ~ .,
      data = train_data_model,
      method = "svmRadial",
      trControl = ctrl,
      metric = "ROC"
    )
  } else {
    model <- caret::train(
      Class ~ .,
      data = train_data_model,
      method = "glm",
      family = "binomial",
      trControl = ctrl,
      metric = "ROC"
    )
  }

  saveRDS(model, file.path(output_dir, paste0(name, "_model.rds")))

  pred_stack <- subset(env_predictors, final_vars)
  pred_raster <- raster::predict(pred_stack, model, type = "prob", index = 2)
  region_pred <- mask(crop(pred_raster, region_poly), region_poly)

  png(file.path(output_dir, paste0("PPR_NorthAfrica_Risk_", name, ".png")), width = 1000, height = 800)
  plot(
    region_pred,
    col = colorRampPalette(c("white", "orange", "red"))(255),
    main = paste("PPR suitability in North Africa (", name, ")", sep = "")
  )
  plot(region_poly, add = TRUE, border = "black")
  dev.off()

  writeRaster(
    region_pred,
    file.path(output_dir, paste0("PPR_NorthAfrica_Risk_", name, ".tif")),
    format = "GTiff",
    overwrite = TRUE
  )

  interpretation_plots <- generate_interpretation(model, name, train_data_model, output_dir)

  list(model = model, raster = region_pred, interp = interpretation_plots)
}

res_rf  <- train_and_map_region("rf", "RandomForest")
res_xgb <- train_and_map_region("xgbTree", "XGBoost")
res_svm <- train_and_map_region("svmRadial", "SVM")
res_glm <- train_and_map_region("glm", "GLM")

rf_model  <- res_rf$model
xgb_model <- res_xgb$model
svm_model <- res_svm$model
glm_model <- res_glm$model

# -------------------------------------------------------------------------
# 13. Ensemble prediction
# -------------------------------------------------------------------------
ensemble_stack <- stack(res_rf$raster, res_xgb$raster, res_svm$raster, res_glm$raster)
ensemble_mean <- calc(ensemble_stack, mean)

png(file.path(output_dir, "PPR_NorthAfrica_Risk_Ensemble.png"), width = 1200, height = 800)
plot(
  ensemble_mean,
  col = colorRampPalette(c("white", "orange", "red"))(255),
  main = "Predicted PPR suitability in North Africa (Ensemble)"
)
plot(region_poly, add = TRUE, border = "black")
dev.off()

writeRaster(
  ensemble_mean,
  file.path(output_dir, "PPR_NorthAfrica_Ensemble.tif"),
  format = "GTiff",
  overwrite = TRUE
)

# -------------------------------------------------------------------------
# 14. Performance metrics
# -------------------------------------------------------------------------
met_rf  <- EstimateErrorRateCV(rf_model)
met_xgb <- EstimateErrorRateCV(xgb_model)
met_svm <- EstimateErrorRateCV(svm_model)
met_glm <- EstimateErrorRateCV(glm_model)

model_results <- data.frame(
  Model = c("Random Forest", "XGBoost", "SVM", "GLM"),
  Accuracy = c(
    met_rf$cm$overall["Accuracy"],
    met_xgb$cm$overall["Accuracy"],
    met_svm$cm$overall["Accuracy"],
    met_glm$cm$overall["Accuracy"]
  ) * 100,
  Specificity = c(
    met_rf$cm$byClass["Specificity"],
    met_xgb$cm$byClass["Specificity"],
    met_svm$cm$byClass["Specificity"],
    met_glm$cm$byClass["Specificity"]
  ) * 100,
  Sensitivity = c(
    met_rf$cm$byClass["Sensitivity"],
    met_xgb$cm$byClass["Sensitivity"],
    met_svm$cm$byClass["Sensitivity"],
    met_glm$cm$byClass["Sensitivity"]
  ) * 100,
  MCC = c(met_rf$mcc, met_xgb$mcc, met_svm$mcc, met_glm$mcc),
  sAUC = c(met_rf$auc, met_xgb$auc, met_svm$auc, met_glm$auc)
)

write.csv(
  model_results,
  file.path(output_dir, "PPR_Model_Performance.csv"),
  row.names = FALSE
)

png(file.path(output_dir, "PPR_Correlation_Matrix.png"), width = 1200, height = 1200)
print(ggcorrplot(correlationMatrix, hc.order = TRUE, type = "lower", lab = TRUE, tl.cex = 8, tl.srt = 45))
dev.off()

results <- resamples(list(RF = rf_model, XGB = xgb_model, SVM = svm_model, GLM = glm_model))
png(file.path(output_dir, "PPR_Model_Comparison_CV.png"), width = 800, height = 600)
print(lattice::bwplot(results, main = "Cross-validation performance"))
dev.off()

# -------------------------------------------------------------------------
# 15. H-statistics and interactions
# -------------------------------------------------------------------------
X_inter <- data_boruta[, final_vars, drop = FALSE]
colnames(X_inter) <- gsub("[\r\n]", "", colnames(X_inter))

for (col in names(X_inter)) {
  if (is.factor(X_inter[[col]])) {
    levels(X_inter[[col]]) <- gsub("[\r\n]", "", levels(X_inter[[col]]))
  }
}

p_fun <- function(object, newdata) {
  predict(object, newdata = newdata, type = "prob")[, "Positive"]
}

models_list <- list(RF = rf_model, XGB = xgb_model, SVM = svm_model, GLM = glm_model)

for (m_name in names(models_list)) {
  curr_model <- models_list[[m_name]]

  tryCatch({
    h_stats_out <- hstats::hstats(curr_model, X = X_inter, pred_fun = p_fun, verbose = FALSE)

    h_table <- as.data.frame(h_stats_out$h)
    h_table$Interaction <- rownames(h_table)

    write.csv(
      h_table,
      file.path(output_dir, paste0("PPR_H_Statistics_", m_name, ".csv")),
      row.names = FALSE
    )

    png(file.path(output_dir, paste0("PPR_H_Statistics_Plot_", m_name, ".png")), width = 1000, height = 800)
    print(plot(h_stats_out) + theme_bw() + ggtitle(paste("Friedman H-Statistics (", m_name, ")", sep = "")))
    dev.off()
  }, error = function(e) {
    message("H-statistics failed for ", m_name, ": ", e$message)
  })
}

tryCatch({
  hs_obj <- hstats::hstats(xgb_model, X = X_inter, pred_fun = p_fun, verbose = FALSE)
  h_table <- hs_obj$h
  interactions <- h_table[grep(":", rownames(h_table)), , drop = FALSE]

  if (nrow(interactions) > 0) {
    top_interaction <- rownames(interactions)[which.max(interactions$H)]
    vars_to_plot <- unlist(strsplit(top_interaction, ":"))

    if (length(vars_to_plot) == 2) {
      pd_inter <- hstats::partial_dep(
        xgb_model,
        v = vars_to_plot,
        X = X_inter,
        pred_fun = p_fun,
        grid_size = 50
      )

      png(file.path(output_dir, "PPR_Interaction_2D_Surface.png"), width = 800, height = 800)
      print(plot(pd_inter, show_points = FALSE, main = paste("Interaction:", top_interaction)))
      dev.off()
    }
  }
}, error = function(e) {
  message("2D interaction surface failed: ", e$message)
})

# -------------------------------------------------------------------------
# 16. Shapley values
# -------------------------------------------------------------------------
run_shapley_pair(xgb_model, "XGBoost", X_inter, train_data_model, output_dir)
run_shapley_pair(rf_model,  "RandomForest", X_inter, train_data_model, output_dir)
run_shapley_pair(svm_model, "SVM", X_inter, train_data_model, output_dir)

# -------------------------------------------------------------------------
# 17. Optional external rendering scripts
# -------------------------------------------------------------------------
if (file.exists("code/04_Figure4_HStats.R")) {
  system("Rscript code/04_Figure4_HStats.R")
}
if (file.exists("code/07_Table1_Performance.R")) {
  system("Rscript code/07_Table1_Performance.R")
}

message("North Africa analysis complete. Outputs written to 'output/'.")
