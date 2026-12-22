#==========================================================================================#
# Individual Tree Segmentation for TLS data via Spanner 
# Author - Benjamin Helms
# last edited 12-22-2026
#==========================================================================================#

# Load Packages 
source("package_setup.R")

# Set Directories  
inDir <- "scanInput" # Add input filepath with las files
outDir <- "treeData" # Add output filepath for tree data 

# Get List of LAS Files  
files <- list.files(pattern = ".las", path = inDir, full.names = TRUE)

# set plot size parameters in meters
plotRadius <- 16.5
clipRadius <- plotRadius + 5 # Clip the point cloud to a radius that is larger than the plot size to keep all crown points. 

# Build data frames 
# Data frame for final tree list
Tree_metrics <- data.frame()

# Build master list for all re-segmentation attempts
All_Intermediate_Metrics_List <- list()

# Build empirical cumulative distribution function for height-DBH ratio - based on CO mixed conifer data.
FIA_predictions <- read.csv("FIA_data/trueMixed_FIA_Prediction_Data.csv") %>% # found in the RProject. Can use your own data if desired
  mutate(
    DBH.m. = DIA*0.0254,
    HT_DBH_Ratio = HT.m./DBH.m.,
    CW.m. = case_when(
      SPCD == 122 ~ (2.3089 + (1.1388 * DIA) + (-0.0089 * DIA^2))*0.3048,
      SPCD == 202 ~ (5.7753 + (1.0639 * DIA) + (-0.0109 * DIA^2))*0.3048,
      SPCD == 93 ~ (5.1218 + (0.5547*DIA))*0.3048,
      SPCD == 746 ~ (2.5515 + (1.2029*DIA))*0.3048),
    CW_DBH_Ratio = CW.m./DBH.m.) 

# Build height-DBH ECDF
ecdf_HT_DBH <- ecdf(FIA_predictions$HT_DBH_Ratio)
plot(ecdf_HT_DBH)

# Build CW-DBH ECDF
ecdf_CW_DBH <- ecdf(FIA_predictions$CW_DBH_Ratio)
plot(ecdf_CW_DBH)

# Find the 90th and 10th percentiles
Tenth_percent_threshold_HT_DBH <- quantile(FIA_predictions$HT_DBH_Ratio, probs = 0.10, na.rm = TRUE)
Fiftith_percent_threshold_HT_DBH <- quantile(FIA_predictions$HT_DBH_Ratio, probs = 0.50, na.rm = TRUE)
Nintyth_percent_threshold_HT_DBH <- quantile(FIA_predictions$HT_DBH_Ratio, probs = 0.90, na.rm = TRUE)

Tenth_percent_threshold_CW_DBH <- quantile(FIA_predictions$CW_DBH_Ratio, probs = 0.10, na.rm = TRUE)
Fiftith_percent_threshold_CW_DBH <- quantile(FIA_predictions$CW_DBH_Ratio, probs = 0.50, na.rm = TRUE)
Nintyth_percent_threshold_CW_DBH <- quantile(FIA_predictions$CW_DBH_Ratio, probs = 0.90, na.rm = TRUE)

#======================================================================================================#

# Start tree extraction for loop 
for (file_path in files) {
  
  start <- Sys.time() 
  
  # Extract plot name, will need to change given your plot names
  plot_name <- tools::file_path_sans_ext(basename(file_path))
  
  # Read LAS file
  las <- readTLS(file_path)
  
  # Clip, Thin, Classify Ground, Normalize, and Filter Noise
  las <- clip_circle(las, x = 0, y = 0, radius = clipRadius) # Clipped beyond the plot radius to avoid cutting tree crowns. 
  las_thin <- decimate_points(las, random_per_voxel(res = 1, n = 1500))
  las_thin <- classify_ground(las_thin, csf(sloop_smooth = TRUE, class_threshold = 0.1,
                                            cloth_resolution = 0.1, rigidness = 1L,
                                            iterations = 500L, time_step = 0.3))
  las_norm <- normalize_height(las_thin, tin())
  las_norm <- classify_noise(las_norm, ivf(0.25, 3))
  las_norm <- filter_poi(las_norm, Classification != LASNOISE)
  las_norm <- filter_poi(las_norm, Z > 0.25)
  
  # Initial inventory/segmentation - get tree locations and radii via spanner
  inventory <- get_raster_eigen_treelocs(
    las = las_norm,
    res = 0.05,
    pt_spacing = 0.0254,
    dens_threshold = .20,
    neigh_sizes = c(0.333, 0.166, 0.5),
    eigen_threshold = 0.6666,
    grid_slice_min = 0.667,
    grid_slice_max = 2.0,
    minimum_polygon_area = 0.0175,
    cylinder_fit_type = "ransac",
    max_dia = 0.75,
    SDvert = 0.25,
    n_best = 25,
    n_pts = 20,
    inliers = 0.9,
    conf = 0.99,
    max_angle = 20
  )
  
  # Segment individual trees via spanner
  segmentedLAS <- segment_graph(
    las = las_norm,
    tree.locations = inventory,
    k = 50,
    distance.threshold = 0.429,
    use.metabolic.scale = FALSE,
    ptcloud_slice_min = 0.50,
    ptcloud_slice_max = 2.0,
    subsample.graph = 0.1,
    return.dense = FALSE
  )
  
  # Filter trees within plot radius (16.5)
  inventory <- inventory %>% 
    mutate(dist.m. = sqrt(st_coordinates(.)[, "X"]^2 + st_coordinates(.)[, "Y"]^2)) %>%
    filter(dist.m. <= plotRadius)
  
  # Ensure treeIDs match between inventory and segmented LAS
  Individual_Tree_Seg <- filter_poi(segmentedLAS, treeID %in% inventory$TreeID)
  inventory <- inventory %>%
    filter(TreeID %in% unique(Individual_Tree_Seg$treeID))
  
  # Calculate plot-level initial inventory metrics via spanner 
  tree_metrics <- process_tree_data(treeData = inventory, segmentedLAS = Individual_Tree_Seg, return_sf = FALSE)
  
  # Remove saplings before flagging, standardize all metric names for consistency, and create initial_tree_metrics data frame, calculate flags, and assign Attempt = 0
  initial_tree_metrics <- tree_metrics %>%
    filter(height >= 1.37) %>%
    rename("treeID" = "TreeID",  
           HT.m. = height, 
           DBH.m. = diameter, 
           CBH.m. = crown_base_height) %>%
    mutate(
      "Plot Name" = plot_name,
      Attempt = 0,
      CW.m. = 2 * sqrt(crown_area / pi),
      `Ht-DBH_ratio` = HT.m./DBH.m., 
      `CW-DBH_ratio` = CW.m./DBH.m.,
      `Ht-DBH_Quant` = ecdf_HT_DBH(`Ht-DBH_ratio`),
      `CW-DBH_Quant`= ecdf_CW_DBH(`CW-DBH_ratio`),
      flag = `Ht-DBH_ratio` < Tenth_percent_threshold_HT_DBH |
        `Ht-DBH_ratio` > Nintyth_percent_threshold_HT_DBH |
        `CW-DBH_ratio` < Tenth_percent_threshold_CW_DBH |
        `CW-DBH_ratio` > Nintyth_percent_threshold_CW_DBH) %>%
    dplyr::select("treeID", "Plot Name", "flag", "Attempt", 
                  "HT.m.", "DBH.m.", "CBH.m.", "CW.m.", "Ht-DBH_ratio", 
                  "CW-DBH_ratio", "Ht-DBH_Quant", "CW-DBH_Quant")
  
  All_Intermediate_Metrics_List <- append(All_Intermediate_Metrics_List, list(initial_tree_metrics))
  
  # Split the initial trees for re-segmentation of flagged trees
  segmented_tree_list <- initial_tree_metrics %>%
    filter(flag == FALSE)
  
  current_tree_metrics_to_process <- initial_tree_metrics %>%
    filter(flag == TRUE) # Only flagged trees proceed into the re-segmentation while loop
  
  # Use the initial segmented LAS for re-segmentation.
  current_segmentedLAS <- Individual_Tree_Seg
  
  # Start while loop for re-segmentation 
  
  max_attempts <- 3
  attempt <- 1
  consecutive_failure_count <- 0 # attempts start a zero
  
  while(TRUE) {
    
    # Separate Good and Flagged Trees from the current tree list
    good_trees_current_round <- current_tree_metrics_to_process %>%
      filter(flag == FALSE)
    
    flagged_trees_next_round <- current_tree_metrics_to_process %>%
      filter(flag == TRUE)
    
    # Add Good trees to the final results
    segmented_tree_list <- dplyr::bind_rows(
      segmented_tree_list, 
      good_trees_current_round
    )
    
    # Log/count flagged and good trees 
    num_flagged <- nrow(flagged_trees_next_round)
    num_good <- nrow(good_trees_current_round)
    
    # Update consecutive failure count
    if (num_good == 0) {
      consecutive_failure_count <- consecutive_failure_count + 1
    } else {
      consecutive_failure_count <- 0
    }
    
    # Initialize log status
    
    # Define while loop stopping conditions
    # Stop condition A: No trees flagged
    if (num_flagged == 0) {
      break
    }
    
    # Stop condition B: Tree list contains only flagged trees twice in a row. 
    if (consecutive_failure_count == 2) {
      cat(paste("Redundancy detected. >2 consecutive failures. Stopping.\n"))
      segmented_tree_list <- bind_rows(segmented_tree_list, flagged_trees_next_round)
      break
    }
    
    # Stop condition C: 3 attempts reached
    if (attempt >= max_attempts) {
      cat(paste("Maximum attempts (", max_attempts, ") reached. Stopping.\n"))
      segmented_tree_list <- bind_rows(segmented_tree_list, flagged_trees_next_round)
      break
    }
    
    # Filter las to only include flagged trees 
    las_to_resegment <- filter_poi(current_segmentedLAS, treeID %in% flagged_trees_next_round$treeID)
    
    # Inventory/Segmentation - tryCatch is used to keep the for loop from stopping if no trees are found or if the point cloud is too thin to resegment
    inventory_flagged <-  tryCatch(
      {
        get_raster_eigen_treelocs(
          las = las_to_resegment,
          res = 0.05,
          pt_spacing = 0.0254,
          dens_threshold = .20,
          neigh_sizes = c(0.333, 0.166, 0.5),
          eigen_threshold = 0.6666,
          grid_slice_min = 0.667,
          grid_slice_max = 2.0,
          minimum_polygon_area = 0.0175,
          cylinder_fit_type = "ransac",
          max_dia = 0.75,
          SDvert = 0.25,
          n_best = 25,
          n_pts = 20,
          inliers = 0.9,
          conf = 0.99,
          max_angle = 20
        )
      },
      error = function(e) {
        message("Segmentation fail for", plot_name)
        return(NULL)
      }
    )
    
    if (is.null(inventory_flagged) || nrow(inventory_flagged) == 0) {
      message(paste("Resegmentation complete:", plot_name, "— No additonal trees found."))
      segmented_tree_list <- bind_rows(segmented_tree_list, flagged_trees_next_round) 
      break 
    }
    
    # Segment Individual Trees
    segmentedLAS_flagged_new <- segment_graph(
      las = las_to_resegment,
      tree.locations = inventory_flagged,
      k = 50,
      distance.threshold = 0.429,
      use.metabolic.scale = FALSE,
      ptcloud_slice_min = 0.50,
      ptcloud_slice_max = 2.0,
      subsample.graph = 0.1,
      return.dense = FALSE
    )
    
    # Ensure treeID's match between inventory and segmentation
    inventory_flagged <- inventory_flagged %>%
      filter(TreeID %in% unique(segmentedLAS_flagged_new$treeID))
    segmentedLAS_flagged_new <- filter_poi(segmentedLAS_flagged_new, treeID %in% inventory_flagged$TreeID)
    
    # Process plot-level inventory metrics via spanner and clean/rename columns
    current_tree_metrics_to_process <- process_tree_data(treeData = inventory_flagged, segmentedLAS = segmentedLAS_flagged_new, return_sf = FALSE) %>%
      mutate(
        CW.m. = 2 * sqrt(crown_area / pi),
        HT.m. = height,
        DBH.m. = diameter,
        CBH.m. = crown_base_height,
        `Ht-DBH_ratio` = HT.m./DBH.m.,
        `CW-DBH_ratio` = CW.m./DBH.m.,
        `Ht-DBH_Quant` = ecdf_HT_DBH(`Ht-DBH_ratio`),
        `CW-DBH_Quant` = ecdf_CW_DBH(`CW-DBH_ratio`),
        flag = `Ht-DBH_ratio` < Tenth_percent_threshold_HT_DBH |
          `Ht-DBH_ratio` > Nintyth_percent_threshold_HT_DBH |
          `CW-DBH_ratio` < Tenth_percent_threshold_CW_DBH |
          `CW-DBH_ratio` > Nintyth_percent_threshold_CW_DBH,
        Attempt = attempt
      ) %>%
      filter(HT.m. >= 1.37) %>%
      rename("treeID" = "TreeID")
    
    # Combine all trees evaluated in this attempt (both good & flagged) with the finalized trees
    full_tally_for_log <- bind_rows(segmented_tree_list, current_tree_metrics_to_process) %>%
      mutate(
        "Plot Name" = plot_name,
        "Attempt" = attempt,
        "Status" = paste0("Attempt ", " Result")
      ) %>%
      dplyr::select(
        "Plot Name", "Attempt", "Status", "treeID", "HT.m.", "DBH.m.", "CBH.m.", "CW.m.",
        "Ht-DBH_ratio", "CW-DBH_ratio", "flag", "Ht-DBH_Quant", "CW-DBH_Quant")
    
    # ----------------------------------------------------------------------
    
    # Append the iteration data frame to the master list
    All_Intermediate_Metrics_List <- append(All_Intermediate_Metrics_List, list(full_tally_for_log))
    
    # Update the segmented LAS data for the next round of segmentation 
    current_segmentedLAS <- segmentedLAS_flagged_new
    
    # Add to the attempt counter for the next loop iteration
    attempt <- attempt + 1
    
  } # End of while loop
  
  end <- Sys.time() 
  
  # Store individual tree metrics
  if (nrow(segmented_tree_list) > 0) {
    segmentedPlot <- segmented_tree_list %>%
      mutate("Plot Name" = plot_name,
             X = st_coordinates(.)[, "X"],
             Y = st_coordinates(.)[, "Y"],
             dist.m. = sqrt((X)^2 + (Y)^2),
             time_s = as.numeric(difftime(end, start, units = "secs"))) %>%
      filter(dist.m. <= plotRadius) %>%
      st_drop_geometry() %>%
      dplyr::select(`Plot Name`, treeID, DBH.m., HT.m., CBH.m., CW.m., `Ht-DBH_ratio`, `CW-DBH_ratio`, `Ht-DBH_Quant`, `CW-DBH_Quant`, flag, Attempt, X, Y, time_s)
    
    Tree_metrics <- rbind(Tree_metrics, segmentedPlot) 
    
  } else {
    message(paste("No trees found for plot:", plot_name, "after filtering. Skipping metrics calculation."))
  }
  
  beepr::beep(sound = 1)
  
} # End of for the loop

# Create the final and intermediate metrics data frame after the loop is complete
if(length(All_Intermediate_Metrics_List) > 0) {
  Master_Intermediate_Metrics <- bind_rows(All_Intermediate_Metrics_List)
} else {
  Master_Intermediate_Metrics <- data.frame()
  warning("All_Intermediate_Metrics_List is empty. No intermediate metrics were recorded.")
}

Master_Intermediate_Metrics <- Master_Intermediate_Metrics %>%
  mutate(X = st_coordinates(.)[, "X"],
         Y = st_coordinates(.)[, "Y"]) %>%
  st_drop_geometry()

# Prepare to save the data

prep_treeList <- function(df) {
  df %>%
    group_by(`Plot Name`) %>%
    mutate(Unique_treeID = row_number()) %>%
    relocate(Unique_treeID, .after = `Plot Name`) %>%
    ungroup() %>%
    dplyr::select("Plot Name", "Unique_treeID", "flag", "Attempt", 
                  "HT.m.", "DBH.m.", "CBH.m.", "CW.m.", "Ht-DBH_ratio", 
                  "CW-DBH_ratio", "Ht-DBH_Quant", "CW-DBH_Quant", "X", "Y", "time_s")
}


# -- User settings --
# print the max number of segmentation attempts
print(max(Master_Intermediate_Metrics$Attempt))

# define which attempts to download
save_treeList <- TRUE  # set to TRUE to save the final Tree_metrics
save_plotSummary <- FALSE # set to TRUE to save a plot_level summary
attempts_to_save <- c(0:max(Master_Intermediate_Metrics$Attempt)) # 0 is Initial.
# ---------------------

# Save final tree list 
if(save_treeList) {
  final_out <- Tree_metrics %>%
    group_by(`Plot Name`) %>% 
    mutate(Unique_treeID = row_number()) %>% 
    relocate(`Plot Name`, Unique_treeID) %>%
    dplyr::select(-c("treeID")) %>%
    ungroup()
  
  write.table(final_out, file.path(outDir, "Forest_Structure_Estimation_Output.csv"), row.names = FALSE, append = TRUE, sep = ",")
}

# Save plot summary
if(save_plotSummary) {
 plotSummary <- Tree_metrics %>%
    group_by(`Plot Name`) %>%
    mutate(BA = (pi*(DBH.m.^2))/4) %>%
    summarize(`DBH (cm)` = mean(DBH.m.*100),
            `Height (m)` = mean(HT.m.),
            `CBH (m)` = mean(CBH.m.),
            `Tree density (trees ha-1)` = round(n()/0.04047),
            `Basal area (m2 ha-1)` = (sum(BA)/0.04047)) %>%
    ungroup()
  
  write.table(plotSummary, file.path(outDir, "Forest_Structure_plotSummary.csv"), row.names = FALSE, append = TRUE, sep = ",")
}

#Save Selected Attempts
for (i in attempts_to_save) {
  attempt_df <- Master_Intermediate_Metrics %>% filter(Attempt == i)
  
  if (nrow(attempt_df) > 0) {
    # Process and Save
    processed <- prep_treeList(attempt_df)
    file_label <- if(i == 0) "Initial" else paste0("Attempt_", i)
    
    write.table(processed, 
                file = file.path(outDir, paste0(file_label, "_Forest_Structure_Estimation.csv")), 
                row.names = FALSE, append = TRUE, sep = ",")
  }
}
