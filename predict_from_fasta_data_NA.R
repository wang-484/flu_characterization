#!/usr/bin/env Rscript
###############################################################################################
#                                                                                             #
# Program: Predict NA Subtype from FASTA Data                                                 #
# This program loads saved models and FASTA file, extracts amino acids at specific positions, #
# makes predictions, and outputs results.                                                     #
#                                                                                             #     
# Authors: Yunfei Wang                                                                        #
# Date:    2026-07-15                                                                         #
# Version: 1.0                                                                                #
#                                                                                             #
# Amino acid positions extracted (1-indexed):                                                 #
#   v34:  position 34                                                                         #
#   v45:  position 45                                                                         #
#   v111: position 111                                                                        #
#   v409: position 409                                                                        #
#                                                                                             # 
# These correspond to the 4 key residue positions used for NA subtype                         #
# classification.                                                                             #                                                                              #
###############################################################################################

# Load required libraries
library(nnet)
library(randomForest)
library(dplyr)
library(seqinr)

# Define mapping for letter to number conversion (same as training)
mapping <- c("-" = 0, "A" = 1, "B" = 2, "C" = 3, "D" = 4, "E" = 5,
             "F" = 6, "G" = 7, "H" = 8, "I" = 9, "J" = 10, "K" = 11,
             "L" = 12, "M" = 13, "N" = 14, "O" = 15, "P" = 16, "Q" = 17,
             "R" = 18, "S" = 19, "T" = 20, "U" = 21, "V" = 22, "W" = 23,
             "X" = 24, "Y" = 25, "Z" = 26)

# Amino acid positions to extract (1-indexed, protein positions)
positions <- c(34, 45, 111, 409)

# Function to extract amino acids at specific positions from FASTA
extract_amino_acids <- function(fasta_file) {
  cat("Processing FASTA file:", fasta_file, "\n")
  
  # Read FASTA file
  fasta_data <- read.fasta(fasta_file, seqtype = "AA", as.string = TRUE)
  
  if (length(fasta_data) == 0) {
    stop("No sequences found in FASTA file")
  }
  
  cat("Found", length(fasta_data), "sequences\n")
  
  # Extract headers and sequences
  headers <- names(fasta_data)
  sequences <- sapply(fasta_data, function(x) x[1])
  
  # Create empty data frame for results
  results <- data.frame(
    header = headers,
    sequence = sequences,
    stringsAsFactors = FALSE
  )
  
  # Add position columns with correct names expected by the model
  pos_names <- paste0("v", positions)
  for (i in 1:length(positions)) {
    pos <- positions[i]
    var_name <- pos_names[i]
    
    # Extract amino acid at position (or "-" if position doesn't exist)
    results[[var_name]] <- sapply(sequences, function(seq) {
      if (nchar(seq) >= pos) {
        substr(seq, pos, pos)
      } else {
        "-"
      }
    })
  }
  
  return(results)
}

# Function to prepare data for prediction
prepare_prediction_data <- function(fasta_df) {
  cat("Preparing data for prediction...\n")

  # Define the variable names expected by the models
  var_names <- paste0("v", positions)

  # Try to load training factor levels if available
  train_levels <- list()
  if (file.exists("test_data_factor.rds")) {
    train_data <- readRDS("test_data_factor.rds")
    for (col in var_names) {
      if (col %in% names(train_data)) {
        train_levels[[col]] <- levels(train_data[[col]])
      }
    }
  }

  # Create factor version (for logistic regression)
  factor_df <- fasta_df

  # Convert each variable to factor with training levels if available
  for (var_name in var_names) {
    if (length(train_levels) > 0 && var_name %in% names(train_levels)) {
      factor_df[[var_name]] <- factor(factor_df[[var_name]], levels = train_levels[[var_name]])
    } else {
      factor_df[[var_name]] <- factor(factor_df[[var_name]])
    }
  }

  # Create numeric version (for random forest)
  numeric_df <- fasta_df
  for (var_name in var_names) {
    numeric_df[[var_name]] <- mapping[as.character(numeric_df[[var_name]])]
  }

  # Replace NA with 0 (for missing amino acids or unknown letters)
  numeric_df[is.na(numeric_df)] <- 0

  return(list(factor = factor_df, numeric = numeric_df))
}

# Function to make predictions
make_predictions <- function(lr_model, rf_model, factor_data, numeric_data) {
  cat("Making predictions...\n")
  
  var_names <- paste0("v", positions)

  # Align factor levels with training data to prevent "new levels" errors
  for (col in intersect(names(lr_model$xlevels), colnames(factor_data))) {
    factor_data[[col]] <- factor(as.character(factor_data[[col]]),
                                  levels = lr_model$xlevels[[col]])
  }

  # Make predictions with logistic regression model
  predictions <- predict(lr_model, factor_data)
  predictions <- as.character(predictions)

  # Handle NA predictions with randomForest
  na_indices <- which(is.na(predictions))

  if (length(na_indices) > 0) {
    cat(paste("Found", length(na_indices), "NA predictions from logistic regression\n"))
    cat("Using random forest to predict these cases...\n")

    # Get data for NA predictions (numeric version)
    rf_data <- numeric_data[na_indices, var_names, drop = FALSE]

    # Make predictions with randomForest
    rf_pred <- predict(rf_model, rf_data)
   
    rf_pred <- as.character(rf_pred)

    # Replace NA predictions
    predictions[na_indices] <- rf_pred

    cat("NA predictions replaced with random forest predictions\n")
  } else {
    cat("No NA predictions from logistic regression\n")
  }

  predictions <- gsub("^N", "", predictions)
  predictions <- paste0("N", as.integer(as.numeric(predictions)))
  return(predictions)
}

# Function to get prediction probabilities
get_probabilities <- function(lr_model, rf_model, factor_data, numeric_data) {
  cat("Calculating prediction probabilities...\n")

  # Align factor levels with training data to prevent "new levels" errors
  for (col in intersect(names(lr_model$xlevels), colnames(factor_data))) {
    factor_data[[col]] <- factor(as.character(factor_data[[col]]),
                                  levels = lr_model$xlevels[[col]])
  }

  lr_probs <- predict(lr_model, factor_data, type = "probs")
  probs <- lr_probs

  na_rows <- which(rowSums(is.na(lr_probs)) > 0)
  if (length(na_rows) > 0) {
    if (rf_model$type == "classification") {
      rf_probs <- predict(rf_model, numeric_data, type = "prob")
      common_cols <- intersect(colnames(probs), colnames(rf_probs))
      probs[na_rows, common_cols] <- rf_probs[na_rows, common_cols]
    } else {
      cat("Warning: RF model is regression, cannot compute class probabilities for NA rows\n")
    }
  }

  return(probs)
}

# Main function
main <- function() {
  cat("========================================\n")
  cat("NA Subtype Predictor from FASTA Data\n")
  cat("========================================\n\n")

  # Get command line arguments
  args <- commandArgs(trailingOnly = TRUE)

  if (length(args) < 1) {
    cat("Usage: Rscript predict_from_fasta_data_NA.R <fasta_file> [output_file]\n")
    cat("\nArguments:\n")
    cat("  fasta_file   : Input FASTA file with protein sequences\n")
    cat("  output_file  : Optional output CSV file (default: na_predictions.csv)\n")
    cat("\nExamples:\n")
    cat("  Rscript predict_from_fasta_data_NA.R NA_sequences.fasta\n")
    cat("  Rscript predict_from_fasta_data_NA.R test.fasta my_predictions.csv\n")
    return()
  }

  fasta_file <- args[1]
  output_file <- ifelse(length(args) > 1, args[2], "na_predictions.csv")

  # Check if FASTA file exists
  if (!file.exists(fasta_file)) {
    stop("FASTA file not found: ", fasta_file)
  }

  # Load saved models
  cat("Loading saved models...\n")
  if (!file.exists("lr_model_NA.rds")) {
    stop("Logistic regression model not found.")
  }
  if (!file.exists("rf_model_NA.rds")) {
    stop("Random forest model not found.")
  }
  
  lr_model <- readRDS("lr_model_NA.rds")
  rf_model <- readRDS("rf_model_NA.rds")
  
  # Load metadata for factor levels
  metadata <- NULL
  if (file.exists("training_metadata.rds")) {
    metadata <- readRDS("training_metadata.rds")
  }
  
  # Extract amino acids from FASTA
  fasta_df <- extract_amino_acids(fasta_file)
  
  # Prepare data for prediction
  prepared_data <- prepare_prediction_data(fasta_df)
  factor_data <- prepared_data$factor
  numeric_data <- prepared_data$numeric
  
  # Make predictions (factor level alignment is handled inside make_predictions)
  predictions <- make_predictions(lr_model, rf_model, factor_data, numeric_data)
  
  # Get probabilities
  probabilities <- get_probabilities(lr_model, rf_model, factor_data, numeric_data)
  
  # Define variable names for position columns
  var_names <- paste0("v", positions)

  # Create results data frame
  results_df <- data.frame(
    header = fasta_df$header,
    sequence = fasta_df$sequence,
    predicted_subtype = predictions,
    confidence = apply(probabilities, 1, max),
    stringsAsFactors = FALSE
  )

  # Add extracted amino acids
  for (i in 1:length(positions)) {
    results_df[[paste0("pos", positions[i])]] <- fasta_df[[var_names[i]]]
  }

  # Add probability for each subtype
  subtype_names <- colnames(probabilities)
  for (st in subtype_names) {
    results_df[[paste0("prob_", st)]] <- probabilities[, st]
  }

  # Save results
  write.csv(results_df, file = output_file, row.names = FALSE)
  cat("Predictions saved to:", output_file, "\n")

  # Print summary
  cat("\n=== Prediction Summary ===\n")
  cat("Total sequences:", nrow(results_df), "\n")
  cat("\nSubtype distribution:\n")
  print(table(results_df$predicted_subtype))

  cat("\nConfidence statistics:\n")
  cat("Mean confidence:", round(mean(results_df$confidence), 3), "\n")
  cat("Median confidence:", round(median(results_df$confidence), 3), "\n")
  cat("Min confidence:", round(min(results_df$confidence), 3), "\n")
  cat("Max confidence:", round(max(results_df$confidence), 3), "\n")

  # Count high confidence predictions
  high_conf <- sum(results_df$confidence >= 0.9)
  medium_conf <- sum(results_df$confidence >= 0.7 & results_df$confidence < 0.9)
  low_conf <- sum(results_df$confidence < 0.7)

  cat("\nConfidence levels:\n")
  cat("High (>=0.9):", high_conf, "(", round(high_conf/nrow(results_df)*100, 1), "%)\n")
  cat("Medium (0.7-0.9):", medium_conf, "(", round(medium_conf/nrow(results_df)*100, 1), "%)\n")
  cat("Low (<0.7):", low_conf, "(", round(low_conf/nrow(results_df)*100, 1), "%)\n")

  # Show first few predictions
  cat("\n=== First 5 Predictions ===\n")
  print(head(results_df[, c("header", "predicted_subtype", "confidence")], 5))

  # Show low confidence predictions (if any)
  low_conf_df <- results_df[results_df$confidence < 0.7, ]
  if (nrow(low_conf_df) > 0) {
    cat("\n=== Low Confidence Predictions (<0.7) ===\n")
    cat("Found", nrow(low_conf_df), "low confidence predictions\n")
    if (nrow(low_conf_df) <= 5) {
      print(low_conf_df[, c("header", "predicted_subtype", "confidence")])
    } else {
      print(head(low_conf_df[, c("header", "predicted_subtype", "confidence")], 5))
      cat("... and", nrow(low_conf_df) - 5, "more\n")
    }
  }

  cat("\n=== Done! ===\n")
  cat("Results saved to:", output_file, "\n")
  cat("You can open this file in Excel or any spreadsheet software.\n")
}

# Run main function if script is executed directly
if (sys.nframe() == 0) {
  # Check for required packages
  required_packages <- c("nnet", "randomForest", "dplyr", "seqinr")
  missing_packages <- required_packages[!sapply(required_packages, requireNamespace, quietly = TRUE)]
  
  if (length(missing_packages) > 0) {
    cat("Installing missing packages:", paste(missing_packages, collapse = ", "), "\n")
    install.packages(missing_packages, repos = "https://cloud.r-project.org")
  }
  
  main()
}