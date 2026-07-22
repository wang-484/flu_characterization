# Influenza A Virus HA and NA Subtype Characterization

Rapid classification of influenza A virus haemagglutinin (HA) and neuraminidase (NA) subtypes using amino acid residue signatures at key positions, based on multinomial logistic regression with random forest fallback.

## Overview

This repository provides:

- **Cross-validation** scripts to evaluate predictive performance of subtype classifiers
- **Prediction** scripts to classify HA/NA subtypes from FASTA protein sequences
- **Training datasets** with amino acid residues at key positions
- **Test datasets** (FASTA format) for demonstration

## File Structure

```
├── cross_validation.R              # Cross-validation of HA and NA subtype classification
├── predict_from_fasta_data_HA.R    # Predict HA subtype from FASTA sequences
├── predict_from_fasta_data_NA.R    # Predict NA subtype from FASTA sequences
├── lr_model_HA.rds                 # Pre-trained HA multinomial logistic regression model
├── rf_model_HA.rds                 # Pre-trained HA random forest fallback model
├── lr_model_NA.rds                 # Pre-trained NA multinomial logistic regression model
├── rf_model_NA.rds                 # Pre-trained NA random forest fallback model
├── HA_dat_4_var.csv                # HA training data (amino acids at positions 45, 48, 56, 125)
├── NA_dat_4_var.csv                # NA training data (amino acids at positions 34, 45, 111, 409)
├── HA_after_2019.fasta                 # HA test sequences (FASTA format)
├── NA_after_2019.fasta                 # NA test sequences (FASTA format)
├── LICENSE                         # MIT License
└── README.md                       # This file
```

## Key Features

- **Multinomial logistic regression** (via `nnet`) as primary classifier
- **Random forest** fallback for samples where the multinomial model cannot predict (e.g., novel amino acid residues)
- **1000-iteration** repeated random subsampling cross-validation (80/20 split)
- Outputs accuracy (with 95% CI), recall, precision, and F1-score per subtype

## Requirements

R packages:

```
install.packages(c("nnet", "randomForest", "dplyr", "seqinr", "gmodels", "openxlsx"))
```

## Usage

### 1. Cross-validation

Evaluate model performance on training data:

```r
Rscript cross_validation.R
```

Outputs:
- `cross_validation_outcome_HA.xlsx` — HA recall, precision, F1-score, and accuracy (95% CI)
- `cross_validation_outcome_NA.xlsx` — NA recall, precision, F1-score, and accuracy (95% CI)

### 2. Predict HA subtype from FASTA

```bash
Rscript predict_from_fasta_data_HA.R <fasta_file> [output_file]
```

Example:
```bash
Rscript predict_from_fasta_data_HA.R HA_G_2019.fasta ha_predictions.csv
```

### 3. Predict NA subtype from FASTA

```bash
Rscript predict_from_fasta_data_NA.R <fasta_file> [output_file]
```

Example:
```bash
Rscript predict_from_fasta_data_NA.R NA_G_2019.fasta na_predictions.csv
```

## Key Amino Acid Positions

| Subtype | Position 1 | Position 2 | Position 3 | Position 4 |
|---------|------------|------------|------------|------------|
| HA      | 45         | 48         | 56         | 125        |
| NA      | 34         | 45         | 111        | 409        |

## Model Details

The multinomial logistic regression model is trained on factor-encoded amino acid residues. A random forest model (trained on numerically encoded residues) serves as a fallback predictor when the multinomial model encounters novel factor levels not seen during training.

## Citation

If you use this software, please cite the corresponding publication.

## Author

Yunfei Wang, DrPH

## License

MIT License — see [LICENSE](LICENSE) for details.
