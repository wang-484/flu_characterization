#########################################################################################
#                                                                                       #
# Title: Cross-validation of influenza HA and NA subtype classification                 #
#        using multinomial logistic regression with random forest fallback              #
#                                                                                       #
# Authors: Yunfei Wang                                                                  #
# Date:    2026-07-15                                                                   #
# Version: 1.0                                                                          #
#                                                                                       #
# Description:                                                                          #
#   This script performs repeated random subsampling cross-validation to                #
#   evaluate the predictive performance of amino acid residue signatures                #
#   at key positions for classifying influenza A virus haemagglutinin (HA)              #
#   and neuraminidase (NA) subtypes.                                                    #
#                                                                                       #
#   For each subtype, a multinomial logistic regression model (via nnet) is             #
#   trained on 80% of the data and tested on the remaining 20%.                         #
#                                                                                       #
#   Input:                                                                              #
#     - HA_dat_4_var.csv:  HA sequences with columns HA_Type, Pos45, Pos48,             #
#                          Pos56, Pos125                                                #
#     - NA_dat_4_var.csv:  NA sequences with columns NA_Type, Pos34, Pos45,             #
#                          Pos111, Pos409                                               #
#                                                                                       #
#   Output:                                                                             #
#     Two Excel files:cross_validation_outcome_HA and cross_validation_outcome_NA       #
#     with each files containing two sheets shown below                                 #
#     - HA_recal_prec_f1_results:   Recall, precision, and F1-score for HA subtypes     #
#     - HA_accuracy:  Overall accuracy and 95% CI for HA                                #
#     - NA_recal_prec_f1_results:   Recall, precision, and F1-score for NA subtypes     #
#     - NA_accuracy:  Overall accuracy and 95% CI for NA                                #
#                                                                                       #
#########################################################################################

rm(list=ls())
gc()

library(dplyr)
library(gmodels)
library(randomForest)
library(nnet)
library(openxlsx)


#setwd("C:/Users/wang_/yunfei/other/paper_for_publication/Flu_subtype_characterization")





## ===========================================================================
##  HA subtype cross-validation
## ===========================================================================

data <- read.csv("HA_dat_4_var.csv")

set.seed(123)  # for reproducibility
iter<-1000
rec_result<-NULL
prec_result<-NULL
f1_score_result<-NULL
acc_result<-NA

for (i in 1:iter) {
  print(i)

  ## Split into training (80%) and test (20%) sets
  train_indices <- sample(1:nrow(data), 0.8 * nrow(data))
  train_data <- data[train_indices, ]
  test_data <- data[-train_indices, ]

  ## --- Prepare factor-encoded data for multinomial model ---
  df<-train_data
  df = df %>%
    mutate(H_Type = paste('H',HA_Type,sep = ""))%>%
    mutate(v45 = factor(Pos45))%>%
    mutate(v48 = factor(Pos48))%>%
    mutate(v56 = factor(Pos56))%>%
    mutate(v125 = factor(Pos125))
  
  selected_columns <- c("H_Type","v45", "v48", "v56", "v125")
  train_data <- df[selected_columns]
  
  df<-test_data
  df = df %>%
    mutate(H_Type = paste('H',HA_Type,sep = ""))%>%
    mutate(v45 = factor(Pos45))%>%
    mutate(v48 = factor(Pos48))%>%
    mutate(v56 = factor(Pos56))%>%
    mutate(v125 = factor(Pos125))
  
  selected_columns <- c("H_Type","v45", "v48", "v56", "v125")
  
  test_data <- df[selected_columns]

  ## Fit multinomial logistic regression model
  lr_model <- multinom(H_Type ~ v125+v56+v45+v48, data = train_data)

  ## Align factor levels between test and training sets
  test_data$v125 <- factor(test_data$v125, levels = levels(train_data$v125))
  test_data$v56 <- factor(test_data$v56, levels = levels(train_data$v56))
  test_data$v45 <- factor(test_data$v45, levels = levels(train_data$v45))
  test_data$v48 <- factor(test_data$v48, levels = levels(train_data$v48))

  ## Set unknown factor levels to NA
  new_levels <- levels(test_data$v125)[!levels(test_data$v125) %in% levels(train_data$v125)]
  test_data$v125[test_data$v125 %in% new_levels] <- NA
  new_levels <- levels(test_data$v56)[!levels(test_data$v56) %in% levels(train_data$v56)]
  test_data$v56[test_data$v56 %in% new_levels] <- NA
  new_levels <- levels(test_data$v45)[!levels(test_data$v45) %in% levels(train_data$v45)]
  test_data$v45[test_data$v45 %in% new_levels] <- NA
  new_levels <- levels(test_data$v48)[!levels(test_data$v48) %in% levels(train_data$v48)]
  test_data$v48[test_data$v48 %in% new_levels] <- NA

  ## Predict using the multinomial model
  predictions <- predict(lr_model, test_data)


  ## Compute accuracy
  accu1<-sum(predictions == test_data$H_Type,na.rm=TRUE)/length(predictions)


  ## Compute per-class recall, precision, and F1-score
  HA_Type<-test_data$H_Type
  Predicted_Type<-predictions
  data2<-cbind(HA_Type,Predicted_Type)
  dim(data2)
  table(HA_Type, Predicted_Type)
  x<-CrossTable(HA_Type, Predicted_Type)
  rec1<-diag(x$prop.row)
  prec1<-diag(x$prop.col)
  f1_score1<-2*rec1*prec1/(rec1+prec1)
  #acc1<-c(accu1,prec1)
  
  rec_result<-rbind(rec_result,rec1)
  prec_result<-rbind(prec_result,prec1)
  f1_score_result<-rbind(f1_score_result,f1_score1)
  acc_result<-c(acc_result,accu1)

}

## Summarise HA results
print('Rec')
HA_res1<-colMeans(rec_result)
HA_res1
print('Prec')
HA_res2<-colMeans(prec_result)
HA_res2
print('f1_score')
HA_res3<-colMeans(f1_score_result)
HA_res3
print('Accuracy')
HA_res4<-c(
  mean(acc_result[-1])-sqrt(var(acc_result[-1]))*1.96,
  mean(acc_result[-1]),
  mean(acc_result[-1])+sqrt(var(acc_result[-1]))*1.96
)
HA_res4
HA_results<-rbind(HA_res1, HA_res2, HA_res3)

# save the results to excel
wb <- createWorkbook()
addWorksheet(wb, "HA_recal_prec_f1_results")
writeData(wb, "HA_recal_prec_f1_results", HA_results)
addWorksheet(wb, "HA_accuracy")
writeData(wb, "HA_accuracy", HA_res4)
saveWorkbook(wb, "cross_validation_outcome_HA.xlsx", overwrite = TRUE)


## ===========================================================================
##  NA subtype cross-validation
## ===========================================================================

data <- read.csv("NA_dat_4_var.csv")

set.seed(123)  # for reproducibility
iter<-1000
rec_result1<-NULL
prec_result1<-NULL
f1_score_result1<-NULL
acc_result1<-NA

for (i in 1:iter) {
  print(i)

  ## Split into training (80%) and test (20%) sets
  train_indices <- sample(1:nrow(data), 0.8 * nrow(data))
  train_data <- data[train_indices, ]
  test_data <- data[-train_indices, ]

  ## --- Prepare factor-encoded data for multinomial model ---
  
  df<-train_data
  df = df %>%
    mutate(N_Type = paste('N',NA_Type,sep = ""))%>%
    mutate(v34 = factor(Pos34))%>%
    mutate(v45 = factor(Pos45))%>%
    mutate(v111 = factor(Pos111))%>%
    mutate(v409 = factor(Pos409))
  
  selected_columns <- c("N_Type","NA_Type","v34", "v45", "v111", "v409")
  train_data <- df[selected_columns]
  
  df<-test_data
  df = df %>%
    mutate(N_Type = paste('N',NA_Type,sep = ""))%>%
    mutate(v34 = factor(Pos34))%>%
    mutate(v45 = factor(Pos45))%>%
    mutate(v111 = factor(Pos111))%>%
    mutate(v409 = factor(Pos409))
  
  selected_columns <- c("N_Type","NA_Type","v34", "v45", "v111", "v409")
  
  test_data <- df[selected_columns]

  ## Fit multinomial logistic regression model
  lr_model <- multinom(N_Type ~ v34+v45+v111+v409, data = train_data)

  ## Align factor levels between test and training sets
  test_data$v409<- factor(test_data$v409, levels = levels(train_data$v409))
  test_data$v111<- factor(test_data$v111, levels = levels(train_data$v111))
  test_data$v45 <- factor(test_data$v45, levels = levels(train_data$v45))
  test_data$v34 <- factor(test_data$v34, levels = levels(test_data$v34))
  ## Set unknown factor levels to NA
  
  new_levels <- levels(test_data$v409)[!levels(test_data$v409) %in% levels(train_data$v409)]
  test_data$v409[test_data$v409%in% new_levels] <- NA
  new_levels <- levels(test_data$v111)[!levels(test_data$v111) %in% levels(train_data$v111)]
  test_data$v111[test_data$v111%in% new_levels] <- NA
  new_levels <- levels(test_data$v45)[!levels(test_data$v45) %in% levels(train_data$v45)]
  test_data$v45[test_data$v45 %in% new_levels] <- NA
  new_levels <- levels(test_data$v34)[!levels(test_data$v34) %in% levels(train_data$v34)]
  test_data$v34[test_data$v34 %in% new_levels] <- NA
  
  ## Predict using the multinomial model
  predictions <- predict(lr_model, test_data)
  
  
  
  

  ## Compute accuracy
  accu1<-sum(predictions == test_data$N_Type,na.rm = TRUE)/length(predictions)
  
  
  ## Compute per-class recall, precision, and F1-score
  NA_Type<-test_data$N_Type
  Predicted_Type<-predictions
  data2<-cbind(NA_Type,Predicted_Type)
  dim(data2)
  table(NA_Type, Predicted_Type)
  x<-CrossTable(NA_Type, Predicted_Type)
  rec1<-diag(x$prop.row)
  prec1<-diag(x$prop.col)
  f1_score1<-2*rec1*prec1/(rec1+prec1)
  #acc1<-c(accu1,prec1)
  
  rec_result1<-rbind(rec_result1,rec1)
  prec_result1<-rbind(prec_result1,prec1)
  f1_score_result1<-rbind(f1_score_result1,f1_score1)
  acc_result1<-c(acc_result1,accu1)


}

## Summarise NA results
print('Rec')
NA_res1<-colMeans(rec_result1)
NA_res1
print('Prec')
NA_res2<-colMeans(prec_result1)
NA_res2
print('f1_score')
NA_res3<-colMeans(f1_score_result1)
NA_res3
print('Accuracy')
NA_res4<-c(
  mean(acc_result1[-1])-sqrt(var(acc_result1[-1]))*1.96,
  mean(acc_result1[-1]),
  mean(acc_result1[-1])+sqrt(var(acc_result1[-1]))*1.96
)
NA_res4


NA_results<-rbind(NA_res1, NA_res2, NA_res3)

# save the results to excel
wb <- createWorkbook()
addWorksheet(wb, "NA_recal_prec_f1_results")
writeData(wb, "NA_recal_prec_f1_results", NA_results)
addWorksheet(wb, "NA_accuracy")
writeData(wb, "NA_accuracy", NA_res4)
saveWorkbook(wb, "cross_validation_outcome_NA.xlsx", overwrite = TRUE)
