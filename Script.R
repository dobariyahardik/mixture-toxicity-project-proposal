library(knitr)

library(ggforce)
library(readr)
library(ggplot2)
library(grid)
library(vcd)
library(plotly)
library(synergyfinder)
library(readr)



mathew_O <- read_csv("mathew.O.csv")
View(mathew_O)



## -----------------------------------------------------------------------------
res <- ReshapeData(
  data = mathew_O,
  data_type = "viability",
  impute = TRUE,
  impute_method = NULL,
  noise = TRUE,
  seed = 1)

## -----------------------------------------------------------------------------
str(res)

## ----message=FALSE, warning=FALSE---------------------------------------------
res <- CalculateSynergy(
  data = res,
  method = c("ZIP", "HSA", "Bliss", "Loewe"),
  Emin = NA,
  Emax = NA,
  correct_baseline = "non")

## -----------------------------------------------------------------------------
res$drug_pairs
str(res$synergy_scores)



## ----message=FALSE, warning=FALSE---------------------------------------------
res <- CalculateSensitivity(
  data = res,
  correct_baseline = "non")

## -----------------------------------------------------------------------------
sensitive_columns <- c(
  "block_id", "drug1", "drug2",
  "ic50_1", "ic50_2",
  "ri_1", "ri_2",
  "css1_ic502", "css2_ic501", "css")
res$drug_pairs[, sensitive_columns]

##--EMIN =NA ,Emax=NA   this is for other then ll4 loglogistic regression

for (i in c(1, 2)){
  PlotDoseResponseCurve(
    data = res,
    plot_block = 2,
    drug_index = i,
    plot_new = FALSE,
    record_plot = FALSE,) }


PlotDoseResponseCurve(
  data =res,
  plot_block = 1,
  drug_index = 1,
  adjusted = TRUE,
  Emin = NA,
  Emax = NA,
  point_color = "#C24B40",
  curve_color = "black",
  text_size_scale = 1,
  plot_title = NULL,
  plot_subtitle = NULL,
  plot_setting = list(cex.lab = 1 * text_size_scale, mgp = c(2, 0.5, 0), font.main = 2,
                      font.lab = 3, cex.main = 14/12 * text_size_scale, bty = "l", lwd = 1.5),
  plot_new = FALSE,
  record_plot = FALSE )


##--

Plot2DrugHeatmap(
    data = res,
    plot_block = 1,
    drugs = c(1, 2),
    plot_value = "response",
    dynamic = FALSE,
    summary_statistic = c("mean",  "median")  )

##--

Plot2DrugHeatmap(
    data = res,
    plot_block = 1,
    drugs = c(1, 2),
    plot_value = "ZIP_synergy",
    dynamic = FALSE,
    summary_statistic = c( "quantile_25", "quantile_75")   )
##--

Plot2DrugContour(
    data = res,
    plot_block = 1,
    drugs = c(1, 2),
    plot_value = "response",
    dynamic = FALSE,
    summary_statistic = c("mean", "median")   )
##--

Plot2DrugContour(
    data = res,
    plot_block = 1,
    drugs = c(1, 2),
    plot_value = "ZIP_synergy",
    dynamic = FALSE,
    summary_statistic = c("quantile_25", "quantile_75")   )

##---

  Plot2DrugSurface(
    data = res,
    plot_block = 1,
    drugs = c(1, 2),
    plot_value = "response",
    dynamic = FALSE,
    summary_statistic = c("mean", "quantile_25", "median", "quantile_75")  )

##---    
  
  Plot2DrugSurface(
    data = res,
    plot_block = 1,
    drugs = c(1, 2),
    plot_value = "ZIP_synergy",
    dynamic = FALSE,
    summary_statistic = c("mean", "quantile_25", "median", "quantile_75")  )

##--
  
for (v in c("response", "ZIP_synergy")) {
  Plot2DrugSurface(
    data = res,
    plot_block = 1,
    drugs = c(1, 2),
    plot_value = v,
    dynamic = TRUE,
    summary_statistic = c("mean", "quantile_25", "median", "quantile_75") )}
  
##-----

  PlotDoseResponse(
    data = res,
    block_ids = c(1, 2),
    drugs = c(1,2),
    save_file = TRUE,
    file_type = "png"  )

###--

PlotSynergy(
    data = res,
    type = "2D",
    method = "ZIP",
    block_ids = c(1, 2),
    drugs = c(1,2),
    save_file = TRUE,
    file_type = "png"  )




# Block1: ispinesib (drug1) 9.7656 nM + ibrutinib (drug2) 50 nM

PlotBarometer(
  data = res,
  plot_block = 1,
  plot_concs = c(9.7656, 50), 
  needle_text_offset = 2.5 )

##--

PlotBarometer(
  data = res, 
  plot_block = 2, 
  plot_concs = c(625, 12.5),
  needle_text_offset = -2.5 )

##--

PlotMultiDrugBar(
  data = res,
  plot_block = 1,
  plot_value = c("response", "ZIP_synergy", "Loewe_synergy", "HSA_synergy", "Bliss_synergy"),
  sort_by = "response",
  highlight_row = c(9.7656, 50),
  highlight_label_size = 8 )

##--

PlotSensitivitySynergy(
  data = res,
  plot_synergy = "ZIP",
  show_labels = TRUE,
  dynamic = FALSE )

##--

PlotBarometer(
  data = res,
  plot_block = 1,
    plot_concs = c(625,0.000)  )







##******************************************************************************
##*******************************************************************************

library(ggplot2)
library(ggforce)
library(grid)
library(vcd)
library(synergyfinder)
library(readr)
library(naniar)
library(conflicted)
library(Hmisc)
library(lattice)
library(survival)
library(Formula)
sessionInfo()###check installed package version

library(readr)
NCATS <- read_csv("NCATS.csv")
#NCATS_screening_data
#NCATS = NCATS_screening_data

## -----------------------------------------------------------------------------
#res <- ReshapeData(   data = NCATS,  data_type = "viability",  impute = TRUE,
 # impute_method = NULL,noise = TRUE, seed = 1 )

res <- ReshapeData(
  data =NCATS,
  data_type = "inhibition",
  impute = TRUE,
  impute_method = NULL,
  noise = TRUE,
  iteration = 10, # Number of iterations for bootstrapping
  seed = 1 )


res1 <- ReshapeData(
  data =NCATS,
  data_type = "viability",
  impute = TRUE,
  impute_method = NULL,
  noise = TRUE,
  iteration = 10, # Number of iterations for bootstrapping
  seed = 1 )


## -----------------------------------------------------------------------------
str(res1)
str(res)

## ----message=FALSE, warning=FALSE---------------------------------------------
res <- CalculateSynergy(
  data = res,
  method = c("ZIP", "HSA", "Bliss", "Loewe"),
  Emin = NA,
  Emax = NA,
  correct_baseline = "non")

## -----------------------------------------------------------------------------
res$drug_pairs
str(res$synergy_scores)

## ----message=FALSE, warning=FALSE---------------------------------------------
res <- CalculateSensitivity(
  data = res,
  correct_baseline = "non" )


## -----------------------------------------------------------------------------

sensitive_columns <- c(
  "block_id", "drug1", "drug2", "drug3",
  "ic50_1", "ic50_2", "ic50_3", 
  "ri_1", "ri_2", "ri_3", 
  "css1_ic502", "css2_ic501","css1_ic503", "css3_ic502", "css2_ic503",
  "css3_ic502", "css")
res$drug_pairs[, sensitive_columns]

##------
summary(res$synergy_scores)


###DOSE RESPONSE COURVE  run three time to generate three curve curve
for (i in c( 1,2,3)){
  PlotDoseResponseCurve(
    data = res,
    plot_block = 1,
    drug_index = i,
    plot_new = FALSE,
    record_plot = FALSE )}

###dose response curve in 3D FOR multiple pesticide

PlotMultiDrugSurface(
  data = res,
  plot_block = 1,
  plot_value = "response",
  summary_statistic = NULL,
  distance_method = "mahalanobis",
  show_data_points = FALSE,plot_title = "drc" ,text_size_scale = NULL,camera_width = NULL,camera_height = NULL,camera_scale = 1)




##-----------  

  PlotMultiDrugSurface(
    data = res,
    plot_block = 1,
    plot_value = "ZIP_synergy",
    summary_statistic = NULL,
    distance_method = "mahalanobis",
    show_data_points = FALSE  )
 
##----------  

  PlotMultiDrugSurface(
    data = res,
    plot_block = 1,
    plot_value = "HSA_synergy",
    summary_statistic = NULL,
    distance_method = "mahalanobis",
    show_data_points = TRUE  )

##------------

  PlotMultiDrugSurface(
    data = res,
    plot_block = 1,
    plot_value = "Bliss_synergy",
    summary_statistic = NULL,
    distance_method = "mahalanobis",
    show_data_points = TRUE  )

##-----  
  
  PlotMultiDrugSurface(
    data = res,
    plot_block = 1,
    plot_value = "Loewe_synergy",
    summary_statistic = NULL,
    distance_method = "mahalanobis",
    show_data_points = TRUE  )  

    
##-- Block1

PlotBarometer(
  data = res,
  plot_block = 1,
  plot_concs = c(0.60000000,0.075000000,0), 
  needle_text_offset = -2.5 )



##-- Block2:


PlotBarometer(
  data = res, 
  plot_block = 2, 
  plot_concs = c(0.002,0.07,0.039),
  needle_text_offset = -2.5 )


##--plot multi drug bar
PlotMultiDrugBar(
  data = res,
  plot_block = 1,
  plot_value = c("response", "ZIP_synergy", "Loewe_synergy", "HSA_synergy", "Bliss_synergy"),
  sort_by = "response",
  highlight_row = c(),
  highlight_label_size = 8 )


##--

PlotSensitivitySynergy(
  data = res,
  plot_synergy = "ZIP",
  show_labels = TRUE,
  dynamic = FALSE )

PlotSensitivitySynergy(
  data = res,
  plot_synergy = "HSA",
  show_labels = TRUE,
  dynamic = FALSE )

PlotSensitivitySynergy(
  data = res,
  plot_synergy = "Bliss",
  show_labels = TRUE,
  dynamic = FALSE )

PlotSensitivitySynergy(
  data = res,
  plot_synergy = "",
  show_labels = TRUE,
  dynamic = FALSE )




#BASE LINE CORRECTION 


####A character value. It indicates the method used for baseline correction. Available values are:
    #non  :No baseline correction.
    #part :Adjust only the negative values in the matrix.
    #all  :Adjust all values in the matrix.

data("mathews_screening_data")
data <- ReshapeData(mathews_screening_data)
response <- data$response[data$response$block_id == 1, ]
adjusted <- CorrectBaseLine(response, method = "all")

