# Machine learning workflows

``` r

library(CellTFusion)
#> Warning: replacing previous import 'S4Arrays::makeNindexFromArrayViewport' by
#> 'DelayedArray::makeNindexFromArrayViewport' when loading 'HDF5Array'
#> Warning: replacing previous import 'S4Arrays::makeNindexFromArrayViewport' by
#> 'DelayedArray::makeNindexFromArrayViewport' when loading 'SummarizedExperiment'
#> 
```

`CellTFusion` cell group scores can be used as features to predict
clinical outcomes with the
[`pipeML`](https://github.com/VeraPancaldiLab/pipeML) package, which is
installed together with `CellTFusion` (version 0.0.3 or later).

The features of the models are the cell group scores. Cell groups are
learned from the data (TF modules, correlations with the deconvolution
features, CCA weights), so they must be learned **within each
cross-validation fold**: learning them on all the training samples
before cross-validation would let the validation samples of each fold
influence the features and overestimate performance.
[`pipeML::prepare_celltfusion_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_celltfusion_folds.html)
does this: in each fold,
[`CellTFusion()`](https://verapancaldilab.github.io/CellTFusion/reference/CellTFusion.md)
is run on the training samples only, and the validation samples are
scored on the resulting cell groups with
[`compute.test.set()`](https://verapancaldilab.github.io/CellTFusion/reference/compute.test.set.md).
The final model uses the cell groups learned on all the training
samples, and
[`pipeML::compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.html)
scores new samples on these same cell groups. The latent factors are a
downstream characterization and are not used as features
([`project_factors()`](https://verapancaldilab.github.io/CellTFusion/reference/project_factors.md)
projects the cell group scores of new samples onto them when needed).

## **Input data**

Split the example data into a training and a test set. The deconvolution
is computed once for all the samples: it is computed independently for
each sample, so this does not leak information between samples.

``` r

raw.counts <- CellTFusion::raw.counts.tuto
traitdata  <- CellTFusion::traitdata.tuto

deconv <- multideconv::compute.deconvolution(
  raw.counts,
  methods    = c("Quantiseq", "Epidish"),
  normalized = TRUE,
  return     = FALSE
)

set.seed(123)
index <- caret::createDataPartition(traitdata$Best.Confirmed.Overall.Response, p = 0.8, list = FALSE)[, 1]

raw.counts_train <- raw.counts[, index]
traitdata_train  <- traitdata[index, ]
deconv_train     <- deconv[index, ]

traitdata_test   <- traitdata[-index, ]
deconv_test      <- deconv[-index, ]
```

## **Training**

The features given to
[`pipeML::train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.html)
are the **raw** deconvolution of the training samples (samples x
deconvolution features, output of `compute.deconvolution()`).
[`pipeML::prepare_celltfusion_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_celltfusion_folds.html)
is given to `custom_features`, with:

- `raw_counts` — count matrix (genes x samples) of the training samples,
  with the sample names (row names of the deconvolution) as column
  names. It is used to compute the TF and pathway activities in each
  fold.
- any other
  [`CellTFusion()`](https://verapancaldilab.github.io/CellTFusion/reference/CellTFusion.md)
  argument, e.g. `TF.collection`, `min_module_size` or `corr` (`deconv`,
  `batch`, `dt`, `tfs` and `pathways` are given by `pipeML` or computed
  in each fold). Arguments given in `tunable`
  (e.g. `tunable = list(corr = c(0.6, 0.7))`) are tuned with the
  hyperparameters of the models.

``` r

ml_res <- pipeML::train_models(
  features_train  = deconv_train,
  task_type       = "classification",
  target_var      = traitdata_train$Best.Confirmed.Overall.Response,
  positive_class  = "PD",
  k_folds         = 5,
  n_rep           = 5,
  custom_features = pipeML::prepare_celltfusion_folds(raw_counts    = raw.counts_train,
                                                      TF.collection = "CollecTRI")
)
```

The final model is trained on the cell group scores of all the training
samples (cell groups learned on all of them). The corresponding
[`CellTFusion()`](https://verapancaldilab.github.io/CellTFusion/reference/CellTFusion.md)
result is in `ml_res$Custom_output$celltfusion`, and the cell group
scores of the training samples in `ml_res$Custom_output$features`. The
latent factors are not computed in `pipeML` (`compute_factors = FALSE`);
to characterize the cell groups of the final model, run
[`compute.latent_factors()`](https://verapancaldilab.github.io/CellTFusion/reference/compute.latent_factors.md)
and
[`compute_cells_niches()`](https://verapancaldilab.github.io/CellTFusion/reference/compute_cells_niches.md)
on them (see [Cell groups and latent
factors](https://verapancaldilab.github.io/CellTFusion/articles/a2_cell_groups.md)).

## **Prediction on an independent cohort**

[`pipeML::compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.html)
takes the **raw** deconvolution of the test samples: the model stores
the cell groups learned on the training samples and scores the test
samples on them with
[`compute.test.set()`](https://verapancaldilab.github.io/CellTFusion/reference/compute.test.set.md)
before predicting them.

``` r

pred <- pipeML::compute_prediction(
  ml_res,
  deconv_test,
  target_var = traitdata_test$Best.Confirmed.Overall.Response
)

pred$Performance
```

The cell group scores of new samples can also be computed directly,
e.g. to project them onto latent factors with
[`project_factors()`](https://verapancaldilab.github.io/CellTFusion/reference/project_factors.md):

``` r

final <- ml_res$Custom_output$celltfusion
features_test <- compute.test.set(final$Processed_deconvolution, final$Cell_groups, deconv_test = deconv_test)
```

## **Survival outcomes**

The same function is used for survival models, with the follow-up time
and event of each sample (the tutorial `traitdata` includes the overall
survival: `os` and `censOS`):

``` r

surv_res <- pipeML::train_models(
  features_train  = deconv_train,
  task_type       = "survival",
  time_var        = traitdata_train$os,
  event_var       = traitdata_train$censOS,
  k_folds         = 5,
  n_rep           = 5,
  custom_features = pipeML::prepare_celltfusion_folds(raw_counts = raw.counts_train)
)

surv_pred <- pipeML::compute_prediction(
  surv_res,
  deconv_test,
  time_var  = traitdata_test$os,
  event_var = traitdata_test$censOS
)

surv_pred$Performance
```

## **Multi-cohort data**

For samples from several cohorts, give the cohort of each training
sample in `batch_var` of
[`pipeML::train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.html)
(in the same order as the rows of `features_train`). It is passed as
`batch` to
[`CellTFusion()`](https://verapancaldilab.github.io/CellTFusion/reference/CellTFusion.md)
in each fold, which then corrects for cohort (see [Multi-cohort
analysis](https://verapancaldilab.github.io/CellTFusion/articles/a6_batch_analysis.md)),
and the validation samples of each cohort are scored separately,
z-scored on their own means and SDs. A cohort with fewer than 10
validation samples in a fold gives a warning, as its scores are then
based on few samples. With the default `inner_cv = "kfold"`, the folds
are stratified by cohort and outcome, so every fold validates part of
each cohort; `inner_cv = "leave_one_cohort_out"` validates whole cohorts
instead:

``` r

ml_res <- pipeML::train_models(
  features_train  = deconv_train,
  task_type       = "classification",
  target_var      = coldata_train$Response,
  positive_class  = "R",
  batch_var       = coldata_train$Cohort,
  inner_cv        = "leave_one_cohort_out",
  custom_features = pipeML::prepare_celltfusion_folds(raw_counts = raw.counts_train)
)
```

For a model trained with `batch_var`, the test samples given to one call
of
[`pipeML::compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.html)
are scored together, z-scored on their own means and SDs: predict each
new cohort in its own call, with enough samples (a warning is given with
fewer than 10, and a single sample cannot be scored this way, as all its
scores would be 0).

**Note:**
[`CellTFusion()`](https://verapancaldilab.github.io/CellTFusion/reference/CellTFusion.md)
is run in every fold. To compute the folds in parallel, set a `future`
plan before training,
e.g. `future::plan(future::multisession, workers = 4)` (`CellTFusion`
must be installed for the parallel workers). See the [pipeML
documentation](https://verapancaldilab.github.io/pipeML/) for the other
options (models, stacking, scaling, feature selection, baselines, SHAP
values).
