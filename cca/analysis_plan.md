# Supplementary CCA analysis plan

Date: 30 October 2026. This is a new retrospective analysis of datasets whose PCA transport results have already been inspected. It does not constitute independent confirmation or alter the original v27/v31 frozen verdicts. This file was written before computing the new CCA outcomes.

## Cohorts and reproduction

Use the exact saved v27 Achilles model and reporter locks (401 models, 17 lineages, 8870 genes), and v31 model, source-gene and drug locks (286 models, 12 lineages, 16137 genes, 277 drugs). Verify available raw-file hashes. Reproduce rank-32 PCA plus OLS in both directions with the original random seeds, missing-value convention and pooled entrywise R squared. Record discrepancies before interpretation.

## Association analysis

For each outer leave-one-lineage-out fold, estimate feature means and SDs on training models, mean-impute missing entries, fit separate rank-32 randomized PCAs, and fit ordinary CCA by full covariance whitening and SVD on the training PC scores. Use the training canonical weights without refitting or changing their relative sign in the held-out lineage. The leading canonical mode is the sole inferential association endpoint in each assay pair. Define its cross-validated association as the sum of within-held-out-lineage centered score cross-products divided by the square root of the corresponding sums of squares. Thus between-lineage or between-fold mean differences alone cannot create the endpoint. Report modes 2 to 4 descriptively, with no mode-specific significance claims.

Generate 999 deterministic permutations of target model identities within each lineage. A permutation is drawn once across the entire model universe and used consistently in all outer folds, for both training and held-out target rows. Refit CCA under each permutation. Training-only PCA bases can be reused because permutation within whole lineages leaves every training sample set and within-assay covariance unchanged. One-sided p=(1+number(null>=observed))/1000. Holm-adjust the two leading-mode tests, one for Achilles and one for GDSC2. This tests model-specific correspondence conditional on lineage; it differs from the historical frozen training-pair null.

## Prediction analysis

Keep 32 target PCs for directional full-profile reconstruction. Compare original source-32 OLS; a leading-source-PC OLS model selected from ranks {0,1,2,4,8,16,32}; and CCA-source-score regression with k in {0,1,2,4,8,16,32}. Rank 0 is the training-mean predictor. For CCA, shrink each PC covariance as (1-alpha)S+alpha trace(S)I/32, with alpha in {0,0.1,0.5,0.9}; use the same alpha on both sides. Fit OLS from retained source canonical scores to all 32 target PC scores, including an intercept. Choose rank and shrinkage using four-fold GroupKFold on the outer training lineages. Refit standardization, missing-value handling, PCA, CCA and regression inside each inner split. Choose by pooled inner target-score squared error; ties within numerical tolerance prefer fewer dimensions and then smaller shrinkage. Evaluate each outer test lineage once. Fit and select independently in each direction. Predictive comparisons are descriptive; no p-values for post-selection prediction differences.

## Dimensionality and implementation controls

At fixed outer target rank four, compare leading-source-rank-four OLS, source-rank-32 OLS, and four unregularized source canonical variates learned against the four target PCs. Verify the algebraic equivalence of the last two predictions up to numerical precision. This tests the meaning of the PCA-coordinate dimension count, not a new biological hypothesis. Check exact-CCA whitening covariances and the equivalence between all-32 canonical-score OLS and original OLS. For CCA rank selection, retaining all source modes is an invertible reparameterization, not a distinct predictive model.

## Missingness and reporting

Preserve the frozen primary preprocessing and all-entry score for reproducibility. Because mean-imputed held-out entries are not observations, also report observed-entry-only full-profile R squared and normalized squared error for every predictive model. Record target missing fractions. This sensitivity uses the same predictions and does not refit on held-out values. CCA association pertains to the mean-imputed assay representation, especially for the incomplete drug matrix.

Report raw signed R squared and normalized squared error SSE/SST=1-R squared, with exactly the original pooled scalar-mean denominator. Do not clip negative scores. Preserve original figures and add a new CCA figure, fold-level results and reproducible code. Interpret CCA association as symmetric shared structure and prediction as directional, representation-dependent recovery. Never equate the number of leading source PCs needed with an intrinsic minimum predictive dimension.
