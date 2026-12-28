# Lasso and ridge regression on the riboflavin data

This is my project in the course High Dimensional Data Analysis at Lund University, autumn 2026.

## What the project is about

The riboflavin data has 71 observations and 4088 predictors. Each observation is one sample of the bacterium Bacillus subtilis. The response is how fast the sample produced riboflavin (on a log scale). The predictors are how active each of its 4088 genes was (also on a log scale).

With more predictors than observations, ordinary least squares does not work. The lasso and ridge regression are two methods that can still be used. The project asks two questions.

1. Which of the two methods predicts better on this data?
2. Which genes does the lasso select, and how stable is that selection when the data is split in different ways?

## What the script does

The whole analysis is in `Lasso & Ridge code.R`.

1. It loads the data and looks at the response and at how strongly the genes are correlated with each other.
2. It does cross-validation with a function written for the project, `cross_validate`. glmnet makes 100 candidate values for lambda. Each fold is held out once, the model is fitted on the other folds, and the held-out fold is predicted. The lambda with the lowest cross-validation error is chosen. The function also saves the predictions and the genes the lasso selected in each fit.
3. It runs 5-fold cross-validation 50 times with new random splits, and leave-one-out cross-validation once. The lasso and ridge always get the same folds.
4. It compares the two methods with the squared error of the predictions. It reports the average score of each method, the score difference (lasso minus ridge) and the standard error of the difference.
5. It counts in how many of the lasso fits each gene was selected. This gives every gene a share between 0 and 1.

## Results

A lower score is better.

| Cross-validation | Lasso | Ridge | Difference | Standard error |
|---|---|---|---|---|
| 5-fold, average of 50 repeats | 0.2276 | 0.2669 | -0.0393 | 0.0279 |
| Leave-one-out | 0.1905 | 0.2559 | -0.0654 | 0.0231 |

The lasso had the lower score in 47 of the 50 repeats of the 5-fold cross-validation. The difference changed with the split, from -0.106 to 0.031.

| Number of genes the lasso selected | 5-fold (250 fits) | Leave-one-out (71 fits) |
|---|---|---|
| At least once | 471 | 97 |
| In at least half of the fits | 19 | 41 |
| In all of the fits | 0 | 12 |

On average a fit selected about 38 genes in the 5-fold cross-validation and about 40 in leave-one-out. So which genes the lasso selects depends a lot on which observations the model is fitted on.

## How to run it

1. Install the R packages `glmnet` and `gridExtra`.
2. Get the file `riboflavin.RData`. The data comes with the R package `hdi` (version 0.1-10), in the data folder of the package. Put the file in a folder on your computer.
3. Change the path in `setwd()` at the top of the script to that folder.
4. Run the script from top to bottom. It takes about a minute.

The script sets a seed with `set.seed(2910)`, so the results are the same every time.

## Where things come from

* The data was provided by DSM (Switzerland) and was used by Bühlmann, Kalisch and Meier (2014).
* The function `prediction_scores` is from lab 4 of the course and was written by the course teacher.
* The methods follow the course books by Hastie, Tibshirani and Wainwright (2015) and Lederer (2022).

## References

Bühlmann, P., Kalisch, M., & Meier, L. (2014). High-dimensional statistics with a view toward applications in biology. *Annual Review of Statistics and Its Application, 1*, 255-278.

Hastie, T., Tibshirani, R., & Wainwright, M. (2015). *Statistical learning with sparsity: The lasso and generalizations*. CRC Press.

Lederer, J. (2022). *Fundamentals of high-dimensional statistics: With exercises and R labs*. Springer.
