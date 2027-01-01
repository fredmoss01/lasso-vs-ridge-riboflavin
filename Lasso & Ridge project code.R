# High Dimensional Data analysis project
# Frederik Nielsen
# HT2026

# Draws tables as pictures
library(gridExtra)

# Package for Lasso and Ridge regression
library(glmnet)

# Set WD
setwd("C:/Users/fredm/Desktop/High Dimensional Data Analysis/Project")

# The riboflavin data for the project
load("riboflavin.RData")

# Set set so we get repeatable results
set.seed(2910)


# Look at the data before fitting anything.

# Each observation in the data is measurements on a bacterium called Bacillus subtilis, which produces riboflavin.
# Each of the 71 observations is one sample of the bacterium.

# The response variable is how fast it produced riboflavin (on a log scale).
# The predictors in the dataset is how active each of its 4088 genes was (also on a log scale).

# Response variable - the log riboflavin production rate
y <- riboflavin$y

# The predictors - the log expression of the genes
X <- riboflavin$x

# Number of rows  and columns of X
dim_x <- dim(X)

# 71 rows (observations) & 4088 (# of genes) columns -> p > n
dim_x

# Number of values in y
length_y <- length(y)

# 71 values in y
length_y

###########
# What does the the response variable look like. What it does and why
# Before we try to predict y, we look at which values it takes. 
# All the prediction errors later are measured on the same scale as y, so you need to know what that scale looks like. 
# This also goes into the data section of the report as the first look at the response
###########

# Smallest, largest and middle values of y
summary(y)

# Picture of how the values of y are spread
# Most observations lie between -8.5 and -5.5. 
# Three observations lie far to the left of the rest, between -10 and -9.5
hist(y, main = "Response", xlab = "Log riboflavin production rate")



###########
# Lasso does not handle strongly correlated predictors ver well according to the sparsity book.
# We therefore check how strongly the genes are related to each other.
# We should expect that groups of genes will be correlated in data like this

# Correlation between every pair of genes

gene_cor <- cor(X)


# A gene's correlation with itself is not of interest, so we set the diagonal of the correlation matrix to 0

diag(gene_cor) <- 0

# Looking at each genes strongest correlation with another gene
# This has two parts. abs(C) removes the minus signs, because a correlation of -0.9 is just as strong as 0.9. 
# apply(..., 2, "max") goes through the table column by column (the 2 means columns) 
# and takes the largest number in each column.

max_gene_cor <- apply(abs(gene_cor), 2, "max")


summary(max_gene_cor)
hist(max_gene_cor)



# Summary table of the response and the gene correlations
summary_table <- rbind(
  "Response" = round(summary(y), 3),
  "Largest correlation of a gene" = round(summary(max_gene_cor), 3))
summary_table

# Draw the table as a picture on a new page
plot.new()
grid.table(summary_table)




######################################################################

# Cross-validation function
# It does the whole cross-validation for one method.
# fold says which fold each observation is in.
# alpha = 1 is the lasso and alpha = 0 is ridge.


# We could have used cv.glmnet and set the number of folds with nfolds.
# nfolds = 5 gives 5-fold and nfolds = n gives leave-one-out.
# It finds the best lambda and its cross-validation error.
# But by default it does not give us the prediction for each observation,
# which we need for the standard error of the score difference.
# It also does not give us the genes the lasso selected in each fit,
# which we need to count how often each gene is selected.
# This function does the same cross-validation, but it also saves the predictions and the selected genes.


cross_validate <- function(fold, alpha) {
  
  # The 100 candidate lambda values, made by glmnet
  lambdas <- glmnet(X, y, alpha = alpha)$lambda
  
  # Empty table for the predictions, one row per observation and one column per lambda
  y_hat_all <- matrix(0, nrow = n, ncol = length(lambdas))
  
  # Empty list for the fits, one per fold
  fits <- list()
  
  # THE LOOP STARTS HERE. Each fold is held out once
  for (k in 1:max(fold)) {
    
    # Fold k is held out, all other observations are used to fit the model
    test_rows <- which(fold == k)
    train_rows <- which(fold != k)
    
    # The held-out observations, kept as a table because predict needs a table
    X_test <- matrix(X[test_rows,], nrow = length(test_rows))
    
    # Fit the model with every candidate lambda
    fits[[k]] <- glmnet(X[train_rows,], y[train_rows], alpha = alpha, lambda = lambdas)
    
    # Predict the held-out fold with every candidate lambda
    y_hat_all[test_rows,] <- predict(fits[[k]], newx = X_test)
  }
  
  
  # Average squared error for each lambda
  cv_errors <- colMeans((y - y_hat_all)^2)
  
  # Position of the lambda with the lowest error
  best <- which.min(cv_errors)
  
  # Genes with a non-zero coefficient at the best lambda, for each fit
  selected_genes <- list()
  for (k in 1:max(fold)) {
    selected_genes[[k]] <- which(fits[[k]]$beta[, best] != 0)
  }
  
  # Hand back the best lambda, the predictions at the best lambda and the selected genes
  list(best_lambda = lambdas[best], y_hat = y_hat_all[, best], selected_genes = selected_genes)
}


#########################################################################

# Number of observations
n <- length(y)

#########################################################################

# In each cross-validation, every observation gets two predictions, one from the lasso and one from ridge.

# Think of each prediction as a shot at a target. 
# For every observation we measure how far the lasso missed and how far ridge missed. 
# The miss is the real value minus the prediction, squared. 
# The lab calls this the score of that observation. A small score is good.

# Two things are then worked out

# (1) The average score of a method. The average miss over the 71 observations. 
# This says how well that method predicts.

# (2) The score difference. For each observation, the lasso's score minus ridge's score. 
# Then the average of those 71 differences. If it is below zero, the lasso missed by less on average.

# The differences are taken observation by observation, because both methods are tested on the same 71 observations. 
# An observation that is hard to predict is hard for both methods. 
# Comparing them on the same observation takes that out.


#####   Finn's score function from lab 4

# Scores, score differences and their standard errors 

# Score_A    = The average of the 71 scores of method A.
# score_Diff = The average of the 71 differences.
# sigma_A    = The standard error of the average.
# sigma_Diff = The standard error of the average difference.

prediction_scores <- function(y_hat_A, y_hat_ref, y) {
  n <- length(y)
  scores_A <- (y - y_hat_A)^2
  scores_Ref <- (y - y_hat_ref)^2
  scores_Diff <- scores_A - scores_Ref
  score_A <- mean(scores_A)
  score_A_sigma <- sd(scores_A)/sqrt(n)
  score_Diff <- mean(scores_Diff)
  score_Diff_sigma <- sd(scores_Diff)/sqrt(n)
  data.frame(
    Score_A = score_A, Score_Diff = score_Diff,
    sigma_A = score_A_sigma,
    sigma_Diff = score_Diff_sigma)
}




################################################################################

# Repeat the 5-fold round with new random splits


# One random split into folds gives one result. A different split gives different numbers.

# So we do the whole round again and again, each time with a new random split, 
# and store the scores from every round. 
# Then we can see how much the result moves just because of how the observations happened to be split.



# Number of times the 5-fold round is repeated
n_repeats <- 50


### Empty places for the results of all repeats

# An empty start for the table of results. NULL means "nothing yet"
results_5fold <- NULL


# An empty list for the selected genes of all the fits.

selected_genes_5fold <- list()

###

# Each repeat uses a new random split into folds
for (r in 1:n_repeats) {
  
  # Fold numbers 1 to 5 in random order, one per observation
  # We assign randomly which fold each observation gets put into using the sample function
  fold <- sample(rep(1:5, c(15, 14, 14, 14, 14)))
  
  
  # One 5-fold for the lasso and one for ridge, with the same folds
  cv_lasso <- cross_validate(fold, alpha = 1)
  cv_ridge <- cross_validate(fold, alpha = 0)
  
  # Predictions at the best lambda of this repeat
  y_hat_lasso <- cv_lasso$y_hat
  y_hat_ridge <- cv_ridge$y_hat
  
  # Says in which place of the list the selected genes go. 
  # Repeat 1 uses places 1 to 5, repeat 2 uses places 6 to 10, and so on. 
  # For example, in repeat 2 and fold 3 the place is (2 minus 1) times 5 plus 3, which is 8. 
  # After 50 repeats the list has 250 places, one per fit.
  for (k in 1:5) {
    selected_genes_5fold[[(r - 1) * 5 + k]] <- cv_lasso$selected_genes[[k]]
  }
  
  # Scores of this repeat, same as earlier (lab 4 code)
  # Lasso score, and the difference lasso minus ridge
  scores_lasso <- prediction_scores(y_hat_A = y_hat_lasso, y_hat_ref = y_hat_ridge, y)
  # Ridge score
  scores_ridge <- prediction_scores(y_hat_A = y_hat_ridge, y_hat_ref = y_hat_lasso, y)
  
  
  # Add one row with the results of this repeat
  results_5fold <- rbind(results_5fold, data.frame(
    repeat_nr = r,
    lasso = scores_lasso$Score_A,
    ridge = scores_ridge$Score_A,
    diff = scores_lasso$Score_Diff,
    sigma_diff = scores_lasso$sigma_Diff))
}


###############################################################################

# Read the results of the repeats

# results_5fold now has one row per repeat. Each row is one full round of 5-fold with its own random split. 
# We sum the rows up in three ways. The average over the repeats, how far the difference moves between repeats, 
# and how often the lasso comes out ahead.





# Average of each column over the repeats
colMeans(results_5fold[, -1])
# Smallest and largest score difference over the repeats
range(results_5fold$diff)
# Number of repeats where the lasso has the lower score
sum(results_5fold$diff < 0)


################################################################################

# Leave-one-out cross-validation

# Leave-one-out is cross-validation where every fold has exactly one observation 
# (where the number of folds equals the number of observations). 
# So there are 71 rounds. In each round we train on 70 observations and predict the one that was left out. 
# This is the scheme the professor suggested for a data set this small.

# Every observation is its own fold, so the fold numbers are 1 to 71
fold_loo <- 1:n

# Leave-one-out cross-validation for each method
cv_lasso_loo <- cross_validate(fold_loo, alpha = 1)
cv_ridge_loo <- cross_validate(fold_loo, alpha = 0)

# Best lambda for each method
cv_lasso_loo$best_lambda
cv_ridge_loo$best_lambda

# Predictions at the best lambda, one per observation
y_hat_lasso_loo <- cv_lasso_loo$y_hat
y_hat_ridge_loo <- cv_ridge_loo$y_hat

# Genes the lasso selected in each of the 71 fits
selected_genes_loo <- cv_lasso_loo$selected_genes


# Scores for leave-one-out
scores_lasso_loo <- prediction_scores(y_hat_A = y_hat_lasso_loo, y_hat_ref = y_hat_ridge_loo, y)
scores_lasso_loo
scores_ridge_loo <- prediction_scores(y_hat_A = y_hat_ridge_loo, y_hat_ref = y_hat_lasso_loo, y)
scores_ridge_loo


###############################################################################


# One row per scheme
compare_schemes <- rbind(
  data.frame(scheme = "5-fold",
             lasso = mean(results_5fold$lasso),
             ridge = mean(results_5fold$ridge),
             diff = mean(results_5fold$diff),
             sigma_diff = mean(results_5fold$sigma_diff)),
  data.frame(scheme = "Leave-one-out",
             lasso = scores_lasso_loo$Score_A,
             ridge = scores_ridge_loo$Score_A,
             diff = scores_lasso_loo$Score_Diff,
             sigma_diff = scores_lasso_loo$sigma_Diff))
compare_schemes


# Comparison table as a picture, rounded to 4 decimals
plot.new()
grid.table(cbind(scheme = compare_schemes$scheme, round(compare_schemes[, -1], 4)))


# Score differences of the 5-fold repeats, with the leave-one-out difference in red
plot(results_5fold$repeat_nr, results_5fold$diff,
     xlab = "Repeat", ylab = "Score difference, lasso minus ridge",
     main = "5-fold repeats (dots) and leave-one-out (red line)")
abline(h = 0)
abline(h = scores_lasso_loo$Score_Diff, col = "red")


################################################################################


# Count how often each gene is selected

# Here we try to answer how stable the lasso's choice of genes is. 



# Earlier we stored the selected genes of every lasso fit. 
# That is 250 with 50 repeats, and 71 fits from leave-one-out. 
# Each fit was trained on a slightly different part of the data.

# If the lasso's choice were stable, the fits would select the same genes again and again. 
# So for each of the 4088 genes we count in how many fits it was selected, and turn that into a share of the fits. 
# A share of 1 means the gene was selected every time. A share of 0 means never.


# Count in how many fits each gene was selected
count_selected <- function(selected_list) {
  
  # Makes one counter per gene. ncol(X) is 4088, so this is 4088 zeros. 
  # Counter number 73 belongs to the gene in column 73 of X.
  count <- rep(0, ncol(X))
  
  # Goes through the fits one at a time. 
  # length(selected_list) is how many fits are in the list, 250 for 5-fold. So j runs from 1 to 250.
  for (j in 1:length(selected_list)) {
    
    # Takes out the gene numbers that fit j selected.
    genes <- selected_list[[j]]
    count[genes] <- count[genes] + 1
  }
  count
}


# Share of the fits that selected each gene, for both schemes
prop_5fold <- count_selected(selected_genes_5fold) / length(selected_genes_5fold)
prop_loo <- count_selected(selected_genes_loo) / length(selected_genes_loo)


# Genes selected at least once, in at least half of the fits, and in every fit
sum(prop_5fold > 0)
sum(prop_5fold >= 0.5)
sum(prop_5fold == 1)
sum(prop_loo > 0)
sum(prop_loo >= 0.5)
sum(prop_loo == 1)


# Number of genes selected in one fit
summary(sapply(selected_genes_5fold, length))
summary(sapply(selected_genes_loo, length))




#######################

# The 100 largest shares, 5-fold in black and leave-one-out in red
plot(sort(prop_5fold, decreasing = TRUE)[1:100], ylim = c(0, 1),
     xlab = "Gene, ordered by share", ylab = "Share of fits that selected the gene",
     main = "5-fold (black) and leave-one-out (red)")
points(sort(prop_loo, decreasing = TRUE)[1:100], col = "red")


#######################

# Table for the appendix
# The genes the lasso selected in at least half of the 5-fold fits, most selected first

# Number of genes in the table
n_genes_table <- sum(prop_5fold >= 0.5)

# Column numbers of those genes, from the largest share to the smallest
top_genes <- order(prop_5fold, decreasing = TRUE)[1:n_genes_table]

# Name of each gene and its share of the fits, for both schemes
gene_table <- data.frame(
  gene = colnames(X)[top_genes],
  share_5fold = round(prop_5fold[top_genes], 2),
  share_loo = round(prop_loo[top_genes], 2))
gene_table

# Draw the table as a picture on a new page
plot.new()
grid.table(gene_table)


###############################################################################

### AI statement
# AI was used in this project. 
# AI helped with documentation clarification and with solving bugs when coding. 
