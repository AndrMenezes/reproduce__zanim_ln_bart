rm(list = ls())

# Path
path_local <- "./microbiome"
path_data <- file.path(path_local, "data")
if (!file.exists(path_data)) dir.create(path_data, recursive = TRUE)


# Import counts from miLineage data
data("data.real", package = "miLineage")
Y <- data.real$OTU.real
taxa_names <- gsub(pattern = "g__", "", data.real$Tax.real[, 6])
colnames(Y) <- taxa_names

# Import covariates from the Wu et al. (2011) source
dat_recall <- readxl::read_excel(path = file.path(path_data, "1208344tables3.xls"),
                                 sheet = "Recall Data (scaled)")
dat_ffq <- readxl::read_excel(path = file.path(path_data, "1208344tables4.xls"),
                              sheet = "FFQ Data (scaled)")
head(dat_recall)
head(dat_ffq)

X_ffq <- as.matrix(dat_ffq[, -1L])
X_recall <- as.matrix(dat_recall[, -1L])
rownames(X_ffq) <- dat_ffq$...1
rownames(X_recall) <- dat_recall$...1

# As in Chen and Li (2013) pick the FFQ which are less correlated
cor_X_ffq <- cor(X_ffq)
cor_X_recall <- cor(X_recall)
rmv_ffq <- caret::findCorrelation(x = cor_X_ffq, cutoff = 0.90, exact = TRUE)
rmv_recall <- caret::findCorrelation(x = cor_X_recall, cutoff = 0.90, exact = TRUE)
ncol(X_recall) - length(rmv_recall)
ncol(X_ffq) - length(rmv_ffq)


# Match the index of covariates with the counts the intake covariates
matched_rows <- match(rownames(data.real$OTU.real), rownames(X_ffq))
X_ffq_subset <- X_ffq[matched_rows, -rmv_ffq]
X_recall_subset <- X_recall[matched_rows, -rmv_recall]

# Quick descriptive statistics
tab_stats <- cbind(mean = colMeans(Y), di = apply(Y, 2, var) / colMeans(Y),
                   prop0 = colMeans(Y == 0),
                   zi = apply(Y, 2, zanicc::zi_binomial, N = rowSums(Y)))
tab_stats
zanicc::mdi(Y)
zanicc::gdi(Y)
zanicc::mcv(Y)
zanicc::zi_multinomial(Y)

# Save data
list_data <- list(Y = Y, X_ffq = X_ffq_subset, X_recall = X_recall_subset,
                  BMI = data.real$covariate.real[, 1L, drop = FALSE])
saveRDS(object = list_data, file = file.path(path_data, "microbiome_gut.rds"))
