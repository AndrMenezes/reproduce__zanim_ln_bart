rm(list = ls())
path_data <- "./pollen/data"
if (!file.exists(path_data)) dir.create(path_data, recursive = TRUE)
# Load data and split into train
data("pollen_data", package = "zanicc")

# Split the data set to perform a validation
set.seed(1212)
size_test <- 2000L
samples_test <- sample.int(n = nrow(pollen_data$Y), size = size_test, replace = FALSE)
X_train <- pollen_data$X[-samples_test, ]
X_test <- pollen_data$X[samples_test, ]
Y_train <- pollen_data$Y[-samples_test, ]
Y_test <- pollen_data$Y[samples_test, ]

saveRDS(list(Y = Y_train, X = X_train), file = file.path(path_data, "pollen_data_train.rds"))
saveRDS(list(Y = Y_test, X = X_test), file = file.path(path_data, "pollen_data_test.rds"))
