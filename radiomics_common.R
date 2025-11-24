#####################################################
#Streamlined predictive model workflow
#Designed for radiomics, adaptable to other -omics feature types

#Mitch Chen, 2025.11.21, Version 2.0
#Adapted from script by K Linton-Reid

#########Install required packages####################

install.packages(c("survMisc", "sysfonts", "showtext", "FactoMineR", "alookr", "Boruta", "factoextra", "ggfortify", "randomForest", "praznik", "mboost", "mltools", "VIM", "pheatmap", "neuroCombat", "caretEnsemble", "igraph", "pbkrtest", "gtable", "caTools", "glmnet", "smotefamily", "gtsummary", "cards", "cardx", "fpp3", "devtools", "kernlab"))
devtools::install_github(c("RomeroBarata/bimba", "dreamRs/esquisse", "jfortin1/neuroCombat_Rpackage"), force = TRUE)
install.packages('BiocManager')
BiocManager::install('RegParallel', force = TRUE)

#########Load libraries###############################

libs <- c(
  "alookr", "bimba", "boot", "Boruta", "cardx", "caret", "caretEnsemble", "cards", "caTools", "class", "corrplot", 
  "data.table", "devtools", "dplyr", "e1071", "FactoMineR", "factoextra", "fpp3", "ggfortify", "ggplot2", "glmnet", 
  "gtable", "gtsummary", "knitr", "magrittr", "mboost", "mice", "mltools", "neuroCombat", "pheatmap", "praznik", 
  "purrr", "randomForest", "readxl", "RegParallel", "RColorBrewer", "ROCR", "pROC", "smotefamily", "survival", 
  "survMisc", "VIM", "xgboost", "kernlab")

invisible(lapply(libs, library, character.only = TRUE))

'%ni%' <- Negate('%in%')

#######################Import Feature Data#####################

setwd("/working_directory/")

#Workbook containing three datasheets, features-i: lesion, features-s: annulus/sheel, features-p: patch
datapath <- "features_opsheet.xlsx"

#Start of the feature columns, columns 1-69 contain ID and clinical features (in radiomics-i sheet)
st_col <- 70

#radiomics lesion
lcdata_lesion <- read_excel(datapath, sheet = "features-i")

#Import shell data
lcdata_shell <- read_excel(datapath, sheet = "features-s")

#Import patch data
lcdata_patch <- read_excel(datapath, sheet = "features-p")

########################Combine the three masks#################
lcdata_interim <- merge(lcdata, lcdata_shell, by = "Patient.ID", all=TRUE)
lcdata <- merge(lcdata_interim, lcdata_patch, by = "Patient.ID", all=TRUE)

rm(lcdata_interim, lcdata_shell, lcdata_patch)

#x: lesion, .y: shell, .: patch

####################Feature Class import########################################
#Feature names import
covariates <- c(colnames(lcdata))
covariates <- covariates[st_col:ncol(lcdata)]

###################Import external validation sets############

#Main lesion data

NRdata <- read_excel(datapath, sheet = "TV-i")
NRdata_shell <- read_excel(datapath, sheet = "TV-s")
NRdata_patch <- read_excel(datapath, sheet = "TV-p")

NRdata_interim <- merge(NRdata, NRdata_shell, by = "Patient.ID", all=TRUE)
extdata <- merge(NRdata_interim, NRdata_patch, by = "Patient.ID", all=TRUE)

#Feature starting column in external data
st_col_ext <- 25

rm(NRdata, NRdata_interim, NRdata_shell, NRdata_patch)

############Summary statistics (for patient characteristics table)##############

mean (as.numeric(extdata$Age))
sd (as.numeric(extdata$Age))
max (as.numeric(extdata$Age))
min (as.numeric(extdata$Age))
tbl <- table(extdata$Gender)
cbind(tbl,prop.table(tbl))

#Wilxocon rank sum test
wilcox.test(x = data$Age, y = as.numeric(extdata$Age),
            mu=0, alt="two.sided", conf.int=T, conf.level=0.95,
            paired=FALSE, exact=T, correct=T)

############SPLIT DATA INTO TRAINING AND EXTERNAL VALIDATION ####################
set.seed(43)

##########Split into 4:1, balanced by age and sex
split = sample.split(data$Age, data$Sex, SplitRatio = 0.8)

train_set <- as.data.frame(subset(data, split == T))
val_set <- as.data.frame(subset(data, split == F))

############Move last columns first (if required)
train_set <- train_set %>%
  dplyr::select(EGFRMut, everything())

###SCALE DATA

train_mean <- colMeans(train_set[st_col:ncol(train_set)]) ## Calulate the mean of the numeric features, note not the categorical features
train_std <- sapply(train_set[st_col:ncol(train_set)], sd, na.rm = TRUE) ## Standard deviation
train_scaled = as.data.frame(scale(train_set[st_col:ncol(train_set)], center = train_mean, scale = train_std))

val_mean <- colMeans(val_set[st_col:ncol(val_set)]) 
val_std <- sapply(val_set[st_col:ncol(val_set)], sd, na.rm = TRUE) 
val_scaled  = as.data.frame(scale(val_set[st_col:ncol(val_set)], center= val_mean, scale= val_std)) # scale the external validation using training data set statistics

st_col_ext <- 26
ext_mean <- colMeans(extdata[st_col_ext:ncol(extdata)]) 
ext_std <- sapply(extdata[st_col_ext:ncol(extdata)], sd, na.rm = TRUE) 
ext_scaled  = as.data.frame(scale(extdata[st_col_ext:ncol(extdata)], center= ext_mean, scale= ext_std)) 

#########Dimensionality reduction steps are either:
# Unsupervised - (1) PCA on the full feature set
# Supervised - removing highly correlated features, FDR step and then: (2) LASSO (3) E-NET (4) RFE (5) BORUTA

x <- as.matrix(train_scaled)  ### Selecting just the input variables, not the outcome variable, as PCA is an unsupervised technique

x <- x[ , which(apply(x, 2, var) != 0)]
train_scaled <- train_scaled[ , which(apply(train_scaled, 2, var) != 0)]

### PCA
prin_comp <- prcomp(x, scale. = F)  
summary (prin_comp)

fviz_pca_var(prin_comp, col.var = "black")
fviz_cos2(prin_comp, choice = "var", axes = 1:2)

# Calculate the std deviation of the PCs and then compute the variance
std_dev <- prin_comp$sdev
pr_var <- std_dev^2

# Compute the proportion of the variance explained by each PC
prop_varex <- pr_var/sum(pr_var)

# Create a scree plot to look at how many PCs to select - "zoom" in to the first x number of PCs rather than looking at all
zoom <- prop_varex[1:50]
plot(zoom, xlab = "Principal Component",
     ylab = "Proportion of Variance Explained",
     type = "b")

# A cumulative scree plot also helps to visualize - this shows that the first ~X PCs explain approx 90% of the variance
plot(cumsum(zoom), xlab = "Principal Component",
     ylab = "Cumulative Proportion of Variance Explained",
     type = "b")

res.pca <- PCA(x, graph = T, scale.unit = T, ncp = 5)
print(res.pca)

eig.val <- get_eigenvalue(res.pca)
fviz_eig(res.pca, addlabels = T, ylim = c(0,50))
vari <- get_pca_var(res.pca)

# Contributions of variables to PC1&2
### REMEMBER TO CHANGE THE NUMBER OF PCs SELECTED HERE - ACCOUNT FOR 80% of VARIANCE OR 15 PCs - whichever is lowest
fviz_contrib(res.pca, choice = "var", axes = 1:2, top = 15)

### Now to make new feature sets for modeling which are the PCs
train.pca<- as.data.frame(prin_comp$x)
train.pca<- train.pca[,1:15] #### HERE YOU SELECT THE NUMBER OF PCs THAT ACCOUNT FOR e.g. 90% of the variance

### Outcome: predictive outcome
train.pca$outcome <- train_set$outcome

val.pca <- as.data.frame(predict(prin_comp, newdata = val_scaled))
val.pca <- val.pca[,1:15] #### AS ABOVE - HERE YOU SELECT THE NUMBER OF PCs THAT ACCOUNT FOR e.g. 90% of the variance
val.pca$outcome <- val_set$outcome

ext.pca <- as.data.frame(predict(prin_comp, newdata = ext_scaled))
ext.pca <- ev.pca[,1:15] #### AS ABOVE - HERE YOU SELECT THE NUMBER OF PCs THAT ACCOUNT FOR e.g. 90% of the variance
ext.pca$outcome <- extdata$outcome

library(ggfortify)  
plot(prin_comp$x[,1], prin_comp$x[,2])
autoplot(prin_comp, data = train.pca, colour = 'Outcome') + theme(title = element_text(size = 15), legend.text = element_text(size = 12)) + theme_bw()

############ SUPERVISED APPROACHES - FOR REMOVE HIGHLY CORRELATED FEATURES AND APPLY FDR###############

### Now to look at just the radiomics features and remove any that are highly correlated
tmp <- cor(train_scaled)
tmp[upper.tri(tmp)] <- 0
diag(tmp) <- 0

#Replace 0.90 if different ICC required
harm_rad_train2 <- as.data.frame(as.matrix(train_scaled)[,!apply(tmp,2,function(x) any(x > 0.90))])

head(harm_rad_train2)
ncol(harm_rad_train2)

harm_rad_train2$outcome <- as.factor(train_set_full$outcome)

harm_rad_train2 <- harm_rad_train2 %>%
  dplyr::select(outcome, everything())

#################FDR step (replace with Linear or Cox regression as appropriate)######################
covariates <- c(colnames(harm_rad_train2))
covariates <- covariates[2:ncol(harm_rad_train2)]

#Preferred FDR Method
set.seed(42)
univ_formulas <- sapply(covariates,
                        function(x) {
                          tmp <- try(coef(summary(glm(as.formula(paste("outcome", x, sep = "~")),
                                                      family=binomial, data = harm_rad_train2)))[2, ], TRUE)
                          if (class(tmp) == "try-error") NULL else tmp})

res <-  as.data.frame(t(univ_formulas))

#FDR treshold = 0.05, replace as appropriate
final = subset(res, res[,4] < 0.05)
uni_LR_variables<-rownames(final)
length(uni_LR_variables)

### Now we subset the training and validation sets to use the significant variables
harm_rad_train2 <- harm_rad_train2[, uni_LR_variables]
harm_rad_val2 <- as.data.frame(val_scaled[,uni_LR_variables])

### Retain just the same FDR filtered features 
harm_rad_ext2 <- as.data.frame(ext_scaled[,colnames(harm_rad_train2)])
harm_rad_ext2$outcome <- extdata$outcome

x <- as.matrix(harm_rad_train2)
y <- as.numeric(train_set$outcome)

### Perform a LASSO (10-fold cross validation on the training data)
set.seed(123)

na_index <- is.na(y)

x <- x[!na_index, ]
y <- y[!na_index]

fit <- glmnet(x, y, family = "binomial", alpha = 1, standardize=TRUE)
cv <- cv.glmnet(x, y, family="binomial",alpha=1, standardize=TRUE)
fit <- glmnet(x, y, family="binomial",alpha=1,lambda=cv$lambda.min,  standardize=TRUE)

plot(cv)
pred <- predict(fit, x)

c<-coef(fit,s='lambda.min') ### can change this to  lambda.1se
inds<-which(c!=0)
variables<-row.names(c)[inds]

'%ni%' <- Negate('%in%')
Lasso.vars <-variables[variables %ni% '(Intercept)']
print(length(Lasso.vars))
Lasso.vars 

### ELASTIC-NET (10-fold cross validation on the training data)
set.seed(123)
fit <- glmnet(x, y, family="binomial",alpha=0.5, standardize=TRUE) ## can always loop throguh alpha but 0.5 is okay for a stating point 
#dev.copy(jpeg, 'Lasso_Trace_Plot.jpg')
plot(fit, label=)
#dev.off()
cv <- cv.glmnet(x, y, family="binomial",alpha=0.5,  standardize=TRUE)
fit <- glmnet(x, y, family="binomial",alpha=0.5,lambda=cv$lambda.min,  standardize=TRUE) ## can change to lambda.1se but min is best
#dev.copy(jpeg, 'lambda_lasso_Plot.jpg')
plot(cv)
#dev.off()
pred <- predict(fit, x)
c<-coef(fit,s='lambda.min') ### again can change this to  lambda.1se
inds<-which(c!=0)
variables<-row.names(c)[inds]
E.Net.vars <-variables[variables %ni% '(Intercept)']
print(length(E.Net.vars))
E.Net.vars ## print the variables here...

### Recursive Feature Elimination
x <- as.data.frame(x)
y <- as.factor(y)

set.seed(321)
control <- rfeControl(functions = rfFuncs, # random forest
                      method = "repeatedcv", # repeated cv
                      repeats = 5, # number of repeats
                      number = 10) # number of folds

result_rfe1 <- rfe(x, y, sizes = c(1:116), rfeControl = control)

# Print the results
result_rfe1

# Print the selected features
predictors(result_rfe1)
rfe.vars <- predictors(result_rfe1)

# Print the results visually
ggplot(data = result_rfe1, metric = "Accuracy") + theme_bw()
ggplot(data = result_rfe1, metric = "Kappa") + theme_bw()


### Plot top 10 features in order of importance as per RFE (can change to more than 10 if needed)
varimp_data <- data.frame(feature = row.names(varImp(result_rfe1))[1:20],
                          importance = varImp(result_rfe1)[1:20, 1])

rfe_importance <- ggplot(data = varimp_data,
                         aes(x = reorder(feature, importance), y = importance, fill = feature)) +
  geom_bar(stat="identity") + labs(x = "Features", y = "Variable Importance", title="Recursive Feature Elimination Results") +
  geom_text(aes(label = round(importance, 2)), hjust = 1.2, color="black", size=3) +
  theme_bw() + theme(legend.position = "none")

rfe_importance + coord_flip()

#5) Boruta
set.seed(123)
y <- as.factor(y)
boruta.train <- Boruta(x, y, doTrace = 2)

final.boruta <- TentativeRoughFix(boruta.train)
print(final.boruta)
bor.vars <- getSelectedAttributes(final.boruta, withTentative = F)

#6) Mutual Information

set.seed(123)

MIM.train <- MIM(x, y, k=10)
mim.vars <- MIM.train$selection
mim.vars

#7) Pearson
### Feature Selection with Pearson Correlation
outcome <- as.numeric(y)

pearson_var <- cor(x,outcome, method = "pearson")
pearson_var <- as.data.frame(abs(pearson_var))
pearson_var <- top_frac(pearson_var, 0.2)
p.vars <- row.names(pearson_var)
print(length(p.vars))
p.vars

#8) Spearman

### Feature Selection with Spearman Correlation
spearman_var <- cor(x,outcome, method = "spearman")
spearman_var <- as.data.frame(abs(spearman_var))
spearman_var <- top_frac(spearman_var, 0.2)
s.vars <- row.names(spearman_var)
print(length(s.vars))
s.vars

#9) Kendall
kendall_var <- cor(x,outcome, method = "kendall")
kendall_var <- as.data.frame(abs(kendall_var))
kendall_var <- top_frac(pearson_var, 0.2)
k.vars <- row.names(pearson_var)
print(length(k.vars))
k.vars

#Regression

pca = str("pca")
features_select <- list(p.vars, s.vars, k.vars, rownames(as.data.frame(mim.vars)), Lasso.vars, E.Net.vars, bor.vars, rfe.vars, pca)

#without pca
#features_select <- list(p.vars, s.vars, k.vars, rownames(as.data.frame(mim.vars)), Lasso.vars, E.Net.vars, bor.vars, rfe.vars)

res <- NULL
res_ext <- NULL

j <- 0

for (i in 1:length(features_select)){
  j = j + 1
  print(i)
  
  #With PCA
  if (j == length(features_select)){ 
    ### Run this chunk in order to convert train2 and test2 into the PCA training and test data - to use PCA for the following models
    rad_train3 <- NULL
    rad_train3 = train.pca
    rad_val3 <- NULL
    rad_val3 = val.pca
    rad_ext <- NULL
    rad_ext <- ev.pca
    j <- 0
  }
  
  else if(j != length(features_select)){
    rad_train3 <- NULL
    rad_train3 <- harm_rad_train2[ ,unlist(features_select[i])]
    rad_val3 <- NULL
    rad_val3 <- harm_rad_val2[ ,unlist(features_select[i])]
    rad_ext <- NULL
    rad_ext <- extdata[ ,unlist(features_select[i])]
  }
  #rad_train3<- NULL
  #rad_train3 <- harm_rad_train2[ ,i] ### Use "Lasso.vars" or "E.Net.Vars" or "rfe.vars" or "bor.vars" etc to switch from one to the other
  rad_train3$outcome <- y
  
  #rad_val3<- NULL
  #rad_val3 <- harm_rad_val2[ ,i] ### Use "Lasso.vars" or "E.Net.Vars" or "rfe.vars" or "bor.vars" etc to switch from one to the other
  rad_val3$outcome <- val_set_full$outcome 
  
  synth_train <- rad_train3
  
  rad_ext$outcome <- extdata$outcome
  
  #synth_train <- ADASYN(rad_train3, perc_min = 50, k=5)
  #synth_val <- ADASYN(rad_val3, perc_min = 50, k=5)
  
  #rad_train3 <- synth_train
  ###rad_val3 <- synth_val
  
  ### 1) GENERALISED LINEAR MODEL
  ###Fitting logistic regression to the training set
  rad_train3$outcome <- as.factor(rad_train3$outcome)
  rad_val3$outcome <- as.factor(rad_val3$outcome)
  rad_ext$outcome <- as.factor(rad_ext$outcome)
  
  trctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 3)
  set.seed(42)
  classifier_glm <- train(form = outcome ~ .,
                          data = rad_train3,
                          method = "glm",
                          family=binomial,
                          trControl = trctrl,
                          tuneLength = 20
  )
  
  # #Predicting the validation set results
  glm_pred = predict(classifier_glm, newdata = rad_val3[-ncol(rad_val3)])
  glm_pred = factor(glm_pred, levels = c("0","1"), labels = c("0","1"))
  cm_glm = confusionMatrix(glm_pred, reference = as.factor(rad_val3$outcome), positive = "1") #Create a confusion matrix comparing the predicted results to the real outcome in validation set.
  
  glm_pred = predict(classifier_glm, newdata = rad_ext[-ncol(rad_ext)])
  glm_pred = factor(glm_pred, levels = c("0","1"), labels = c("0","1"))
  cm_glm_ext = confusionMatrix(glm_pred, reference = as.factor(rad_ext$outcome), positive = "1") 
  
  
  ## 2 KNN
  trctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 3)
  set.seed(42)
  
  ###Fitting knn to the training set
  classifier_knn2 = train(form = outcome ~ .,
                          data = rad_train3,
                          method = "knn",
                          trControl=trctrl,
                          tuneLength = 20)
  
  classifier_knn2$bestTune #Predicting the validation set results
  knn2_pred = predict(classifier_knn2, newdata = rad_val3[-ncol(rad_val3)])
  knn2_pred = factor(knn2_pred, levels = c("0","1"), labels = c("0","1"))
  cm_knn2 = confusionMatrix(knn2_pred, reference = as.factor(rad_val3$outcome), positive = "1") #Create a confusion matrix comparing the predicted results to the real outcome in validation
  
  knn2_pred = predict(classifier_knn2, newdata = rad_ext[-ncol(rad_ext)])
  knn2_pred = factor(knn2_pred, levels = c("0","1"), labels = c("0","1"))
  cm_knn2_ext = confusionMatrix(knn2_pred, reference = as.factor(rad_ext$outcome), positive = "1") #Create a confusion matrix comparing the predicted results to the real outcome in validation
  
  ### 3) LINEAR SUPPORT VECTOR MACHINE - with GridSearch using CARET (optimised hyperparameters for better results)
  set.seed(42)
  trctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 3)
  classifier_svm2 = train(form = outcome ~ .,
                          data = rad_train3,
                          method = "svmLinear",
                          trControl=trctrl,
                          tuneLength = 20
  )
  svm_pred = predict(classifier_svm2, newdata = rad_val3)
  svm_pred = factor(svm_pred, levels = c("0","1"), labels = c("0","1"))
  cm_svm2 = confusionMatrix(svm_pred, reference = as.factor(rad_val3$outcome), positive = "1") #Create a confusion matrix comparing the predicted results to the real outcome in validation set.
  
  svm_pred = predict(classifier_svm2, newdata = rad_ext)
  svm_pred = factor(svm_pred, levels = c("0","1"), labels = c("0","1"))
  cm_svm2_ext = confusionMatrix(svm_pred, reference = as.factor(rad_ext$outcome), positive = "1") #Create a confusion matrix comparing the predicted results to the real outcome in validation set.
  
  ### 4) NAIVE BAYES CLASSIFIER
  set.seed(42)
  trctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 3)
  
  classifier_nb = train(form = outcome ~ .,
                        method = "naive_bayes",
                        trControl=trctrl,
                        tuneLength = 20
  )
  
  classifier_nb$bestTune
  classifier_nb
  
  # Predicting the validation set results
  nb_pred = predict(classifier_nb, newdata = rad_val3)
  nb_pred = factor(nb_pred, levels = c("0","1"), labels = c("0","1"))
  cm_nb = confusionMatrix(nb_pred, reference = as.factor(rad_val3$outcome), positive = "1") #Create a confusion matrix comparing the predicted results to the real outcome in validation set.
  
  nb_pred = predict(classifier_nb, newdata = rad_ext)
  nb_pred = factor(nb_pred, levels = c("0","1"), labels = c("0","1"))
  cm_nb_ext = confusionMatrix(nb_pred, reference = as.factor(rad_ext$outcome), positive = "1") #Create a confusion matrix comparing the predicted results to the real outcome in validation set.
  
  ### 5) Random Forest
  set.seed(42)
  trctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 3)
  mtry <- sqrt(ncol(rad_train3))
  tunegrid <- expand.grid(mtry = c(2,3,mtry))
  #tunegrid <- expand.grid(mtry = 2)
  classifier_rf = train(form = outcome ~ .,
                        data = rad_train3,
                        method = "rf",
                        trControl=trctrl,
                        tuneGrid = tunegrid
                        #tuneLength = 20
  )
  
  rf_pred = predict(classifier_rf, newdata = rad_val3[-ncol(rad_val3)])
  rf_pred = factor(rf_pred, levels = c("0","1"), labels = c("0","1"))
  cm_rf = confusionMatrix(rf_pred, reference = rad_val3$outcome, positive = "1") #Create a confusion matrix comparing the predicted results to the real outcome in validation set.### 6) ARTIFICIAL NEURAL NETWORK
  
  rf_pred = predict(classifier_rf, newdata = rad_ext[-ncol(rad_ext)])
  rf_pred = factor(rf_pred, levels = c("0","1"), labels = c("0","1"))
  cm_rf_ext = confusionMatrix(rf_pred, reference = rad_ext$outcome, positive = "1") #Create a confusion matrix comparing the predicted results to the real outcome in validation set.### 6) ARTIFICIAL NEURAL NETWORK
  
  ### 6) ARTIFICIAL NEURAL NETWORK
  set.seed(42)
  trctrl <- trainControl(method = "repeatedcv", number = 1, repeats = 1, verboseIter = FALSE)
  classifier_nnet = train(form = outcome ~ .,
                          data = rad_train3,
                          method = "nnet",
                          trace=FALSE,
                          trainControl = trctrl,
                          tuneLength = 20,
                          verboseIter=FALSE
  )
  # Predicting the NN validation set results
  nn_pred = predict(classifier_nnet, newdata = rad_val3[-ncol(rad_val3)])
  nn_pred = factor(nn_pred, levels = c("0","1"), labels = c("0","1"))
  cm_nnet = confusionMatrix(nn_pred, as.factor(rad_val3$outcome), positive = "1") #Create a confusion matrix comparing the predicted results to the real outcome in validation set.
  
  nn_pred = predict(classifier_nnet, newdata = rad_ext[-ncol(rad_ext)])
  cm_nnet_ext = confusionMatrix(nn_pred , reference = rad_ext$outcome) #Create a confusion matrix comparing the predicted results to the real outcome in validation set.
  
  ### 7) XGBOOST - with grid search
  set.seed(10)
  trctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 1)
  trgrid <- expand.grid(nrounds = 1000,
                        eta = c(0.3, 0.1, 0.01, 0.001),
                        max_depth = c(2, 4, 6, 8),
                        gamma = c(0, 1),
                        subsample = c(0.5, 0.6),
                        colsample_bytree=c(0.5,0.6),
                        min_child_weight = seq(1)
  )
  classifier_xgb = train(form = outcome ~ .,
                         data = rad_train3,
                         method = "xgbTree",
                         trControl = trctrl,
                         #tuneLength = 10
                         tuneGrid = trgrid
  )
  xgb_pred = predict(classifier_xgb, newdata = rad_val3[-ncol(rad_val3)])
  cm_xgb = confusionMatrix(xgb_pred, reference = rad_val3$outcome) #Create a confusion matrix comparing the predicted results to the real outcome in validation set.
  
  xgb_pred = predict(classifier_xgb, newdata = rad_ext[-ncol(rad_ext)])
  cm_xgb_ext = confusionMatrix(xgb_pred , reference = rad_ext$outcome) #Create a confusion matrix comparing the predicted results to the real outcome in validation set.
  
  ### 8) PARTIAL LEAST SQUARES - with grid search
  set.seed(42)
  trctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 3)
  
  classifier_pls = train(form = outcome ~ .,
                         data = rad_train3,
                         method = "pls",
                         trainControl = trctrl,
                         tuneLength = 20
  )
  # Predicting the validation set results
  pls_pred = predict(classifier_pls, newdata = rad_val3[-ncol(rad_val3)])
  cm_pls = confusionMatrix(pls_pred, reference = rad_val3$outcome) #Create a confusion matrix comparing the predicted results to the real outcome in validation set.
  
  pls_pred = predict(classifier_pls, newdata = rad_ext[-ncol(rad_ext)])
  cm_pls_ext = confusionMatrix(pls_pred, reference = rad_ext$outcome) #Create a confusion matrix comparing the predicted results to the real outcome in validation set.
  
  ### 9) Ridge Regression - with grid search
  
  #First make a set of lambda values
  lambda <- 10^seq(-3, 3, length = 100)
  #lambda <- c(0, 0.0001)
  trctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 3)
  
  set.seed(123)
  classifier_ridge <- train( outcome ~.,
                             data = rad_train3,
                             method = "glmnet",
                             family = "binomial",
                             trControl = trctrl,
                             tuneGrid = expand.grid(alpha = 0, lambda = lambda)
  )
  
  # Model coefficients
  coef(classifier_ridge$finalModel, classifier_ridge$bestTune$lambda)
  
  classifier_ridge$bestTune
  
  #Make predictions on the validation set
  ridge_pred = predict(classifier_ridge, newdata = rad_val3[-ncol(rad_val3)])
  ridge_pred = factor(ridge_pred, levels = c("0","1"), labels = c("0","1"))
  cm_ridge = confusionMatrix(ridge_pred, reference = as.factor(rad_val3$outcome), positive = "1") #Create a confusion matrix comparing the predicted results to the real outcome in validation set.
  
  ridge_pred = predict(classifier_ridge, newdata = rad_ext[-ncol(rad_ext)])
  ridge_pred = factor(ridge_pred, levels = c("0","1"), labels = c("0","1"))
  cm_ridge_ext = confusionMatrix(ridge_pred, reference = as.factor(rad_ext$outcome), positive = "1") #Create a confusion matrix comparing the predicted results to the real outcome in validation set.
  
  ### 10) LASSO Regression - with grid search
  
  #First make a set of lambda values
  lambda <- 10^seq(-3, 3, length = 100)
  
  set.seed(123)
  classifier_lasso <- train(outcome ~.,
                            data = rad_train3, 
                            method = "glmnet",
                            family = "binomial",
                            trControl = trainControl("repeatedcv", number = 10, repeats = 3),
                            tuneGrid = expand.grid(alpha = 1, lambda = lambda)
  )
  
  # Make predictions on the validation set
  lasso_pred = predict(classifier_lasso, newdata = rad_val3[-ncol(rad_val3)])
  lasso_pred = factor(lasso_pred, levels = c("0","1"), labels = c("0","1"))
  cm_lasso = confusionMatrix(lasso_pred, reference = as.factor(rad_val3$outcome), positive = "1") #Create a conf### 11) Elastic Net Regression - with grid search
  
  lasso_pred = predict(classifier_lasso, newdata = rad_ext[-ncol(rad_ext)])
  lasso_pred = factor(lasso_pred, levels = c("0","1"), labels = c("0","1"))
  cm_lasso_ext = confusionMatrix(lasso_pred, reference = as.factor(rad_ext$outcome), positive = "1") #Create a conf### 11) Elastic Net Regression - with grid search
  
  ##### 11) Elastic Net 
  #First make a set of lambda values
  lambda <- 10^seq(-3, 3, length = 100)
  
  set.seed(123)
  classifier_elastic <- train(outcome ~.,
                              data = rad_train3, 
                              method = "glmnet",
                              trControl = trainControl("repeatedcv", number = 10, repeats = 3),
                              tunelength = expand.grid(alpha = 0.5, lambda = lambda)
  )
  # Make predictions on the validation set
  elastic_pred = predict(classifier_elastic, newdata = rad_val3[-ncol(rad_val3)])
  elastic_pred = factor(elastic_pred, levels = c("0","1"), labels = c("0","1"))
  cm_elastic = confusionMatrix(elastic_pred, reference = as.factor(rad_val3$outcome), positive = "1")
  
  elastic_pred = predict(classifier_elastic, newdata = rad_ext[-ncol(rad_ext)])
  elastic_pred = factor(elastic_pred, levels = c("0","1"), labels = c("0","1"))
  cm_elastic_ext = confusionMatrix(elastic_pred, reference = as.factor(rad_ext$outcome), positive = "1")
  
  #cm_glm, cm_knn2, cm_svm2, cm_nb, cm_rf, cm_nnet, cm_xgb, cm_pls, cm_ridge, cm_lasso, cm_elastic
  
  #tmp <- list(cm_elastic$byClass[7], cm_glm$byClass[7], cm_lasso$byClass[7], cm_ridge$byClass[7], cm_nb$byClass[7], cm_knn2$byClass[7], cm_nnet$byClass[7], cm_rf$byClass[7], cm_svm2$byClass[7], cm_xgb$byClass[7], cm_pls$byClass[7])
  #mp <- list(cm_elastic$overall[1], cm_glm$byClass[1], cm_lasso$byClass[1], cm_ridge$byClass[1], cm_nb$byClass[1], cm_knn2$byClass[7],cm_rf$byClass[7], cm_svm2$byClass[7], cm_pls$byClass[7])
  #tmp <- list(cm_elastic$overall[1], cm_glm$overall[1], cm_lasso$overall[1], cm_ridge$overall[1], cm_knn2$overall[1],cm_rf$overall[1], cm_svm2$overall[1], cm_pls$overall[1])
  
  #tmp <- c(cm_elastic$overall[1], cm_glm$overall[1], cm_lasso$overall[1], cm_ridge$overall[1], cm_knn2$overall[1],cm_rf$overall[1], cm_svm2$overall[1], cm_pls$overall[1])
  
  tmp <- c(cm_elastic$overall[1], cm_glm$overall[1], cm_lasso$overall[1], cm_ridge$overall[1], cm_knn2$overall[1],cm_rf$overall[1], cm_svm2$overall[1], cm_pls$overall[1], cm_xgb$overall[1], cm_nnet$overall[1], cm_nb$overall[1])
  
  #tmp_ext <- list(cm_elastic_ext$overall[1], cm_glm_ext$overall[1], cm_lasso_ext$overall[1], cm_ridge_ext$overall[1], cm_knn2_ext$overall[1],cm_rf_ext$overall[1], cm_svm2_ext$overall[1], cm_pls_ext$overall[1])
  #tmp_ext <- c(cm_elastic_ext$overall[1], cm_glm_ext$overall[1], cm_lasso_ext$overall[1], cm_ridge_ext$overall[1], cm_knn2_ext$overall[1],cm_rf_ext$overall[1], cm_svm2_ext$overall[1], cm_pls_ext$overall[1])
  
  tmp_ext <- c(cm_elastic_ext$overall[1], cm_glm_ext$overall[1], cm_lasso_ext$overall[1], cm_ridge_ext$overall[1], cm_knn2_ext$overall[1],cm_rf_ext$overall[1], cm_svm2_ext$overall[1], cm_pls_ext$overall[1], cm_xgb_ext$overall[1], cm_nnet_ext$overall[1], cm_nb_ext$overall[1])
  
  res <- cbind(res,tmp)
  res_ext <- cbind(res_ext,tmp_ext)
  
}

## model validation results as a DF 
res <- as.data.frame(res)

### Rank features in order of importance according to the one of the models
importance <- varImp(classifier_nb, scale=FALSE)
# summarize importance
print(importance)
# plot importance
plot(importance, top=33, main="Feature Importance for NB model - predicting Mallignancy", ylab="Features")

breaksList = seq(0.5, 1, by = 0.01)

rownames(res) <- c("ENet", "GLM", "LASSO","Ridge", "KNN", "RF", "SVM", "PLS", "XGB", "NNet", "NB")
colnames(res) <- c("Pearson", "Spearman", "Kendall", "MI", "LASSO", "ENet", "Boruta", "RFE","PCA")

## heatmap of validation results- will need to add colnames/ rownames to make work
pheatmap(res,display_numbers = TRUE, treeheight_row = 0, treeheight_col =0, fontsize = 15, order=FALSE,  cluster_rows=F, cluster_cols=F, color = colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(length(breaksList)), # Defines the vector of colors for the legend (it has to be of the same lenght of breaksList)
         breaks = breaksList)

rownames(res_ext) <- c("ENet", "GLM", "LASSO","Ridge", "KNN", "RF", "SVM", "PLS", "XGB", "NNet","NB")
colnames(res_ext) <- c("Pearson", "Spearman", "Kendall", "MI", "LASSO", "ENet", "Boruta", "RFE","PCA")

pheatmap(res_ext,display_numbers = TRUE, treeheight_row = 0, treeheight_col =0, order=FALSE,  cluster_rows=F, cluster_cols=F, color = colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(length(breaksList)), # Defines the vector of colors for the legend (it has to be of the same lenght of breaksList)
         breaks = breaksList)

##################################Best Stats Method###################################

##LASSO

i = 2

rad_train4 <- NULL
rad_train4 <- harm_rad_train2[ ,unlist(features_select[i])]
rad_val4 <- NULL
rad_val4 <- harm_rad_val2[ ,unlist(features_select[i])]
rad_ext4 <- NULL
rad_ext4 <- extdata[ ,unlist(features_select[i])]

nFolds <- 50
foldid <- sample(rep(seq(nFolds), length.out = nrow(rad_train4)))

forlasso <- rad_train4

list.of.fits <- list()
for (i in 0:10){
  cvfit.name <- paste0("cvalpha", i/10)
  list.of.fits[[cvfit.name]]<- cv.glmnet(x=as.matrix(forlasso), y=train_set_full$outcome, type.measure = "mse", alpha = i/10, family = "binomial", nfolds = nFolds, foldid = foldid)
}

results <- data.frame()

#test it
for (i in 0:10){
  fit.name <- paste0("alpha", i/10)
  cvfit.name <- paste0("cvalpha", i/10)
  list.of.fits[[fit.name]] <- glmnet(x=as.matrix(forlasso), y=train_set_full$outcome, type.measure = "mse", alpha=i/10,  family="binomial", nfolds = nFolds, lambda=list.of.fits[[cvfit.name]]$lambda.min, foldid = foldid)
  
  predicted <- predict(list.of.fits[[fit.name]], newx=as.matrix(rad_val4, list.of.fits[[cvfit.name]]$lambda.min))
  
  mse <- mean((y= val_set_full$outcome - predicted)^2)
  results <- rbind(results, mse)
}

cvfit <- cv.glmnet(x=as.matrix(forlasso), y=train_set_full$outcome, type.measure = "mse", alpha = 1, family = "binomial", nfolds = nFolds, foldid = foldid)
plot(cvfit)

#Get cross validated R squared for goodness of fit
rsq = 1 - cvfit$cvm/var(y)
plot(cvfit$lambda,rsq)

fit <- glmnet(x=as.matrix(forlasso), y=train_set_full$outcome, type.measure = "mse", alpha = 0.1, family = "binomial", nfolds = nFolds, lambda=cvfit$lambda.min, foldid = foldid)
fit$beta[,1]

coef(fit)
tidy(fit)

#Prediction
prediction_model_dis <- predict(fit, newx=as.matrix(rad_train4, cvfit$lambda.min))

#internal validation
prediction_model_val <- predict(fit, newx=as.matrix(rad_val4, cvfit$lambda.min))

#external validation and testing sets
prediction_ext <- predict(fit, newx=as.matrix(rad_ext4, cvfit$lambda.min))

EV_nor<-cbind(EV_nor,prediction_EV)
T_nor<-cbind(T_nor,prediction_T)

##################################AUROC Plots###################################

library(ROCit)

rad_train4$outcome <- train_set_full$outcome 
rad_val4$outcome <- val_set_full$outcome 
synth_train4 <- rad_train4
rad_ext4$outcome <- extdata$outcome

cate_dis <- as.numeric(rad_ext4$outcome)

for (i in 1:length(cate_dis)) {
  if (cate_dis[i] == "1"){
    cate_dis[i] <- '+'
  } else {
    cate_dis[i] <- '-'
  }
}

score_dis <- prediction_ext

ROCit_obj <- rocit(score=score_dis, class=cate_dis, negref = "-", method ="bin")

par(cex.axis=1.0)

AUC_obj <- ciAUC(ROCit_obj, level = 0.95)
p <- plot(ROCit_obj)
text(0.95, 0.2, paste0("AUC=", round(AUC_obj$AUC, 2), ", 95% CI [", round(AUC_obj$lower, 2), ",", round(AUC_obj$upper, 2), "]"), adj = 1, font = 4, cex=1.0)
title("EGFR-RPV: EGFR Exclusive Positivity - External Testing")

##################################Survival Plots################################

# Load required libraries
library(survival)
library(survminer)
library(ggplot2)

# -----------------------------
# Data
# 'time'  -> survival time
# 'status' -> event indicator (0=censored, 1=event)
# 'score'  -> numeric score used to stratify patients
# -----------------------------

#Survival data available
T_final <- cbind(EVAL, prediction_ext)
names(T_final)[names(T_final) == "s0"] <- "score"

EV_final <- cbind(val_set_full, prediction_model_val)
names(EV_final)[names(EV_final) == "s0"] <- "score"

Dis_final <- cbind(train_set_full, prediction_model_dis)
names(Dis_final)[names(Dis_final) == "s0"] <- "score"

Dis_combined <- merge(Dis_final, EV_final, all=TRUE)
names(Dis_combined)[names(Dis_combined) == "OS.event"] <- "status"
names(Dis_combined)[names(Dis_combined) == "Overall.survival..days."] <- "time"

rad_combined <- merge(rad_train4, rad_val4, all=TRUE)

# Step 1: Stratify patients into High vs Low based on score
# Here we split at median to maximize separation; other methods possible

library(survminer)

cutpoint <- surv_cutpoint(
  Dis_combined, 
  time = "time", 
  event = "status", 
  variables = "score"
)

optimal_cut <- cutpoint$cutpoint$cutpoint

median_score <- median(Dis_combined$score, na.rm = TRUE)

Dis_combined$RiskGroup <- ifelse(Dis_combined$score > optimal_cut, "High Risk", "Low Risk")

# Convert to factor with specified order
Dis_combined$RiskGroup <- factor(Dis_combined$RiskGroup, levels = c("Low Risk", "High Risk"))

# Step 2: Fit Kaplan-Meier survival curves
fit <- survfit(Surv(time, status) ~ RiskGroup, data = Dis_combined)

# Step 3: Define custom theme for plotting
theme_custom <- theme(
  axis.line = element_line(colour = "black"),
  panel.grid.major = element_line(colour = "white"),
  panel.grid.minor = element_line(colour = "white"),
  panel.border = element_blank(),
  panel.background = element_blank()
)

# Step 4: Plot using ggsurvplot
a <- ggsurvplot(
  fit,
  data = Dis_combined,
  pval = TRUE,
  conf.int = TRUE,
  xlim = c(0, 1095),
  break.time.by = 100,
  ggtheme = theme_custom,
  risk.table.y.text.col = TRUE,
  risk.table.y.text = TRUE,
  legend.labs = c("Low Risk", "High Risk"),
  risk.table = TRUE,
  palette = "jco",
  tables.theme = theme_custom,
  title = "Kaplan-Meier Plots of Stratified Groups By Score",
  xlab = "Time in Days",
  ylab = "Probability of Overall Survival",
  surv.median.line = "v",
  ylim = c(0,1),
  cumevents = FALSE,
  surv.scale = "percent"
)

# Step 5: Customize the plot and tables
# Customize main plot
p <- a$plot
p <- p + scale_x_continuous(breaks = c(0, 200, 400, 600, 800, 1000, 1095))

# Customize risk table
tab <- a$table
tab$layers <- NULL
tab <- tab + 
  geom_text(aes(x = time, y = rev(strata), label = llabels), 
            data = tab$data[tab$data$time %in% c(0, 200, 400, 600, 800, 1000), ]) +
  scale_x_continuous(breaks = c(0, 200, 400, 600, 800, 1000))

# Customize cumulative events table if present
if (!is.null(a$cumevents)) {
  tab2 <- a$cumevents
  tab2$layers <- NULL
  tab2 <- tab2 + 
    geom_text(aes(x = time, y = rev(strata), label = cum.n.event), 
              data = tab$data[tab$data$time %in% c(0, 200, 400, 600, 800, 1000), ]) +
    scale_x_continuous(breaks = c(0, 200, 400, 600, 800, 1000))
  a$cumevents <- tab2
}

# Add plots back
a$plot <- p
a$table <- tab

# Step 6: Print the final plot
a


###########SHAP################################
# Install packages if not installed
install.packages("iml")

library(iml)
library(randomForest)  # example model
library(ggplot2)

# Assume rad_combined is your feature matrix and score is predicted outcome

rad_combined_extHis <- subset(rad_combined, select = -His)

X <- rad_combined_extHis[, colnames(rad_combined_extHis) != "score"]
y <- Dis_combined$score

rf_model <- randomForest(x = X, y = y)

predictor <- Predictor$new(rf_model, data = X, y = y)

shap <- Shapley$new(predictor, x.interest = X[1, ])  # explain first sample
p <- shap$plot()

p <- p +
  theme_minimal(base_size = 14) +       # clean background
  theme(
    panel.grid.major = element_blank(), # remove major gridlines
    panel.grid.minor = element_blank(), # remove minor gridlines
    axis.line = element_line(colour = "black"), # black axes
    legend.position = "right"           # optional: move legend
  ) +
  labs(
    title = "SHAP Feature Importance",
    x = "Feature Value",
    y = "SHAP Contribution"
  )

print(p)

##############Nomogram Creation#######################
#install.packages(c("PASWR","rms"))
library(PASWR)
library("rms")

T_roc <- Dis_combined[ -c(10,11,12) ]
T_roc <- subset(T_roc, T_roc$Histology<3)

T_roc <- T_roc[complete.cases(T_roc$His),]

T_roc$`RPV` <- abs(T_roc$s0)
t.data <- datadist(T_roc)
options(datadist = 't.data')

fit <- lrm(formula = outcome~ Gender + Ethnicity + `RPV`, data = T_roc)
plot(nomogram(fit, fun = function(x)plogis(x)))

#################Draw Forest Plot for Multivariable Regression##################
library(forestplot)
library(caret)

T_roc$Gender <- ifelse(T_roc$Gender==1,"Male","Female")
T_roc$Ethnicity<-ifelse(T_roc$Ethnicity == 1,"Caucasian",ifelse(T_roc$Ethnicity == 3,"Asian","Other"))

set.seed(100)

logitmod1 <- glm(formula = outcome ~ Gender, family = binomial(link = "logit"), data = T_roc)

summary(logitmod)
confint(logitmod)

library(tidyverse)
library(forestmodel)

plot1 <- forest_model(logitmod1)
plot1

logitmod2 <- glm(formula = outcome ~ Ethnicity, family = binomial(link = "logit"), data = T_roc)
logitmod4 <- glm(formula = outcome ~ `RPV`, family = binomial(link = "logit"), data = T_roc)
plot2 <- forest_model(logitmod2)
plot4 <- forest_model(logitmod4)

logitmod <- glm(formula = outcome ~ Gender + Ethnicity + `RPV`, family = binomial(link = "logit"), data = T_roc)

library(ggpubr)

ggarrange(plot1, plot2, plot4, ncol=1, nrow=3)
