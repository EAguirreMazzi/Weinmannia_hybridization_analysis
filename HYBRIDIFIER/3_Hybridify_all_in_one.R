rm(list = ls())
library(abc)
library(randomForest)

NGSAdmixture_version <- "min80";source("2_hybridization/central_andes/scripts/common_info.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath<- paste(wd,"hybridifier/", sep="")

fpath_gghybrid<-gsub("hybridifier","gghybrid",fpath)
#Load simulated and observed Hibrid index(hi) data
sim_hi <- read.table(paste0(fpath,"gghybrid_sim_allpairs_min80.txt"), header = T)
#concat and read obs hi
path_to_tests<- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/gghybrid/hindex_min80/"
obs_hi<- do.call(rbind,lapply(paste0(path_to_tests,list.files(path_to_tests)),read.table, header=T))
#get test info
sim_test_info <- read.table("2_hybridization/central_andes/v5/hybridifier/simulated_test_info_min80.txt", header = T)
obs_test_info <- read.table("2_hybridization/central_andes/v5/gghybrid/empirical_test_info_min80.txt", header = T)
## Lets do all in one
#Prepare data and variables for ABC and RF
#1st one simulated data hi posterior did not converged or gave inf and NA values, since this is just training data will remove
#sim_hi <- sim_hi[-which(is.na(sim_hi$h_posterior_mode)),]
#2nd four empirical data hi posterior did not converged or gave NA inf. Ill just remove them because they are not test subjects (are pure)
obs_hi<- obs_hi[!is.na(obs_hi$h_posterior_mode),]
obs_hi[obs_hi$INDLABEL=="cayo_4767_1",]

names(obs_hi)
all_variables <- c("h_posterior_mode","h_cred_int_lower","h_cred_int_upper", "beta_mean", "beta_var", "beta_shape1","beta_shape2")
model_index<-sim_hi$POPID
#RANDOM FOREST
#fist do a test to see wich variables are good predictors
rf0 <- randomForest(factor(model_index) ~., data= sim_hi[,all_variables], ntree=10000, importance=T)
#before predicting data I will select important variables and also merge F1/f2 BXf1/bxf2
#select important variables
varImpPlot(rf0)#partialPlot(rf, sumstats, "h_posterior_mode") #tooo slow
importance<-data.frame(rf0$importance)
vars_ranked_mda<-row.names(importance)[order(importance$MeanDecreaseAccuracy, decreasing = T)][1:4]
vars_ranked_mdg<-row.names(importance)[order(importance$MeanDecreaseGini, decreasing = T)][1:4]
important_variables<-union(vars_ranked_mda, vars_ranked_mdg)
#do the anlysis meging categories that had lot of class.err basically the approach cant distiguish F1 and F2
model_index6<-gsub("F1$", "F1/F2",gsub("F2$", "F1/F2",gsub("BX0_1", "BX0",gsub("BX0_2", "BX0", 
              gsub("BX1_1", "BX1",gsub("BX1_2", "BX1",model_index))))))
#REDO the RF model with this index and the important variables
rf01 <- randomForest(factor(model_index6) ~., data= sim_hi[,all_variables], ntree=10000, importance=T)
importance<-data.frame(rf01$importance)
vars_ranked_mda<-row.names(importance)[order(importance$MeanDecreaseAccuracy, decreasing = T)][1:4]
vars_ranked_mdg<-row.names(importance)[order(importance$MeanDecreaseGini, decreasing = T)][1:4]
important_variables<-union(vars_ranked_mda, vars_ranked_mdg)
varImpPlot(rf01)
rf <- randomForest(factor(model_index6) ~., data= sim_hi[,important_variables], ntree=10000, importance=T)
#THis one looks better 0% classification error!!!!
varImpPlot(rf)
#lets predict hybrid categories in the data now
vote <- predict(rf01, obs_hi[,all_variables], type = "prob")
vote<-data.frame(as.matrix(vote))
names(vote)<- gsub("\\.","_",names(vote)) # just replace the . for a / to keep thing homogeneous
##APROXIMATE BAYESIAN COMPUTATION
#fist calculate the category with the least observations for defining the number of observattions for the cross validation
mincat<-min(aggregate(model_index6, list(model_index6), FUN=length)$x)
n_val<- mincat*0.1 # lets take  10% of the minimum category for the cross validation 
#create the predictive posterior probs
cv <-cv4postpr(model_index6, sumstat = sim_hi[,important_variables], nval = n_val, method = "rejection", tols = 0.005)
#determine posterior model probabilities for empirical data using all data
Ne <-nrow(obs_hi) #number of empirical observations
ABC.summary <- list()
ABC.table <- matrix(NA, Ne, 5)



for (i in 1:Ne){
  abc.emp <- postpr(target = obs_hi[i,important_variables], index = model_index6,
                        sumstat = sim_hi[,important_variables],
                        tol = 0.005, method="rejection")
  ABC.summary[[obs_hi$INDLABEL[i]]] <- summary(abc.emp)
  ABC.table[i,]<- ABC.summary[[obs_hi$INDLABEL[i]]]$Prob
}


ABC.table<-data.frame(ABC.table)
colnames(ABC.table) <- names(ABC.summary[[obs_hi$INDLABEL[i]]]$Prob)
colnames(ABC.table)[3] <- "F1_F2"

#first make sure they are in the same order
names(vote) == names(ABC.table)
categories<-names(ABC.table)
## Categorize RESULTS FROM ABC ANC RF and append sample label to each
names(vote)<- paste0(names(vote), ".RF")
vote <- cbind(vote,
class_RF = categories[unlist(apply(vote,MARGIN = 1, FUN=which.max))],
votes_RF = apply(vote,MARGIN = 1, FUN=max))
names(ABC.table)<- paste0(names(ABC.table), ".ABC")
ABC.table <- cbind(ABC.table,
class_ABC = categories[unlist(apply(ABC.table,MARGIN = 1, FUN=which.max))],
prob_ABC = apply(ABC.table,MARGIN = 1, FUN=function(x){max(x, na.rm = TRUE)}))
# merge gghybrid results + RF and ABC classification probabilities in ONE df

all_data <- cbind(obs_hi, vote, ABC.table)
names(all_data)

sum(all_data$class_ABC == all_data$class_RF)/Ne
hist(all_data$prob_ABC[all_data$prob_ABC<0.8])
sum(all_data$prob_ABC<0.6)

hist(all_data$votes_RF)
sum(all_data$votes_RF<0.6)

write.table(all_data,
  file=paste0(fpath, "hybridifier_allpairs_min80.txt"), 
  col.names = TRUE,
  row.names = TRUE, quote = FALSE)


#export RF diagnostic results
write.table(round(rf0$confusion,3),
  file=paste0(fpath, "votes_Confusion_matrix_8cat_min80.txt"), 
  col.names = TRUE,
  row.names = TRUE, quote = FALSE)
write.table(round(rf$confusion,3),
  file=paste0(fpath,"Confusion_matrix_6cat_min80.txt"), 
  col.names = TRUE,
  row.names = TRUE, quote = FALSE)

svg(paste0(figures, "random_forest_variable_importance_6catmodel_min80.svg"))
varImpPlot(rf01,
 main="Random Forest variable importance", 
 color= rev(ifelse(all_variables %in% important_variables, "blue","black")))#this does not make sense but works
dev.off()

list.files(fpath)


library(gridExtra)

svg(paste0(figures, "random_forest_classification_error_6catmodel.svg"))
plot(tableGrob(round(rf01$confusion,3)))
dev.off()
