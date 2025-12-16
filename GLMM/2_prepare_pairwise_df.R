rm(list = ls())

## HybrID

library(ape)
library(reshape2)
#
source("2_hybridization/central_andes/scripts/GLMM/custom_functions.R")

NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath<- paste(wd,"GLMM/", sep="")
#Load classification results
#load hybrid proportions and number tables
fpath<- paste(wd,"hybridifier/", sep="")
test_summary <- read.table(file = paste0(fpath, "Hybrid_summary_table.txt"))
prop_test_hybrids <- read.table(file = paste0(fpath, "proportion_test_allhybrids.txt"))
prop_test_F12 <- read.table(file = paste0(fpath, "proportion_test_f12.txt"))
prop_test_BX <- read.table(file = paste0(fpath, "proportion_test_bx.txt"))
#Now merge category and cound data
colnames(prop_test_hybrids)<- paste0(colnames(prop_test_hybrids),"_all")
colnames(prop_test_F12)<- paste0(colnames(prop_test_F12),"_F12")
colnames(prop_test_BX)<- paste0(colnames(prop_test_BX),"_BX")
test_summary<- cbind(test_summary,
      prop_test_hybrids[,c("estimate_proportion_all", "p_val_all")],
      prop_test_F12[,c("estimate_proportion_F12", "p_val_F12")],
      prop_test_BX[,c("estimate_proportion_BX", "p_val_BX")])

test_summary

#first complete information or those pairs of species where no hybrids were detected
#basically count how many speciemesn there are and complete the data
test_with_no_hybrids<-paste0("test", 1:45)[!paste0("test", 1:45) %in% test_summary$test]
pairs_with_no_hybrids <-data.frame(matrix(0,nrow= length(test_with_no_hybrids), ncol =ncol(test_summary) ))
names(pairs_with_no_hybrids) <- names(test_summary)
pairs_with_no_hybrids$test <- test_with_no_hybrids
pairs_with_no_hybrids$Nloci <- pairs_with_no_hybrids$p_val_all <- pairs_with_no_hybrids$p_val_F12 <- pairs_with_no_hybrids$p_val_BX <- NA

for(i in seq_along(pairs_with_no_hybrids$test)){
    vect<-db[,pairs_with_no_hybrids$test[i]]
    vect<-vect[!vect=="exclude"]
    pairs_with_no_hybrids$source0[i] <- unique(vect)[1]
    pairs_with_no_hybrids$source1[i] <- unique(vect)[2]
    pairs_with_no_hybrids$Nindiv[i]  <- length(vect)
    pairs_with_no_hybrids$Pure[i]  <- length(vect)
}
hybrid_complete<-rbind.data.frame(test_summary, pairs_with_no_hybrids)

names(hybrid_complete)

#complete the reverse(this is needed to make the matrix symetric when plotting)
hybrid_complete_rev<-hybrid_complete[,c(1:3, 5,4, 6:7, 9,8, 10:15)]

names(hybrid_complete_rev)<- names(hybrid_complete)
hybrid_complete<-rbind(hybrid_complete,hybrid_complete_rev)

#load pairwise metrics
fpath<- paste(wd,"GLMM/", sep="")
alt_dist<-read.table(paste0(fpath,"elevation_overlap_df_all_pure.txt"), header = TRUE, sep = "\t")
geo_dist<-read.table(paste0(fpath,"geographic_distance_all_pure.txt"), header = TRUE, sep = "\t")
phy_dist<-read.table(paste0(fpath,"phylogenetic_distance_ALL.txt"), header = TRUE, sep = "\t")
fst_dist<-read.table(paste0(fpath,"FST_all_pure.txt"), header = TRUE, sep = "\t")
#merge the pairwise data
#fisrt prepare phy_data
dim(alt_dist);dim(geo_dist);dim(fst_dist);dim(phy_dist)
distances <- merge(fst_dist,
merge(alt_dist, geo_dist, 
by=c("source0","source1")),by=c("source0","source1"))
#remove diagonal observations(if it would be a square pairwise matrix)
distances<-distances[!distances$source0 == distances$source1,]
distances <-merge(distances, phy_dist, by=c("source0","source1"))

#NOW MERGE ALL (create data frame that will input the GLMM and for plots)
df_lm <- merge(hybrid_complete, distances, by=c("source0","source1"))
dim(df_lm)
names(df_lm)




write.table(df_lm, row.names=FALSE, col.names=TRUE, sep="\t", quote=FALSE,
            file=paste0(fpath, "Ready_data_frame.txt"))

df_lm[df_lm$test=="test45",]
