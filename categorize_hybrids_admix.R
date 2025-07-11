rm(list = ls())
library(reshape2)
library(ggpubr)
library(ggplot2)
library(RColorBrewer)
# Function to calculate p-value for each observation
# perm_test <- function(observed, data, n_perm, threshold = 0.8) {
#   # Shift the data to create a null distribution centered around the threshold
#   shifted_data <- data - mean(data) + threshold
  
#   # Generate the permutation distribution
#   perm_means <- replicate(n_perm, mean(sample(shifted_data, size = length(data), replace = TRUE)))
  
#   # Calculate the p-value based on the observed value
#   p_value <- mean(perm_means >= observed)
  
#   return(p_value)
# }

#define a color palette to work with
colors <- brewer.pal(12, "Set3")  # Use Dark2 for sober colors
colors <- c(colors, c("darkgray", "tomato", "forestgreen") )  # Add from Set3 to reach 15
barplot(rep(1, 15), col = colors, border = "white", space = 0.5,
        main = "Sober and Distinctive Colors")
##
wd<- "2_hybridization/central_andes/v4/compare_admixture/"
method <- c("SNMF","STRUCTURE","ADMIXTURE", "NGSadmix" )
dataset <- c("minInd0","minInd140","minInd210")
#load missingness per sample
imiss <- cbind(
read.table("2_hybridization/central_andes/all_data/raw565_R20_minmaf5/WCA420_minInd0.imiss", header=TRUE)[,c("INDV","F_MISS")],
read.table("2_hybridization/central_andes/all_data/raw565_R20_minmaf5/WCA420_minInd140.imiss", header=TRUE)[,c("F_MISS")],
read.table("2_hybridization/central_andes/all_data/raw565_R20_minmaf5/WCA420_minInd210.imiss", header=TRUE)[,c("F_MISS")]
)
names(imiss)<-c("Sequence_ID", dataset)
index<- read.table(text=list.files(wd)[grep(".Q",list.files(wd))], sep = "_")
index$V3<- NULL
index$V4<-as.numeric(gsub(".Q","", index$V4))
names(index) <- c('method', 'dataset', 'K')
index$path_matrix <- paste(wd, list.files(wd)[grep(".Q",list.files(wd))], sep = "")
#LOAD DB for species dets
samples <- read.table(index$path_matrix[1], header = FALSE)$V1
db<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_2bRADsequencedSamples_v0.tsv",sep="\t")
dets<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_determinations_v0.tsv",sep="\t")
db<-db[db$Sequence_ID %in% samples,]
db<-merge(db,dets[,c("Project_ID",paste("det",1:5,"_species", sep=""))], by = "Project_ID")
#
unique(db$det2_species)
#first guess of actual "species"
db$species <- db$det2_species#db$det2_species
db$species[db$species%in%c("nebularum","bangii","davidsonii")] <- "bangii"
db$species[db$species%in%c("cundinamarcensis", "subsessiliflora")] <- "subsessiliflora"
db$species[db$species%in%c("fagaroides", "mariquitae")] <- "fagaroides"
db$species[db$species%in%c("pinnata", "lechleriana")] <- "lechleriana"
species<-unique(db$species)

# READ q matrices and categorize hybrids and groups for all K values
index$path_matrix[index$dataset== "minInd140" & index$method == "NGSadmix"]
db_admix <- db
for(k in 2:15){
    mat_k <- read.table(paste("2_hybridization/central_andes/v4/compare_admixture/NGSadmix_minInd140_K_",k,".Q",sep = ""))
    rownames(mat_k)<- mat_k$V1;mat_k$V1<-NULL; mat_k<- as.matrix(mat_k)
    max_each<-round(apply(mat_k, MARGIN = 1, max ),2)
    # Apply permutation test to each value
    cutoff <- t.test(max_each)$conf.int[1]
    print(paste("for k=", k, " cutoff is ", cutoff))
 
    putative_hybrids <- max_each[max_each <= cutoff]
    
    db_admix[db_admix$Sequence_ID %in% names(putative_hybrids),paste("K",k,sep = "")]<- "hybrid"
    for(i in 1:k){
      db_admix[db_admix$Sequence_ID %in% names(mat_k[,i][mat_k[,i]>= cutoff]),paste("K",k,sep = "")]<- paste("group",i,sep = "") 
    }
}
aggregate(db_admix$Sequence_ID, 
  by=list(db_admix$K7),
  FUN=length)

write.table(db_admix, "2_hybridization/central_andes/v4/NGSadmix/W420CA/DB_NGSAdmix_groups_minInd140.txt")
read.table("2_hybridization/central_andes/v4/NGSadmix/W420CA/DB_NGSAdmix_groups_minInd140.txt")
##SOMETHING SIMILAR BUT WE'll try to identify F1 and beyond

# READ q matrices and categorize hybrids and groups for all K values
rm(db_selK)
db_selK <- db
k=7
mat_k <- read.table(paste("2_hybridization/central_andes/v4/compare_admixture/NGSadmix_minInd140_K_",k,".Q",sep = ""))
rownames(mat_k)<- mat_k$V1;mat_k$V1<-NULL; mat_k<- as.matrix(mat_k)
max_each<-round(apply(mat_k, MARGIN = 1, max ),2)
cutoff <- t.test(max_each)$conf.int[1]
print(paste("for k=", k, " cutoff is ", cutoff))
#extract highest proportion for each taxa
sorted<-apply(mat_k, MARGIN = 1, sort.int,decreasing = TRUE, index.return = TRUE)
top3_vals <- cbind.data.frame(do.call(rbind,lapply(sorted, function(s) s[[1]][1:3])),
  do.call(rbind,lapply(sorted, function(s) paste("group",s[[2]][1:3],sep = ""))))
colnames(top3_vals)<- c("p1","p2","p3","g1","g2","g3")
top3_vals$Sequence_ID <- rownames(top3_vals)

db_selK<- merge(db_selK,top3_vals , by = "Sequence_ID")
db_selK$admix_category <- "pure"
db_selK$admix_category[db_selK$p1 <= cutoff] <- "hybrid"
db_selK$admix_category[db_selK$p1 >= cutoff/2 & db_selK$p2 >= cutoff/2] <- "F1/F2"
db_selK$admix_category[db_selK$admix_category == "hybrid" & db_selK$p1 >= cutoff*0.75 & db_selK$p2 >= cutoff*0.25] <- "BC1"
db_selK$admix_category[db_selK$admix_category == "hybrid" & db_selK$p1 >= cutoff*0.875 & db_selK$p2 >= cutoff*0.125] <- "BC2"
db_selK$admix_category[db_selK$admix_category == "hybrid" & db_selK$p1 >= cutoff*0.33 & db_selK$p2 >= cutoff*0.33 & db_selK$p3 >= cutoff*0.33] <- "TWH"
db_selK$admix_category[db_selK$admix_category == "hybrid" & (db_selK$p1 + db_selK$p2 + db_selK$p3) >= cutoff] <- "swarm"


sums<-cbind.data.frame(sum=rowSums(db_selK[,c("p1","p2","p3")]), cat=db_selK$admix_category)
boxplot(sum~cat, sums)
aggregate(sums$sum, by=list(sums$cat), FUN=length)
# Identify individuals for species pairs to test in gghybrids etc.
pairs<-combn(paste("group", 1:k, sep = ""), 2)
for(pair in 1:ncol(pairs)){
  test_name<-paste("test", pair, sep = "")
  db_selK[,test_name]<- "exclude"
  db_selK[db_selK$admix_category=="pure" & db_selK$g1 == pairs[1,pair], test_name]<-pairs[1,pair] 
  db_selK[db_selK$admix_category=="pure" & db_selK$g1 == pairs[2,pair], test_name]<-pairs[2,pair]
  test <- db_selK$Sequence_ID[db_selK$admix_category %in% c("BC1","BC2","F1/F2") & db_selK$g1 %in% pairs[,pair] & db_selK$g2 %in% pairs[,pair]]
  db_selK[db_selK$admix_category %in% c("BC1","BC2","F1/F2") & db_selK$g1 %in% pairs[,pair] & db_selK$g2 %in% pairs[,pair],test_name] <- "test"
}
db_selK$admix_category[rowSums(db_selK[,paste("test", 1:ncol(pairs),sep="")]=="exclude") == ncol(pairs)]
write.table(db_selK,
  "2_hybridization/central_andes/v4/NGSadmix/W420CA/DB_NGSAdmix_K7_categories_minInd140.txt",
  row.names = F, quote = T)

