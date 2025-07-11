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
1+1
#define a color palette to work with
##
prefix<-"WCA470_min50"
dataset<-"minInd194"#c("minInd0","minInd140","minInd210")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/NGSadmix/"
#fpath<- paste(wd,prefix,"/",dataset[analysis],"/", sep = "") 
fpath<- paste(wd,prefix,"/", sep = "") 
kvals<- 1:15
#load missingness per sample
imiss <- read.table(paste0(fpath,"WCA470.imiss"), header=TRUE)[,c("INDV","F_MISS")]; names(imiss)<-c("Sequence_ID","F_MISS")
hist(imiss$F_MISS)
#
pop<-colnames(read.table(paste(fpath,"/",prefix,".BEAGLE.PL", sep = ""), header = T))[-(1:3)];pop<- pop[seq(1, length(pop), 3)]
list_Q<-paste(fpath,prefix,"_",kvals,".qopt", sep = "")
#
#load full db + determinations, merge them
db<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_2bRADsequencedSamples_v0.tsv",sep="\t")
dets<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_determinations_v0.tsv",sep="\t")
specimens <- pop
db<-db[db$Sequence_ID %in% specimens,]

db<-merge(db,dets[,c("Project_ID",paste("det",1:5,"_species", sep=""))], by = "Project_ID")
db$Sequence_ID == specimens
db$labels <- paste(db$det2_species, sep = "/")

# READ q matrices and categorize hybrids and groups for all K values
db_admix <- db
for(k in 2:15){
    mat_k <- read.table(list_Q[k])
    rownames(mat_k)<- pop; mat_k<- as.matrix(mat_k)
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
  by=list(db_admix$K4),
  FUN=length)


write.table(db_admix, paste0(fpath, "DB_NGSAdmix_groups_WCA583.txt"))
#read.table(paste0(fpath, "DB_NGSAdmix_groups_WCA519.txt"))
##SOMETHING SIMILAR BUT WE'll try to identify F1 and beyond

# READ q matrices and categorize hybrids and groups for all K values
hybrid_categories<-pop
for(k in 2:15){
#rm(db_selK)
db_selK <- db
mat_k <- read.table(list_Q[k])
rownames(mat_k)<- pop; mat_k<- as.matrix(mat_k)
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

hybrid_categories<- cbind(hybrid_categories, db_selK$admix_category);

sums<-cbind.data.frame(sum=rowSums(db_selK[,c("p1","p2","p3")]), cat=db_selK$admix_category)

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

#db_selK$admix_category[rowSums(db_selK[,paste0("test", 1:ncol(pairs))]=="exclude") == ncol(pairs)]

db_selK<-merge(db_selK, imiss, by= "Sequence_ID")

if(is.element(k, 12)){
write.table(db_selK,
  paste0(fpath, "DB_NGSAdmix_K",k,"_categories.txt"),
  row.names = F, quote = T)
}
}
colnames(hybrid_categories)<- c("Sequence_ID", paste0("K", 2:15))
hybrid_categories<-as.data.frame(hybrid_categories)

## pick one K and explore species groupings
k<-12
#rm(db_selK)
db_selK <- db
mat_k <- read.table(list_Q[k])
rownames(mat_k)<- pop; mat_k<- as.matrix(mat_k)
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
#
selK_res <-merge(hybrid_categories, db_selK[,c("Sequence_ID","det2_species","g1")], by="Sequence_ID")
#
pure_selK<-aggregate(selK_res$det2_species, by=list(selK_res[,paste0("K",k)],selK_res$g1), FUN=c)
pure_selK<-pure_selK[pure_selK$Group.1== "pure",]

group_species0<-list()
for(i in 1:k){
  group_each_K<-aggregate(pure_selK$x[i],x=pure_selK$x[i],length);names(group_each_K)<-c("species", "count");group_each_K<-group_each_K[order(group_each_K$count, decreasing = TRUE),]; rownames(group_each_K)<-NULL;group_each_K$group <- paste0("group",i)
  group_species0[[i]]<- group_each_K
}
group_species0


#I'll do one round of removing TWH and swarm, 
undethybs_sp<-aggregate(
db$det2_species[db_selK$admix_category %in% c("swarm", "hybrid", "TWH")],
list(db$det2_species[db_selK$admix_category %in% c("swarm", "hybrid", "TWH")]),
length)
sum(undethybs_sp$x)
##CHECK version 1 of this script for ideas to further clean Dataset





#Create a list of putative-species that correspond to the groups (see db_selK by hand the group species list above has the order of groups mixed-up!!)
# group_species<- data.frame(group=paste0("group",1:12),
#   species=c("auriculata","subsessiliflora","davidsonii-nebularum-bangii",
#   "hirtella", "sorbifolia-parvifolia", "yungasensis",
#  "reticulata", "fagaroides","lechleriana",
#  "ovata", "hirt-lechl(2)", "crassifolia"
# ))

#NEW NAMES (FINAL)
group_species<- data.frame(group=paste0("group",1:12),
  species=c("auriculata","subsessiliflora","bangii",
  "hirtella", "sorbifolia", "yungasensis",
  "reticulata", "fagaroides","lechleriana",
  "ovata", "sp1", "crassifolia"
))


#auriculata is my guess this was considered a hybrid species. group3 is also dudoso

for(i in k:1){
db_selK$g1<-gsub(group_species[i,1],group_species[i,2], db_selK$g1)
db_selK$g2<-gsub(group_species[i,1],group_species[i,2], db_selK$g2)
db_selK$g3<-gsub(group_species[i,1],group_species[i,2], db_selK$g3)
}


# Identify individuals for species pairs to test in gghybrids etc.
# Identify individuals for species pairs to test in gghybrids etc.
pairs<-combn(group_species$species, 2)
for(pair in 1:ncol(pairs)){
  test_name<-paste("test", pair, sep = "")
  db_selK[,test_name]<- "exclude"
  db_selK[db_selK$admix_category=="pure" & db_selK$g1 == pairs[1,pair], test_name]<-pairs[1,pair] 
  db_selK[db_selK$admix_category=="pure" & db_selK$g1 == pairs[2,pair], test_name]<-pairs[2,pair]
  test <- db_selK$Sequence_ID[db_selK$admix_category %in% c("BC1","BC2","F1/F2") & db_selK$g1 %in% pairs[,pair] & db_selK$g2 %in% pairs[,pair]]
  db_selK[db_selK$admix_category %in% c("BC1","BC2","F1/F2") & db_selK$g1 %in% pairs[,pair] & db_selK$g2 %in% pairs[,pair],test_name] <- "test"
}

write.table(db_selK,
  paste0(fpath, "DB_NGSAdmix_K",k,"_categories_with_names.txt"),
  row.names = F, quote = T)


seq(1,1000,36)
#Make a popmap for this dataset for running finestruscture

apopmap_470 <- cbind(db_selK$Sequence_ID, "apop")
write.table(apopmap_470, file = gsub("NGSadmix/","WCA470_apopmap.txt",wd), 
quote = F, row.names = F, col.names=F, sep = "\t")


popmap_470NH <- cbind(db_selK$Sequence_ID[db_selK$admix_category=="pure"],
                      db_selK$g1[db_selK$admix_category=="pure"])
write.table(popmap_470NH , file = gsub("NGSadmix/","WCA470NH_popmap.txt",wd), 
quote = F, row.names = F, col.names=F, sep = "\t")

# bsub -G compute-christine.e.edwards -q general -R "rusage[mem=32GB]" \
#      -a "docker(gcc:12.2.0)" /bin/bash -c \
#      "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/WCA470/WCA482_popmap.txt -O /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/WCA482 -R 0.4 --min-maf 0.05 --vcf -t8"


# #NH FINESTR
# bsub -G compute-christine.e.edwards -q general -R "rusage[mem=32GB]" \
#      -a "docker(gcc:12.2.0)" /bin/bash -c \
#      "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/WCA470_finestr/no_hybrids/WCA470NH_popmap.txt -O /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/WCA470_finestr/no_hybrids -R 0.4 --min-maf 0.05 -H --radpainter -t8"

# #ALL FINESTR
# bsub -G compute-christine.e.edwards -q general -R "rusage[mem=32GB]" \
#      -a "docker(gcc:12.2.0)" /bin/bash -c \
#      "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/WCA470_finestr/all/WCA470_apopmap.txt -O /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/WCA470_finestr/all -R 0.4 --min-maf 0.05 -H --radpainter -t8"


     
