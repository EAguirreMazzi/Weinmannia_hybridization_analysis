rm(list = ls())

library(reshape2)
library(ggpubr)
library(ggplot2)
library(RColorBrewer)
NGSAdmixture_version <- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")

report<-aggregate(db$admix_category, list(db$admix_category), FUN=length)
report$P<-report$x/470

sum(report$x)
(132+27)/470
##470*(6/15)
prefix<-"WCA470_min80"
dataset<-"minInd235"#c("minInd0","minInd140","minInd210")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/NGSadmix/"
#fpath<- paste(wd,prefix,"/",dataset[analysis],"/", sep = "") 
fpath<- paste(wd,prefix,"/", sep = "") 
kvals<- 1:15
#load missingness per sample
imiss <- read.table(paste0(fpath,"WCA470.imiss"), header=TRUE)[,c("INDV","F_MISS")]; names(imiss)<-c("Sequence_ID","F_MISS")
hist(imiss$F_MISS)
#
pop<-colnames(read.table(paste(fpath,"/",prefix,".BEAGLE.PL", sep = ""), header = T))[-(1:3)];pop<- pop[seq(1, length(pop), 3)]

bestreps <- read.table(paste0(fpath, "best_reps_list_min80.txt"), header=T)

list_Q<- bestreps$path

#load full db + determinations, merge them

db<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_2bRADsequencedSamples_v0.tsv",sep="\t")
dets<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_determinations_v0.tsv",sep="\t")


specimens <- pop
db<-db[db$Sequence_ID %in% specimens,]

db<-merge(db,dets[,c("Project_ID",paste("det",0:5,"_species", sep=""))], by = "Project_ID")
db$Sequence_ID == specimens
db$labels <- paste(db$det2_species, sep = "/")

# READ q matrices and categorize hybrids and groups for all K values
#read.table(paste0(fpath, "DB_NGSAdmix_groups_WCA519.txt"))
##WE'll not try to identify F1 and beyond here is too COMPLOCATE SEE PREVIOUS VERSION OF THIS SCRIPT
# READ q matrices and categorize hybrids and groups for all K values
hybrid_categories<-pop
#for(k in 2:15){
k<-10
#rm(db_selK)
db_selK <- db
mat_k <- read.table(list_Q[k])
rownames(mat_k)<- pop; mat_k<- as.matrix(mat_k)
max_each<-round(apply(mat_k, MARGIN = 1, max ),2)
ttest <-t.test(max_each)
cutoff <- ttest$conf.int[1]
print(paste("for k=", k, " cutoff is ", cutoff))

sum(max_each <= cutoff)
sum(max_each <= cutoff/2)


if(k==10){
  svg(paste0(figures,"FIGURE_S3_min80.svg"))
  hist<-hist(max_each, breaks=50)
  hist(max_each, breaks=50,ylim= c(-3, 75), xlab="Maximim admixture proportion of each individual (K=12)",
  col=ifelse(hist$breaks <= cutoff, "white", "gray") , main="")
  axis(2, at = seq(0, 75, by = 5))
  par(new = TRUE)  # Allow new plot on top of the existing one
  boxplot(max_each, horizontal = TRUE, at =-3, add = TRUE, axes = FALSE, boxwex = 5, col = "white")
  #abline(v=ttest$estimate, col="blue", lty=1)
  abline(v=ttest$conf.int[1], col="blue", lty=2, lwd=3)
  #abline(v=ttest$conf.int[2], col="blue", lty=2)
  legend(x=0.4,y=40, legend = c("Putative hybrids", "Pure"), fill=c("white", "gray"))
  dev.off()
}
#extract highest proportion for each taxa
sorted<-apply(mat_k, MARGIN = 1, sort.int,decreasing = TRUE, index.return = TRUE)
top3_vals <- cbind.data.frame(do.call(rbind,lapply(sorted, function(s) s[[1]][1:3])),
  do.call(rbind,lapply(sorted, function(s) paste("group",s[[2]][1:3],sep = ""))))
colnames(top3_vals)<- c("p1","p2","p3","g1","g2","g3")
top3_vals$Sequence_ID <- rownames(top3_vals)

db_selK<- merge(db_selK,top3_vals , by = "Sequence_ID")
db_selK$admix_category <- "pure"
db_selK$admix_category[db_selK$p1 <= round(cutoff,2)] <- "hybrid"
db_selK$admix_category[db_selK$p1 <= round(cutoff/2,2) & db_selK$p2 <= round(cutoff/2,2)]<- "exclude"


db_selK$det1_species[db_selK$admix_category == "hybrid"]

#db_selK$admix_category[rowSums(db_selK[,paste0("test", 1:ncol(pairs))]=="exclude") == ncol(pairs)]
#db_selK<-merge(db_selK, imiss, by= "Sequence_ID")

## NOW Lets use the above df to K explore species groupings
pure_selK <-db_selK[db_selK$admix_category == "pure",]
group_taxa <- aggregate(pure_selK$Project_ID, by=list(group=pure_selK$g1, taxa=pure_selK$det2_species), FUN=length)
group_species0<-list()
for(i in 1:k){
  group_species0[[i]]<-group_taxa[group_taxa$group == paste0("group", i),]
}
group_species0
#NEW NAMES (FINAL) THIS SCRIPT CAN BE LOADED source(common_info.R)
group_species_new<- data.frame(group=paste0("group",1:10),
  species=c("reticulata",
            "bangii",
            "yungasensis",
            "fagaroides",
            "subsessiliflora",#5
            "crassifolia",#6
            "lechleriana",#7
            "ovata",#8
            "sorbifolia",#9
            "hirtella"
))
group_species_new$color        <-  paleta[1:10]
group_species_new$abbreviation <-  substr(group_species_new$species,1,4)

#auriculata is my guess this was considered a hybrid species. group11 is also dudoso

for(i in k:1){
db_selK$g1<-gsub(group_species[i,1],group_species[i,2], db_selK$g1)
db_selK$g2<-gsub(group_species[i,1],group_species[i,2], db_selK$g2)
db_selK$g3<-gsub(group_species[i,1],group_species[i,2], db_selK$g3)
}


# Identify individuals for species pairs to test in gghybrids etc.
pairs<-combn(group_species$species[1:10], 2)

for(pair in 1:ncol(pairs)){
  test_name <- paste("test", pair, sep = "")
  db_selK[,test_name]<- "exclude"
  db_selK[db_selK$admix_category=="pure" & db_selK$g1 == pairs[1,pair], test_name]<-pairs[1,pair] 
  db_selK[db_selK$admix_category=="pure" & db_selK$g1 == pairs[2,pair], test_name]<-pairs[2,pair]
  test <- db_selK$Sequence_ID[db_selK$admix_category %in% c("hybrid") & db_selK$g1 %in% pairs[,pair] & db_selK$g2 %in% pairs[,pair]]
  db_selK[db_selK$admix_category %in% c("hybrid") & db_selK$g1 %in% pairs[,pair] & db_selK$g2 %in% pairs[,pair],test_name] <- "test"
}


write.table(db_selK,
  paste0(fpath, "DB_NGSAdmix_K",k,"_categories_with_names.txt"),
  row.names = F, quote = T)




#write.table(rbind(group_species_new,group_species[13:17,]), file=paste0(fpath, "group_species_colors.txt"),
#    row.names = F, col.names = T, quote=F, sep="\t")

  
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


     
