
rm(list = ls())

prefix<-"phy10X"
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/phylogeny/"
#fpath<- paste(wd,prefix,"/",dataset[analysis],"/", sep = "") 
fpath<- paste(wd,prefix,"/", sep = "") 

#Load db with results from admixture and hybridifier then apply stringent filters to avoind including hybrids
db_selK<-read.table("2_hybridization/central_andes/v5/NGSadmix/WCA470_min50/DB_NGSAdmix_K12_categories_with_names.txt", header = TRUE)
#make a list of samples for analysis that rely on the phylogeny
db_phy<-db_selK[db_selK$admix_category == "pure" & db_selK$p1 > 0.80,]

samples_keep<-c()
for(sp in unique(db_phy$g1)){
  tmp<-db_phy[db_phy$g1 == sp,]
  index<-sort(tmp$p1, index.return=TRUE, decreasing = TRUE)$ix[1:10]
  index<-index[!is.na(index)]
  samples_keep<- c(samples_keep,tmp$Sequence_ID[index])
}
db_phy<-db_phy[db_phy$Sequence_ID %in% samples_keep,]
aggregate(db_phy$Sequence_ID, by=list(db_phy$g1, db_phy$CountryName), FUN=length)
outgroup <- c("fuen_22001_1","fuen_22003_1",
              "sego_1_2","sego_2_1","sego_3_1","sego_4_1","sego_5_1",
              "rhum_157_1","gori_159_1",
              "rhum_158_1","rhum_160_1","rhum_161_1","rhum_165_1","rhum_168_1")
outgroup_sp <- c(rep("boliviensis",2),
                 rep("trichosperma",5),
                 rep("mauritiana",2),
                 rep("tinctoria",5))


popmap_phy<-c(db_phy$Sequence_ID, outgroup)
popmap_phy<- cbind(popmap_phy, paste0("W", stringr::str_pad(seq_along(popmap_phy),3,pad = "0")))


write.table(popmap_phy, file = paste0(fpath,prefix,"_indiv_popmap.txt"), 
quote = F, row.names = F, col.names=F, sep = "\t")


#NOW create a population map for building the species tree
popmap_sp_phy<-c(db_phy$Sequence_ID, outgroup)
abreviations<- cbind(c(db_phy$g1, outgroup_sp),substr(popmap_sp_phy[,2],1,4))
popmap_sp_phy<-cbind(popmap_sp_phy, abreviations[,2])
write.table(popmap_sp_phy, file = paste0(fpath,prefix,"_species_tree_popmap.txt"), 
quote = F, row.names = F, col.names=F, sep = "\t")

#Use the same spp tree but for for Dsuite
sets <-popmap_sp_phy
sets[,2] <- ifelse(sets[,2] %in% c("boli","tric","tinc","maur"),"Outgroup",popmap_D_phy[,2])
write.table(sets, file = paste0(gsub("phylogeny","Dsuite",fpath),"SETS.txt"), 
quote = F, row.names = F, col.names=F, sep = "\t")

#BSUB command to create new assembly(PHYLIP) for specimen tree
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=8GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/phy_10X/min30/phy10X_indiv_popmap.txt -O /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/phy_10X/min40/ -R 0.40 --min-maf 0.05 --phylip-var-all -t8"

#BSUB command to create new assembly(PHYLYP) for species tree
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=16GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/phy_10X/species_tree/phy10X_species_tree_popmap.txt -O /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/phy_10X/species_tree/ -R 0.40 --min-maf 0.05 --phylip-var-all -t8"


#BSUB command to create new assembly (VCF) for Dsuite svdQuartets ETC 
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=16GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/phy_10X/species_tree/phy10X_species_tree_popmap.txt -O /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/phy_10X/min40_vcf/ -R 0.40 --min-maf 0.05 --vcf -t8"









db_hybridifier<-read.table("2_hybridization/central_andes/v5/hybridifier/hybridifier_allpairs.txt.txt", header = TRUE)
#same procedure as in plotting
db_hybridifier$category<- ifelse(db_hybridifier$prob_ABC>=0.7, db_hybridifier$class_ABC, ifelse(db_hybridifier$votes_RF>=0.6, db_hybridifier$class_RF,""))












#make a list of samples for analysis that rely on the phylogeny
#get all pure individuals from admixture that have Q > 0.8 
db_phy<-db_selK[db_selK$admix_category == "pure" & db_selK$p1 > 0.85,]
dim(db_phy)

#now use hybridifier to filter all those putative pures if they are not pure in any test we exclude them
db_hybridifier_pure <- db_hybridifier[db_hybridifier$INDLABEL %in% db_phy$Sequence_ID,]
mean_hi<-aggregate(db_hybridifier_pure$h_posterior_mode, by=list(db_hybridifier_pure$INDLABEL), FUN=mean)
min_ABC_prob<-aggregate(db_hybridifier_pure$prob_ABC, by=list(db_hybridifier_pure$INDLABEL), FUN=min)
min_RF_prob<-aggregate(db_hybridifier_pure$votes_RF, by=list(db_hybridifier_pure$INDLABEL), FUN=min)
#min prob are ALL 1 so not quite useful!, but a good sign, I will use mean
pure0_index<-which(db_hybridifier_pure$h_posterior_mode < 0.1)
pure1_index<-which(db_hybridifier_pure$h_posterior_mode > 0.9)
candidate_index<-union(pure0_index, pure1_index)
db_hybridifier_pure<- db_hybridifier_pure[candidate_index,]

#Lets see how many individuals of each species survived this filtering
#first remove duplicated that arise from all test
candidate_count <-aggregate(db_hybridifier_pure$analysis, by=list(POPID=db_hybridifier_pure$POPID,INDLABEL=db_hybridifier_pure$INDLABEL), FUN=length)
#now lets count how many indidivuals per species
(candidate_count <-aggregate(candidate_count$INDLABEL, by=list(POPID=candidate_count$POPID), FUN=length))
#it does not look too bad


unique(db_hybridifier_pure$INDLABEL[db_hybridifier_pure$POPID =="crassifolia"])


db_hybridifier_pure<-db_hybridifier_pure[db_hybridifier_pure$INDLABEL %in% phy10_v0$V1,] 


:





                       POPID  x
1                   auriculata  7
2                  crassifolia  7
3  davidsonii-nebularum-bangii  9
4                   fagaroides 16
5                hirt-lechl(2)  1
6                     hirtella 16
7                  lechleriana 25
8                        ovata 17
9                   reticulata 15
10       sorbifolia-parvifolia  7
11             subsessiliflora 15
12                 yungasensis  9


phy10_v0<-read.table("2_hybridization/central_andes/v5/phylogeny/phy_10X/phy_10_indiv_popmap.txt")
