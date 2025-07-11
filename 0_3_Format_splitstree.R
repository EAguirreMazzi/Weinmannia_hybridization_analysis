rm(list=ls())
library(adegenet)
library(vcfR)
source("2_hybridization/central_andes/scripts/source_functions.R")
#Filesystem
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v3/"
#load full db + determinations, merge them
db<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_2bRADsequencedSamples_v0.tsv",sep="\t")
dets<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_determinations_v0.tsv",sep="\t")
db<-merge(db,dets[,c("Project_ID",paste("det",1:5,"_species", sep=""))], by = "Project_ID")
#clum togheter taxa that belong to same species (nomenclature issues)
db$species<- db$det2_species
db$species[db$species == "davidsonii"]<- "bangii"
db$species[db$species == "nebularum"]<- "bangii"
db$species[db$species == "cundinamarcensis"]<- "subsessiliflora"
# #Load vcf
vcfg1<-read.vcfR(paste(wd,"data/CA_G1_m25.vcf.gz", sep = ""))
vcfg2<-read.vcfR(paste(wd,"data/CA_G2_m25.vcf.gz", sep = ""))
#subset db for samples group
db<-db[db$Sequence_ID %in% c(colnames(vcfg2@gt[,-1]),colnames(vcfg1@gt[,-1])),]
# colors in html format for splitstree
color_species<- data.frame(species=unique(db$species),
  color=c("yellow", "blue", "red", "green", "purple", "orange", "cyan", "magenta", "brown", "pink", "gray"))
db<-merge(color_species,db, by="species")
db$html_color_labels<- paste("<size \"24\"><bg ",db$color,">",db$species,"_",gsub("_","",abbreviate(db$Project_ID)),sep = "")


#subset db for each group
dbg1<-db[db$Sequence_ID %in% colnames(vcfg1@gt[,-1]),]
dbg2<-db[db$Sequence_ID %in% colnames(vcfg2@gt[,-1]),]
#export concatenated SNPS as phylip
g1_taxa<-vcfR2phy(vcfg1,paste(wd,"data/CA_G1_m25.phy", sep = ""))
g2_taxa<-vcfR2phy(vcfg2,paste(wd,"data/CA_G2_m25.phy", sep = ""))
#create taxon label format for splitstree
#dbg1<-dbg1[order(match(dbg1$Sequence_ID,g1_taxa)),]
#dbg2<-dbg2[order(match(dbg1$Sequence_ID,g1_taxa)),]
write.table(dbg1[,c("Sequence_ID","html_color_labels")], paste(wd,"data/CA_G1_m25_taxon.tsv", sep = ""),sep = "\t", quote = F, row.names = FALSE, col.names = FALSE)
write.table(dbg2[,c("Sequence_ID","html_color_labels")], paste(wd,"data/CA_G2_m25_taxon.tsv", sep = ""),sep = "\t", quote = F, row.names = FALSE, col.names = FALSE)
