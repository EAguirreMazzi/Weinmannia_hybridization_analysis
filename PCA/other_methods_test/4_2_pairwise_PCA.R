rm(list = ls())
library(vcfR)
library(adegenet)
source("2_hybridization/central_andes/scripts/source_functions.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v3/"
fpath<- paste(wd,"/PCA/pairwise/", sep="")
#Use the full vcf
vcf0<-read.vcfR("2_hybridization/central_andes/all_data/CA546_m4_biallelic_usnp_vcfR.vcf")
#load full db + determinations, merge them
db<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_2bRADsequencedSamples_v0.tsv",sep="\t")
dets<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_determinations_v0.tsv",sep="\t")
db<-merge(db,dets[,c("Project_ID",paste("det",1:5,"_species", sep=""))], by = "Project_ID")
# FIRST CLUMP THOSE SPECIES THAT ARE ONE
db$species<- db$det2_species
db$species[db$species == "davidsonii"]<- "bangii"
db$species[db$species == "nebularum"]<- "bangii"
db$species[db$species == "cundinamarcensis"]<- "subsessiliflora"
aggregate(db$Project_ID,by=list(db$species),FUN=length)
#subset our DB with the specimens in the alignment
db <- db[db$Sequence_ID %in% colnames(vcf0@gt[,-1]),]
dim(db)
#### PCA FOR EACH SPECIES PAIR
species_list<-unique(db$species[db$species != "hybrid"])

#subset vcfs first
pairwise_analysis<-data.frame((matrix(NA,nrow = 45,ncol=6)))
names(pairwise_analysis) <- c("index","species1","species2","title","Nsamples","Nloci")
pairs_genind<- list()
count<-0
for(i in 1:(length(species_list) - 1)){
    for(j in (i + 1):length(species_list)){
        count<- count+1
        tmp_vcf<- vcf0
        specimens<-db$Sequence_ID[db$species %in% c(species_list[i], species_list[j],"hybrid")]
        tmp_vcf@gt <- tmp_vcf@gt[,c("FORMAT",specimens)]
        N <- length(specimens)
        tmp_vcf <- clean_vcf(tmp_vcf,0.4,0.7)
        write.vcf(tmp_vcf, file = paste(fpath,"/vcf/",species_list[i],"_", species_list[j],".vcf.gz", sep = ""))
        tmp_genind <- vcfR2genind(tmp_vcf)
        (row.names(tmp_genind$tab) == db$Sequence_ID[db$Sequence_ID %in% row.names(tmp_genind$tab)])
        tmp_genind$pop<-as.factor(db$species[db$Sequence_ID %in% row.names(tmp_genind$tab)])
        pairs_genind[[count]] <- tmp_genind
        #populate the dataframe
        pairwise_analysis$index[count]<-count
        pairwise_analysis$species1[count]<-species_list[i]
        pairwise_analysis$species2[count]<-species_list[j]
        pairwise_analysis$title[count]<- paste(species_list[i], "vs.", species_list[j])
        pairwise_analysis$Nsamples[count]<-length(row.names(tmp_genind$tab))
        pairwise_analysis$Nloci[count]<-length(tmp_genind$loc.n.all)
        #
    }
}
write.csv(pairwise_analysis, paste(fpath,"pairwise_hybrids_PCA0407.csv", sep = ""))
svg( paste(fpath,"pairwise__hybrids_PCA0407.svg", sep = ""),
     height = 9*4,width =5*4 )
par(mfrow=c(9,5))
for(i in pairwise_analysis$index){
    tmp_genind <- pairs_genind[[i]]
    #extract allelic data (as frequencies) and replace missing values using the accessor tab
    x <- tab(tmp_genind, freq=TRUE, NA.method="mean")
    #then use the PCA procedure (dudi.pca)
    pca.ca <- dudi.pca(x, center=TRUE, scale=FALSE, nf = 3,scannf = FALSE)
    s.class(pca.ca$li, fac=pop(tmp_genind), col=funky(3))
}
dev.off()

pairwise_analysis
pairs_genind


