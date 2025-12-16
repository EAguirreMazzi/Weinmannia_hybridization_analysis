rm(list = ls())

library(dartR)
library(vcfR)
library(SNPfiltR)

wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"phylogenomics/SVDQ/")
dir.create(fpath)
outpath<- paste0(fpath,"filt_10X")
dir.create(outpath)

#all snps
#gl<-(paste0(gsub("Dsuite","SVDQ",fpath), prefix,"_SNPfiltr.allsnps.vcf.gz"))
#usnps
#read vcf filter and load it to dartR
vcfR_created<- "yes"
if(vcfR_created == "no"){
vcfR <- read.vcfR("2_hybridization/central_andes/v6/phylogenomics/indiv_ALL/populations.snps.vcf")
vcfR <- missing_by_sample(vcfR,cutoff=0.6)
vcfR <- missing_by_snp(vcfR,cutoff=0.5)
vcfR <- min_mac(vcfR,min.mac=1)
vcfR <- distance_thin(vcfR, 36)
write.vcf(vcfR, paste0(outpath, "filt10X.vcf.gz"))
};rm(vcfR)
#
gl<-gl.read.vcf(paste0(outpath, "filt10X.vcf.gz"))
gl<- gl.compliance.check(gl)

#read popmap and assign populations (needed for SVDquartets if using more than one individual per species/population)
popmap<-read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt", sep = "\t", header = T)
popmap<- popmap[popmap$Sequence_ID %in% gl$ind.names,]
popmap$Sequence_ID[match(popmap$Sequence_ID , gl$ind.names)] == gl$ind.names 
gl$pop<- factor(popmap$species[match(popmap$Sequence_ID , gl$ind.names)])

#filter downsample overrepresented species (skip)
count_per_species<-aggregate(popmap$Sequence_ID, list(popmap$species), length)
#select 10 for each of for these species (Its extremely slow if you have many):
gt10_sp<-count_per_species$Group.1[count_per_species$x > 7]
p4<-"tmp";gl.report.callrate(gl, method="ind", save2tmp=TRUE);tmp<- tempfile();sink(tmp);gl.report.callrate(gl, "ind");sink();skip<-grep("ind_name",readLines(tmp))-1
callrate<-read.table(tmp, skip = skip, nrows=length(gl$ind.names), header=TRUE)

samples_to_drop<-c()
for(i in seq_along(gt10_sp)){
  tmp<-callrate[callrate$pop == gt10_sp[i],]
  tmp<- tmp[order(tmp$missing_data, decreasing = TRUE),]
  samples_to_drop<-c(samples_to_drop,tmp$ind_name[1:(length(tmp$ind_name)-10)])
}
gl <- gl.drop.ind(gl, ind.list=samples_to_drop,mono.rm=TRUE, recalc=TRUE)
#create nexus file for svdq
gl2svdquartets(gl,
                outfile = "filt_10X.nex",
                outpath = outpath)

#Edit the svdquartets block in the file to adjust analysis then run on cluster (or locally)

bsub -G compute-christine.e.edwards -q general -R "rusage[mem=32GB]" \
     -a "docker(python:2.7)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/paup/paup4a168_ubuntu64 ./filt_10X.nex -n"

bsub -G compute-christine.e.edwards -q general -R "rusage[mem=32GB]" \
     -a "docker(python:2.7)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/paup/paup4a168_ubuntu64 ./ALL_notaxpar.nex -n"





