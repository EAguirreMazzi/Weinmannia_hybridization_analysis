rm(list = ls())

library(dartR)

wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"phylogenomics/SVDQ/")
dir.create(fpath)
#all snps
#gl<-(paste0(gsub("Dsuite","SVDQ",fpath), prefix,"_SNPfiltr.allsnps.vcf.gz"))
#usnps
gl<-gl.read.vcf("2_hybridization/central_andes/v6/phylogenomics/species_tree_12X/populations.snps.vcf")
gl<- gl.compliance.check(gl)

#read popmap and assign populations
popmap<-read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt", sep = "\t", header = T)
popmap<- popmap[popmap$Sequence_ID %in% gl$ind.names,]
popmap$Sequence_ID[match(popmap$Sequence_ID , gl$ind.names)] == gl$ind.names 
gl$pop<- factor(popmap$species[match(popmap$Sequence_ID , gl$ind.names)])
#Keep one SNP per locus
keep_first_snp <- gl$loc.names[!duplicated(gl$chromosome)]
keep_last_snp <- gl$loc.names[!duplicated(gl$chromosome,fromLast=TRUE)]
gl<- gl.keep.loc(gl,loc.list = keep_first_snp)
#keep x indivper locus

#create nexus file for svdq
gl2svdquartets(gl,
                outfile = "species_tree_12X.nex",
                outpath = fpath)

#Edit the file a bit then run on cluster (or locally)

bsub -G compute-christine.e.edwards -q general -R "rusage[mem=32GB]" \
     -a "docker(python:2.7)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/paup/paup4a168_ubuntu64 ./ALL_taxpar.nex -n"

bsub -G compute-christine.e.edwards -q general -R "rusage[mem=32GB]" \
     -a "docker(python:2.7)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/paup/paup4a168_ubuntu64 ./ALL_notaxpar.nex -n"





