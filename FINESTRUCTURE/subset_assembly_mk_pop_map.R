rm(list = ls())
library(vcfR)

fpath<-"2_hybridization/central_andes/v6/FINESTRUCTURE/"

index<-read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt", header = T, sep="\t")
#subset all mnus outgroup
index<-index[!index$group == "outgroup",]
dim(index)

write.table(cbind(index$Sequence_ID, index$abbreviation),
     col.names = F, row.names = F, quote = F, sep = "\t",
     file= paste0(fpath, "nonadmixed_popmap.txt"))
# #NH FINESTR
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=8GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/FINESTRUCTURE/nonadmixed_popmap.txt -O /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/FINESTRUCTURE/ -R 0.5 --min-maf 0.01 --radpainter -t8"

