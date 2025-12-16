rm(list = ls())

library(dartR)

wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"phylogenomics/RAxML/")
outpath<- paste0(fpath,"filt_10X")
#use same dataset as in SVDQ
nexus<-ape::read.nexus.data("2_hybridization/central_andes/v6/phylogenomics/SVDQ/filt_10X/filt_10X.nex")
#we lost boliviensis here not a problem was outgroups (problematically)
#read popmap and assign populations
popmap<-read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt", sep = "\t", header = T)
popmap<- popmap[popmap$Sequence_ID %in% names(nexus),]
#just make a popmap and make the assembly in stacks
dim(popmap)
popmap[,c("Sequence_ID","species")]
popmap[,c("Sequence_ID","index")]

write.table(popmap[,c("Sequence_ID","species")], file=paste0(outpath,"/species_tree/popmap.txt"), col.names = F, row.names = F, quote = F, sep = "\t")
write.table(popmap[,c("Sequence_ID","index")], file=paste0(outpath,"/specimen_tree/popmap.txt"), col.names = F, row.names = F, quote = F, sep = "\t")

#then build the assemblies
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=8GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/RAxML/filt_10X/species_tree/popmap.txt -O /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/RAxML/filt_10X/species_tree/ -R 0.40 --min-maf 0.05 --phylip-var-all -t8"
#Make a vcf for this guys as well (use species popmap or not does not make much difference since we don't filter within pops)
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=8GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/RAxML/filt_10X/species_tree/popmap.txt -O /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/RAxML/filt_10X/species_tree/ -R 0.50 --min-maf 0.05 --vcf -t8"

#FOR SPECIMEN TREE
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=8GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/RAxML/filt_10X/specimen_tree/popmap.txt -O /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/RAxML/filt_10X/specimen_tree/ -R 0.40 --min-maf 0.05 --phylip-var-all -t8"
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=8GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/RAxML/filt_10X/specimen_tree_R20/popmap.txt -O /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/RAxML/filt_10X/specimen_tree_R20/ -R 0.20 --min-maf 0.05 --phylip-var-all -t8"
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=8GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/RAxML/filt_10X/specimen_tree_R30/popmap.txt -O /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/RAxML/filt_10X/specimen_tree_R30/ -R 0.30 --min-maf 0.05 --phylip-var-all -t8"
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=8GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/RAxML/filt_10X/specimen_tree_R50/popmap.txt -O /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/RAxML/filt_10X/specimen_tree_R50/ -R 0.50 --min-maf 0.05 --phylip-var-all -t8"
#then run phylogenies
#sed -i '$d' populations.all.phylip #RUN THIS ONLY ONCE WILL REMOVE THRASH AT THE END OF FILE
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=32GB]" \
     -a "docker(condaforge/mambaforge)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/conda/envs/ipyrad_pkg/bin/raxmlHPC-PTHREADS-AVX2 -f a -s /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/RAxML/filt_10X/species_tree/populations.all.phylip -x 12345 -p 12345 -m GTRCAT -# 200 -T16 -n species_tree"
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=32GB]" \
     -a "docker(condaforge/mambaforge)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/conda/envs/ipyrad_pkg/bin/raxmlHPC-PTHREADS-AVX2 -f a -s ./populations.all.phylip -p 12345 -x 12345 -m GTRCAT -T16 -# 200 -n tree_search_a"

