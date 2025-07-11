source("2_hybridization/central_andes/scripts/common_info.R")

db$Sequence_ID[db$admix_category=="pure"]


write.table(
cbind(db$Sequence_ID[db$admix_category=="pure"], db$g1[db$admix_category=="pure"]),
file="2_hybridization/central_andes/v5/FineSTRUCTURE/W239/popmap.txt", quote = F, col.names = F, row.names = F, sep = "\t")


# #NH FINESTR
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=32GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/W239/popmap.txt -O /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/W239 -R 0.4 --min-maf 0.05 --radpainter -t8"
