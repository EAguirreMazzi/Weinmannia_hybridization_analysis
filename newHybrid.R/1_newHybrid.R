rm(list=objects())
library(vcfR)
library(dartR)
library(hierfstat)
#library(parallelnewhybrid)
NGSAdmixture_version <- "min80";source("2_hybridization/central_andes/scripts/common_info.R")


source("2_hybridization/central_andes/scripts/source_functions.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath<- paste(wd,"newhybrid/", sep="")
dir.create(fpath)


#subset data for each test
vcfR<-read.vcfR("2_hybridization/central_andes/v5/v1/WCA470.SNPfiltr.usnps.vcf.gz")

#load full VCF and db + determinations + selectedK data
#subset data for each test
gl<-vcfR2genlight(vcfR)
gl<-gl.compliance.check(gl)

#select valid tests(aka includind hybrids)
empirical_test_info<- read.table("2_hybridization/central_andes/v5/gghybrid/empirical_test_info_min80.txt", header = T)

#lets make a loop for each test
#i=1
for(i in 1:length(empirical_test_info$test)){
  test<-empirical_test_info$test[i]
  keep_ind<-db$Sequence_ID[!db[,test] == "exclude"]
  gl_tmp <- gl.keep.ind(gl, keep_ind, recalc = TRUE, mono.rm=TRUE)
  gl_tmp <- gl.filter.callrate(gl_tmp, threshold=0.5, mono.rm = TRUE, recalc = TRUE)
  gl_tmp@pop<- as.factor(db[db$Sequence_ID %in% keep_ind,test])
  #gl_tmp@ploidy <- rep(2, length(gl_tmp@ind.names))
  #get fst values for LOCI between source species
  genlight_matrix <- as.matrix(gl_tmp)
  populations <- gl_tmp@pop  # Extract population information
  hierfstat_data <- data.frame(pop = populations, genlight_matrix)
  #remove test individuals from this fst calculation
  #hierfstat_data <- hierfstat_data[,!hierfstat_data$pop == "test"]
  #remove loci with more than 50% missing individuals within this subset
  #hierfstat_data <- hierfstat_data[,which(colSums(is.na(hierfstat_data)) <= nrow(hierfstat_data)*0.5)]
  #Compute fst per.loc and missingness per.loc
  fst_ranked_loci <- wc(hierfstat_data)$per.loc
  fst_ranked_loci$loc.names<- gsub('\\.', ":", gsub("X", "", rownames(fst_ranked_loci)), perl = TRUE)
  fst_ranked_loci<- fst_ranked_loci[order(fst_ranked_loci$FST, decreasing = TRUE),]
  missingness<-data.frame(loc.names=colnames(genlight_matrix),missingness=colSums(is.na(genlight_matrix))/nrow(genlight_matrix))
  fst_ranked_loci<-merge(fst_ranked_loci, missingness, by="loc.names")
  standardise_vals <- function(x, w){((x-min(x))/(max(x)-min(x)))*w}
  fst_ranked_loci$w_sum<-
    standardise_vals(fst_ranked_loci$FST, 0.9)  - 
    standardise_vals(fst_ranked_loci$missingness, 0.1)
  fst_ranked_loci<-fst_ranked_loci[order(fst_ranked_loci$w_sum, decreasing = TRUE),]
  fst_ranked_loci[,"included"]<- FALSE
  fst_ranked_loci[1:200,"included"]<- TRUE
  gl_tmp <- gl.keep.loc(gl_tmp,loc.list = fst_ranked_loci$loc.names[1:200])
  #
  gl2 <- as.matrix(gl_tmp)
  ##get population assignnmet for source
  g0<- empirical_test_info$source0[i]
  g1<- empirical_test_info$source1[i]
  #Lets start shaping the input file for newhybrids
  pop_col<-rownames(gl2)
  pop_col[is.element(gl_tmp$pop,g0)]<-"z0"
  pop_col[is.element(gl_tmp$pop,g1)]<-"z1"
  pop_col[!is.element(gl_tmp$pop,g0)& !is.element(gl_tmp$pop,g1)]<-"  "
  #REplace genotypes in newhyb format
  gl2[gl2 == 2] <- 22
  gl2[gl2 == 1] <- 12
  gl2[gl2 == 0] <- 11
  gl2[is.na(gl2)] <- 0
  n.loci <- ncol(gl2)
  rownum <- seq(1:nrow(gl2))
  gl2 <- data.frame(gl2)
  gl2<- cbind(rownum,pop_col, gl2)
  head(gl2)
  sample_index<- data.frame(index=rownum,parental=pop_col,ID=rownames(gl2))
  rownames(gl2) <- NULL
  colnames(gl2) <- NULL
  #gl2 is ready to export
  dir.create(paste0(fpath,test), recursive = T)
  sink(paste0(fpath,test,"/nhyb.txt"))
  cat(c("NumIndivs ", nrow(gl2), "\n"))
  cat(c("NumLoci ", n.loci, " \n"))
  cat(c("Digits 1\nFormat Lumped \n"))
  MASS::write.matrix(gl2)
  sink()
  #write some other useful stuff
  write.table(fst_ranked_loci, paste0(fpath,test,"/loci_info.txt"), row.names = FALSE, quote = FALSE)
  write.table(sample_index, paste0(fpath,test,"/sample_info.txt"), row.names = FALSE, quote = FALSE)
}


#create a custom:by
# To make the NewHybrids genotype frequency table less stringent for assigning individuals to the Bx category and combine F1 and F2 into a single category, you can modify the frequency classes as follows:
# Relax Bx category assignment: Allow more flexibility in the genotype frequencies. For instance, instead of requiring exact proportions (e.g., 0.5, 0.25, 0.25), you could widen the range of acceptable frequencies for the Bx categories.
# Combine F1 and F2: Define a new "F1_F2" category by merging the criteria for F1 and F2.
# Here’s an updated table reflecting these changes:
path_to_new_TwoGensGtypFreq <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/scripts/newHybrid.R/NewTwoGensGtypFreq.txt"
new_TwoGensGtypFreq<-rbind(
#          11     01      10      11
pure_0 = c(1.0,   0.0,    0.0,    0.0),
pure_1 = c(0.0,   0.0,    0.0,    1.0),
F1     = c(0.1,   0.4,    0.4,    0.1),
F2     = c(0.25,  0.25,   0.25,   0.25),
BX_0   = c(0.4,   0.25,   0.25,   0.1),
BX_1   = c(0.1,   0.25,   0.25,   0.4)
)

sink(path_to_new_TwoGensGtypFreq)
write.table(6, col.names = FALSE, row.names = FALSE, quote = FALSE)
write.table(new_TwoGensGtypFreq, col.names = FALSE , quote = FALSE, sep = "\t")
sink()

writeClipboard(empirical_test_info$test)

# Explanation of Changes:
# Pure Categories (Pure_0 and Pure_1): lower the thresholds so that it alouds more ambiguous genotypes given the amount of admixture.
# F1_F2 Category:
# Combines the F1 and F2 genotype frequencies by averaging their values and allowing a broader range for hybrid categories.
# Bx Categories (0_Bx and 1_Bx):
# Expanded the proportions slightly to accommodate some variation in the genotype frequencies.
# Allows for intermediate individuals to be classified more flexibly.
# This approach should make the model less strict in assigning individuals to specific categories and treat F1 and F2 as a single hybrid class, which may better reflect real-world genetic variation. If you are using software or scripts to implement this, you would need to adjust the classification rules accordingly to reflect these relaxed constraints.

