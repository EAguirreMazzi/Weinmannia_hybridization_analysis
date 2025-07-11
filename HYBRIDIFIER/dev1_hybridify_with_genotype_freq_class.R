rm(list = ls())
library(adegenet)
library(dartR)
#
source("2_hybridization/central_andes/scripts/source_functions.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/"
fpath<- paste(wd,"hybridifier/", sep="")
dir.create(paste0(fpath, "structure"), recursive = TRUE)
#load(paste0(fpath,"hybridifier.Rdata"))
#load full VCF and db + determinations + selectedK data
gl<-gl.read.vcf("2_hybridization/central_andes/v5/v1/WCA470.SNPfiltr.usnps.vcf.gz")
gl<-gl.compliance.check(gl)
#
db<-read.table("2_hybridization/central_andes/v5/NGSadmix/WCA470_min50/DB_NGSAdmix_K12_categories_with_names.txt", header = TRUE)
empirical_test_info<- read.table(file= paste0(gsub("hybridifier","gghybrid",fpath), "empirical_test_info.txt"),header = T)
#
test_info <- data.frame(matrix(nrow = length(empirical_test_info$test), ncol= 5))
colnames(test_info) <- c("test",  "Nloci", "Nindiv","source0", "source1")
test_info$test<- empirical_test_info$test
#





i<-1
for(i in seq_along(test_info$test)){
  test<- empirical_test_info$test[i]
  sample_to_keep<- db$Sequence_ID[!db[,test] %in% c("exclude" ,"test")]
  population <- db$g1[!db[,test] %in% c("exclude" ,"test")]
  s0 <- empirical_test_info$source0[i]
  s1 <- empirical_test_info$source1[i]
  #subset data for each test
  gl_test<-gl.keep.ind(gl,ind.list =sample_to_keep,recalc=TRUE, mono.rm=TRUE)
  gl_test<- gl.filter.callrate(gl_test,threshold = 0.5)
  gl_test$pop<-factor(population, levels = unique(population))
  #
  gl0<-gl.keep.pop(gl_test, pop.list = s0, recalc = TRUE)
  gl1<-gl.keep.pop(gl_test, pop.list = s1, recalc = TRUE)
  #
  gl0<- gl.filter.allna(gl0)
  gl1<- gl.filter.allna(gl1)
  loci_to_keep<-intersect(gl0$loc.names, gl1$loc.names)
  gl0<- gl.keep.loc(gl0, loc.list = loci_to_keep)
  gl1<- gl.keep.loc(gl1, loc.list = loci_to_keep)
  #
  PURE0  <- gl2gi(gl0);PURE0$pop <- factor(rep("Pure_0", length(PURE0$pop)))
  PURE1  <- gl2gi(gl1);PURE1$pop <- factor(rep("Pure_1", length(PURE1$pop)))
  #Simulate 15 hybrids on each category
  F1  <- hybridize(PURE0,PURE1, n=15, pop= "F1", hyb.label = "F1_")
  F2  <- hybridize(F1, F1,  n=15, pop ="F2", hyb.label = "F2_")
  F1BX0 <- hybridize(PURE0,F1,  n=15, pop ="BX0_1", hyb.label = "F1BX0_")
  F2BX0 <- hybridize(PURE0,F2,  n=15, pop ="BX0_2", hyb.label = "F2BX0_")
  F1BX1 <- hybridize(PURE1,F1,  n=15, pop ="BX1_1", hyb.label = "F1BX1_")
  F2BX1 <- hybridize(PURE1,F2,  n=15, pop ="BX1_2", hyb.label = "F2BX1_")
  #
  gi_repooled <- repool(PURE0, PURE1, F1, F2, F1BX0, F2BX0, F1BX1,F2BX1)
  gl_sim <- gi2gl(gi_repooled)
  #
  geno <- as.matrix(gl_sim)  # rows: individuals, columns: loci
  freq_het <- rowMeans(geno == 1, na.rm = TRUE)
  freq_hom0 <- rowMeans(geno == 0, na.rm = TRUE)
  freq_hom2 <- rowMeans(geno == 2, na.rm = TRUE)
  genotype_freq <- data.frame(freq_hom0=freq_hom0,freq_het=freq_het,freq_hom2=freq_hom2)
   
  genotype_freq$class<- gl_sim$pop

 boxplot(freq_hom0~class, genotype_freq)
 boxplot(freq_het~class, genotype_freq)
 boxplot(freq_hom2~class, genotype_freq)
 
 


  gi_repooled
  
  vcf<-gl2vcf(gl_sim, plink_path = )
  
gl_sim$pop

  #
  gl2structure(gl_sim ,addcolumns = gl_sim@pop,
        outfile = paste(test,"_simulated.str", sep = ""),
        outpath = paste(fpath,"/structure/", sep = "")
  )
}