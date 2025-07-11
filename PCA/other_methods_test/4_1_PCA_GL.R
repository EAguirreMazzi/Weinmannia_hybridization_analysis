
rm(list = ls())
library(vcfR)
library(polyRAD)
library(VariantAnnotation)

source("2_hybridization/central_andes/scripts/source_functions.R")
#set up filesystem
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v4/"
prefix<- "WCA420"
fpath<- paste(wd,"/PCA/",prefix, sep="");dir.create(fpath,recursive = TRUE)
#load data
path_to_vcf<-"2_hybridization/central_andes/all_data/raw565_R20_minmaf5/WCA420_minInd140.SNPfiltr.usnps.vcf.gz"
vcf<- read.vcfR(path_to_vcf)

db<-read.table("2_hybridization/central_andes/v4/NGSadmix/W420CA/DB_NGSAdmix_groups_minInd140.txt")
#SUBSET VCF

#For your own VCF files, you will want to compress and index them before reading them. This has 
#already been done for the file supplied with polyRAD, but here is how you would do it:
unlink(mybg)
mybg <- bgzip(path_to_vcf, overwrite=TRUE)
indexTabix(mybg, format = "vcf")
##create a vector indicating ploidy
pld_vect <- rep(2, 420)
names(pld_vect) <- colnames(vcf@gt)[-1]

#Now we can make our RADdata object. Because this is a small example dataset, we are 
#setting expectedLoci and expectedAlleles to very low values; in a real dataset they
# should reflect how much data you are actually expecting. It is best to slightly
# overestimate the number of expected alleles and loci.
list.files("2_hybridization/central_andes/all_data/raw565_R20_minmaf5/WCA420_minInd140.SNPfiltr.usnps.vcf.bgz")
mydata <- VCF2RADdata("2_hybridization/central_andes/all_data/raw565_R20_minmaf5/WCA420_minInd140.SNPfiltr.usnps.vcf.bgz",
                      expectedLoci = nrow(vcf@fix), expectedAlleles = length(vcf@gt),
                      min.ind.with.reads = 140,
                      min.ind.with.minor.allele = 5,#round(N*(mls/8)),
                      phaseSNPs=FALSE)
#Quality control and parameter estimation
#For natural populations and diversity panels, we can run TestOverdispersion before
# performing any genotype calling.
overdispersionP <- TestOverdispersion(mydata, to_test = 2:15)
sapply(overdispersionP[names(overdispersionP) != "optimal"],
       quantile, probs = c(0.01, 0.25, 0.5, 0.75, 0.99))
#we are looking for columns where the 25th percentile is about 0.25, the 50th percentile is about 
#0.5, etc. These libraries were made with 15 PCR cycles. If you used more PCR cycles you are 
#likely to have a lower optimal value for the overdispersion parameter, or conversely if you used 
#fewer PCR cycles you will probably have a higher value for the overdispersion parameter.
my_ovdisp <- 9
#Before we perform genotype calling, we can also test for Mendelian segregation at each marker 
#using the Hind/HE statistic
myhindhe <- HindHe(mydata)
myhindheByLoc <- colMeans(myhindhe, na.rm = TRUE)
hist(myhindheByLoc, col = "lightgrey",
     xlab = "Hind/He", main = "Histogram of Hind/He by locus")
abline(v = 0.5, col = "blue", lwd = 2)
#The peak below 0.5 indicates well-behaved diploid loci. For estimation of inbreeding, we’ll just 
#want to look at markers with a minor allele frequency of at least 0.05, since lower minor allele 
#frequencies tend to have a lot of bias in Hind/HE dependent on sample size. We will also just look
# at the predominant ploidy (diploid in this case) to estimate inbreeding.
mydata <- AddAlleleFreqHWE(mydata)
theseloci <- GetLoci(mydata)[mydata$alleles2loc[mydata$alleleFreq >= 0.05 & mydata$alleleFreq < 0.5]]
theseloci <- unique(theseloci)

myhindheByLoc2 <- colMeans(myhindhe[mydata$taxaPloidy == 2L, theseloci], na.rm = TRUE)
hist(myhindheByLoc2, col = "lightgrey",breaks=100,
     xlab = "Hind/He", main = "Histogram of Hind/He by locus, MAF >= 0.05")
abline(v = 0.5, col = "blue", lwd = 2)
abline(v = 0.05, col = "red", lwd = 2)
#In a typical dataset with more markers, you can get more resolution on the histogram (see the 
#breaks argument of hist), but let’s say the peak is at 0.35. The graph below can be used to  
# estimate inbreeding from Hind/HE and overdispersion. For a diploid with overdispersion of 
#10 and Hind/HE of 0.35, inbreeding is about 0.25. Note that the graph assumes a sequencing 
#error rate of 0.001 and a minor allele frequency of at least 0.05.

#### Genotype calling ####

#We can iteratively estimate genotype probabilities assuming Hardy-Weinberg equilibrium.
# The argument tol is set to a higher value than the default here in order to help the
# tutorial run more quickly. Since Miscanthus is highly outcrossing, we will leave the 
#selfing.rate argument at its default of zero.
mydataHWE <- IterateHWE(mydata, tol = 1e-3, overdispersion = my_ovdisp)
#Let’s take a look at allele frequencies:
hist(mydataHWE$alleleFreq, breaks = 100, col = "lightgrey")
pca.ca<-AddPCA(mydataHWE)

plot(pca.ca$PCA[,1],pca.ca$PCA[,2])

?ppca()

#We can do a different genotype probability estimation that models population structure and variation
#in allele frequencies among populations. We don’t need to specify populations, 
#since principal components analysis is used to assess population structure assuming
# an isolation-by-distance model, with gradients of gene flow across many groups of individuals.
#This dataset includes a very broad sampling of Miscanthus across Asia, so it is very appropriate
#to model population structure in this case.

#For this example, since random number generation is used internally by IteratePopStruct for probabalistic principal components analysis, I am setting a seed so that the vignette always renders in the same way.
library(pcaMethods)
set.seed(20212)
mydataPopStruct <- ?IteratePopStruct(mydata, nPcsInit = 10, tol = 5e-03,
                                    overdispersion = my_ovdisp)



#Allele frequency estimates have changed slightly:
hist(mydataPopStruct$alleleFreq, breaks = 100, col = "lightgrey")
#EXTRACT GL and PL
if(method == "PopStruct"){
probs <- mydataPopStruct$posteriorProb[[1]] # OJO: this an array with 3 dimensions)
}
if(method == "HWE"){
probs <- mydataHWE$posteriorProb[[1]] # OJO: this an array with 3 dimensions)
}
# Get the dimnames (genotype, taxa, loci)
genotype_names <- dimnames(probs)[[1]]
taxa_names <- dimnames(probs)[[2]]
loci_names <- dimnames(probs)[[3]]
#
phred_sc <- function(x) {return(round(-10 * log10(x)))}
#
# Reshape array to long format using apply and do.call with rbind
GL_long <- do.call(rbind, lapply(1:dim(probs)[3], function(locus_idx) {
  # Extract the 2D matrix for each locus
  locus_probs <- probs[, , locus_idx]
  # Create a data frame for this locus with taxa and genotype columns
  locus_df <- data.frame(
    Sequence_ID = taxa_names,
    allele = loci_names[locus_idx],
    genotype0 = phred_sc(locus_probs[1, ]),
    genotype1 = phred_sc(locus_probs[2, ]),
    genotype2 = phred_sc(locus_probs[3, ])
  )
  return(locus_df)
}))
tmp <-data.frame(do.call(rbind,strsplit(GL_long$allele, "_")))
colnames(tmp)<- c("CHROM", "POS", "base")
tmp$CHROM <- gsub("loc", "RAD_", tmp$CHROM)
tmp$POS <- gsub("pos", "", tmp$POS)
GL_long<-cbind(GL_long, tmp);rm(tmp)
#The value of GQ is simply the difference between the second lowest PL and the lowest PL 
#Note that the value of GQ is capped at 99 for practical reasons, so even if the calculated
# GQ is higher, the value emitted to the VCF will be 99.
minGL<-apply(GL_long[,c("genotype0","genotype1","genotype2")], MARGIN=1, min)
minGL_2nd<-apply(GL_long[,c("genotype0","genotype1","genotype2")], MARGIN=1, function(x){min( x[x!=min(x)] )})
GL_long$GQ <- minGL_2nd - minGL #Phred scaled quality based on prob 
GL_long$GQ<-ifelse(GL_long$GQ > 99, 99, GL_long$GQ)

hist(GL_long$GQ, breaks=100)
##save the vcf FROM POLY RAD

path_to_vcf_with_GL=paste(fpath, "polyrad_HWE_GL.vcf", sep = "")
RADdata2VCF(mydataHWE,path_to_vcf_with_GL)
#NOW OPEN THAT VCF AND ADD GL AND GQ
vcf_gl<- read.vcfR(paste(path_to_vcf_with_GL, sep = ""))
genind<-vcfR2genind(vcf_gl)

species <- db$K7[db$Sequence_ID %in% indNames(genind)]
#assign species to pop in the genind object
db$Sequence_ID[db$Sequence_ID %in% indNames(genind)] == indNames(genind)
genind$pop <- as.factor(species)
#extract allelic data (as frequencies) and replace missing values using the accessor tab

allelic_data <- tab(genind, freq=TRUE, NA.method="mean")

#then use the PCA procedure (dudi.pca)
pca.ca <- dudi.pca(allelic_data, center=TRUE, scale=FALSE, nf = 3,scannf = FALSE)

svg(paste(fpath,"_PCA_all.svg", sep = ""),
width = 14, height = 14)
s.class(pca.ca$li, fac=pop(genind), col=funky(8))
dev.off()






# get the REFERENCE ALLELE AND PASTE IT O THE GL table
GL_long<-merge(GL_long,vcf_gl@fix[,c("REF","CHROM")], by="CHROM")
GL_long<-GL_long[GL_long$base == GL_long$REF,]
GL_long$PL <- paste(GL_long$genotype0,GL_long$genotype1,GL_long$genotype2, sep = ",")
# now we hve all the data and are ready to create the final vcf
#first create matrix for GL and GQ
library(reshape2)
# Create the matrix with CHROM as rows, Sequence_ID as columns, and GQ GL as values
GQ_matrix <- dcast(GL_long, CHROM ~ Sequence_ID, value.var = "GQ", fill = NA)
rownames(GQ_matrix)<- GQ_matrix$CHROM; GQ_matrix$CHROM<-NULL; GQ_matrix<-as.matrix(GQ_matrix)
GQ_matrix<- GQ_matrix[vcf_gl@fix[,"CHROM"],colnames(vcf_gl@gt[,-1])]
##
PL_matrix <- dcast(GL_long, CHROM ~ Sequence_ID, value.var = "PL", fill = NA)
rownames(PL_matrix)<- PL_matrix$CHROM; PL_matrix$CHROM<-NULL; PL_matrix<-as.matrix(PL_matrix)
PL_matrix<- PL_matrix[vcf_gl@fix[,"CHROM"],colnames(vcf_gl@gt[,-1])]

# check the order matches the vcf
sum(rownames(GQ_matrix) == vcf_gl@fix[,"CHROM"]) == nrow(vcf_gl@fix) 
sum(colnames(GQ_matrix) == colnames(vcf_gl@gt[,-1])) == ncol(vcf_gl@gt[,-1])
sum(rownames(PL_matrix) == vcf_gl@fix[,"CHROM"]) == nrow(vcf_gl@fix)
sum(colnames(PL_matrix) == colnames(vcf_gl@gt[,-1])) == ncol(vcf_gl@gt[,-1])
#
for(sample in colnames(vcf_gl@gt[,-1])){
  vcf_gl@gt[,sample]<- paste(vcf_gl@gt[,sample], PL_matrix[,sample],GQ_matrix[,sample], sep=":")
}
vcf_gl@gt[,"FORMAT"] <- "GT:AD:DP:PL:GQ"
vcf_gl@fix[,"CHROM"]<-0
vcf_gl@meta[1]<- "##fileformat=VCFv4.0"

#
write.vcf(vcf_gl,paste(path_to_vcf_with_GL, ".gz", sep = ""))
#### THE END ###