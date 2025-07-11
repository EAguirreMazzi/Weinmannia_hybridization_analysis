library(vcfR)
vcf<- read.vcfR('data/CA546_m4.recode.vcf')
#keep only biallelic loci
non_biallelic_loci<- -grep(",",vcf@fix[,"ALT"])
vcf@fix <- vcf@fix[non_biallelic_loci,]
vcf@gt <- vcf@gt[non_biallelic_loci,]
nrow(vcf@fix)
nrow(vcf@gt)
#keep only the first snp/loci
first_snp <- !duplicated(vcf@fix[,"CHROM"])
vcf@fix <- vcf@fix[first_snp,]
vcf@gt <- vcf@gt[first_snp,]
nrow(vcf@fix)
nrow(vcf@gt)

#write.vcf(vcf, file="CA546_m4_biallelic_usnp_vcfR.vcf.gz")
#gl<-vcfR2genlight(vcf)
#save(gl,file="CA546_m4_biallelic_usnp_gl.Rdata")

#keep only those individuals that share more loci in common
bin_mat<-ifelse(vcf@gt[,-1]=="./.:0:0,0,0,0",0,1)
colnames(bin_mat)
rownames(bin_mat) <- vcf@fix[,"ID"]
#jaccard distance matrix
d<-dist(t(bin_mat), method="binary")
save(d, file="binary_matrix_CA546_m4_biusnps.Rdata")
?hclust
# Perform hierarchical clustering
hc <- hclust(d, method = "average")
# Plot the dendrogram
svg("Cluster_analisis_CA546_m4_biusnp.svg",width = 14,height = 14)
plot(hc)
dev.off()
# Cut the dendrogram to get 350 individuals (or desired number of clusters)
for(i in 2:20){
clusters <- cutree(hc, k = i)
print(paste("k=",i, "N=", sum(clusters==1)))
}
clusters <- cutree(hc, k = 10)
# Find the group of individuals sharing most loci
selected_individuals <- names(which(clusters == 1))  # or choose another cluster with most shared loci
#subset these individuals
vcf@gt<- vcf@gt[,c("FORMAT",selected_individuals)]
vcf@fix<-vcf@fix[rowSums(vcf@gt != "./.:0:0,0,0,0")>= 4,]
vcf@gt <- vcf@gt[rowSums(vcf@gt != "./.:0:0,0,0,0")>= 4,]
write.vcf(vcf, file="CA365_m4_biallelic_usnp_vcfR.vcf.gz")

svg("histogram_sample_per_loci_CA365_m4_biusnp.svg",width = 14,height = 14)
hist(rowSums(vcf@gt != "./.:0:0,0,0,0"))
dev.off()

svg("histogram_loci_per_sample_CA365_m4_biusnp.svg",width = 14,height = 14)
hist(colSums(vcf@gt[,-1] != "./.:0:0,0,0,0"))
dev.off()

?hist


gl<-vcf2genlight(vcf)
