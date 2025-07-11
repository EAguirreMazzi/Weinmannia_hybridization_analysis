
rm(list = ls())
library(ape)
library(ggplot2)
library(ggpubr)
library(dartR)
library(reshape2)
#
NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath<- paste(wd,"GLMM/", sep="")
#get test info

MLtree <- read.tree(text=MLtopology)
SVDtree<- read.tree(text=SVDtopology)


#use tree to order heatmaps
tree_to_use<-"SVD" #$c("SVD", "ML")
if(tree_to_use=="SVD"){
    tree<-SVDtree
    } else if(tree_to_use=="ML"){
        tree<-MLtree
}
tree<-"2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/net1_majtree_rooted.nw"
#
specimen_table <- read.table("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/FIGURES/Appendix_1_Specimen_table_min80.txt", header = TRUE, sep="\t")
index<-read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt",header=TRUE,sep="\t")

db$Inferred.hybrid.generation<-specimen_table$Inferred.hybrid.generation[match(db$Project_ID,specimen_table$Specimen.Number)]



#COmpute fst test for species pairs
vcf<-"2_hybridization/central_andes/v6/phylogenomics/indiv_ALL/populations.snps.vcf"
vcfR<- vcfR::read.vcfR(vcf)
vcfR<- SNPfiltR::distance_thin(vcfR = vcfR, min.distance = 36)
tmpfl<-tempfile()
vcfR::write.vcf(vcfR, tmpfl);rm(vcfR)
gl<- gl.read.vcf(tmpfl)
gl<-gl.keep.ind(gl,ind.list = ind_to_keep, recalc = TRUE, mono.rm = TRUE)
gl<-gl.drop.ind(gl, ind.list = index$Sequence_ID[index$group %in% "outgroup"])
gl<-gl.filter.monomorphs(gl)
gl<-gl.recalc.metrics(gl)

gl$pop <- factor(index$species[match(gl$ind.names, index$Sequence_ID)], levels = unique(index$species[match(gl$ind.names, index$Sequence_ID)])) 

fst_pop<-gl.fst.pop(gl,nboots = 100)


#prepare fst matrix
m_fst<-fst_pop$Fsts; diag(m_fst)<-0
m_pfst<-fst_pop$Pvalues ; diag(m_pfst)<-0
# Copy lower triangle to upper triangle for analisis
m_fst[upper.tri(m_fst)] <- t(m_fst)[upper.tri(m_fst)]
df_fst<- melt(m_fst); names(df_fst)<- c("source0","source1","FST")

write.table(df_fst, row.names=FALSE, col.names=TRUE, sep="\t", quote=FALSE,
            file=paste0(fpath, "FST_all_pure.txt"))
