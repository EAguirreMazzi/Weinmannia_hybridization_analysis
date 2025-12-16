
library(dartR)

wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"phylogenomics/PhyloNet/")

gl <- gl.read.vcf("2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/multi/usnps.vcf.gz",)
gl <- gl.compliance.check(gl)
gl<- gl.filter.monomorphs(gl)

#open imap subset and reorder
imap <-read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt", sep = "\t", header = T)
imap<- imap[imap$index %in% gl$ind.names,]
#assign pops and remove all but one ourgroup
gl$pop <- factor(imap$species, levels = unique(imap$species))
# Extract genotypes as a matrix (0/1/2)
geno_matrix <- as.matrix(gl)
# Replace NA with "?" (missing data)
geno_matrix[is.na(geno_matrix)] <- "?"


species<-unique(imap$species)
major_geno_matrix <- matrix(nrow=length(species),ncol = ncol(geno_matrix))
rownames(major_geno_matrix)<-species


for(sp in seq_along(species)){
    ind_tmp  <- imap$index[imap$species %in% species[sp]]
    tmp_geno <- geno_matrix[ind_tmp,]
    count<-apply(tmp_geno,2, function(x){aggregate(x, list(x), length)})
    major_gt <- unlist(lapply(count , function(x){x$Group.1[which.max(x$x)]}))
    second_gt <- unlist(lapply(count, function(x) {
        sorted_indices <- order(x$x, decreasing = TRUE)  # Sort in descending order
        x$Group.1[sorted_indices[2]]  # Take the second entry (second max)
    }))
    major_gt[which(major_gt=="?")] <-second_gt[which(major_gt=="?")] 
major_geno_matrix[species[sp],]<-major_gt
}
major_geno_matrix[is.na(major_geno_matrix)] <- "?"

taxon_map<- aggregate(imap$index, list(imap$species), c)
taxon_map_str <-paste0(paste0(taxon_map$Group.1,":",unlist(lapply(taxon_map$x, function(x){paste(x, collapse = ",")}))), collapse = "; ")


outfile<-paste0(fpath, "BiMarker_data_majorgt.nex")
# Write NEXUS file
cat("#NEXUS\n", file = outfile)
cat("Begin data;\n", file = outfile, append = TRUE)
cat(paste0("Dimensions ntax=", nrow(major_geno_matrix), " nchar=", ncol(major_geno_matrix), ";\n"), 
    file = outfile, append = TRUE)
cat('Format datatype=dna symbols="012" missing=? gap=-;\n', file = outfile, append = TRUE)
cat("Matrix\n", file = outfile, append = TRUE)
# Write each species genotype
for (i in 1:nrow(major_geno_matrix)) {
  cat(paste0(rownames(major_geno_matrix)[i], " ", paste(major_geno_matrix[i, ], collapse = ""), "\n"), 
      file = outfile, append = TRUE)
}
cat(";\nEnd;\n", file = outfile, append = TRUE)

#Start PhyloNet Block
cat("BEGIN PHYLONET;\n", file = outfile, append = TRUE)
cat(paste0("MLE_BiMarkers -pseudo -pl 4 -mnr 1 -mr [max_reticulation] -snet [starting_net] -diploid -mno 50 -sd [seed] -tm <",paste0(paste0(species,":", species), collapse = "; "),"> "), file = outfile, append = TRUE)
cat(" ;\nEND;", file = outfile, append = TRUE)





##WRITE ONE PER INDIVIDUAL (need to experiment might be not tractable )
# outfile<-paste0(fpath, "BiMarker_data_individuals.nex")
# # Write NEXUS file
# cat("#NEXUS\n", file = outfile)
# cat("Begin data;\n", file = outfile, append = TRUE)
# cat(paste0("Dimensions ntax=", nrow(geno_matrix), " nchar=", ncol(geno_matrix), ";\n"), 
#     file = outfile, append = TRUE)
# cat('Format datatype=dna symbols="012" missing=? gap=-;\n', file = outfile, append = TRUE)
# cat("Matrix\n", file = outfile, append = TRUE)

# # Write each sample's genotype
# for (i in 1:nrow(geno_matrix)) {
#   cat(paste0(rownames(geno_matrix)[i], " ", paste(geno_matrix[i, ], collapse = ""), "\n"), 
#       file = outfile, append = TRUE)
# }
# cat(";\nEnd;\n", file = outfile, append = TRUE)

