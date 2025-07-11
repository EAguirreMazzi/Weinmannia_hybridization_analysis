


fpath<- "2_hybridization/central_andes/v5/BPP/"
#read make popmaps to make the "sample index" with species and specimens codes that will be in the analysis
sample_index<-cbind(read.table("2_hybridization/central_andes/v5/phylogeny/phyAll/phyAll_indiv_popmap.txt")$V2,
                    read.table("2_hybridization/central_andes/v5/phylogeny/phyAll/phyAll_species_tree_popmap.txt"))
names(sample_index)<-c("sample_index","Sequence_ID","species")
species_codes<-data.frame(species=unique(sample_index$species), species_code=LETTERS[1:length(unique(sample_index$species))])
sample_index<-merge(sample_index, species_codes, by="species")
#export these files
write.table(sample_index[,c("sample_index","species")], quote = F, col.names = F, row.names=F,
            file=paste0(fpath, "imap_indiv.txt"), sep = "\t")
write.table(sample_index, quote = F, col.names = F, row.names=F,
            file=paste0(fpath, "sample_index_indiv.txt"))

