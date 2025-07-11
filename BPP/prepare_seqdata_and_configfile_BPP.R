library(seqinr)
library(ape)
# Input files
stacks_output="/storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/phyAll/indiv_popmap/"
phylip_parti="populations.all.partitions.phylip"
phylip_align="populations.all.phylip"
#open alignment (from stacks)
concat_align <-read.dna(paste0(stacks_output, phylip_align))
#rownames(concat_align) <- paste0("^",rownames(concat_align)) #add caret to name
#parse partitions file from stachs
partitions<- read.table(paste0(stacks_output, phylip_parti))
partitions<-data.frame(do.call(rbind,strsplit(do.call(rbind,strsplit(partitions$V2,"="))[,2], "-")))
names(partitions)<- c("start","end")
partitions$locus <- rownames(partitions)
#
Nloci_per_sample <- 500



#define functions for phasing data
# NOTE FROM BPP manual: If at position the phase variable is 1, each sequence from species is treated as an unphased diploid sequence, 
# with heterozygous sites represented using the ambiguity characters YRMKSW. The missing data tokens N-? are allowed and are all treated as ?,
# but other ambiguity characters (HBVD) are not allowed.

# Convert IUPAC codes to nucleotides
iupac_to_bases <- function(code) {
  iupac <- list(
    A = c("A", "A"), C = c("C", "C"), G = c("G", "G"), T = c("T", "T"),
    R = c("A", "G"), Y = c("C", "T"), S = c("G", "C"), W = c("A", "T"), K = c("G", "T"), M = c("A", "C"),
    H=c("C","G","T"),B=c("A","G","T"),V=c("A","C","T"),D=c("A","C","G")
  )
  if (code %in% names(iupac)) {
    return(sample(iupac[[code]],2))
  } else {
    return(c("N", "N"))
  }
}


#
# Generate phased haplotypes
generate_phased <- function(seq) {
  s1 <- character(length(seq))
  s2 <- character(length(seq))
  for (i in seq_along(seq)) {
    alleles <- iupac_to_bases(toupper(seq[i]))
    if (alleles[1] == alleles[2]) {
      s1[i] <- alleles[1]
      s2[i] <- alleles[2]
    } else {
      # Random phasing (could be replaced by probabilistic phasing)
      if (runif(1) < 0.5) {
        s1[i] <- alleles[1]
        s2[i] <- alleles[2]
      } else {
        s1[i] <- alleles[2]
        s2[i] <- alleles[1]
      }
    }
  }
  return(list(hap1 = s1, hap2 = s2))
}


# Apply to all sequences
phased_list <- lapply(1:nrow(concat_align), function(i) {
  generate_phased(as.character(concat_align[i, ]))
})
# Reconstruct haplotype sequences
hap_seqs <- do.call(rbind, lapply(phased_list, function(x) rbind(x$hap1, x$hap2)))
#make labels and NEW IMAP
labels<-rep(gsub("\t","", rownames(concat_align)),each=2)
hap_names <- paste0(labels, c("_0","_1"))
seq_names <- 1:length(hap_names)
#string pad names :D
row.names(hap_seqs)<- paste0(hap_names,"^",seq_names)
max_len <- max(nchar(row.names(hap_seqs)))+4  # Find the longest string
row.names(hap_seqs) <- sprintf("%-*s", max_len, row.names(hap_seqs))  # Left-align and pad with spaces


## Make the seqdta file for bpp
for(subset in 1:10){
subset_loci  <- sample(partitions$locus,Nloci_per_sample)
subset_parti <- partitions[partitions$locus %in% subset_loci,]
    for(loci in 1:Nloci_per_sample){
    locus_align<- hap_seqs[,subset_parti$start[loci]:subset_parti$end[loci]]
    check_missing_loci <- rowSums(locus_align=="N") >= 35
    locus_align<- locus_align[!check_missing_loci,]
    # Write each locus as PHYLIP
    file_name <- paste0("seqData_subset",subset,".txt")
    sink(file_name, append = ifelse(loci==1, FALSE, TRUE))
    writeLines(paste(nrow(locus_align), ncol(locus_align)))
    write.table(locus_align, col.names = F, row.names = T, quote=F,sep="")
    sink()
    # write.dna(locus_align,
    #     file= file_name,
    #     append = ifelse(loci==1, FALSE, TRUE),
    #     colw=36,
    #     format = "interleaved")
    # # Format file properly without tabs between seqID and sequence (BPP does not like this)
    # tmp_txt<-gsub("\\\t","",readLines(file_name))
    # sink(file_name)
    # writeLines(tmp_txt)
    # sink()
    }
}

#write configfile for each subset
SVDtree<-"(((boli,tric),(maur,tinc)),(sorb,(((auri,faga),(hirt,sp1)),((ovat,(lech,subs)),(reti,(cras,(bang,yung)))))));"
reference_tree <- "SVDQ"
path_to_seqs <- "/storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/phyAll/BPP/alignments/"
path_to_imap <- "/storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/phyAll/BPP/imap_indiv.txt"
path_to_output <- "/storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/phyAll/BPP/A00_SVDQ/"
imap<-read.table(file=path_to_imap)
write.table(t(aggregate(imap$V1, by=list(imap$V2), FUN=length)), quote = F, row.names = F, col.names = F)


new_imap<-cbind(seq_names,imap$V2[match(labels, imap$V1)],row.names(hap_seqs), labels )##LAST TWO COLUMS ARE JUST TO CHECK ALL IS OK

write.table(new_imap[,1:2], row.names = F, col.names = F, quote=F, sep="\t",
            file="haplotype_imap.txt")


for(subset in 1:10){
sink(paste0("configfile_subset",subset,".txt"))
writeLines(
  c("seed = -1",
  paste0("jobname = ",path_to_output,"subset",subset),
  paste0("seqfile = ",path_to_seqs, "seqData_subset",subset,".txt"),
  paste0("Imapfile = ", path_to_seqs, "haplotype_imap.txt"),
 #AOO analyis
 # fixed number of species/populations
"speciesdelimitation = 0" ,
# fixed species tree
"speciestree = 0",
#
"species&tree = 16 auri bang boli cras faga hirt lech maur ovat reti sorb sp1 subs tinc tric yung",
"18 22  2 14 18 22 33  2 21 26 21  3 20  5  5 11",
SVDtree,
#"phase =   1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1",
"phase =   0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0", # phased data for all  populations
#Use broad uninformative priors
"thetaprior = 3 0.01 e",
"tauprior = 3 0.04",
"phiprior = 1 1",
"usedata = 1",      ## use sequence likelihood
"nloci = 500",
"cleandata = 1"    ,# remove sites with ambiguity data
"locusrate = 0",
"clock = 1",
"heredity = 0",
# MCMCsamples, locusrate, heredityscalars, genetrees, substitutionparams
"finetune =  1",#: 99 0.00034 0.002 0.00013 0.03 0.03 0.01196 0.01",
"print = 1 0 0 0",
"burnin = 100000",
"sampfreq = 100",
"nsample = 100000"
  )
)
sink()
}




bsub -G compute-christine.e.edwards -q general -M 32GB -R "rusage[mem=32GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/bpp/src/bpp --cfile /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/phyAll/BPP/alignments/configfile_subset1.txt"

