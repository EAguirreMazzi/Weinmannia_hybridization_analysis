# Define a function to replace ambiguous IUPAC bases with random bases
replace_ambiguous <- function(sequence) {
  # Define possible replacements for each ambiguous IUPAC base
  iupac_to_random <- list(
    R = c("A", "G"),    # Purine
    Y = c("C", "T"),    # Pyrimidine
    S = c("G", "C"),    # Strong interaction
    W = c("A", "T"),    # Weak interaction
    K = c("G", "T"),    # Keto
    M = c("A", "C"),    # Amino
    B = c("C", "G", "T"),
    D = c("A", "G", "T"),
    H = c("A", "C", "T"),
    V = c("A", "C", "G")
  )

  # Convert each character in the sequence
  sapply(strsplit(sequence, "")[[1]], function(base) {
    if (base %in% names(iupac_to_random)) {
      # Replace ambiguous base with a random choice from its corresponding bases
      sample(iupac_to_random[[base]], 1)
    } else if (base == "N") {
      # For "N", select randomly from A, C, T, G
      base
    } else {
      base  # Keep non-ambiguous bases as they are
    }
  }) #|> paste(collapse = "")
  print("needs debugging here")
}

vcfR2phy <-function(vcf, file, hetero_consens=FALSE){
  cons<-t(alleles2consensus(extract.gt(vcf, "GT",return.alleles = TRUE)))
  seq<-data.frame(apply(cons, MARGIN =1, function(x) toupper(paste(x, collapse = ""))))
  colnames(seq)<-paste(dim(cons), collapse = " ")
  if(hetero_consens == FALSE){
    seq[,1]<-sapply(seq[,1], replace_ambiguous)
  }
  write.table(seq,file=file, quote = F, row.names = T, col.names = T)
  print(paste("PHYLYP file was created at:", file))
  return(rownames(seq))
}

####
read.qmatrix <- function(file,IDs, ignore_rownames=FALSE){
    qmatrix <- read.table(file)[,-1]
    if(ignore_rownames==TRUE){qmatrix <- read.table(file)[,-1]}
    colnames(qmatrix) <- paste("Gr",1:dim(qmatrix)[2],sep = "")
    row.names(qmatrix) <- IDs
    return(qmatrix)
}
####


#define a color palette to work with
paleta <- RColorBrewer::brewer.pal(12, "Set3")  # Use Dark2 for sober colors
paleta <- c(paleta, c("darkgray", "tomato", "forestgreen") )  # Add from Set3 to reach 15
#barplot(rep(1, 15), col = paleta, border = "white", space = 0.5,main = "15 Sober and Distinctive Colors")

plot.qmatrix<-function(qm=matrix(), colpal=paleta, cutoff.line=0.8, prefix=prefix){
    K<-dim(qm)[2]
    d<-dist(qm)
    clust<-hclust(d)
    dend<-as.dendrogram(clust)
    order_bars<-row.names(qm)[order.dendrogram(dend)]
    qm_melt<-reshape2::melt(qm)
    names(qm_melt)<- c("labels","variable","value")
    qm_melt$labels <- factor(qm_melt$labels, levels = order_bars)
    p <- ggplot(qm_melt, aes(fill=variable, y=value, x=labels)) + 
         geom_bar(position="fill", stat="identity")+
         scale_fill_manual(values = colpal)+
         geom_hline(aes(yintercept=cutoff.line))+
         geom_hline(aes(yintercept=(1-cutoff.line)))+
         #ggtitle(paste(prefix," K=",K, sep = ""))+
         theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1),axis.text.y=element_blank(),
            axis.title.x=element_blank (),axis.title.y=element_blank (),legend.position="none")
    return(p)
}


find.hybrids <- function(qmatrix, genetic_groups,cutoff=0.8){
    N<-nrow(qmatrix)
    cutoff<-cutoff
    category<- vector("character", N)
    p1<- vector("character", N)
    p2<- vector("character", N)
    p3<- vector("character", N)
    g1<- vector("character", N)
    g2<- vector("character", N)
    g3<- vector("character", N)

    for(i in 1:nrow(qmatrix)){
        row <- round(qmatrix[i,genetic_groups],2)
        top_3_indices<-order(as.numeric(row), decreasing = TRUE)[1:3]
        first<-p1[i]<-row[top_3_indices[1]]
        second<-p2[i]<-row[top_3_indices[2]]
        third<-p3[i]<-row[top_3_indices[3]]
        g1[i]<-names(row)[top_3_indices[1]]
        g2[i]<-names(row)[top_3_indices[2]]
        g3[i]<-names(row)[top_3_indices[3]]

        category[i] <- ifelse(first >= cutoff, "pure",
            ifelse(first >= (cutoff * 0.875) & second >= (cutoff * 0.125), "BX2",
            ifelse(first >= (cutoff * 0.75) & second >= (cutoff * 0.25), "BX1",
            ifelse(first >= (cutoff * 0.625) & second >= (cutoff * 0.25) & third >= (cutoff * 0.125), "BXTWH",
            ifelse(first >= (cutoff * 0.50) & second >= (cutoff * 0.25) & third >= (cutoff * 0.25), "TWH",
            ifelse(first >= (cutoff * 0.333) & second >= (cutoff * 0.333) & third >= (cutoff * 0.333), "F2TWH",
            ifelse(first >= (cutoff * 0.5) & second >= (cutoff * 0.5), "F1",
            ifelse(first >= (cutoff * 0.4) & second >= (cutoff * 0.4), "F2",
            "HS"
            ))))))))
    }
    report<-aggregate(category,by=list(category),FUN=length)
        names(report)<- c("category","count")
    P <- 1-(report$count[report$category == "pure"]/sum(report$count))
    print(paste(round(P,3), "individuals where categorized as hybrids!"))
    print(report)
    
    df<-data.frame(
        category=category,
        p1=unlist(p1),
        p2=unlist(p2),
        p3=unlist(p3),
        g1=g1,
        g2=g2,
        g3=g3
    )
    result<- list(df,report,P)
    return(result)
}
#function
clean_vcf<- function(vcf, min.sample.loci, min.loci.sample){
  samples_each_loci<-rowSums(vcf@gt[,-1] != "./.:0:0,0,0,0")
  loci_each_sample<-colSums(vcf@gt[,-1] != "./.:0:0,0,0,0")
  Nsamples<-ncol(vcf@gt[,-1])
  Nloci<-nrow(vcf@gt)
  #remove loci
  vcf@fix<-vcf@fix[samples_each_loci >= Nsamples*min.sample.loci,]
  vcf@gt<-vcf@gt[samples_each_loci >= Nsamples*min.sample.loci,]
  #update
  loci_each_sample<-colSums(vcf@gt[,-1] != "./.:0:0,0,0,0")
  Nloci<-nrow(vcf@gt)
  #remove individuals with less than msl
  vcf@gt<-vcf@gt[,c("FORMAT",names(which(loci_each_sample >= Nloci*min.loci.sample)))]
  #update
  samples_each_loci<-rowSums(vcf@gt[,-1] != "./.:0:0,0,0,0")
  Nsamples<-ncol(vcf@gt[,-1])
  #again remove loci
  vcf@fix<-vcf@fix[samples_each_loci >= Nsamples*min.sample.loci,]
  vcf@gt<-vcf@gt[samples_each_loci >= Nsamples*min.sample.loci,]
  return(vcf)
}



#THE following logic should add some tolerance but it not working as expected

# category[i] <- ifelse(first >= (cutoff - tolerance) & first <= (cutoff + tolerance), "pure",
# ifelse(first >= (cutoff * 0.875 - tolerance) & first <= (cutoff * 0.875 + tolerance) & 
#        second >= (cutoff * 0.125 - tolerance) & second <= (cutoff * 0.125 + tolerance), "BX2",
# ifelse(first >= (cutoff * 0.75 - tolerance) & first <= (cutoff * 0.75 + tolerance) & 
#        second >= (cutoff * 0.25 - tolerance) & second <= (cutoff * 0.25 + tolerance), "BX1",
# ifelse(first >= (cutoff * 0.625 - tolerance) & first <= (cutoff * 0.625 + tolerance) & 
#        second >= (cutoff * 0.25 - tolerance) & second <= (cutoff * 0.25 + tolerance) & 
#        third >= (cutoff * 0.125 - tolerance) & third <= (cutoff * 0.125 + tolerance), "BXTWH",
# ifelse(first >= (cutoff * 0.50 - tolerance) & first <= (cutoff * 0.50 + tolerance) & 
#        second >= (cutoff * 0.25 - tolerance) & second <= (cutoff * 0.25 + tolerance) & 
#        third >= (cutoff * 0.25 - tolerance) & third <= (cutoff * 0.25 + tolerance), "TWH",
# ifelse(first >= (cutoff * 0.333 - tolerance) & first <= (cutoff * 0.333 + tolerance) & 
#        second >= (cutoff * 0.333 - tolerance) & second <= (cutoff * 0.333 + tolerance) & 
#        third >= (cutoff * 0.333 - tolerance) & third <= (cutoff * 0.333 + tolerance), "F2TWH",
# ifelse(first >= (cutoff * 0.5 - tolerance) & first <= (cutoff * 0.5 + tolerance) & 
#        second >= (cutoff * 0.5 - tolerance) & second <= (cutoff * 0.5 + tolerance), "F1|F2", "HS")))))))



read.strHarvester <- function(path_harvester=character(), evanno=FALSE){
  if(evanno == TRUE){
    evanno<-read.table(paste(path_harvester,"/evanno.txt", sep=""),header = F)
    names(evanno)<- c("K",	"Reps",	"Mean_LnP(K)",	"Stdev_LnP(K)",	"Ln_prime_(K)","abs(Ln_2prime_(K)","Delta_K")
    return(evanno)
  } else {
     sum_table<-readLines(paste(path_harvester,"summary.txt", sep=""))
     sum_table<-read.table(text=sum_table[(grep("# File name",sum_table)+1):(grep("Software written by Dent Earl",sum_table)-2)])
     names(sum_table) <- c("File_name","K","Est_Ln_prob_of_data","Mean_value_of_Ln_likelihood","Variance_of_Ln_likelihood")
     return(sum_table)
  }
  
}

read.qmatrix_f <- function(file=character(), pop=vector()){
    repx<-suppressWarnings(readLines(file))
    begin<-grep("Inferred ancestry of individuals:", repx)+2
    end<-grep("Estimated Allele Frequencies in each cluster", repx)-3
    repx<-read.table(text=repx[begin:end])
    repx<-repx[,-c(1:4)]
    if(class(repx)=="numeric"){
    repx<- data.frame(Gr1=repx)
    rownames(repx)<- pop  
    }else {
      names(repx) <- paste("Gr", 1:dim(repx)[2], sep = "")
      rownames(repx)<- pop
    }
   return(repx)
   
}
