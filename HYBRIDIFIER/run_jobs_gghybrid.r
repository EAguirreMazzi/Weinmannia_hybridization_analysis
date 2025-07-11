#!/bin/bash
# Skip header and process each row
tail -n +5 simulated_test_info_min80.txt | head -n1 | while read -r line; do
    # Split line into variables
    test=$(echo "$line" | awk '{print $1}')
    Nloci=$(echo "$line" | awk '{print $2}')
    Nindiv=$(echo "$line" | awk '{print $3}')
    s0=$(echo "$line" | awk '{print $4}')
    s1=$(echo "$line" | awk '{print $5}')
    
    # Run R script with arguments
    bsub -G compute-christine.e.edwards -q general -R "rusage[mem=2GB]" \
    -a "docker(eduar2/hybritools)" /bin/bash -c \
     "Rscript ./gghybrid.R "$test" "$Nloci" "$Nindiv" "$s0" "$s1""
done
#
#
#

cd /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/hybridifier
R
library(gghybrid)
test_info <- read.table("simulated_test_info_min80.txt", header = TRUE)
for(i in 1:15){
       test=test_info$test[i]
       dat =  read.data( file=paste("structure_min80/",test,"_simulated.str",sep = ""),
              nprecol=2,NUMLOCI= test_info$Nloci[i], INDLABEL=1, MARKERNAME=1, 
              NUMINDS=test_info$Nindiv[i], ONEROW=0, POPID=1, MISSINGVAL=NA)
       prepdata =data.prep(data=dat$data,
              loci=dat$loci,
              alleles=dat$alleles,
              S0= test_info$source0[i], #POPID names for the first parental reference set#
              S1= test_info$source1[i] , #POPID names for the second parental reference set#
              precols=dat$precols,
              return.genotype.table=F,
              return.locus.table=F)
       ###The help section for commands in this package are especially ...helpful
       hindlabel=  esth(data.prep.object = prepdata$data.prep,
              read.data.precols = dat$precols,
              include.Source = TRUE,	#Set to TRUE if you want hybrid indices for the parental reference individuals#
              nitt=3000,burnin=2000)

       ## harvest some info from this analys
       df<-as.data.frame(hindlabel$hi)
       df$analysis<-rep(test,dim(df)[1])
       write.table(df,
              file= paste("hindex_min80/",test, sep = ""),
              #append = ifelse(i == 1, FALSE, TRUE),
              col.names = TRUE,
              row.names = FALSE, quote = FALSE)
}


