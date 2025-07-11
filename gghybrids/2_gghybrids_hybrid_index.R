rm(list=objects())
library(gghybrid)
NGSAdmixture_version <- "min80";source("2_hybridization/central_andes/scripts/common_info.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/"
fpath<- paste(wd,"gghybrid/", sep="")


# info for each test
test_info<- read.table(file= paste0(fpath, "empirical_test_info_min80.txt"),header = T)
#PERFORM THE ANALYSIS
for(i in 6:nrow(test_info)){
       test=test_info$test[i]
       dat =  read.data( file=paste(fpath,"structure_min80/",paste(test,".str", sep = ""), sep = ""),
              nprecol=2,NUMLOCI= test_info$Nloci[i], INDLABEL=1, MARKERNAME=1, NUMINDS=test_info$Nindiv[i], ONEROW=0, POPID=1, MISSINGVAL=NA)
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
              file= paste(fpath,"gghybrid_empirical_allpairs_min80.txt", sep = ""),
              append = ifelse(i == 1, FALSE, TRUE),
              col.names = ifelse(i == 1, TRUE, FALSE),
              row.names = FALSE, quote = FALSE)
}

#df<-read.table(
# paste(fpath,"gghybrid_allpairs.txt", sep = ""), header=TRUE)




