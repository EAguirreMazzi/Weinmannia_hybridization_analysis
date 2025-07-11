##FIX some stuff
rm(list = ls())
library(gghybrid)
#
fpath<- paste(getwd(),"/2_hybridization/central_andes/v5/hybridifier/", sep="")
test_info<-read.table(paste0(fpath,"simulated_test_info_min80.txt"), header = TRUE)

for(i in seq_along(test_info$test)){
  test<- test_info$test[i]
  sim_dat= read.data(file=paste0(fpath,"structure_min80/",test,"_simulated.str"),
      nprecol=2, NUMLOCI= test_info$Nloci[i], NUMINDS=test_info$Nindiv[i],
      INDLABEL=1,ONEROW=0, POPID=1, MARKERNAME=1, MISSINGVAL=NA)

  sim_prepdata=data.prep(data=sim_dat$data,
      loci=sim_dat$loci,
      alleles=sim_dat$alleles,
      S0="Pure_0", #POPID names for the first parental reference set#
      S1="Pure_1", #POPID names for the second parental reference set#
      precols=sim_dat$precols,
      return.genotype.table=F,
      return.locus.table=F)
  #
  sim_hindlabel=  esth(data.prep.object = sim_prepdata$data.prep,
                  read.data.precols = sim_dat$precols,
                  include.Source = TRUE,	#Set to TRUE if you want hybrid indices for the parental reference individuals#
                  nitt=3000,burnin=2000)

  sim_hi <- data.frame(sim_hindlabel$hi)
  sim_hi$analysis<-rep(test,dim(sim_hi)[1])

  write.table(sim_hi,
  paste(fpath,"gghybrid_sim_allpairs_min80.txt", sep = ""),
  append = ifelse(i == 1, FALSE, TRUE),
  col.names = ifelse(i == 1, TRUE, FALSE),
  row.names = FALSE, quote = FALSE)
}
