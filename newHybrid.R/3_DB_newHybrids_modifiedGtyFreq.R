rm(list=objects())
NGSAdmixture_version <- "min80";source("2_hybridization/central_andes/scripts/common_info.R")
source("2_hybridization/central_andes/scripts/source_functions.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath<- paste(wd,"newhybrid/", sep="")

#
#select valid tests(aka includind hybrids)
empirical_test_info<- read.table("2_hybridization/central_andes/v5/gghybrid/empirical_test_info_min80.txt", header = T)
#
#valid_tests
tests <- empirical_test_info$test

newhybrids<- list()
for(i in seq_along(tests)){
tf<-tempfile()
writeLines(gsub("   ", " zx ", readLines(paste0(fpath, tests,"/sample_info.txt")[i])),tf)
nh_res<-cbind(read.table(tf, header = TRUE),read.table(paste0(fpath, tests,"/aa-PofZ.txt")[i], skip = 1)[-(1:2)])
names(nh_res)<-c("test_index", "parental","Sequence_ID","Pure_0","Pure_1","F1","F2","BX0","BX1")
nh_res$analysis <- tests[i]
newhybrids[[i]]<- nh_res
}
newhybrids<- do.call(rbind, newhybrids)
#merge F1+F2
newhybrids$F1_F2 <- newhybrids$F1 + newhybrids$F2;newhybrids$F1 <-NULL;newhybrids$F2 <-NULL

newhybrids<- newhybrids[,c("test_index","parental","Sequence_ID",
    "Pure_0","Pure_1","F1_F2","BX0","BX1","analysis")]
names(newhybrids)
categories<-c("Pure_0","Pure_1","F1_F2","BX0","BX1")

max_category <- categories[apply(newhybrids[,categories], MARGIN=1, which.max)]
max_category_posterior   <- apply(newhybrids[,categories], MARGIN=1, max)
newhybrids<- cbind(newhybrids, data.frame(class_NH=max_category, prob_NH=max_category_posterior))

write.table(newhybrids, 
    file=paste0(fpath,"newHybrid_classes_allpairs.txt"), quote = F, row.names = F, col.names = T)

dim(newhybrids)
