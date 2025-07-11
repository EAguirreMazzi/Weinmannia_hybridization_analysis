getwd()

#load full db + determinations
db<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_2bRADsequencedSamples_v0.tsv",sep="\t")
dets<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_determinations_v0.tsv",sep="\t")
db<-merge(db,dets[,c("Project_ID",paste("det",1:5,"_species", sep=""))], by = "Project_ID")
#Subset all samples from bolivia an peru + selected ourgroups
outgroup_species<- c("boliviensis", "trichosperma", "tinctoria", "mauritiana")
db_study<-db[db$CountryName %in% c("Peru", "Bolivia") | db$det4_species %in% outgroup_species,]
# keep good quality repetitions
#remove samples with poor sequencing
hist(db_study$reads_raw, breaks=100);abline(v=250000, col="red")
db_study<- db_study[db_study$reads_raw > 250000,]
db_study<-db_study[db_study$include_analysis=="YES",]
dim(db_study)
#
species_count<-aggregate(db$Project_ID,by = list(db$det2_species),FUN=length)
species_count<-species_count[order(species_count$x),]
# subset species of interest
plot(db_study$LongitudeDecimal,db_study$LatitudeDecimal)

#might leave this after running ustacks to see the actual number of loci instead of raw reads
#Make popmap for stacks
fpath<-"2_hybridization/central_andes/V6/assemblies/"
write.table(cbind(db_study$Sequence_ID, rep("apop", length(db_study$Sequence_ID))),
  file = paste0(fpath, "popmap_v6_raw_assembly.txt"), 
  col.names = F,row.names = F, quote = F, sep = "\t")


W583<-read.table("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/NGSadmix/WCA583/best_like_allK.txt", header = T)
plot(diff(W583$likelihood))


diff(c(2,3,5,8,13,21,21+13))
?brms::gr






/storage1/fs1/christine.e.edwards/Active/aguirre/conda/envs/ipyrad_pkg/bin/raxmlHPC-PTHREADS-AVX2 -s populations.all.phylip -f d -m GTRCAT -p 123 -T10 -n phyAll_indiv >> raxml.log