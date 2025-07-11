getwd()

#load full db + determinations
db<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_2bRADsequencedSamples_v0.tsv",sep="\t")
dets<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_determinations_v0.tsv",sep="\t")
#
db<-merge(db,dets[,c("Project_ID",paste("det",1:5,"_species", sep=""))], by = "Project_ID")
db<-db[db$CountryName %in% c("Peru", "Bolivia"),]
db<-db[!db$det2_species == "boliviensis",]
db<-db[db$include_analysis=="YES",]
dim(db)

#
species_count<-aggregate(db$Project_ID,by = list(db$det2_species),FUN=length)
species_count<-species_count[order(species_count$x),]
# subset species of interest
species_to_use<-c(
  "subsessiliflora","cundinamarcensis",  #1
  "hirtella","pinnata","lechleriana",    #2
  "yungasensis",                         #3
  "davidsonii","nebularum","bangii",     #4 
  "fagaroides","sorbifolia",             #5 
  "ovata","crassifolia",                 #6
  "reticulata","mariquitae",             #7
  "hybrid"                               #8?
)
db<- db[db$det2_species %in% species_to_use,]
#narrow geographic range
db<- db[db$LongitudeDecimal > -60 & db$LatitudeDecimal < -17,]
plot(db$LongitudeDecimal,db$LatitudeDecimal)
#remove samples with poor sequencing
hist(db$reads_raw, breaks=100);abline(v=150000, col="red")
db<- db[db$reads_raw > 250000,]
#might leave this after running ustacks to see the actual number of loci instead of raw reads

#count species in the new dataset
species_count<-aggregate(db$Project_ID,by = list(db$det2_species),FUN=length)
species_count<-species_count[order(species_count$x),]
#export the list of specimens to use
#write.table(paste("/storage1/fs1/christine.e.edwards/Active/weinmannia/data/", db$plate, "/samples/", db$Sequence_ID, ".vcf.gz", sep=""),
#  "2_hybridization/central_andes/all_data/stacks/selected_specimens_raw.txt", col.names = F,row.names = F, quote = F)


write.table(cbind(db$Sequence_ID, rep("apop", length(db$Sequence_ID))),
  file = "2_hybridization/central_andes/v5/selected_specimens_v5_raw.popmap", 
  col.names = F,row.names = F, quote = F, sep = "\t")

list.dirs(getwd())



