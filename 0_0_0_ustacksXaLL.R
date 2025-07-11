#load full db + determinations
db<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_2bRADsequencedSamples_v0.tsv",sep="\t")
dets<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_determinations_v0.tsv",sep="\t")
#
db<-merge(db,dets[,c("Project_ID",paste("det",1:5,"_species", sep=""))], by = "Project_ID")
db<- db[db$include_analysis =="YES",]

##

ustacks <- "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/ustacks"
file<- paste("/storage1/fs1/christine.e.edwards/Active/weinmannia/data/", db$plate, "/samples/", db$Sequence_ID, ".fastq.gz", sep="")
output<-"/storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all"

command<-paste(ustacks, " -f ", file, " -o ", output, " -m 3 -M 2 --disable-gapped", sep = "" )

#export the commands with all specimens to use
length(command)
#writeClipboard(command[1:182])
#writeClipboard(command[183:365])
#writeClipboard(command[366:547])
#writeClipboard(command[548:729])
#writeClipboard(command[730:913])

#popmap

writeClipboard(paste(db$Sequence_ID, rep("apop",length(db$Sequence_ID)), sep = "\t"))

