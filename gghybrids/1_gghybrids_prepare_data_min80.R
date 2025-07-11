rm(list=objects())
library(gghybrid)
library(vcfR)
library(dartR)
NGSAdmixture_version <- "min80";source("2_hybridization/central_andes/scripts/common_info.R")



source("2_hybridization/central_andes/scripts/source_functions.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/"
fpath<- paste(wd,"gghybrid/", sep="")
#dir.create(paste(fpath,"structure_min80/", sep = ""), recursive = TRUE)

#subset data for each test
vcfR<-read.vcfR("2_hybridization/central_andes/v5/v1/WCA470.SNPfiltr.usnps.vcf.gz")
gl<-vcfR2genlight(vcfR)
gl<-gl.compliance.check(gl)

#select valid tests(aka includind hybrids)
tests <- names(which(!colSums(db[,paste0("test", 1:45)]=="test")==0))

for(i in seq_along(tests)){
       test<-tests[i]
       keep_ind<-db$Sequence_ID[!db[,test] == "exclude"]
       gl_tmp <- gl.keep.ind(gl, keep_ind, recalc = TRUE, mono.rm=TRUE)
       gl_tmp <- gl.filter.callrate(gl_tmp, threshold=0.5, mono.rm = TRUE, recalc = TRUE)
       gl_tmp@pop<- as.factor(db[db$Sequence_ID %in% keep_ind,test])
       gl_tmp@ploidy <- as.factor(rep(2, length(gl_tmp@ind.names)))
       gl_tmp<-gl.compliance.check(gl_tmp)
       source0 <- as.character(unique(gl_tmp$pop)[!unique(gl_tmp$pop)=="test"][1])
       source1 <- as.character(unique(gl_tmp$pop)[!unique(gl_tmp$pop)=="test"][2])
       #save important info on the test
       write.table(cbind(test=test, Nloci=gl_tmp@n.loc, Nindiv=length(gl_tmp$ind.names), source0=source0, source1=source1),
              file= paste0(fpath, "empirical_test_info_min80.txt"),
              quote = F, row.names = F, append = ifelse(i==1, FALSE,TRUE), col.names =ifelse(i==1, TRUE,FALSE) )


       gl2structure(gl_tmp,addcolumns = gl_tmp@pop,
       outfile = paste(test,".str", sep = ""),
       outpath = paste(fpath,"/structure_min80/", sep = ""),
       )
       ## Before reading in the structrue file into gghybrid add the collumns header for "INDLABEL" and "POPID". 
       ## Also replaced all 9's with NA in the file for missing data. 
       pre_str<-readLines(paste(fpath,"/structure_min80/",paste(test,".str", sep = ""), sep = ""))
       pre_str[1]<-paste("INDLABEL\tPOPID\t",pre_str[1], sep = "")
       pre_str<-gsub("\t-9", "\tNA", pre_str)
       conection<-file(paste(fpath,"/structure_min80/",paste(test,".str", sep = ""), sep = ""))
       writeLines(text=pre_str,con=conection)
}
       
       #PERFORM THE ANALYSIS
       dat=   read.data(
              file=paste(fpath,"structure_min80/",paste(test,".str", sep = ""), sep = ""),
              nprecol=2, NUMLOCI= gl_tmp@n.loc, INDLABEL=1, MARKERNAME=1, NUMINDS=length(gl_tmp@ind.names), ONEROW=0, POPID=1, MISSINGVAL=NA)
 
        
      prepdata=data.prep(data=dat$data,
                   loci=dat$loci,
                   alleles=dat$alleles,
                   S0=unique(db[!db[,test] %in% c("test","exclude"),test])[1], #POPID names for the first parental reference set#
                   S1=unique(db[!db[,test] %in% c("test","exclude"),test])[2] , #POPID names for the second parental reference set#
                   precols=dat$precols,
                   return.genotype.table=F,
                   return.locus.table=F)
                   
###The help section for commands in this package are especially ...helpful
hindlabel=  esth(data.prep.object = prepdata$data.prep,
                read.data.precols = dat$precols,
                include.Source = TRUE,	#Set to TRUE if you want hybrid indices for the parental reference individuals#
                nitt=3000,burnin=2000)
#Take a look at the results#
hindlabel
help("plot_h")
setkey(hindlabel$hi,POPID)	#function from data.table, for rapid sorting and subsetting#


abc = plot_h(data=hindlabel$hi,
             test.subject=hindlabel$test.subject,
             mean.h.by="POPID",			                    #Calculate the mean hybrid index for each value of the "POPID" column#
             sort.by=c("mean_h","POPID","h_posterior_mode"),	#Order test subjects along the x axis by the mean hybrid index calculated above and also by 
             #individual hybrid index ("POPID" is included as some population pairs may have identical mean hi).
             col.group="POPID",
             group.sep="POPID",
             fill.source=TRUE,
             basic.lines=FALSE,
             source.col=c("#0072b2","#019e72"),
             source.limits=c("#8e6ef3","red"),
             cex=1,pch=16,
             cex.lab=1.5,cex.main=1.5,ylim=c(0,1))

#Add a legend using the 'plot_h' object 'abc'#

setkey(abc,rn)		#Order data by row number#
legend("topleft",	#Place the legend in the top left of the figure#
       abc[,POPID], 		#Name of the field by which data point colours are grouped#
       bg="white",			#Background colour#
       text.col=c("black"), #Text colour#
       pch=22, 				#Text size#
       col=abc[,col.Dark2], #Name of the field containing colour information#
       pt.bg=abc[,col.Dark2],	#Name of the field containing colour information#
       ncol=2,				#Number of columns for the group names#
       cex=1, pt.cex=1)

svg(paste(fpath,test,".svg", sep = ""))
plot_h(data=hindlabel$hi,
       test.subject=hindlabel$test.subject,
       mean.h.by="POPID",			                    #Calculate the mean hybrid index for each value of the "POPID" column#
       sort.by=c("mean_h","POPID","h_posterior_mode"),	#Order test subjects along the x axis by the mean hybrid index calculated above and also by 
       #individual hybrid index ("POPID" is included as some population pairs may have identical mean hi).
       col.group="POPID",
       group.sep="POPID",
       fill.source=TRUE,
       basic.lines=FALSE,
       source.col=c("#0072b2","#019e72"),
       source.limits=c("#8e6ef3","red"),
       cex=1,pch=16,
       cex.lab=1.5,cex.main=1.5,ylim=c(0,1))

setkey(abc,rn)		#Order data by row number#
legend("topleft",	#Place the legend in the top left of the figure#
       abc[,POPID], 		#Name of the field by which data point colours are grouped#
       bg="white",			#Background colour#
       text.col=c("black"), #Text colour#
       pch=22, 				#Text size#
       col=abc[,col.Dark2], #Name of the field containing colour information#
       pt.bg=abc[,col.Dark2],	#Name of the field containing colour information#
       ncol=2,				#Number of columns for the group names#
       cex=1, pt.cex=1)
dev.off()

## harvest some info from this analys
df<-as.data.frame(hindlabel$hi)
df$analysis<-rep(test,dim(df)[1])
write.table(df,
 paste(fpath,"gghybrid_allpairs.txt", sep = ""),
 append = ifelse(i == 1, FALSE, TRUE),
 col.names = ifelse(i == 1, TRUE, FALSE),
 row.names = FALSE, quote = FALSE)
 
}


df<-read.table(
 paste(fpath,"gghybrid_allpairs.txt", sep = ""), header=TRUE)





