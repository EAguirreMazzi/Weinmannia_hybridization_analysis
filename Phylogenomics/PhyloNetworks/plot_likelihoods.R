rm(list = ls())
library(ggtree)
library(tanggle)
library(phangorn)
NGSAdmixture_version<-"min80"
source("2_hybridization/central_andes/scripts/common_info.R")

wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/"
fpath<- paste(wd, sep = "") 

maxh<- 0:6
loglik<-list()
networks<- c()

for(i in seq_along(maxh)){
 likelihood <- strsplit(readLines(paste0(fpath, "net",maxh[i],ifelse(maxh[i]==0,".out",".networks"))), ", with -loglik ")
 network<- unlist(lapply(likelihood, FUN = function(x) x[1]))
 networks[i]<- network[1]
 #
 likelihood <- unlist(lapply(likelihood, FUN = function(x) x[2]))
 likelihood <- as.numeric(gsub(" \\(best network found, remaining sorted by log-pseudolik; the smaller, the better\\)","",likelihood))
 loglik[[i]] <- likelihood[complete.cases(likelihood)]
}

loglik_1 <-unlist(lapply(loglik, min))
loglik_2 <-unlist(lapply(loglik, function(x) min(x[-which.min(x)])))
plot(maxh,loglik_2, type="b", col="blue")
plot(maxh,loglik_1, type="b", col="blue")
 


write.table(
data.frame(Hmax= maxh, log_likelihood= loglik_2, topology=networks  ),
file= paste0(fpath, "/phylonetworks_table.txt"),
quote=F, row.names=F, sep="\t")

read.net <- function(file=character()){
ape::read.evonet(text=strsplit(readLines(file)[1],", with")[[1]][1])
}
best_net<-read.net(paste0(fpath,"net1_rooted.nw"))

plot(best_net)

class(net2)
library(tanggle)
read.evonet()

ggevonet(best_net,layout = "rectangular") + geom_tiplab() + geom_nodelab()

