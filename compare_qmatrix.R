rm(list = ls())
library(reshape2)
library(ggpubr)
library(ggplot2)
library(RColorBrewer)

#define a color palette to work with
colors <- brewer.pal(12, "Set3")  # Use Dark2 for sober colors
colors <- c(colors, c("darkgray", "tomato", "forestgreen") )  # Add from Set3 to reach 15
barplot(rep(1, 15), col = colors, border = "white", space = 0.5,
        main = "Sober and Distinctive Colors")
##
wd<- "2_hybridization/central_andes/v4/compare_admixture/"
method <- c("SNMF","STRUCTURE","ADMIXTURE", "NGSadmix" )
dataset <- c("minInd0","minInd140","minInd210")
#load missingness per sample
imiss <- cbind(
read.table("2_hybridization/central_andes/all_data/raw565_R20_minmaf5/WCA420_minInd0.imiss", header=TRUE)[,c("INDV","F_MISS")],
read.table("2_hybridization/central_andes/all_data/raw565_R20_minmaf5/WCA420_minInd140.imiss", header=TRUE)[,c("F_MISS")],
read.table("2_hybridization/central_andes/all_data/raw565_R20_minmaf5/WCA420_minInd210.imiss", header=TRUE)[,c("F_MISS")]
)
names(imiss)<-c("Sequence_ID", dataset)


index<- read.table(text=list.files(wd)[grep(".Q",list.files(wd))], sep = "_")
index$V3<- NULL
index$V4<-as.numeric(gsub(".Q","", index$V4))
names(index) <- c('method', 'dataset', 'K')
index$path_matrix <- paste(wd, list.files(wd)[grep(".Q",list.files(wd))], sep = "")
#LOAD DB for species dets
samples <- read.table(index$path_matrix[1], header = FALSE)$V1
db<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_2bRADsequencedSamples_v0.tsv",sep="\t")
dets<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_determinations_v0.tsv",sep="\t")
db<-db[db$Sequence_ID %in% samples,]
db<-merge(db,dets[,c("Project_ID",paste("det",1:5,"_species", sep=""))], by = "Project_ID")
#
unique(db$det2_species)
#first guess of actual "species"
db$species <- db$det2_species#db$det2_species


db$species[db$species%in%c("nebularum","bangii","davidsonii")] <- "bangii"
db$species[db$species%in%c("cundinamarcensis", "subsessiliflora")] <- "subsessiliflora"
db$species[db$species%in%c("fagaroides", "mariquitae")] <- "fagaroides"
db$species[db$species%in%c("pinnata", "lechleriana")] <- "lechleriana"
species<-unique(db$species)
##SUBSET DATASETS AND PLOT resutls


for(ds in dataset){
    for(k in 5:10){
        path_mat_tmp <-index$path_matrix[index$K == k & index$dataset == ds]
        method_name_tmp <-index$method[index$K == k & index$dataset == ds]
        if(ds == "minInd0" | ds == "minInd210" ){
          path_mat_tmp<- c(path_mat_tmp, index$path_matrix[index$K == k & index$method == "STRUCTURE"])
          method_name_tmp<-c(method_name_tmp, index$method[index$K == k & index$method == "STRUCTURE"] )
        }


qmat <-lapply(path_mat_tmp, function(x) {read.table(x, header = FALSE)})
qmat <-do.call(rbind,qmat)
qmat$method<- rep(method_name_tmp, each=420)
names(qmat) <- c("Sequence_ID", paste("Gr", 1:k, sep = ""), "method")
qmat<-merge(db[,c("Sequence_ID", "species")], qmat, by= "Sequence_ID" )
qmat_long<- melt(qmat, id.vars=c("Sequence_ID", "species", "method"), variable.name="group", value.name = "probability" )


plots<- list();i <- 1; j<-1
for(sp in 1:length(species)){
    qmat_long_species<- qmat_long[qmat_long$species==species[sp],]
    qmat_long_species$Sequence_ID<-factor(qmat_long_species$Sequence_ID, levels = unique(qmat_long_species$Sequence_ID))
    #subset imiss
    imiss_subset<-imiss[imiss$Sequence_ID %in% unique(qmat_long_species$Sequence_ID),c("Sequence_ID",ds)]
    imiss_subset$Sequence_ID<-factor(imiss_subset$Sequence_ID, levels = unique(qmat_long_species$Sequence_ID))
    names(imiss_subset)[2] <- "missing_data" 
    for(m in 1:length(method)){
#LEts plot the results now
qmat_long_subset<- qmat_long_species[qmat_long_species$method==method[m],]
qmat_long_subset<-qmat_long_subset[complete.cases(qmat_long_subset$Sequence_ID),]

axis_text_y <- if (i %in% seq(1, length(unique(species))*4, 4)) element_text() else element_blank()
axis_title_y <- if (i %in% seq(1, length(unique(species))*4, 4)) element_text() else element_blank()
axis_name_y <- if (i %in% seq(1, length(unique(species))*4, 4)) species[sp] else NULL
#panel_title <- if (i %in% 1:4) method[m] else NULL
p <- ggplot(qmat_long_subset, aes(fill=group, x=probability, y=Sequence_ID)) + 
        geom_bar(position="fill", stat="identity")+
        scale_fill_manual(values = colors)+
        geom_vline(aes(xintercept=0.8))+
        geom_vline(aes(xintercept=(1-0.8)))+
        #labs(title=panel_title)+
        theme_minimal()+
        theme(axis.text.x = element_blank(),
        axis.text.y= element_blank(),
        axis.title.x=element_blank(),
        axis.title.y=axis_title_y,
        legend.position="none")+
        labs(y=axis_name_y)
        plots[[j]] <- p
        if(i %in% seq(4, length(unique(species))*4, 4) ){ 
        m<- ggplot(imiss_subset ,aes(x=missing_data, y=Sequence_ID))+
        geom_bar(stat="identity", fill="darkblue")+
        geom_vline(aes(xintercept=0.5))+
        geom_vline(aes(xintercept=0.8), color="red")+
        #labs(title=panel_title)+
        theme_minimal()+
        theme(axis.text.x = element_blank(),
        axis.text.y= element_text(),
        axis.title.x=element_blank(),
        axis.title.y=axis_title_y,
        legend.position="none")+
        labs(y=axis_name_y)
        plots[[j+1]] <- m
        j<- 1+j
        }
          
        i<- 1+i
        j<- 1+j
    }
}

panel_labels<- c(method,"missingness")
ggexport(
    ggarrange(plotlist = plots,ncol=length(method)+1, nrow=length(species),
    labels = panel_labels),
    filename = paste(wd, ds,"_K",k,".svg", sep = ""),
    height = 105, width = 30
    )

    }
}

## LETS MAKE THE SAME PLOT BUT WITHOUT panels per SPECIES. ORDERED IN TERMS OF ADMIXTURE PROPORTIONS FOM NGSadmix

for(ds in dataset){
    for(k in 5:10){
        path_mat_tmp <-index$path_matrix[index$K == k & index$dataset == ds]
        method_name_tmp <-index$method[index$K == k & index$dataset == ds]
        if(ds == "minInd0" | ds == "minInd210" ){
          path_mat_tmp<- c(path_mat_tmp, index$path_matrix[index$K == k & index$method == "STRUCTURE"])
          method_name_tmp<-c(method_name_tmp, index$method[index$K == k & index$method == "STRUCTURE"] )
        }
        #NGSadmix or method of choice for set up order of tips
        NGSadmix_k <-read.table(index$path_matrix[index$K == k & index$dataset == ds & index$method =="NGSadmix"])
        rownames(NGSadmix_k) <- NGSadmix_k$V1; NGSadmix_k$V1<-NULL; NGSadmix_k<- as.matrix(NGSadmix_k)
        clust<-hclust(dist(NGSadmix_k))
        ordering<-clust$labels[clust$order]


qmat <-lapply(path_mat_tmp, function(x) {read.table(x, header = FALSE)})
qmat <-do.call(rbind,qmat)
qmat$method<- rep(method_name_tmp, each=420)
names(qmat) <- c("Sequence_ID", paste("Gr", 1:k, sep = ""), "method")
qmat<-merge(db[,c("Sequence_ID", "species")], qmat, by= "Sequence_ID" )


qmat_long<- melt(qmat, id.vars=c("Sequence_ID", "species", "method"), variable.name="group", value.name = "probability" )


plots<- list();i <- 1; j<-1



    for(m in 1:length(method)){
#LEts plot the results now
qmat_long_subset<- qmat_long[qmat_long$method==method[m],]
qmat_long_subset<-qmat_long_subset[complete.cases(qmat_long_subset$Sequence_ID),]
qmat_long_subset$Sequence_ID <- factor(qmat_long_subset$Sequence_ID, levels=ordering)
#subset imiss

imiss_subset<-imiss[,c("Sequence_ID",ds)]
imiss_subset$Sequence_ID<-factor(imiss_subset$Sequence_ID, levels = ordering)
names(imiss_subset)[2] <- "missing_data" 
#panel_title <- if (i %in% 1:4) method[m] else NULL
p <- ggplot(qmat_long_subset, aes(fill=group, x=probability, y=Sequence_ID)) + 
        geom_bar(position="fill", stat="identity")+
        scale_fill_manual(values = colors)+
        geom_vline(aes(xintercept=0.8))+
        geom_vline(aes(xintercept=(1-0.8)))+
        theme_minimal()+
        theme(axis.text.x = element_blank(),
        axis.text.y= element_blank(),
        axis.title.x=element_blank(),
        axis.title.y=element_blank(),
        legend.position="none")
        
        plots[[j]] <- p
        if(i %in% 4 ){ 
        miss<- ggplot(imiss_subset ,aes(x=missing_data, y=Sequence_ID))+
        geom_bar(stat="identity", fill="darkblue")+
        geom_vline(aes(xintercept=0.5))+
        geom_vline(aes(xintercept=0.8), color="red")+
        #labs(title=panel_title)+
        theme_minimal()+
        theme(axis.text.x = element_blank(),
        axis.text.y= element_text(),
        axis.title.x=element_blank(),
        axis.title.y=axis_title_y,
        legend.position="none")+
        labs(y=axis_name_y)
        plots[[j+1]] <- miss
        j<- 1+j
        }
          
        i<- 1+i
        j<- 1+j
    
}
panel_labels<- c(method,"missingness")
ggexport(
    ggarrange(plotlist = plots,ncol=length(method)+1, nrow=1,
    labels = panel_labels),
    filename = paste(wd, ds,"_K",k,"_ONE.svg", sep = ""),
    height = 105, width = 30
    )

    }
}



#ggplot()+
#geom_text(aes(x=1,y=1:length(levels(qmat_long_subset$Sequence_ID)),
#              label=levels(qmat_long_subset$Sequence_ID)))+
#              labs(title = species[sp])+
#              theme_void()




