rm(list = ls())
library(ggplot2)
library(ggpubr)
library(reshape2)
#
NGSAdmixture_version <- "min80";source("2_hybridization/central_andes/scripts/common_info.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath<- paste(wd,"hybridifier/", sep="")
#get test info
test_info <- read.table("2_hybridization/central_andes/v6/gghybrid/empirical_test_info_min80.txt", header = T)

#load results from ABC
#load hybridifier data (rm duplicated sample_analysis that were run twice when doing batches[no longer needed in v6])
hybridifier<-read.table(file=paste0(fpath, "hybridifier_allpairs_min80.txt"), header = TRUE)
#hybridifier<-hybridifier[-which(duplicated(paste(hybridifier$INDLABEL, hybridifier$analysis, sep = "_"))),]
#asign hybrid generation or category
hybridifier$category <- hybridifier$class_ABC #ifelse(hybridifier$prob_ABC >= 0.8, hybridifier$class_ABC, hybridifier$class_RF )
test_info <- read.table("2_hybridization/central_andes/v6/gghybrid/empirical_test_info_min80.txt", header = T)
(470 - length(unique(hybridifier$INDLABEL)) == sum(db$admix_category=="exclude"))
hybridifier$category[hybridifier$category %in% c("Pure_0", "Pure_1")]<- "Pure"
check<-aggregate(hybridifier$INDLABEL, by=list(hybridifier$category, hybridifier$INDLABEL), FUN=length)
dups_check<-check$Group.2[duplicated(check$Group.2)]
#
discrepancy_among_tests<-hybridifier[hybridifier$INDLABEL %in% unique(dups_check),c("INDLABEL","POPID","prob_ABC","category", "analysis")]
discrepant<-unique(discrepancy_among_tests$INDLABEL)
# lets manually curate each of these cases
discrepancy_among_tests[discrepancy_among_tests$INDLABEL == discrepant[3],]
curated_class_for_dicrepant<- cbind.data.frame(
  INDLABEL=discrepant,
  CLASS=c("Pure","BX0","Pure","Pure","BX0","BX1","BX0","BX1","BX0","BX0","BX0","BX0","BX1"),
  NOTE=c("hybrid<0.85","test7","hybrid<0.85","hybrid<0.85","multiple","test42","test45","test42_45", "test45","test45","test45","test45", "test30")
)
write.table(curated_class_for_dicrepant, file=paste0(fpath, "curated_categories_discrepant_among_test.txt"), row.names = F, sep="\t")

for(i in 1:nrow(curated_class_for_dicrepant)){
    hybridifier$category[hybridifier$INDLABEL %in% curated_class_for_dicrepant$INDLABEL[i]] <- curated_class_for_dicrepant$CLASS[i] 
}
#
#LOAD RESULTS FROM NEW HYBRIDS (JUST TO COMPARE, validate our method)
newhybrid<-read.table(file=paste0("2_hybridization/central_andes/v6/newHybrid/newHybrid_classes_allpairs.txt"), header = TRUE);names(newhybrid)[4:8]<- paste0(names(newhybrid)[4:8], ".NH") ;names(newhybrid)[3]<-"INDLABEL"
#some checks
(470 - length(unique(hybridifier$INDLABEL)) == sum(db$admix_category=="exclude"))
(470 - length(unique(newhybrid$INDLABEL)) == sum(db$admix_category=="exclude"))
#there is one individuaals discarted in hybridify because gghybrid coul not estimate hi succesfully
dim(newhybrid)
dim(hybridifier)
#Merge all data in one DF for easier manipulation
df<-merge( newhybrid,hybridifier, by=c("INDLABEL", "analysis"))
dim(df)
df$POPID<- gsub("test","putative_hybrid",df$POPID)
#explore concordance among methods
concordance<-apply(cbind(df$class_RF,df$class_ABC,df$class_NH), MARGIN = 1, function(x) length(unique(x)))
sum(concordance==1)/length(concordance)
discordant_df<-df[which(concordance>1),]
cbind(#discordant_df$Source, 
  discordant_df$class_NH, discordant_df$class_RF, discordant_df$class_ABC, 
  discordant_df$prob_NH,  discordant_df$votes_RF, discordant_df$prob_ABC, discordant_df$category)


##based on this will just use ABC categories, and curated one because they use more loci and provide a probabilistic framework aligned with bayesian.
probs<-melt(cbind.data.frame(ABC=df$prob_ABC,RF=df$votes_RF,NH=df$prob_NH))
ggplot(probs[probs$value <0.95,])+
    geom_histogram(aes(x=value))+
    facet_grid(vars(variable), scales = "free")
plot(density(df[,c("prob_NH")]))
plot(density(df[,c("prob_ABC")]))
plot(density(df[,c("votes_RF")]))



#define categories based on ABC. When discrepant we will curate manually
df$category[df$category %in% c("Pure_0", "Pure_1")]<- "Pure"
df$significance <- ifelse(df$prob_ABC>=0.85, ">85", "<85")
# df$category<- ifelse(df$prob_ABC>=0.7, df$class_ABC,
#               ifelse(df$votes_RF>=0.7, df$class_RF,
#               ifelse(df$prob_NH>=0.7, df$class_NH,"?")))
#plot all in panel
#define colums to use in each subplot
gg_cols<-c("h_posterior_mode" ,"h_cred_int_lower" ,"h_cred_int_upper")
rf_cols<-names(df)[grep("\\.RF", names(df))]
abc_cols<-names(df)[grep("\\.ABC", names(df))]
nh_cols<-names(df)[grep("\\.NH", names(df))]
#define color palletes
colors5 <- RColorBrewer::brewer.pal(5, "Dark2")  # Use Dark2 for sober colors
names(colors5)<- c("Pure_1","BX1","F1_F2","BX0","Pure_0")
pie(rep(1,5),col=colors5)

#ind tests
tests<-test_info$test
#plot_list<-vector("list", length= length(tests))
outpath<-paste0(fpath,"Pairwise_hybrid_generation_inference")
#make a color legend for categories

for(i in seq_along(tests)){
#define names of s0 and s1 species, and order of these
s0<-test_info$source0[i]
s1<-test_info$source1[i]
POPID_order<- c(s0, "putative_hybrid", s1)
#make a legend for the plots
custom_legend<- get_legend(ggplot(data.frame(x=1:5, y=1:5,species=c(POPID_order,POPID_order[1:2]),category=names(colors5),color=colors5))+
geom_bar(aes(x=x, fill=category))+
geom_point(aes(x=x,y=y, shape=species))+
scale_shape_manual(values = setNames(c(15,16,17), POPID_order))+
scale_fill_manual(values=colors5)+theme_classic()+
theme(legend.position = "bottom", legend.text = element_text(size=5),
legend.title = element_text(size = 5)))

#subset hi data
tmp_gg<- df[df$analysis== tests[i],c("INDLABEL","POPID","category","significance","class_ABC",gg_cols)]
# Reorder Sequence_ID based on the levels of Source
INDLABEL_order <- tmp_gg$INDLABEL[order(match(tmp_gg$POPID, POPID_order))]
tmp_gg$INDLABEL <- factor(tmp_gg$INDLABEL, levels =INDLABEL_order )

tmp_gg$POPID <- factor(tmp_gg$POPID, levels = POPID_order)
tmp_gg$class_ABC <- factor(tmp_gg$class_ABC, levels = names(colors5))

#
s0_line<- max(tmp_gg[tmp_gg$POPID == s0,c("h_cred_int_lower","h_cred_int_upper") ])
s1_line<- min(tmp_gg[tmp_gg$POPID == s1,c("h_cred_int_lower","h_cred_int_upper") ])

pgg<-ggplot(tmp_gg) +
   geom_point(aes(y = h_posterior_mode,x = INDLABEL, shape=POPID, color=class_ABC), size=1)+
   geom_segment(aes(y = h_cred_int_lower,yend=h_cred_int_upper, x = INDLABEL,xend = INDLABEL,color=class_ABC))+
   scale_color_manual(values = colors5[names(colors5) %in% levels(tmp_gg$class_ABC)],guide="none")+
   scale_shape_manual(values = setNames(c(15,16,17), POPID_order))+
   geom_hline(yintercept = s0_line, linewidth=0.5, lty=2, color=colors5[5])+
   geom_hline(yintercept = s1_line, linewidth=0.5, lty=2, color=colors5[1])+
   ylab("Hibrid Index")+
   theme_classic()+
   theme(axis.text.x = element_text(angle=90, vjust =0, size = 4),#, vjust = 0.5, size=5),
        axis.text.y = element_text( size=5),
        axis.title = element_text(size=5),
        legend.position = c(0.1,0.75))
pgg

#RF
tmp_rf<- melt(df[df$analysis== tests[i],c("INDLABEL",rf_cols)])
tmp_rf$variable<-gsub("\\.","/",gsub("\\.RF","",tmp_rf$variable))
tmp_rf$variable<- factor(tmp_rf$variable, levels = names(colors5))
tmp_rf$INDLABEL <- factor(tmp_rf$INDLABEL, levels = INDLABEL_order)

prf <- ggplot(tmp_rf, aes(fill=variable, y=value, x=INDLABEL)) + 
        geom_bar(position="fill", stat="identity")+
        scale_fill_manual(values = colors5)+
        theme_minimal()+
        ylab("Votes (RF)")+
        theme(axis.text.x = element_blank(),
        axis.title.x=element_blank(),
        axis.title.y=element_text(size = 5),
        axis.text = element_text(size = 5),
        legend.position="none")
#ABC
tmp_abc<- melt(df[df$analysis== tests[i],c("INDLABEL",abc_cols)])
tmp_abc$variable<-gsub("\\.","/",gsub("\\.ABC","",tmp_abc$variable))
tmp_abc$variable<- factor(tmp_abc$variable, levels = names(colors5))
tmp_abc$INDLABEL <- factor(tmp_abc$INDLABEL, levels = INDLABEL_order)

pabc <- ggplot(tmp_abc, aes(fill=variable, y=value, x=INDLABEL)) + 
        geom_bar(position="fill", stat="identity")+
        scale_fill_manual(values = colors5)+
        theme_minimal()+
        ylab("Bayes Factor (ABC)")+
        theme_classic()+
        theme(axis.text.x = element_blank(),
        axis.title.x=element_blank(),
        axis.title.y=element_text(size = 5),
        axis.text = element_text(size = 5),
        legend.position="none")
        
#NewHybrids
tmp_nh<- melt(df[df$analysis== tests[i],c("INDLABEL",nh_cols)])
tmp_nh$variable<-gsub("\\.","/",gsub("\\.NH","",tmp_nh$variable))
tmp_nh$variable<- factor(tmp_nh$variable, levels = names(colors5))
tmp_nh$INDLABEL <- factor(tmp_nh$INDLABEL, levels = INDLABEL_order)

pnh <- ggplot(tmp_nh, aes(fill=variable, y=value, x=INDLABEL)) + 
        geom_bar(position="fill", stat="identity")+
        scale_fill_manual(values = colors5)+
        theme_minimal()+
        ylab("Probability (newHybrid)")+    
        theme_classic()+
        theme(axis.text.x = element_blank(),
        axis.title.x=element_blank(),
        axis.title.y=element_text(size = 5),
        axis.text = element_text(size = 5),
        legend.position="none")

p<-ggarrange(ggarrange(pnh,prf,pabc, ncol = 1, nrow = 3), pgg, ncol=1, nrow=2, heights = c(1,2),
legend.grob = custom_legend, legend = "bottom" )
#p<-ggarrange(ggarrange(pnh,prf,pabc,pgg, ncol = 1, nrow = 4, labels = LETTERS[1:4]))
p<-annotate_figure(p, top = text_grob(paste0(s0," vs. ",s1), color = "black", face = "bold", size = 14))
p<-annotate_figure(p, 
bottom = text_grob(paste0(
"\nHy-MLC Figure ",i, ". Classification of parental (", paste0(s0," and ",s1), ") and putative hybrid individuals based hybrid index analysis and ABC.\n",
"Top row: Posterior probabilities of hybrid category assignment (pure sp1, pure sp2, F1, F2, backcrosses) from NewHybrids.\n",
"Second row: Hybrid category classification votes from Random Forest. Third row: Hybrid category posterior probabilities (Bayes factors)\n",
"from Approximate Bayesian Computation (ABC). Bottom row (Panel D): Bayesian hybrid index estimates. Points show posterior medians, with\n",
"lines indicating 95% highest density intervals (HDI). Dashed lines represent boundaries for source0 and source1, specimens falling between\n",
"these lines are 'test' subjects in hybrid index analysis. Shapes represent NGSadmix-assigned clusters, and colors denote ABC-derived hybrid\n",
"categories including non admixed individuals in points, and hybrid assigment probability in barplots.\n"),
color = "black", size = 8,x = unit(0.1, "lines"), 
               y = unit(0, "lines"),
               hjust = 0, vjust = 0))

ggexport(p, filename=paste0(outpath,"/", paste0("Hy-MLC_Figure",i,"_",s0,"_",s1,".svg")))
#plot_list[[i]]<-p
}
saveRDS(df, file = paste0(fpath, "Hy-MLC_curated_classification.RDS"))