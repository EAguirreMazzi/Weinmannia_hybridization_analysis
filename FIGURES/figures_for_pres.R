rm(list = ls())
specimen_table <- read.table("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/FIGURES/Appendix_1_Specimen_table_min80.txt", header = TRUE, sep="\t")
#
specimen_table$Inferred.hybrid.generation[specimen_table$Inferred.hybrid.generation %in% c("BX0","BX1")]<- "Backcross"
specimen_table$Inferred.hybrid.generation[specimen_table$Inferred.hybrid.generation %in% c("F1_F2")]<- "F1 or F2"
specimen_table$Inferred.hybrid.generation[specimen_table$Inferred.hybrid.generation %in% c("Pure")]<- "Non-admixed"
specimen_table$Inferred.hybrid.generation[specimen_table$Inferred.hybrid.generation %in% c("not_evaluated")]<- "Complex admixture"
#
specimen_table$NGSAdmixture.category[specimen_table$NGSAdmixture.category %in% c("pure")]<- "Non-admixed"
specimen_table$NGSAdmixture.category[specimen_table$NGSAdmixture.category %in% c("hybrid")]<- "Hybrid"
specimen_table$NGSAdmixture.category[specimen_table$NGSAdmixture.category %in% c("uncertain parentals")]<- "Complex admixture"
#
specimen_table$Field_determination <- ifelse(specimen_table$Determination.qualifier == "x","Hybrid", 
                                        ifelse(specimen_table$Determination.qualifier == "no_qualifier", "Non-admixed", "sp."))
#
sum_hymlc<-aggregate(specimen_table$Inferred.hybrid.generation,list(specimen_table$Inferred.hybrid.generation), FUN=length)
sum_ngsad<-aggregate(specimen_table$NGSAdmixture.category,list(specimen_table$NGSAdmixture.category),FUN=length)
sum_field<-aggregate(specimen_table$Field_determination,list(specimen_table$Field_determination),FUN=length)

sum_hymlc$method<- "Hy-MLC"
sum_ngsad$method<- "NGSadmix"
sum_field$method<- "Field\ndetermination"
#
sum_h<- rbind.data.frame(sum_ngsad,sum_hymlc, sum_field)
names(sum_h)<- c("category", "count", "method")
sum_h$category<-factor(sum_h$category, levels = rev(c("Non-admixed","Hybrid","sp.","Backcross","F1 or F2","Complex admixture")))
sum_h$method<-factor(sum_h$method,levels=c("Field\ndetermination","NGSadmix","Hy-MLC"))
sum_h$label<- paste0("\n",round(sum_h$count/470,2)*100, "% (",sum_h$count,")")
#
figs<-"2_hybridization/central_andes/v6/FIGURES/presentation/"
#dir.create(figs)
library(ggplot2)

cat_colors<- setNames(RColorBrewer::brewer.pal(6, "Dark2"),levels(sum_h$category)) 



#lump F1|F2 and BX 
sum_hl<-sum_h[!sum_h$category %in% c("F1 or F2","Backcross" ),]
sum_hl<-rbind.data.frame(sum_hl, c("Hybrid",(74+65), "Hy-MLC" , "Hybrids 30% (139)"))
sum_hl$category<-factor(sum_hl$category, levels = rev(c("Non-admixed","Hybrid","sp.","Complex admixture")))
sum_hl$method<-factor(sum_hl$method,levels=c("Field\ndetermination","NGSadmix","Hy-MLC"))
sum_hl$count <- as.numeric(sum_hl$count)





svg(paste0(figs,"boxplots_hybrids2.svg"), width = 9, height = 3.5)
ggplot(sum_h, aes(fill = category, x = count, y = method)) +
     geom_bar(position = "fill", stat = "identity")+
     scale_fill_manual(values= cat_colors)+
     labs(fill="")+ylab("")+xlab("")+
     geom_text(data=sum_h,aes(label= label, group=category),
     stat="identity",position=position_fill(vjust=0.5), size=6)+
     theme_minimal()+
     theme(text=element_text(size = 20),
          #axis.text=element_text(size=10),
     #axis.text.y = element_text(angle=45),
     axis.text.x = element_blank(),
     legend.position = "bottom") 
     #legend.text = element_text(size=15))
dev.off()

svg(paste0(figs,"boxplots_hybrids1.svg"))
ggplot(sum_hl, aes(fill = category, y = count, x = method)) +
     geom_bar(position = "fill", stat = "identity")+
     scale_fill_manual(values=cat_colors[-c(2:3)] )+
     labs(fill="")+ylab("")+xlab("")+
     geom_text(data=sum_hl,aes(label= label, group=category),
     stat="identity",position=position_fill(vjust=0.5), size=5)+
     theme_minimal()+
     theme(axis.text=element_text(size=10),
     axis.text.x = element_text(angle=45, size=12),
  axis.text.y = element_blank(),
     legend.position = "none") 
#      legend.text = element_text(size=15))
dev.off()

svg(paste0(figs,"boxplots_hybrids3.svg"))
ggplot(sum_hl[!sum_hl$method=="NGSAdmixture",], aes(fill = category, y = count, x = method)) +
     geom_bar(position = "fill", stat = "identity")+
     scale_fill_manual(values= cat_colors)+
     labs(fill="")+ylab("")+xlab("")+
     geom_text(data=sum_hl[!sum_hl$method=="NGSAdmixture",],aes(label= label, group=category),
     stat="identity",position=position_fill(vjust=0.5), size=5)+
     theme_minimal()+
     theme(axis.text=element_text(size=10),
     axis.text.x = element_text(angle=45, size=12),
      legend.text = element_text(size=15))
dev.off()
