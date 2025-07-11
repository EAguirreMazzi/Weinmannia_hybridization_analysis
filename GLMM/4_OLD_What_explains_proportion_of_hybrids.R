
rm(list = ls())
library(ape)
library(ggplot2)
library(ggpubr)
library(aod)
library(reshape2)
library(MuMIn)
source("2_hybridization/central_andes/scripts/HYBRIDIFIER/custom_functions.R")

#
source("2_hybridization/central_andes/scripts/common_info.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/"
fpath<- paste(wd,"hybridifier/", sep="")
#get test info
MLtree <- read.tree(text=MLtopology)
SVDtree<- read.tree(text=SVDtopology)
#use tree to order heatmaps
tree_to_use<-"SVD" #$c("SVD", "ML")
if(tree_to_use=="SVD"){
    tree<-SVDtree
    } else if(tree_to_use=="ML"){
        tree<-MLtree
}
#
df_info<-read.table(file = paste0(fpath, "Hybrid_summary_table.txt"), header=TRUE)
pall <-read.table(file = paste0(fpath, "proportion_test_allhybrids.txt"), header=TRUE)
pf12 <-read.table(file = paste0(fpath, "proportion_test_f12.txt"), header=TRUE)
pbx  <-read.table(file = paste0(fpath, "proportion_test_bx.txt"), header=TRUE)
##
df_hybr <- cbind(df_info, pall)
df_f12 <- cbind(df_info, pf12)
df_bx <- cbind(df_info, pbx)
##make this matrices symetruc (fill all cells)
df_hybr_sym <-make_symetric_data(df_hybr)
df_f12_sym <-make_symetric_data(df_f12)
df_bx_sym <-make_symetric_data(df_bx)
#make this tables in a matrix format for mantel test
m_hybr<-make_matrix(df_hybr_sym, "estimate_proportion")
m_f12<-make_matrix(df_f12_sym, "estimate_proportion")
m_bx<-make_matrix(df_bx_sym, "estimate_proportion")

#
load(file=paste0(fpath, "FST_df_and_plot.Rdata"))
load(file=paste0(fpath, "Elevation_dissimilarity_df_and_plot.Rdata"))
load(file=paste0(fpath, "geo_distance_df_and_plot.Rdata"))
##
fixed_effects<-merge(merge(df_fst, min_dist_df, by=c("source0", "source1")),elevation_overlap_df, by=c("source0", "source1"))
#prepare a df for lm framework
data_frames<- list(df_hybr_sym, df_f12_sym, df_bx_sym)
names <- c("allhybrids", "f1andf2", "backcrosses")
variable<- c("hybrids","F1_F2", "BX")
diagnostic_plots <- list()
model_plots<- list()
hybr_heatmaps<- list()
model_coefficient_tables<- list()
likelihood_ratio_test<- list()
subsets <- c("(BX + F1|F2)","(F1|F2)","(BX)")

for(i in seq_along(subsets)){#1:1){#
df_lm <- merge(data_frames[[i]], fixed_effects, by =c ("source0", "source1"))
#complete the Nindiv column
species_count <- aggregate(df_info$Pure_0, by=list(df_info$source0), FUN=function(x){min(x, na.rm = TRUE)} )
#sp1 missing in source1 column, complete this
species_count[12,] <- c("sp1", 3) 
for(j in 1:nrow(df_lm)){
  if(is.na(df_lm$Nindiv[j])){
    df_lm$Pure_0[j] <- as.numeric(species_count$x[match(df_lm$source0[j], species_count$Group.1)])
    df_lm$Pure_1[j] <- as.numeric(species_count$x[match(df_lm$source1[j], species_count$Group.1)])
  }
}
df_lm$Nindiv <- df_lm$Pure_0+ df_lm$Pure_1
df_lm$F1_F2[is.na(df_lm$F1_F2)]<- 0
df_lm$BX0[is.na(df_lm$BX0)]<- 0
df_lm$BX1[is.na(df_lm$BX1)]<- 0
df_lm$BX <- df_lm$BX0+df_lm$BX1
df_lm$hybrids <- df_lm$BX0+df_lm$BX1+df_lm$F1_F2
df_lm$estimate_proportion[is.na(df_lm$estimate_proportion)]<-0
#remove rows that have the same species in s1 and so
df_lm<-df_lm[!df_lm$source0 == df_lm$source1,]


# Lets make a pairwise matrix for each hybrid proportions and pvalues of those proportions
m_hybr_hm <- xtabs(estimate_proportion~ source0+source1, data=df_lm)
m_hybr_hm <- m_hybr_hm[tree$tip.label[-1],tree$tip.label[-1]]
m_hybr_hm[lower.tri(m_hybr_hm)]<-NA
diag(m_hybr_hm) <-NA
#same for its Pval
m_Phybr_hm <- xtabs(p_val~ source0+source1, data=df_lm)
m_Phybr_hm <- m_Phybr_hm[tree$tip.label[-1],tree$tip.label[-1]]
m_Phybr_hm[lower.tri(m_Phybr_hm)]<-NA
diag(m_Phybr_hm) <-NA
#same for number of hybrids
form_tbl<-as.formula(paste0(variable[i], "~source0+source1" ))
m_Nhybr_hm <- xtabs(form_tbl, data=df_lm[,c("source0","source1", variable[i])])
m_Nhybr_hm <- m_Nhybr_hm[tree$tip.label[-1],tree$tip.label[-1]]
m_Nhybr_hm[lower.tri(m_Nhybr_hm)]<-NA
diag(m_Nhybr_hm) <-NA

#make a df for ggplot
df_hybr_hm<-melt(m_hybr_hm, value.name = "Proportion")
df_Phybr_hm<-melt(m_Phybr_hm, value.name = "P_val")
df_Nhybr_hm<-melt(m_Nhybr_hm, value.name = "count")
#df_Phybr_hm$source1 == df_hybr_hm$source1
#df_Phybr_hm$source1 == df_Nhybr_hm$source1
df_hybr_hm$P_val <- df_Phybr_hm$P_val
df_hybr_hm$count <- df_Nhybr_hm$count
df_hybr_hm$significance_code <- ifelse(df_hybr_hm$P_val <= 0.05 & !df_hybr_hm$count==0, "*", "") #given that all test had pval < 0.05 this simplyfies the code
##make the hybrid heatmaps
heatmap_hybr <- ggplot(data=df_hybr_hm,
 aes(x=source0, y=source1, fill=Proportion))+
 geom_tile()+
 geom_text(aes(label = significance_code ), nudge_y = 0.2, size=5, color="black")+
 geom_text(aes(label = count),size=2)+
 scale_fill_distiller(palette = "Spectral", direction=-1,na.value = "white")+
 scale_x_discrete(position = "top") +
 labs(fill=paste0("Proportion of Hybrids ", subsets[i]))+
 theme_minimal()+
 theme(panel.grid = element_blank(),
       legend.position = c(0.8,0.2),
       legend.text = element_text(size=5),   # Reduce legend text size
       legend.title = element_text(size=5),  # Reduce legend title size
       legend.key.size = unit(0.5, "cm"),    # Reduce legend key size (scale)
       axis.title = element_blank(), 
       axis.text.x = element_text(angle=90, vjust = 0.5))

#now lets make the models
#1st set a cap on geographic distance to avoid false tendency driven by outliers (basically sorbifolia)
df_lm$min_dist[df_lm$min_dist>200]<-200

#1st scale fixed effects for easier comparision and better results
names(df_lm)

scale_df<- cbind(df_lm[!names(df_lm) %in% c("FST","min_dist","KSD") ],  scale(df_lm[,c("FST","min_dist","KSD")], center = TRUE))
#coplot(estimate_proportion~ FST | min_dist | Elevation_overlap,data = df_lm)
#df_lm$min_dist <- df_lm$min_dist^2
#scale_df$min_dist_cat <- ifelse(scale_df$min_dist>=10, ">10km", "<10km")

model <- betabin(formula = cbind(df_lm[,variable[i]],df_lm$Nindiv - df_lm[,variable[i]]) ~ FST + min_dist + KSD , data = scale_df, link = "logit", random= ~1, na.action = na.fail)
null_model <- betabin(formula = cbind(df_lm[,variable[i]],df_lm$Nindiv) ~ 1 , data = scale_df, link = "logit", random= ~1, na.action = na.fail)
LRT<-anova(null_model,model)@anova.table
#Pdis <- deviance(model) / df.residual(model)

#Variance Inflation Factor (VIF) is typically used to assess multicollinearity in linear regression models, but for Beta-Binomial models, computing VIF is not straightforward because they are not based on ordinary least squares (OLS). However, you can still approximate VIF using Generalized Variance Inflation Factors (GVIFs) or by fitting an equivalent Generalized Linear Model (GLM) and extracting VIFs from it.
# Fit an equivalent Binomial GLM (ignoring overdispersion)
model_vif <- glm(formula = cbind(df_lm[,variable[i]],df_lm$Nindiv) ~ FST + min_dist + KSD , data = df_lm, family=binomial(link=logit) )
car::vif(model_vif)

fixeff_names<-paste(c("FST" , "Mean distance (km)" , "Altitudinal distribution dissimilarity (KSD)"), paste("VIF =",round(car::vif(model_vif),2)), sep ="\n")
#pairs(formula = ~ FST + min_dist + Elevation_overlap , data = df_lm, labels= fixeff_names )
#model selection
(dredge_hybr <-dredge(model, rank = "AICc"))
#dredge_hybr <- data.frame(do.call(cbind, dredge_hybr))
#dredge_hybr<-round(dredge_hybr,4)
#rownames(dredge_hybr)<- c(paste0(subsets[i], " ~ FST"), "Null Model")
#std_coef<-std.coef(model, partial.sd = FALSE)
summ <- summary(model)
names(summ@Phi)[4]<-"p value"
names(summ@Coef)[4]<-"p value"
summ_coef<-rbind(summ@Coef,summ@Phi)
row.names(summ_coef) <- c("Intercept (alpha)", "FST effect parameter (beta1)","Mean distance effect parameter (beta2)", "Altitudinal dissimilarity effect parameter (beta3)","Dispersion parameter (phi)")
summ_coef<-round(summ_coef,4)
# Plot results

#diagnostic test
yhist<-ggplot(df_lm)+
    geom_histogram(aes(estimate_proportion), bins=15, fill="skyblue", color="black")+
    xlab(paste0("Proportion of Hybrids ", subsets[i]))
rhist<-ggplot(df_lm)+
    geom_histogram(aes(residuals(model)), bins=15, fill="skyblue", color="black")+
    xlab(paste0("Model Residuals ", subsets[i]))
qqn<-qqnorm(residuals(model))
qqplot<-ggplot()+
    geom_point(aes(x=qqn$x, y=qqn$y), pch=21)+
    ylim(c(min(qqn$y),max(qqn$y) ))+
    geom_smooth(aes(x=qqn$x, y=residuals(model)),method="lm", color="blue")+
    xlab("Theoretical Quantiles")+ylab("Sample Quantiles")+labs(title = "Normal Q-Q Plot")
rfp<-ggplot()+
 geom_point(aes(x=fitted(model), y=residuals(model)), color="blue", pch=21)+
 geom_smooth(aes(x=fitted(model), y=residuals(model)), color="blue")+
 ylim(c(min(residuals(model)),max(residuals(model)) ))+
 xlab("Predicted Values")+ylab("Residuals")+labs(title = "Residuals vs. Fitted")

# model_pred_fst <-ggplot()+
#     geom_point(aes(x=df_lm$FST, y=df_lm$estimate_proportion),color="blue", pch=21)+
#     geom_smooth(aes(x=df_lm$FST, y=predictions$fit),color="tomato",method = loess, se=FALSE)+
#     geom_ribbon(aes(x=df_lm$FST,
#       ymin = loess(predictions$fit - predictions$se.fit ~ df_lm$FST, span = 0.95)$fitted,
#       ymax = loess(predictions$fit + predictions$se.fit ~ df_lm$FST, span = 0.95)$fitted),
#       fill = "gray", alpha = 0.3) +  # Shaded SE area
#     #labs(title = paste0("Zero-Inflated Beta Regression ", subsets[i]))+
#     ylab(paste0("Proportion of Hybrids ", subsets[i]))+xlab("FST")+
#     theme_classic()


# Create new dataset for prediction across a range of values
new_data_fst <- expand.grid(
  FST = scale_df$FST,
  min_dist = median(scale_df$min_dist),
  KSD = median(scale_df$KSD)
)
# Get model predictions
new_data_fst <- cbind(new_data_fst,
    predict(model, newdata = new_data_fst,
    type = "response", se=TRUE))
new_data_fst$observed_y <- df_lm$estimate_proportion
new_data_fst$observed_x <- df_lm$FST

model_pred_fst <- ggplot(data = new_data_fst)+
    geom_point(aes(x=observed_x, y=observed_y),color="blue", pch=21)+
    geom_point(aes(x=observed_x, y=fit),color="tomato",pch=21, alpha=0.7)+
    #geom_abline(intercept= mean((predictions$fit+predictions$se.fit)[df_lm$FST==min(df_lm$FST)]), slope= summ_coef$Estimate[2], color="tomato", alpha=0.7)+
    geom_smooth(aes(x=observed_x, y=fit),color="tomato",method="lm", se=FALSE, alpha=0.7)+
    geom_segment(aes(x=observed_x,xend=observed_x, y=fit-se.fit, yend=fit+se.fit), color="tomato", alpha=0.7)+
    ylim(c(0, max(new_data_fst$observed_y)))+
    ylab(paste0("Proportion of Hybrids ", subsets[i]))+xlab("FST")+
    theme_classic()

#DISTANCE
new_data_dist <- expand.grid(
  FST = median(scale_df$FST),
  min_dist = scale_df$min_dist,
  KSD = median(scale_df$KSD)
)
# Get model predictions
new_data_dist <- cbind(new_data_dist,predict(model, newdata = new_data_dist, type = "response", se=TRUE))
new_data_dist$observed_y <- df_lm$estimate_proportion
new_data_dist$observed_x <- df_lm$min_dist

model_pred_dist <- ggplot(data = new_data_dist)+
    geom_point(aes(x=observed_x, y=observed_y),color="blue", pch=21)+
    geom_point(aes(x=observed_x, y=fit),color="tomato",pch=21, alpha=0.7)+
    #geom_abline(intercept= mean((predictions$fit+predictions$se.fit)[df_lm$FST==min(df_lm$FST)]), slope= summ_coef$Estimate[2], color="tomato", alpha=0.7)+
    geom_smooth(aes(x=observed_x, y=fit),color="tomato",method="lm", se=FALSE, alpha=0.7)+
    geom_segment(aes(x=observed_x,xend=observed_x, y=fit-se.fit, yend=fit+se.fit), color="tomato", alpha=0.7)+
    ylim(c(0, max(new_data_dist$observed_y)))+
    ylab(paste0("Proportion of Hybrids ", subsets[i]))+xlab("Mean distance (Km)")+
    theme_classic()


# ELEVATION OVERLAP
new_data_overlap <- expand.grid(
  FST = median(scale_df$FST),
  min_dist = median(scale_df$min_dist),
  KSD = scale_df$KSD
)
# Get model predictions
new_data_overlap <- cbind(new_data_overlap,predict(model, newdata = new_data_overlap, type = "response", se=TRUE))
new_data_overlap$observed_y <- df_lm$estimate_proportion
new_data_overlap$observed_x <- df_lm$KSD

model_pred_overlap <- ggplot(data = new_data_overlap)+
    geom_point(aes(x=observed_x, y=observed_y),color="blue", pch=21)+
    geom_point(aes(x=observed_x, y=fit),color="tomato",pch=21, alpha=0.7)+
    #geom_abline(intercept= mean((predictions$fit+predictions$se.fit)[df_lm$FST==min(df_lm$FST)]), slope= summ_coef$Estimate[2], color="tomato", alpha=0.7)+
    geom_smooth(aes(x=observed_x, y=fit),color="tomato",method="lm", se=FALSE, alpha=0.7)+
    geom_segment(aes(x=observed_x,xend=observed_x, y=fit-se.fit, yend=fit+se.fit), color="tomato", alpha=0.7)+
    ylim(c(0, max(new_data_overlap$observed_y)))+
    ylab(paste0("Proportion of Hybrids ", subsets[i]))+xlab("Altitudunal distribution dissimilarity (KSD)")+
    theme_classic()


panel1 <-ggarrange(yhist, rhist,qqplot, rfp,ncol=2, nrow =2 , labels = c("A", "B", "C", "D"))
panel1 <-annotate_figure(panel1, top=paste0("Zero-Inflated Beta Regression ", subsets[i]) )
panel2 <-ggarrange(model_pred_fst,model_pred_dist, model_pred_overlap, ncol=3, nrow = 1, labels = if(subsets[i]=="(BX)") LETTERS[6:8] else LETTERS[3:5])

#save all plots to lists and export model selection and coefficient tables
diagnostic_plots[[i]] <- panel1
model_plots[[i]]<- panel2
hybr_heatmaps[[i]]<- heatmap_hybr
#model_selection_tbls[[i]]<- model_selection

model_coefficient_tables[[i]]<- summ_coef
likelihood_ratio_test[[i]] <- LRT

}







svg(paste0(figures, "model_coef_diagnostics_", names[1],".svg" ), height =8.5, width = 8 )
diagnostic_plots[[1]]
dev.off()

svg(paste0(figures, "model_coef_diagnostics_", names[2],".svg" ), height = 8.5, width = 8)
diagnostic_plots[[2]]
dev.off()

svg(paste0(figures, "model_coef_diagnostics_", names[3],".svg" ), height = 8.5, width = 8)
diagnostic_plots[[3]]
dev.off()

library(TreeDist)
#
MLtree <- read.tree(text=MLtopology)
SVDtree<- read.tree(text=SVDtopology)
#
SVDtree$node.label <- round(as.numeric(SVDtree$node.label),2)*100
SVDtree$node.label[is.na(SVDtree$node.label)]<- ""

MLtree$node.label <- round(as.numeric(MLtree$node.label),2)*100
MLtree$node.label[is.na(MLtree$node.label)]<- ""
svg(paste0(figures, "FIGURE_3_compare_topologies.svg" ), width = 7,height = 5)
VisualizeMatching(Func=RobinsonFouldsMatching,tree1=MLtree,tree2=SVDtree,
                 show.node.label = TRUE)
dev.off()
SVDtree_ingroup<- drop.tip(SVDtree, "trichosperma")

library(ggtree)

tree_plot<-ggtree(SVDtree_ingroup,branch.length = "none")+theme(plot.margin=margin(t=70))
tree_plot_h<-ggtree(SVDtree_ingroup, layout = "dendrogram", branch.length = "none")+theme(plot.margin=margin(l=70))







hybrids_with_svd_topology <- ggarrange(
    ggarrange(ggplot()+theme_void(), tree_plot_h, ncol=2,widths = c(0.25,0.75)),
    ggarrange(tree_plot,hybr_heatmaps[[1]], ncol=2, widths = c(0.25,0.75)),
    nrow = 2, heights = c(0.25,0.75), align = "hv")
fst_with_svd_topology <- ggarrange(
    ggarrange(ggplot()+theme_void(), tree_plot_h, ncol=2,widths = c(0.25,0.75)),
    ggarrange(tree_plot,fst_plot, ncol=2, widths = c(0.25,0.75)),
    nrow = 2, heights = c(0.25,0.75), align = "hv")

svg(paste0(figures, "FIGURE_3_with_topology.svg" ), width=14, height = 10)
    ggarrange(
    ggarrange(fst_with_svd_topology, hybrids_with_svd_topology, ncol=2, nrow=1,labels = LETTERS[1:2]),
    ggarrange(plotlist = model_plots[1] , ncol=1, labels = c("CDE")),
    nrow = 2, heights = c(0.57,0.43)
)
dev.off()

svg(paste0(figures, "SUPP_F1_and BX_models.svg" ), width=10, height = 10)
ggarrange(
ggarrange(
ggarrange(
    ggarrange(ggplot()+theme_void(), tree_plot_h, ncol=2,widths = c(0.25,0.75)),
    ggarrange(tree_plot,hybr_heatmaps[[2]], ncol=2, widths = c(0.25,0.75)),
    nrow = 2, heights = c(0.25,0.75), align = "hv"),
ggarrange(
    ggarrange(ggplot()+theme_void(), tree_plot_h, ncol=2,widths = c(0.25,0.75)),
    ggarrange(tree_plot,hybr_heatmaps[[3]], ncol=2, widths = c(0.25,0.75)),
    nrow = 2, heights = c(0.25,0.75), align = "hv"),
ncol=2, labels = c("A", "B")),
ggarrange(plotlist = model_plots[2:3], nrow=2),
nrow = 2, heights = c(0.40, 0.6)
)
dev.off()
##
db_spa <- db[db$admix_category == "pure",]
enviro_data<- read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_Environmental_data_30s.csv", header = TRUE)
db_spa$ElevationDisplay<-enviro_data$ElevationDisplay[match(db_spa$Project_ID, enviro_data$Project_ID)]
db_spa$g1 <- factor(db_spa$g1, levels = tree$tip.label[-1])


elevation_distr <- ggplot( db_spa)+
    geom_density(aes(x=ElevationDisplay, fill=g1,y=after_stat(count)*100), alpha=0.7)+
    geom_histogram(aes(x=ElevationDisplay, fill=g1),color="black", alpha=0.7, bins=100)+
    scale_fill_manual(values= species_colors)+
    ylab("Count/Density")+xlab("Elevation (m)")+#labs(fill="Species")+
    #geom_vline(xintercept = c(2000, 3000), linetype=2, alpha=0.6, color="blue")+
    facet_grid(vars(g1), scales = "free_y")+
    theme_classic()+ #theme(legend.position = "bottom")
    theme(
        legend.position = "none",  # Remove legend
    #   strip.text = element_text(color = "white", face = "bold", size = 12), # Label text color
    #   strip.background = element_rect(fill = c("red", "blue")) # Background fill
    )




svg(paste0(figures, "ELEVATION_OVERLAP_and_spatial_distance.svg" ), width=10, height = 10)
ggarrange(elevation_distr,
ggarrange(elevation_overlap_plot,min_dist_plot, nrow=2),
ncol=2)
dev.off()
#explore for (BX+F!|F2) what is happening with the elevation/ Why...?
df_lm <- merge(data_frames[[1]], fixed_effects, by =c ("source0", "source1"))
df_lm$p_val[is.na(df_lm$p_val)] <- 1

selected_pairs<-df_lm[complete.cases(df_lm$Nindiv),]
#selected_pairs<-selected_pairs[selected_pairs$p_val<=0.05 & selected_pairs$Pure_0 >=5 & selected_pairs$Pure_1>=5,]
selected_pairs<-selected_pairs[selected_pairs$p_val<=0.05,]

selected_pairs<-selected_pairs[!duplicated(selected_pairs$test),]


elevation_distr_hybr<-list()
for(i in seq_along(selected_pairs$test)){
  tmp_test <- db[!db[,selected_pairs$test[i]]== "exclude",]
  tmp_test$g1<- tmp_test[,selected_pairs$test[i]]
  tmp_test$g1[tmp_test$g1=="test"] <- "hybrid"
  tmp_test$ElevationDisplay<-enviro_data$ElevationDisplay[match(tmp_test$Project_ID, enviro_data$Project_ID)]
  #plot
  elevation_distr_hybr[[i]] <- ggplot( tmp_test)+
  #geom_histogram(aes(x=ElevationDisplay, fill=g1),color="black", alpha=0.9, bins=30)+
  geom_density(aes(x=ElevationDisplay, fill=g1,y=after_stat(count)*100), alpha=0.7)+
  scale_fill_manual(values= species_colors)+
  ylab("")+xlab("")+
  labs(title =paste(unique(tmp_test$g1)[!unique(tmp_test$g1)=="hybrid"], collapse = " and "))+
#  geom_vline(xintercept = c(3000), linetype=2, alpha=0.9, color="blue")+
  #facet_grid(vars(test38), scales = "free_y")+
  theme_classic()+ #theme(legend.position = "bottom")
  theme(legend.position = "none")
}


svg(paste0(figures, "HYBRID_ELEVATION_DISTR.svg" ), width=8.5, height = 11)
ggarrange(plotlist =  elevation_distr_hybr, ncol=2, nrow=6)
dev.off()


##FOR SEMINAR


all_seminar<-hybr_heatmaps[[1]]
all_seminar$layers[[3]]$aes_params$size<- 5

F_seminar<-hybr_heatmaps[[2]]
F_seminar$layers[[3]]$aes_params$size<- 5

BX_seminar<-hybr_heatmaps[[3]]
BX_seminar$layers[[3]]$aes_params$size<- 5



svg(paste0(figures,"SEMINAR_hybridsall.svg"), width = 5, height = 5)
all_seminar
dev.off()

svg(paste0(figures,"SEMINAR_splitall.svg"), width = 10, height = 5)
ggarrange(F_seminar, BX_seminar, ncol=2)
dev.off()

fst_seminar<-fst_plot
fst_seminar$layers[[2]]$aes_params$size<- 5

svg(paste0(figures,"SEMINAR_FST.svg"), width = 8, height = 5)
fst_seminar
dev.off()

range(df_fst$FST[!df_fst$FST==0])
mean(df_fst$FST[!df_fst$FST==0])



svg(paste0(figures,"SEMINAR_elevation_distr.svg"), width = 6, height = 8)
elevation_distr
dev.off()

ele_seminar<- elevation_overlap_plot
ele_seminar$layers[[2]]$aes_params$size<- 5

svg(paste0(figures,"SEMINAR_elevation_HM.svg"), width = 6, height = 5)
ele_seminar
dev.off()


library(gridExtra)

coef_table<-model_coefficient_tables[[1]]
svg(paste0(figures,"SEMINAR_model coef.svg"), width = 10, height = 5)
ggarrange(tableGrob(coef_table))
dev.off()

likelihood_ratio_test[1]

PPC_model <- model_plots[[1]]

svg(paste0(figures,"SEMINAR_model PPC.svg"), width = 7, height = 3)
PPC_model$layers
dev.off()
