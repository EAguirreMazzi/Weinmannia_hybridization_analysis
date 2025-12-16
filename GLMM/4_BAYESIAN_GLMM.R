rm(list = ls())
library(ape)
library(ggplot2)
library(ggpubr)
library(reshape2)
library(brms)
library(performance) # to get GVIF

#source("2_hybridization/central_andes/scripts/HYBRIDIFIER/custom_functions.R")
NGSAdmixture_version<- "min80";source("2_hybridization/central_andes/scripts/common_info.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath<- paste(wd,"GLMM/", sep="")
df_lm<-read.table( file=paste0(fpath, "Ready_data_frame.txt"),sep="\t", header = TRUE)

#rename variables to avoid changing downstream script
names(df_lm)[names(df_lm)%in% c("geo_dist_mean","phylo_dist_mean")] <- c("geo_dist","phylo_dist")

#prepare a df for lm framework
#1st set a cap on geographic distance to avoid false tendency driven by outliers (basically sorbifolia)
boxplot(df_lm$geo_dist)
df_lm$geo_dist <- df_lm$geo_dist/1000
df_lm$geo_dist[df_lm$geo_dist>200]<-200 #due to few outlier will just cap
range(df_lm$geo_dist)

#Litle exploration of importance of variables
#library(randomForest)
#rf<-randomForest(factor(df_lm$estimate_proportion_all) ~., data= df_lm[,names(df_lm)[16:35]], ntree=10000, importance=T)
#varImpPlot(rf)
#plot(df_lm$KSD, df_lm$petraitis)


#set up the model formulas and names of variables
fixed_effects<- cbind.data.frame(variable=c("FST", "phylo_dist","TCPD_net", "geo_dist","KSD"), 
    name= c("Fixation index (FST)", "Phylogenetic distance\n(substitutions/site)","Phylogenetic distance\n(TCDI)", "Geographic distance (Km)", "Altitudinal dissimilarity (KSD)"),
    short_name= c("FST", "Phylogenetic\ndistance","Phylogenetic\ndistance (TCDI)", "Geographic\ndistance", "Altitudinal\ndissimilarity"))
response_variables <- cbind.data.frame(variable_sufix = c("_all", "_F12", "_BX"),
    names   =  c("(BX + F1|F2)","(F1|F2)","(BX)"))
model_setup<- cbind.data.frame(
    index=1:9,
    variable_sufix = rep(c("_all", "_F12", "_BX"),each=3),
    model_legend = rep(c("All hybrids", "F1 or F2 hybrids" ,"Backcross hybrids"),each=3),
    response_names = paste0("Proportion of hybrids ", rep(c("(BX + F1|F2)","(F1|F2)","(BX)"),each=3)),
    genetic_dist_metric = rep(c("FST_distance", "Phylogenetic_distance","TCDI"),3),
    equation =  c(
        #all hybrid models
        "(F1_F2 + BX0 + BX1) | resp_trials(Nindiv) ~ scale(FST) + scale(KSD) + scale(geo_dist) + (1|mm(source0, source1))",
        "(F1_F2 + BX0 + BX1) | resp_trials(Nindiv) ~ scale(phylo_dist) + scale(KSD) + scale(geo_dist) + (1|mm(source0, source1))",
        "(F1_F2 + BX0 + BX1) | resp_trials(Nindiv) ~ scale(TCPD_net) + scale(KSD) + scale(geo_dist) + (1|mm(source0, source1))",
        # F1 F2 only models
        "(F1_F2) | resp_trials(Nindiv) ~ scale(FST) + scale(KSD) + scale(geo_dist) + (1|mm(source0, source1))",
        "(F1_F2) | resp_trials(Nindiv) ~ scale(phylo_dist) + scale(KSD) + scale(geo_dist) + (1|mm(source0, source1))",
        "(F1_F2) | resp_trials(Nindiv) ~ scale(TCPD_net) + scale(KSD) + scale(geo_dist) + (1|mm(source0, source1))",
        # Backcross only models
        "(BX0 + BX1) | resp_trials(Nindiv) ~ scale(FST) + scale(KSD) + scale(geo_dist) + (1|mm(source0, source1))",
        "(BX0 + BX1) | resp_trials(Nindiv) ~ scale(phylo_dist) + scale(KSD) + scale(geo_dist) + (1|mm(source0, source1))",
        "(BX0 + BX1) | resp_trials(Nindiv) ~ scale(TCPD_net) + scale(KSD) + scale(geo_dist) + (1|mm(source0, source1))"
))


#check priors that we can define
default_prior(model_setup$equation[1],data= df_lm, family = zero_inflated_beta_binomial())

#define some priors:
bprior <- c(
  prior_string("normal(0, 1)", class = "b"),
  prior_string("normal(0,2)", class = "Intercept"),
  prior_string("exponential(2)", class = "sd"),
  prior_string("exponential(2)", class = "sd", group = "mmsource0source1"),
  prior_string("exponential(2)", class = "sd", coef = "Intercept", group = "mmsource0source1"),
  prior_string("gamma(2, 0.1)", class = "phi"),
  prior_string("beta(1, 1)", class = "zi")
)
#RATIONALE
# Fixed effects (b) since predictors are scaledSince predictors are scaled, a normal(0, 1) prior implies 95% of the effect size will fall between -2 and 2 (on the logit scale). This is reasonable for standardized variables and avoids extreme values.
# INTERCEPT (intercept) The default is student_t(3, 0, 2.5), which is a reasonable weakly informative prior. However, in zero-inflated models, the intercept can sometimes be overly influential. If you want a more regularizing prior:
# Standard Deviations for Grouping Factors (sd): This prior has a mode at 0 and a 95% mass under ~2.5, encouraging shrinkage unless the data strongly support variability.
# Overdispersion Parameter (phi): The default gamma(0.01, 0.01) is extremely vague and could cause problems. This has a mean of 20 and mode of 10, allowing for reasonable overdispersion but discouraging extreme values. Adjust if your data is highly overdispersed.
#Zero-inflation (zi) : keep default since we expect mid to hight zero inflation

##CHECK stanconde to check if these made it to the model
# stancode(model_setup$equation[1],data= df_lm, family = zero_inflated_beta_binomial(),prior = bprior)

# model_setup[c(3,6,9),]
# ## Fit models
# for(i in model_setup$index[c(3,6,9)]){
#     fit <- brm( formula= as.formula(model_setup$equation[i]), 
#         family = zero_inflated_beta_binomial(),
#         data =df_lm,
#         prior = bprior, 
#         iter=10000,
# #        control = list(adapt_delta = 0.95),
#         cores=6,
#         save_model=paste0(fpath,"Stan_model.stan")
#     )
#     save(fit, file=paste0(fpath, "fit",model_setup$variable_sufix[i],"_",model_setup$genetic_dist_metric[i], ".RData"))
# }


#initialize objects to store plots and model data
diagnostic_plots <- list()
model_coefficient_tables<- list()
bayes_R2_fits <- list()
loo_diagnostics <- list()
GVIFs<- list()
cor_bs<- list()


for(i in model_setup$index){
rm(fit)
load(file=paste0(fpath, "fit",model_setup$variable_sufix[i],"_",model_setup$genetic_dist_metric[i], ".RData"))
#make diagnostic_plots
#following line is to call the variable dynamically in ggplot with !!sym("var_as_char")
estimate_proportion<-as.name(paste0("estimate_proportion",model_setup$variable_sufix[i]))
#check distribution of residuals and Y variable
residual_fit<-data.frame(residuals(fit))
yhist<-ggplot(df_lm)+
    geom_histogram(aes(!!sym(estimate_proportion)),
     bins=15, fill="skyblue", color="black")+
    xlab(model_setup$response_names[i])+
    theme_classic()
rhist<-ggplot(residual_fit)+
    geom_histogram(aes(Estimate), bins=15, fill="skyblue", color="black")+
    xlab(paste0("Model Residuals (MAP) "))+
    theme_classic()

#MAKE QQPLOT (NOT NECCESSARY DATA NOT EXPECTED TO BE NORMAL)
# qqn<-qqnorm(residual_fit$Estimate, plot.it=FALSE)
# # Calculate line parameters (same as qqline does)
# # Get 1st and 3rd quartiles (25% and 75%)
# y_quantiles <- quantile(qqn$y, probs = c(0.25, 0.75), na.rm = TRUE)
# x_quantiles <- qnorm(c(0.25, 0.75))  # Theoretical normal quantiles
# # Calculate slope and intercept
# slope <- (y_quantiles[2] - y_quantiles[1]) / (x_quantiles[2] - x_quantiles[1])
# intercept <- y_quantiles[1] - slope * x_quantiles[1]
# qqplot<-ggplot()+
#     geom_point(aes(x=qqn$x, y=qqn$y), pch=21)+
#     ylim(c(min(qqn$y),max(qqn$y) ))+
#     geom_abline(slope = slope, intercept = intercept, color = "red") + 
#     xlab("Theoretical Quantiles")+ylab("Sample Quantiles")+labs(title = "Normal Q-Q Plot")+
#     theme_classic()

## Check heteroscedasticity (You can still look at residuals, though they won’t be normally distributed, and interpretation differs:)
fitted_vals <- data.frame(fitted(fit))
rfp<-ggplot()+
 geom_point(aes(x=fitted_vals$Estimate, y=residual_fit$Estimate), color="blue", pch=21)+
 geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
 xlab("Fitted Values")+ylab("Residual Values")+labs(title = "Residuals vs. Fitted Vaues")+
 theme_classic()
#Look for patterns (curves, fanning) rather than normality or symmetry.
#Don’t assume standard residual plots are meaningful the same way as in Gaussian models
rhat<-mcmc_plot(fit, type="rhat_hist")
neff<-mcmc_plot(fit, type="neff_hist" )

#This will compare the number of 0s (and other counts) in simulated vs. observed data.
bayes_R2_fit <- bayes_R2(fit)
loo_diagnostic<-brms::loo(fit)
pareto_k <- ggplot()+
    geom_histogram(aes(loo_diagnostic$diagnostics$pareto_k), bins=15, fill="skyblue", color="black")+
    geom_vline(xintercept = 0.7, color="red")+
    labs(title ="Pareto's K estimates")+
    xlab(paste0("K"))+
    theme_classic()
ESS <- ggplot()+
    geom_histogram(aes(loo_diagnostic$diagnostics$r_eff), bins=10, fill="skyblue", color="black")+
    geom_vline(xintercept = 1, color="red")+
    labs(title ="ESS-adjusted reliability of LOO estimates")+
    xlab(paste0("Effective Sample Size (r_eff)"))+
    theme_classic()
mcse_elpd_loo <- ggplot()+
    geom_histogram(aes(loo_diagnostic$pointwise[,"mcse_elpd_loo"]), bins=10, fill="skyblue", color="black")+
    geom_vline(xintercept = loo_diagnostic$estimates[1,2], color="red")+
    labs(title ="Monte Carlo Standard Error (MCSE)")+
    xlab(paste0("MCSE of elpd_loo"))+
    theme_classic()


Model_diagnostics<-
ggarrange(
yhist, rhist, rfp, rhat,neff,
#posterior predictive checks (check model fit)
pp_check(fit, type = "scatter_avg"),  # Mean predicted vs. observed
pp_check(fit, type = "stat", stat = "mean"),
pp_check(fit, type = "stat", stat = "sd"),  # Distribution of predicted SD
#Check the model’s ability to capture zero inflation:
pp_check(fit, type = "bars", ndraws = 100),
pareto_k, ESS,mcse_elpd_loo,
ncol=3, nrow = 4, labels = LETTERS[1:12])


#finally check if multicollinearity that could compromise effect interpretation
GVIFs[[i]] <- check_collinearity(fit, component="all")
cor_bs[[i]] <- cor(as_draws_df(fit)[, 2:4])

#explore interaction effects? not for now. Complex interpretation to much for this paper?
#conditional_effects(fit, effects= "KSD:FST")
#conditional_effects(fit, effects= "KSD:geo_dist")
#conditional_effects(fit, effects= "FST:geo_dist")

#get MAP for fief coefficients
# draws_all<- as_draws_matrix(fit$fit)
# map_estimates<-apply(draws_all, MARGIN=2, FUN=function(x){
#     d<-density(x); map_estimate <- d$x[which.max(d$y)]; return(map_estimate)
# })
hdis<- bayestestR::hdi(fit, effects="all")
map_estimates<- bayestestR::map_estimate(fit,effects="all")
#
effect_estimates <- cbind.data.frame(
    parameter=map_estimates$Parameter,
    MAP=map_estimates$MAP_Estimate,
    lower_95CI=hdis$CI_low,
    upper_95CI=hdis$CI_high, 
    effect=hdis$Effects)
for(j in c("r_mmsource0source1\\[",",Intercept\\]","b_scale","_mmsource0source1_","b_")){
  effect_estimates$parameter<- gsub(j,"",effect_estimates$parameter)
}
effect_estimates$parameter[15]<-"sd(Intercept)"

summary_fit<-summary(fit)
summary_fit<-rbind(summary_fit$fixed,summary_fit$random$mmsource0source1,summary_fit$spec_pars)
summary_fit<- cbind(parameter=gsub("scale","",rownames(summary_fit)),summary_fit)
summary_fit$MAP<-effect_estimates$MAP[match(summary_fit$parameter, effect_estimates$parameter)]
summary_fit$hdi_text<- rep(NA,7)
summary_fit$hdi_text[2:4]<- paste0("MAP = ",round(summary_fit$MAP[2:4],3),"; 95%CI = ", round(summary_fit[2:4,"l-95% CI"],3)," to ",round(summary_fit[2:4,"u-95% CI"],3))

# ggplot(data=summary_fit[2:4,])+
# geom_violin(data=melt(draws), aes(x=value, y=variable))+
# geom_point(aes(y=parameter, x=MAP), color="blue", size=10)+
# geom_segment(aes(y=parameter,yend=parameter, x=`l-95% CI`, xend=`u-95% CI`),
#   color="skyblue", linewidth=8, alpha=0.7)+
# geom_text(aes(y=parameter, x=MAP, label=hdi_text))+
# geom_vline(xintercept = 0, color="red", linetype=2)+
# labs(x="Fixed Effect Coefficient", y="Predictor")
#  theme_classic()

#make pannels
panel1 <- Model_diagnostics
panel1 <-annotate_figure(panel1, top=paste0(model_setup$response_names[i]," with ", model_setup$genetic_dist_metric[i]) )
#save all plots to lists and export model selection and coefficient tables
diagnostic_plots[[i]] <- panel1
model_coefficient_tables[[i]]<- summary_fit
bayes_R2_fits[[i]] <- bayes_R2_fit
loo_diagnostics[[i]] <- loo_diagnostic$estimates
}

#plot model coefficients
# plot model predictions for each predictor while fixing the other predictors as average
#genetic distance metric
## SUMMARIZE COLLECTED DATA ALL MODELS AND EXPORT PLOTS
all_model_coefficients<- do.call(rbind,model_coefficient_tables)
all_model_coefficients$response_variable <- rep(model_setup$model_legend,each=7)
all_model_coefficients$molecular_distance_metric <- rep(model_setup$genetic_dist_metric,each=7)

fixeff_est <-all_model_coefficients[all_model_coefficients$parameter %in% c("FST", "phylo_dist","TCPD_net","geo_dist", "KSD"),
    c("parameter","response_variable","molecular_distance_metric","l-95% CI","u-95% CI","MAP")]

fixeff_est$parameter<- factor(fixed_effects$short_name[match(fixeff_est$parameter, fixed_effects$variable)],
 levels=fixed_effects$short_name)

names(all_model_coefficients)

coefficient_report_table<-data.frame(
    Model= paste0(all_model_coefficients$response_variable, " with ", all_model_coefficients$molecular_distance_metric),
    Parameter= all_model_coefficients$parameter,
    Mean_Estimate = paste0(all_model_coefficients$Estimate,"", all_model_coefficients$Est.Error),
    MAP= all_model_coefficients$MAP,
    CI95 = paste0("[",all_model_coefficients$`l-95% CI`,", ", all_model_coefficients$`u-95% CI`,"]"),
    Rhat=all_model_coefficients$Rhat,
    Bulk_ESS = all_model_coefficients$Bulk_ESS,
    Tail_ESS = all_model_coefficients$Tail_ESS,
    text_remove = all_model_coefficients$hdi_text
)

write.table(coefficient_report_table, file=paste0(fpath, "Model_coefficients_GLMM.txt"), row.names=F, quote=F, sep="\t")

# Set a fixed seed for reproducible jitter
#for each model generate predicted values one predictor at a time while setting the other predictors to mean values
conditional_predicted_values <- list()
for(i in model_setup$index){
    rm(fit)
    load(file=paste0(fpath, "fit",model_setup$variable_sufix[i],"_",model_setup$genetic_dist_metric[i], ".RData"))
    #
    if(model_setup$genetic_dist_metric[i]=="FST_distance"){
    genetic_dist_cond_eff<- conditional_effects(fit, effects= "FST", resolution= nrow(df_lm))$FST[,c("FST","estimate__", "lower__", "upper__")]
    genetic_dist_cond_eff$obs_value_x<- df_lm[,"FST"]
    } else if (model_setup$genetic_dist_metric[i]=="Phylogenetic_distance") {
    genetic_dist_cond_eff<- conditional_effects(fit, effects= "phylo_dist",resolution= nrow(df_lm))$phylo_dist[,c("phylo_dist","estimate__", "lower__", "upper__")] 
    genetic_dist_cond_eff$obs_value_x<- df_lm[,"phylo_dist"]
    
    } else if (model_setup$genetic_dist_metric[i]=="TCDI") {
    genetic_dist_cond_eff<- conditional_effects(fit, effects= "TCPD_net",resolution= nrow(df_lm))$TCPD_net[,c("TCPD_net","estimate__", "lower__", "upper__")] 
    genetic_dist_cond_eff$obs_value_x<- df_lm[,"TCPD_net"]
    }
    genetic_dist_cond_eff$fixed_effect <- names(genetic_dist_cond_eff)[1]
    names(genetic_dist_cond_eff)[1] <- "value_x"
      
    #
    geographic_dist_cond_eff<-conditional_effects(fit, effects= "geo_dist",resolution= nrow(df_lm))$geo_dist[,c("geo_dist","estimate__", "lower__", "upper__")]
    geographic_dist_cond_eff$obs_value_x<- df_lm[,"geo_dist"]
    geographic_dist_cond_eff$fixed_effect <- names(geographic_dist_cond_eff)[1]
    names(geographic_dist_cond_eff)[1] <- "value_x"
    #
    altitudinal_dist_cond_eff<-conditional_effects(fit, effects= "KSD",resolution= nrow(df_lm))$KSD[,c("KSD","estimate__", "lower__", "upper__")]
    altitudinal_dist_cond_eff$obs_value_x<- df_lm[,"KSD"]
    altitudinal_dist_cond_eff$fixed_effect <-names(altitudinal_dist_cond_eff)[1]
    names(altitudinal_dist_cond_eff)[1] <- "value_x"
    #
    tmp <- rbind.data.frame(genetic_dist_cond_eff,geographic_dist_cond_eff,altitudinal_dist_cond_eff)
    tmp$response_variable <- model_setup$model_legend[i]
    tmp$genetic_distance_metric <- model_setup$genetic_dist_metric[i]
    tmp$obs_y <- df_lm[,(paste0("estimate_proportion",model_setup$variable_sufix[i] ))]
    conditional_predicted_values[[i]] <- tmp
 }
conditional_predicted_values<-do.call(rbind.data.frame,conditional_predicted_values)

#
conditional_predicted_values$fixed_effect <- fixed_effects$name[match(conditional_predicted_values$fixed_effect,fixed_effects$variable)]
conditional_predicted_values$fixed_effect<- factor(conditional_predicted_values$fixed_effect, levels=fixed_effects$name)


conditional_predicted_values$response_variable<- factor(conditional_predicted_values$response_variable,levels = c("All hybrids","F1 or F2 hybrids","Backcross hybrids"))

#pred vals plot
predicted_values <- ggplot(data= conditional_predicted_values)+
    geom_point(aes(y=estimate__, x=value_x,color=genetic_distance_metric), ,pch=21, alpha=0.7)+
#   geom_segment(aes(x=value_x,xend=value_x, y=lower__, yend=upper__,color=genetic_distance_metric), alpha=0.95)+
    geom_ribbon(aes(x = value_x, ymin = lower__, ymax = upper__, fill = genetic_distance_metric), alpha = 0.2) +
    geom_line(aes(y=estimate__, x=value_x,color=genetic_distance_metric), alpha=0.5)+
    geom_point( aes(y=obs_y, x=obs_value_x), color="blue", pch=21)+
    scale_color_manual(values=RColorBrewer::brewer.pal(3, "Dark2"))+
    scale_fill_manual(values=RColorBrewer::brewer.pal(3, "Dark2"))+
    facet_grid(rows=vars(response_variable), cols=vars(fixed_effect),scales=c("free"), switch = "x")+
    ylab("Estimate proportion of hybrids")+xlab("Predictor")+labs(color="Evolutionary/Genetic\ndistance")+
    theme_minimal()+guides(fill = "none")


fixeff_est$response_variable<- factor(fixeff_est$response_variable,levels = c("All hybrids","F1 or F2 hybrids","Backcross hybrids"))
#effect size plor
jitter_pos <- position_jitter(width = 0, seed = 123)
effect_sizes<- ggplot(data=fixeff_est)+
    geom_segment(aes(y=!!sym("u-95% CI"), yend=!!sym("l-95% CI"), x=parameter, xend=parameter,color=molecular_distance_metric),position = jitter_pos,alpha=0.7, linewidth=1)+
    geom_point(aes(y=MAP,x=parameter, color=molecular_distance_metric),position = jitter_pos, size=3, alpha=0.7)+
    scale_color_manual(values=RColorBrewer::brewer.pal(3, "Dark2"))+
    geom_hline(yintercept = 0, linetype=2, color="blue")+
    labs(x = "Predictor", y = "Effect Size (slope coefficient)") +
    facet_grid(rows=vars(response_variable), scales = "free")+
    theme_minimal()




svg(paste0(fpath,"effect_sizes.svg"),width = 15, height = 8)
ggarrange(predicted_values,effect_sizes, common.legend = TRUE, ncol=2, widths = c(1,0.5), labels = c("A","B"))
dev.off()




#new variant of figures for final paper.


fixeff_est$Parameter <- as.character(fixeff_est$parameter)
fixeff_est$Parameter[fixeff_est$Parameter %in% c("FST", "Phylogenetic\ndistance", "Phylogenetic\ndistance (TCDI)")] <- "Evolutionary/Genetic\ndistance"
fixeff_est$Parameter <- factor(fixeff_est$Parameter, levels = c("Evolutionary/Genetic\ndistance","Geographic\ndistance","Altitudinal\ndissimilarity")) 

effect_sizes_new<- ggplot(data=fixeff_est)+
    geom_segment(aes(y=!!sym("u-95% CI"), yend=!!sym("l-95% CI"), x=Parameter, xend=Parameter,color=molecular_distance_metric),position = jitter_pos,alpha=0.7, linewidth=1)+
    geom_point(aes(y=MAP,x=Parameter, color=molecular_distance_metric),position = jitter_pos, size=3, alpha=0.7)+
    scale_color_manual(values=RColorBrewer::brewer.pal(3, "Dark2"))+
    geom_hline(yintercept = 0, linetype=2, color="blue")+
    labs(x = "Predictor", y = "Effect Size (slope coefficient)", color="Evolutionary/Genetic\ndistance") +
    facet_grid(rows=vars(response_variable), scales = "free")+
    theme_minimal()+theme(legend.position = "top")



svg(paste0(figures,"FIGURE5_effect_sizes.svg"),width = 8, height = 7)
effect_sizes_new
dev.off()

svg(paste0(figures,"FIGURES12_Predicted_values.svg"),width =15, height = 9)
predicted_values +theme(legend.position = "top")
dev.off()


 c(1,0.5)


#make a simplified version of effect size plot for presentations

fixeff_est_reduced<- fixeff_est
fixeff_est_reduced$parameter <- as.character(fixeff_est_reduced$parameter)

fixeff_est_reduced$parameter[fixeff_est_reduced$parameter %in% c("FST","Phylogenetic\ndistance (TCDI)" ,"Phylogenetic\ndistance")] <- "Evolutionary/Genetic\ndistance"
fixeff_est_reduced$parameter <- factor(fixeff_est_reduced$parameter, levels = c("Evolutionary/Genetic\ndistance","Geographic\ndistance","Altitudinal\ndissimilarity"))

fixeff_est_reduced<-fixeff_est_reduced[!fixeff_est_reduced$response_variable == "All hybrids",]
fixeff_est_reduced<-fixeff_est_reduced[fixeff_est_reduced$molecular_distance_metric == "TCDI",]


jitter_pos <- position_jitter(width = 0.1,seed = 123)

effect_sizes_red<- ggplot(data=fixeff_est_reduced)+
    geom_segment(aes(y=!!sym("u-95% CI"), yend=!!sym("l-95% CI"), x=parameter, xend=parameter,color=response_variable),position = jitter_pos,alpha=0.7, linewidth=1)+
    geom_point(aes(y=MAP,x=parameter, color=response_variable),position = jitter_pos, size=5, alpha=0.7)+
    scale_color_manual(values=RColorBrewer::brewer.pal(2, "Dark2"))+
    geom_hline(yintercept = 0, linetype=2, color="blue")+
    labs(x = "Predictor", y = "Effect Size\n(slope coefficient)", color="Hybrid generation") +
    #facet_grid(rows=vars(response_variable), scales = "free")+
    theme_minimal()+
    theme(legend.position = "top",
        text = element_text(size = 18))

svg(paste0(figures,"/presentation/effect_sizes_reduced.svg"),width =8 , height = 4)
effect_sizes_red
dev.off()




#plot diagnostic plots
#make legend for these plots
diagnostic_plots_legends<- list()
for(i in model_setup$index){
caption_text<-
paste(
"Model diagnostic figure ", model_setup$index[i], ". Diagnostic plots for Hierarchical Bayesian linear model (A-L) assessing model fit, residuals, and convergence for the model predicting proportion of ", model_setup$model_legend[i], " as a function of genetic distance (", model_setup$genetic_dist_metric[i], ") geographic distance (mean distance in Km) and Altitudinal distribution dissimilarity [Kolmogorov-Smirnov distance (KSD)] A. Response Distribution: Histogram of observed response values showing zero inflated distribution. B. Residual Distribution: Histogram of model residuals (MAP estimates). Ideally symmetric around zero. C. Residuals vs. Fitted: Pattern checking for heteroscedasticity (red line at y=0). Random scatter suggests good fit. D. R-hat Values across MCMC samples, values lower than 1.05 indicate good convergence. E. Effective Sample Size (n_eff) divided by sample size indicates sampling efficiency for parameters values higher than 0.1 indicate fair sampling. F. Observed vs. Predicted: Posterior predictive check (PPC) showing mean predictions (yrep) vs. actual data (y). Points should cluster around diagonal. G. Mean PPC: Distribution of predicted means vs. observed mean (vertical blue line). Predicted distribution should cover observed value. H. SD PPC: Distribution of predicted SDs vs. observed SD. Checks variance capture. I. Count PPC: For discrete models - compares predicted vs. observed counts. Bars should roughly match indicates reliable performance of hierarchical grouping (random effect when using a frequentist terminology). J. Pareto-k Values: Influential observation diagnostic (k < 0.7 ideal, red line shows threshold). Many high values suggest problematic observations. K. ESS-adjusted LOO Reliability: Relative effective sample sizes for LOO-CV. Values around 1 (red line) are preferred validating the use of LOO-CV for assesing model fit. L. MCSE of elpd_loo: Monte Carlo error for LOO estimates. Small values relative to elpd_loo (red line) difference suggest reliable comparisons.")
# Automatically wrap text to 80 characters width
wrapped_text <- strwrap(caption_text, width = 200)
# Combine the wrapped lines with newline characters
diagnostic_plots_legends[[i]] <- paste(wrapped_text, collapse = "\n")
}
diagnostic_plots_with_legends<-list()
for(i in model_setup$index){
    diagnostic_plots_with_legends[[i]]<- annotate_figure(diagnostic_plots[[i]], 
        bottom= text_grob(diagnostic_plots_legends[[i]], size=16))
}
pdf(paste0(fpath,"diagnostic_plots_GLMM.pdf"),width = 21, height = 28)
diagnostic_plots_with_legends
dev.off()

#export tables with bayesR2 and loo fits

R2_fits <- do.call(rbind, bayes_R2_fits)
fit_table <- cbind.data.frame(
    model = paste0(model_setup$model_legend, " with ", model_setup$genetic_dist_metric),
    R2_estimate = paste0(round(R2_fits[,1],3), " ± ",round(R2_fits[,2],3) ),
    R2_fits_95CI= paste0("[",round(R2_fits[,3],3), ", ",round(R2_fits[,4],3),"]" ),
    do.call(rbind, lapply(loo_diagnostics, function(x) {paste0(round(x[,1],3), " ± ",round(x[,2],3) )}))
)
names(fit_table)<- c("model", "R2_estimate", "R2_95CI", "elpd_loo ", "p_loo", "looic")
write.table(fit_table,
file= paste0(fpath, "R2_loo_fits_models.txt"), row.names = F, sep = "\t")
#

#evaluate correlations Multicollinearity
cors_bs_summ<-do.call(rbind,cor_bs)
cors_bs_summ[cors_bs_summ ==1] <- NA

quantile(cors_bs_summ, probs =c(0.05, 0.95), na.rm=TRUE)
mean(cors_bs_summ, na.rm=TRUE)

GVIFs_summ<-do.call(rbind,GVIFs)
mean(GVIFs_summ$VIF)
range(GVIFs_summ$VIF)

