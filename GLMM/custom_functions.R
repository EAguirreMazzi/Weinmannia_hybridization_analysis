##write a function to make pairwise matrix for all combinations of species
make_symetric_data <- function(df){
    #complete pairs with 0
    df2<- df; names(df2)[4:5] <- rev(names(df2)[4:5])
    df2<-df2[, names(df)]
    df<- rbind(df, df2)
    #add missing species with NA
    # Get all unique species names from both columns
    species <- unique(c(df$source0, df$source1))
    # Create a full grid of species pairs to ensure symmetry
    all_combinations <- expand.grid(source0 = species, source1 = species, stringsAsFactors = FALSE)
    # Merge with the existing data, filling missing values with NA
    df <- dplyr::left_join(all_combinations, df, by = c("source0", "source1"))
    #NOW get the upper triangle for each plot
    return(df)
}
#make this tables in a matrix format for mantel test
make_matrix <- function(df_long, variable, zero_diagonal=TRUE){
    form <- as.formula(paste0(variable,"~","source0","+","source1"))
    tbl <- xtabs(form, df_long[,c("source0","source1",variable)])
    if(zero_diagonal){
        diag(tbl)<-0
        }
    return(tbl)
}

#To estimate niche overlap using niche overlap index:






# To estimate niche overlap based on a continuous variable like elevation, you can use kernel density estimation (KDE) or empirical cumulative distribution functions (ECDFs) to quantify similarity between the species' distributions. Here are some approaches:
# 1. Kernel Density Estimation (KDE) + Overlap Metrics
# This method estimates the probability density function (PDF) of elevation values for each species and then quantifies their overlap.
# Steps
# Estimate the KDE for each species' elevation values.
# Compute niche overlap indices based on the density estimates.
# Schoener’s D: use probability densities of species 1 and 2.
# Bhattacharyya’s Coefficient (BC): which measures similarity between distributions.
continuos.overlap<-function(species1=vector(),species2=vector(),class_interval_number=10){
library(ks)  # Kernel smoothing package
library(spaa)
# Define common bandwidth to minimize errors
#bw_value <- (density(species1)$bw + density(species2)$bw)/2
# Kernel Density Estimates with fixed bandwidth
#kde1 <- density(species1, bw = bw_value)
#kde2 <- density(species2, bw = bw_value)

kde1 <- density(species1)
kde2 <- density(species2)
# Interpolate densities onto a common grid
grid_x <- seq(min(c(species1, species2)), max(c(species1, species2)), length.out = 1000)
pdf1 <- approx(kde1$x, kde1$y, xout = grid_x, rule = 2)$y
pdf2 <- approx(kde2$x, kde2$y, xout = grid_x, rule = 2)$y
# Compute Schoener’s D
D <- 1 - 0.5 * sum(abs(pdf1 - pdf2)) * diff(grid_x)[1]
# Compute Bhattacharyya Coefficient
BC <- sum(sqrt(pdf1 * pdf2)) * diff(grid_x)[1]

cat("Schoener’s D:", D, "\n")
cat("Bhattacharyya Coefficient:", BC, "\n")


# 2. Empirical CDF Overlap (Kolmogorov-Smirnov Test)
# Instead of density functions, you can compare the empirical cumulative distribution functions (ECDFs).
# Steps
# Compute ECDF for each species.
# Compute the Kolmogorov-Smirnov statistic (KS) as a measure of niche differentiation.
ks_test <- ks.test(species1, species2)
ks_test$statistic  # Returns D statistic (max ECDF difference)
#A lower KS statistic suggests higher niche overlap.


#Use more predefined niche overlap metrics but require some categorization (based on the class interval number here)
total_range<-unique(sort(c(species1,species2)))
class_interval<-seq(min(total_range), max(total_range), length.out=class_interval_number)
species_vectors<-data.frame(species1=rep(0,class_interval_number), species2=rep(0,class_interval_number))
for(i in 1:class_interval_number){
    if(i < class_interval_number){
        species_vectors$species1[i]<-sum(species1>=class_interval[i] & species1<class_interval[i+1])
        species_vectors$species2[i]<-sum(species2>=class_interval[i] & species2<class_interval[i+1])
        } else if (i == class_interval_number) {
           species_vectors$species1[i]<-sum(species1>=class_interval[i])
            species_vectors$species2[i]<-sum(species2>=class_interval[i])
        }
}
niche_overlap_index<- c()
for(method in c("pianka", "schoener","petraitis","czech","morisita", "levins")){
    niche_overlap_index[method]<-niche.overlap.pair(species_vectors$species1, species_vectors$species2, method = method)
}



#Which Method to Choose?
# KDE + Schoener's D / Bhattacharyya Coefficient → Best for fine-scale continuous distributions.
# KS Test on ECDFs → Good for comparing overall distribution shapes.



stats<-data.frame(D=D, BC=BC, KSD=ks_test$statistic, KSD_pval=ks_test$p.value, data.frame(t(niche_overlap_index)))
return(stats)
}