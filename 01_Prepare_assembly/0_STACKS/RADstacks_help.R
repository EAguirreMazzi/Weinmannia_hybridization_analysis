library(RADstackshelpR)

#optimize_m function will generate summary stats on your 5 iterative runs
#input can be full path to each file, or just the file name if the vcf files are in your working directory
m.out<-optimize_m(
           m3="2_hybridization/central_andes/all_data/stacks/par_opt/bigM_vcf/bigM3.snps.vcf",
           m4="2_hybridization/central_andes/all_data/stacks/par_opt/bigM_vcf/bigM4.snps.vcf",
           m5="2_hybridization/central_andes/all_data/stacks/par_opt/bigM_vcf/bigM5.snps.vcf",
           m6="2_hybridization/central_andes/all_data/stacks/par_opt/bigM_vcf/bigM6.snps.vcf",
           m7="2_hybridization/central_andes/all_data/stacks/par_opt/bigM_vcf/bigM7.snps.vcf")

#Assigning the output of this function to the variable 'm.out' should generate a list containing five objects of class 'data.frame' with the following characteristics: 'depth' showing depth per sample for each m value, 'snp' showing the number of non-missing SNPs retained in each sample at each m value, 'loci' showing the number of non-missing loci retained in each sample at each m value, 'snp.R80' showing the total number of SNPs retained at an 80% completeness cutoff, and 'loci.R80' showing the total number of polymorphic loci retained at an 80% completeness cutoff.


pdf("2_hybridization/central_andes/all_data/stacks/par_opt/optimize_m.pdf")
#Use this output list as input for this function, to visualize the effect of varying m on the depth of each sample
vis_depth(output = m.out)
#> [1] "Visualize how different values of m affect average depth in each sample"
#> Picking joint bandwidth of 9.53

#visualize the effect of varying m on the number of SNPs retained
vis_snps(output = m.out, stacks_param = "m")
#> Visualize how different values of m affect number of SNPs retained.
#> Density plot shows the distribution of the number of SNPs retained in each sample,
#> while the asterisk denotes the total number of SNPs retained at an 80% completeness cutoff.
#> Picking joint bandwidth of 7190

#visualize the effect of varying m on the number of loci retained
vis_loci(output = m.out, stacks_param = "m")
#> Visualize how different values of m affect number of polymorphic loci retained.
#> Density plot shows the distribution of the number of loci retained in each sample,
#> while the asterisk denotes the total number of loci retained at an 80% completeness cutoff. The optimal value is denoted by red color.
#> Picking joint bandwidth of 3420
dev.off()


#Use RADstackshelpR to visualize the output of these 8 runs and determine the optimal value for the parameter ‘M’

#optimize_bigM function will generate summary stats on 4 iterative runs
M.out<-optimize_bigM(
           M1="2_hybridization/central_andes/all_data/stacks/par_opt/bigM_vcf/bigM1.snps.vcf",
           M2="2_hybridization/central_andes/all_data/stacks/par_opt/bigM_vcf/bigM2.snps.vcf",
           M3="2_hybridization/central_andes/all_data/stacks/par_opt/bigM_vcf/bigM3.snps.vcf",
           M4="2_hybridization/central_andes/all_data/stacks/par_opt/bigM_vcf/bigM4.snps.vcf",)

#Assigning the output of this function to the variable 'M.out' should generate a list containing four objects of class 'data.frame' with the following characteristics: 'snp' showing the number of non-missing SNPs retained in each sample at each m value, 'loci' showing the number of non-missing loci retained in each sample at each m value, 'snp.R80' showing the total number of SNPs retained at an 80% completeness cutoff, and 'loci.R80' showing the total number of polymorphic loci retained at an 80% completeness cutoff.
pdf("2_hybridization/central_andes/all_data/stacks/par_opt/optimize_bigM.pdf")
#use this function to visualize the effect of varying 'M' on the number of SNPs retained
vis_snps(output = M.out, stacks_param = "M")
#> Visualize how different values of M affect number of SNPs retained.
#> Density plot shows the distribution of the number of SNPs retained in each sample,
#> while the asterisk denotes the total number of SNPs retained at an 80% completeness cutoff.
#> Picking joint bandwidth of 6090

#visualize the effect of varying 'M' on the number of polymorphic loci retained
vis_loci(output = M.out, stacks_param = "M")
#> Visualize how different values of M affect number of polymorphic loci retained.
#> Density plot shows the distribution of the number of loci retained in each sample,
#> while the asterisk denotes the total number of loci retained at an 80% completeness cutoff. The optimal value is denoted by red color.
#> Picking joint bandwidth of 2920
dev.off()



#Use RADstackshelpR to visualize the output of these 3 runs and determine the optimal value for ‘n’.

#optimize n
n.out<-optimize_n(
           nequalsMminus1="2_hybridization/central_andes/all_data/stacks/par_opt/n_vcf/n1.snps.vcf",
           nequalsM="2_hybridization/central_andes/all_data/stacks/par_opt/n_vcf/n2.snps.vcf",
           nequalsMplus1="2_hybridization/central_andes/all_data/stacks/par_opt/n_vcf/n3.snps.vcf")

##Assigning the output of this function to the variable 'n.out' should generate a single object of class 'data.frame' showing the number of SNPs and loci retained across filtering levels for each value of n.



pdf("2_hybridization/central_andes/all_data/stacks/par_opt/optimize_n.pdf")
#visualize the effect of varying n on the number of SNPs retained
vis_snps(output = n.out, stacks_param = "n")
#> Visualize how different values of n affect number of SNPs retained.
#> Density plot shows the distribution of the number of SNPs retained in each sample,
#> while the asterisk denotes the total number of SNPs retained at an 80% completeness cutoff.
#> Picking joint bandwidth of 7420

#visualize the effect of varying n on the number of polymorphic loci retained
vis_loci(output = n.out, stacks_param = "n")
#> Visualize how different values of n affect number of polymorphic loci retained.
#> Density plot shows the distribution of the number of loci retained in each sample,
#> while the asterisk denotes the total number of loci retained at an 80% completeness cutoff. The optimal value is denoted by red color.
#> Picking joint bandwidth of 3230
dev.off()