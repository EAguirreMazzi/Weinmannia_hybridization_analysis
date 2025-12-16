using PhyloNetworks
using PhyloPlots
using DataFrames

cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNet/")
#net
phylonet_df = CSV.read("Best_levelK_NetsDF.txt", DataFrame, delim="\t")
phylonet =  readnewick(phylonet_df.Full_network_string[argmax(phylonet_df.Likelihood)])
rootatnode!(phylonet, "trichosperma")



cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/2alleles/")
snaq_df = CSV.read("all_level1_nets_with_likelihoods.txt", DataFrame, delim="\t")
snaq =  readnewick(snaq_df.newick_string[argmin(snaq_df.Ploglik)])
rootatnode!(snaq, "trichosperma")






R"graphics.off()"
R"svg('C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/FIGURES/Figure4.svg', width=8)"
R"layout(matrix(1:2, 1, 2))"
plot(snaq, showgamma=true, xlim = [0,20])
R"mtext"("SNaQ_level1_h2\nScore=856.15")
plot(phylonet, showgamma=true, xlim = [0,20])
R"mtext"("PhyloNet_levelk_h3\nScore=1189.84")
R"dev.off"()

