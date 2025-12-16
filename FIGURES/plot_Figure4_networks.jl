

using PhyloNetworks
using PhyloPlots

using DataFrames
using CSV


cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNet/")
#net
phylonet_df = CSV.read("Best_levelK_NetsDF.txt", DataFrame, delim="\t")
phylonet =  readnewick(phylonet_df.Full_network_string[argmax(phylonet_df.Likelihood)])
rootatnode!(phylonet, "trichosperma")

cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/2alleles/")
snaq_df = CSV.read("all_level1_nets_with_likelihoods.txt", DataFrame, delim="\t")
snaq =  readnewick(snaq_df.newick_string[argmin(snaq_df.Ploglik)])
rootatnode!(snaq, "trichosperma")


admixtools= readTopology("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/admixtools/automated_graph_as_newick/admixtools_levelk_h5_full_topology.nwk")
rootatnode!(admixtools, "trichosperma")
#order to mathc bettter
plot(admixtools,shownodenumber=true)
rotate!(admixtools, -2)
rotate!(admixtools, -3)
rotate!(admixtools, -4)
rotate!(admixtools, -15)
rotate!(admixtools, -16)
plot(admixtools,shownodenumber=true)


#NOW LETS PLOT This topoogies
using RCall


R"graphics.off()"
R"svg('C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/FIGURES/Figure4.svg', width=12)"
R"layout(matrix(1:3, 1, 3),widths = c(1, 1, 1.5))"
R"par"(mar=[0,0,3,0], oma=[0,0,0,0]) # to reduce margins (no margins at all here)
plot(snaq, showgamma=true, xlim = [0,16], minorhybridedgecolor="red", tipcex=1.5)
R"mtext"("SNaQ_level1_h2\nScore=856.15")
plot(phylonet, showgamma=true, xlim = [0,18.1],minorhybridedgecolor="red", tipcex=1.5)
R"mtext"("PhyloNet_levelk_h3\nScore=1189.84")
plot(admixtools, showgamma=true, xlim = [0,12],minorhybridedgecolor="red", tipcex=1.5)
R"mtext"("Admixtools_levelk_h5\nScore=299.1")
R"dev.off"()



R"graphics.off()"
R"svg('C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/FIGURES/Figure4_majtree_style.svg', width=12)"
R"layout(matrix(1:3, 1, 3))"
R"par"(mar=[0,0,0,0], oma=[0,0,0,0]) # to reduce margins (no margins at all here)
plot(snaq, showgamma=true, xlim = [0,15], minorhybridedgecolor="red", tipcex=1.5, style=:majortree)
R"mtext"("SNaQ_level1_h2\nScore=856.15")
plot(phylonet, showgamma=true, xlim = [0,17.1],minorhybridedgecolor="red", tipcex=1.5,style=:majortree)
R"mtext"("PhyloNet_levelk_h3\nScore=1189.84")
plot(admixtools, showgamma=true, xlim = [0,12],minorhybridedgecolor="red", tipcex=1.5,style=:majortree)
R"dev.off"()
