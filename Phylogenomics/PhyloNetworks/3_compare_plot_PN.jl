
using PhyloNetworks
using PhyloPlots
using SNaQ
using RCall
#USE LOCALLY NOT in DOCKER
cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/2alleles/")
#load networks h1 to h4
nets = readmultinewick(["net0.out","net1.out","net2.out","net3.out","net4.out"])
#Load concordance factors
CFfile = joinpath("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/2alleles/SNPs2CF_2alleles_allQ_bootstrap.csv");
CF = readtableCF(CFfile)
#optimize netorks to be able to get likelihhod here
#nets_opt = [topologymaxQpseudolik!(x, CF) for x in nets]
[topologyQpseudolik!(x, CF) for x in nets]
Ploglik = [loglik(x) for x in nets]
[rootatnode!(x, "trichosperma") for x in nets]

print(Ploglik)

#Export all networks plots
R"svg"(joinpath(pwd(),"best_networks_1to4.svg"), width=8, height=13) # starts image file
R"layout(matrix(1:6, 3, 2, byrow=TRUE))" # to get 2 plots into a single figure: 1 row, 2 columns
R"par"(mar=[0,0,0,0], oma=[0,0,0,0])        # for smaller margins
plot(nets[1], showgamma=true,minorhybridedgecolor="red");
R"mtext"("hmax=0", line=-2)
plot(nets[2], showgamma=true,minorhybridedgecolor="red");
R"mtext"("hmax=1", line=-2)
plot(nets[3], showgamma=true,minorhybridedgecolor="red");
R"mtext"("hmax=2", line=-2)
plot(nets[4], showgamma=true,minorhybridedgecolor="red");
R"mtext"("hmax=3", line=-2)
plot(nets[5], showgamma=true,minorhybridedgecolor="red");
R"mtext"("hmax=4", line=-2)
R"dev.off"()


bestnet = nets[argmin(Ploglik)]

bestnet_majortree = majorTree(bestnet)
plot(bestnet_majortree)
writenewick(bestnet_majortree, "SNaQ_h2_major_tree_bestnet.nw")

#work with best net to get phylogenetic distance
edgelengths = [e.length for e in bestnet.edge]
print(edgelengths)
sum(edgelengths .< 0)
#too many unidentifiable branch lengths :( wont be able to use this tree but the topology is good
#use PhyloNet
istimeconsistent(bestnet)
istimeconsistent(majorTree(bestnet))

#fit this net in Phylonet run:
# java -jar C:/Users/aedua/Documents/PhyloNet/PhyloNetv3_8_2.jar net2_optimize_BL_in_PhyloNet.nex
# the resulting net is:
majorTree(bestnet)
#Now in R do
majtree <- ape::read.tree(text= "(trichosperma,((lechleriana,(subsessiliflora,(ovata,((yungasensis,crassifolia):0.039015884617526295,(reticulata,bangii):0.0198175479732369):1.4240171409782597e-6):0.006224771261843195):0.029494763584264783):0.04835362020784344,((hirtella,fagaroides):0.023426983375097056,sorbifolia):0.02236575304230682));")
umajortree <- ape::chronos(majtree)
#IN CONCLUSION THERE IS NO HOPE TO USE THIS TOPOLOGY (for some downstream) BECAUSE IS HARD TO MAKE IT ULTRAMETRIC