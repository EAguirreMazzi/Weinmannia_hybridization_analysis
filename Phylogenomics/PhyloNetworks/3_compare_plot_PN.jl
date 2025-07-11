
using PhyloNetworks
using PhyloPlots
using RCall
#USE LOCALLY NOT in DOCKER
cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/")

net0 = readTopology("net0.out")
net1 = readTopology("net1.networks")
net2 = readTopology("net2.networks")
net3 = readTopology("net3.networks")
net4 = readTopology("net4.networks")
net5 = readTopology("net5.networks")
net6 = readTopology("net6.networks")

rootatnode!(net0, "trichosperma")
rootatnode!(net1, "trichosperma")
rootatnode!(net2, "trichosperma")
rootatnode!(net3, "trichosperma")
rootatnode!(net4, "trichosperma")
rootatnode!(net5, "trichosperma")
rootatnode!(net6, "trichosperma")

writeTopology(net1, "net1_rooted.nw", round=true)
#extract all trees diplayed at the best network
t = displayedtrees(net1, 0.0)
writeTopology(t[1], "net1_majtree_rooted.nw", round=true)
writeTopology(t[2], "net1_mintree_rooted.nw", round=true)


#Export all networks plots
R"svg"(joinpath(pwd(),"best_networks_1to6.svg"), width=8, height=9) # starts image file
R"layout(matrix(1:8, 2, 4, byrow=TRUE))" # to get 2 plots into a single figure: 1 row, 2 columns
R"par"(mar=[0,0,0,0], oma=[0,0,0,0])        # for smaller margins
plot(net0, showgamma=true,minorhybridedgecolor="red",useedgelength=false);
R"mtext"("hmax=0", line=-2)
plot(net1, showgamma=true,minorhybridedgecolor="red",useedgelength=false);
R"mtext"("hmax=1", line=-2)
plot(net2, showgamma=true,minorhybridedgecolor="red",useedgelength=false);
R"mtext"("hmax=2", line=-2)
plot(net3, showgamma=true,minorhybridedgecolor="red",useedgelength=false);
R"mtext"("hmax=3", line=-2)
plot(net4, showgamma=true,minorhybridedgecolor="red",useedgelength=false);
R"mtext"("hmax=4", line=-2)
plot(net5, showgamma=true,minorhybridedgecolor="red",useedgelength=false);
R"mtext"("hmax=5", line=-2)
plot(net6, showgamma=true,minorhybridedgecolor="red",useedgelength=false);
R"mtext"("hmax=6", line=-2)
R"dev.off"()


#Boostrap best network all net 2 - 5 all exactly same topology but 5 has sliglty more likelihood

bootnet = bootsnaq(tre, buckyDat, hmax=1, nrep=10, runs=1,
                   filename="bootsnaq1", ftolRel=1.0e-4, ftolAbs=1.0e-4,liktolAbs = 1.0e-4)
writeTopology(net5, "net5rooted.nw", round=true)


writeTopology(net5, "net5rooted.nw", round=true)



SVDQ_tree = readTopology("(tric:156.4,(sorb:100,(((auri:100,faga:100):87.8,(hirt:100,sp1:100)0.814000:81.4)0.878000:56.4,((ovat:100,(lech:100,subs:100)0.558000:55.8)0.647000:36.2,(reti:100,(cras:100,(bang:100,yung:100)0.928000:92.8)0.813000:63.2)0.708667:25.4)0.933333:71.6)0.778000:72.8)0.931000:95.2)0.982667;")
ML_tree = readTopology("(tric:0.002325,(sorb:0.000471,((hirt:0.000543,(sp1:0.001362,faga:0.000937):0.000535)0.070000:0.000674,(auri:0.000774,((lech:0.00069,(ovat:0.0004,subs:0.000253)0.645000:0.000245)0.952500:0.000485,((yung:0.000724,reti:0.000329)0.915000:0.00043,(bang:0.000186,cras:0.000174)0.320000:0.000165)0.956667:0.000507)1.000000:0.000877)0.983571:0.000606)0.937500:0.000566)0.998750:0.000763)1.000000;")
majtree_net2 = majortree(net2)



rootatnode!(ML_tree, "trichosperma")
rootatnode!(SVDQ_tree, "trichosperma")


plot(majtree_net2)



hardwiredClusterDistance(net0, majtree_net2, true)
hardwiredClusterDistance(net0, ML_tree, true)
hardwiredClusterDistance(net0, SVDQ_tree, true)
hardwiredClusterDistance(SVDQ_tree, majtree_net2, true)
hardwiredClusterDistance(ML_tree, majtree_net2, true)
hardwiredClusterDistance(ML_tree, SVDQ_tree, true)


t = displayedTrees(net2, 0.5)
writeTopology(t[1], round=true)

Phylonet_majtree = "(tric,(((((faga,auri):0.113,hirt):0.177,sorb):0.118,sp1):0.024,(lech,(subs,((((yung,reti):0.12,cras):0.055,bang):0.119,ovat):0.008):0.286):0.243));"


plot(net2, showedgenumber = true)



#CHANGE TIP LABELS
println.(["$i: $(label)" for (i, label) in enumerate(net2.names)])
println.(["$i: $(label)" for (i, label) in enumerate(net2.leaf)])

net2.names = ["subsessiliflora", "lechleriana", "fagaroides", "auriculata","H14",
                  "hirtella", "sorbifolia", "sp1","trichosperma","yungasensis",
                  "reticulata","crassifolia","H15", "bangii", "ovata"]
net2.leaf[1].name = net2.names[1]
net2.leaf[2].name = net2.names[2]
net2.leaf[3].name = net2.names[3]
net2.leaf[4].name = net2.names[4]
net2.leaf[5].name = net2.names[6]
net2.leaf[6].name = net2.names[7]
net2.leaf[7].name = net2.names[8]
net2.leaf[8].name = net2.names[9]
net2.leaf[9].name = net2.names[10]
net2.leaf[10].name = net2.names[11]
net2.leaf[11].name = net2.names[12]
net2.leaf[12].name = net2.names[14]
net2.leaf[13].name = net2.names[15]

#plot best net

R"svg"(joinpath(pwd(),"best_network.svg"), width=5, height=7) # starts image file
#R"layout(matrix(1:6, 3, 2, byrow=TRUE))" # to get 2 plots into a single figure: 1 row, 2 columns
R"par"(mar=[0,0,0,0], oma=[0,0,0,0])        # for smaller margins
plot(net2, showgamma=true,minorhybridedgecolor="blue",majorhybridedgecolor="red", tipcex=2);
R"dev.off"()

