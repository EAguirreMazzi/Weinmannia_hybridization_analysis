using PhyloNetworks
using PhyloPlots

cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/admixtools/automated_level1")


#Load backbone topologies of admixtools then add hybrid edges manually inspecting admixgraph (not ideal but practical and accurate.#
# I tryed programatically in R and/or Julia but its quite complicated, need ~a week to figure out)
#h0
admx0 =  readTopology("admixtools_max0_h0.nwk")
admx1 =  readTopology("admixtools_max1_h1_majtree.nwk")
admx2 =  readTopology("admixtools_max2_h2_majtree.nwk")
admx3 =  readTopology("admixtools_max3_h2_majtree.nwk")
admx4 =  readTopology("admixtools_max4_h1_majtree.nwk")
admx5 =  readTopology("admixtools_max5_h3_majtree.nwk")



#h1
plot(admx1, showedgenumber=true, shownodenumber=true);
PhyloNetworks.addhybridedge!(admx1, admx1.edge[9], admx1.edge[6], true, 0.0, 0.2)
plot(admx1, showedgenumber=true, shownodenumber=true, showgamma=true);
#h2
plot(admx2, showedgenumber=true, shownodenumber=true);
PhyloNetworks.addhybridedge!(admx2, admx2.edge[7], admx2.edge[9], true, 0.0, 0.13)
plot(admx2, showedgenumber=true, shownodenumber=true, showgamma=true);
PhyloNetworks.addhybridedge!(admx2, admx2.edge[15], admx2.edge[2], true, 0.0, 0.25)
plot(admx2, showedgenumber=true, shownodenumber=true, showgamma=true);
#h3
plot(admx3, showedgenumber=true, shownodenumber=true);
PhyloNetworks.addhybridedge!(admx3, admx3.edge[7], admx3.edge[9], true, 0.0, 0.13)
plot(admx3, showedgenumber=true, shownodenumber=true, showgamma=true);
PhyloNetworks.addhybridedge!(admx3, admx3.edge[15], admx3.edge[2], true, 0.0, 0.25)
plot(admx3, showedgenumber=true, shownodenumber=true, showgamma=true);
#h4
plot(admx4, showedgenumber=true, shownodenumber=true);
PhyloNetworks.addhybridedge!(admx4, admx4.edge[16], admx4.edge[2], true, 0.0, 0.37)
plot(admx4, showedgenumber=true, shownodenumber=true, showgamma=true);
#h5
plot(admx5, showedgenumber=true, shownodenumber=true);
PhyloNetworks.addhybridedge!(admx5, admx5.edge[18], admx5.edge[9], true, 0.0, 0.44)
plot(admx5, showedgenumber=true, shownodenumber=true, showgamma=true);
PhyloNetworks.addhybridedge!(admx5, admx5.edge[6], admx5.edge[3], true, 0.0, 0.28)
plot(admx5, showedgenumber=true, shownodenumber=true, showgamma=true);
PhyloNetworks.addhybridedge!(admx5, admx5.edge[17], admx5.edge[15], true, 0.0, 0.41)
plot(admx5, showedgenumber=true, shownodenumber=true, showgamma=true);
#fit these networks now

#load concordance factors
using SNaQ
CFfile = joinpath("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/2alleles/SNPs2CF_2alleles_allQ_bootstrap.csv");

CF = readtableCF(CFfile)
#fit networks optimize branch lengths and gammas
net0 = topologymaxQpseudolik!(admx0, CF,ftolRel=1e-10, xtolAbs=1e-10);
net1 = topologymaxQpseudolik!(admx1, CF,ftolRel=1e-10, xtolAbs=1e-10);
net2 = topologymaxQpseudolik!(admx2, CF,ftolRel=1e-10, xtolAbs=1e-10);
net3 = topologymaxQpseudolik!(admx3, CF,ftolRel=1e-10, xtolAbs=1e-10);
net4 = topologymaxQpseudolik!(admx4, CF,ftolRel=1e-10, xtolAbs=1e-10);
net5 = topologymaxQpseudolik!(admx5, CF,ftolRel=1e-10, xtolAbs=1e-10);
#score net with given bl and gammas
topologyQpseudolik!(net0,CF);
topologyQpseudolik!(net1,CF);
topologyQpseudolik!(net2,CF);
topologyQpseudolik!(net3,CF);
topologyQpseudolik!(net4,CF);
topologyQpseudolik!(net5,CF);
#root again in root
rootatnode!(net0, "trichosperma")
rootatnode!(net1, "trichosperma")
rootatnode!(net2, "trichosperma")
rootatnode!(net3, "trichosperma")
rootatnode!(net4, "trichosperma")
rootatnode!(net5, "trichosperma")
#compare likelihoods (well pseudo-deviance, the lower the better)
loglik(net0)
loglik(net1)
loglik(net2)
loglik(net3)
loglik(net4)
loglik(net5)

SNaQ.updateBL!(net2,CF)
net2 = topologymaxQpseudolik!(net2, CF,ftolRel=1e-10, xtolAbs=1e-10);

writenewick(net0,"admixtools_max0_snaq_h0.nwk")
writenewick(net1,"admixtools_max1_snaq_h1.nwk")
writenewick(net2,"admixtools_max2_snaq_h2.nwk")
writenewick(net3,"admixtools_max3_snaq_h2.nwk")
writenewick(net4,"admixtools_max4_snaq_h1.nwk")
writenewick(net5,"admixtools_max5_snaq_h3.nwk")



using DataFrames


DataFrame(pairwisetaxondistancematrix(net3), tiplabels(net3))


