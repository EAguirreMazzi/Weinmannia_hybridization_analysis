using PhyloNetworks
using PhyloPlots

cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/admixtools/automated_graph_as_newick")


#Load backbone topologies of admixtools then add hybrid edges manually inspecting admixgraph (not ideal but practical and accurate.#
# I tryed programatically in R and/or Julia but its quite complicated, need ~a week to figure out)
#h0
admx5 =  readTopology("admixtools_levelK_5.majortree")

plot(admx5, showedgenumber=true, shownodenumber=true);
PhyloNetworks.addhybridedge!(admx5, admx5.edge[15], admx5.edge[6], true, 0.0, 0.07)
plot(admx5, showedgenumber=true, shownodenumber=true, showgamma=true);
PhyloNetworks.addhybridedge!(admx5, admx5.edge[14], admx5.edge[1], true, 0.0, 0.21)
plot(admx5, showedgenumber=true, shownodenumber=true, showgamma=true);
PhyloNetworks.addhybridedge!(admx5, admx5.edge[26], admx5.edge[9], true, 0.0, 0.14)
plot(admx5, showedgenumber=true, shownodenumber=true, showgamma=true);
PhyloNetworks.addhybridedge!(admx5, admx5.edge[24], admx5.edge[8], true, 0.0, 0.33)
plot(admx5, showedgenumber=true, shownodenumber=true, showgamma=true);
PhyloNetworks.addhybridedge!(admx5, admx5.edge[21], admx5.edge[4], true, 0.0, 0.35)
plot(admx5, showedgenumber=true, shownodenumber=true, showgamma=true);

writenewick(admx5,"admixtools_levelk_h5_full_topology.nwk")

using RCall
imagefilename = "admixtools_levelk_h5_full_topology.svg"

R"svg"(imagefilename, width=11, height=11) # starts image file
R"par"(mar=[0,0,0,0], oma=[0,0,0,0]) # to reduce margins (no margins at all here)
plot(admx5, showgamma=true, minorhybridedgecolor="red", tipcex=1.5, xlim=[0,15]);
R"mtext"("Admixtools_levelK_h5", line=-2) # network is plotted & sent to file
R"dev.off()"; # wrap up and save image file

