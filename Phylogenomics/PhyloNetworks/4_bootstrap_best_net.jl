using PhyloNetworks
using PhyloPlots
using CSV, DataFrames
using RCall


cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/")

"bootstap_best_network"

#docker run -it -p 80:80 -v ${PWD}:/mnt/ --rm eduar2/phylonetworks:0

net1 = readTopology("net1.networks")
rootatnode!(net1, "trichosperma")
#rotate some nodes to avoid edges crossing
rotate!(net1,-8)
rotate!(net1,-6)
rotate!(net1,-3)
rotate!(net1,-4)
plot(net1, shownodenumber=true)
#


#read bootstrap reps and map the bs support values on tree
bootnet = readMultiTopology(joinpath("bootstap_best_network/bootstraps_all.out"))
BSe_tree, tree1 = treeedges_support(bootnet,net1);
plot(net1, showedgenumber=true)


show(BSe_tree, allrows=true, allcols=true)



#plot BS values < 100

plot(net1, edgelabel=filter(row -> row[:proportion] < 100, BSe_tree));
plot(tree1, edgelabel=filter(row -> row[:proportion] < 100, BSe_tree));

#support for hybrid edges
BSn, BSe, BSc, BSgam, BSedgenum = hybridclades_support(bootnet, net1);

#We can plot the support values of the 2 hybrid edges in the best network:
plot(net1, edgelabel=BSe[:,[:edge,:BS_hybrid_edge]]);
#This is showing the support for each hybrid edge: the percentage of networks in the sample, with an edge from the same sister clade to the same hybrid clade. 
#Alternatively, we could show the support for the full reticulation relationships in the network, one at each hybrid node (support for same hybrid with same sister clades).
plot(net1, nodelabel=BSn[!,[:hybridnode,:BS_hybrid_samesisters]]);

#place tree edge support and hybrid edge support on the same plot.
tmp = filter(row -> !ismissing(row[:edge]), BSe) # filter rows
select!(tmp, [:edge,:BS_hybrid_edge])            # select 2 columns only
rename!(tmp, :BS_hybrid_edge => :proportion)     # rename those columns, to match names in BSe_tree
rename!(tmp, :edge => :edgeNumber)
tmp = vcat(BSe_tree, tmp)
plot(net1, edgelabel=filter(row -> row[:proportion] < 100, BSe_tree), nodelabel=BSn[:, [:hybridnode,:BS_hybrid_samesisters]])


#support for the origin of gene flow
#We can plot the support for the various placements of the gene flow origin (minor sister clade), first mapped to each node with positive support for being the origin of gene flow, and then mapped along the parent edge of these nodes.
# We filtered clades to show those with sister support > 5%:

plot(net1, nodelabel=filter(r->r[:BS_minor_sister]>5, BSn)[!,[:node,:BS_minor_sister]]);
plot(net1, edgelabel=filter(r->r[:BS_minor_sister]>5, BSn)[!,[:edge,:BS_minor_sister]]);

#
BSgam

minimum(BSgam[:,2])

 maximum(BSgam[:,1])
 maximum(BSgam[:,2])

using Statistics
mean(BSgam[:,2])
std(BSgam[:,2])

 #THIS IS THE MINIMAL FOR BOOTSTRAPING (RECOMMEND RUN ONE REP AT A TIME AND CLOSE OTHERWISE WILL CRASH AT SOME POINT (YOU CAN DO THIS ON THE CLUSTER))
#using PhyloNetworks
#using CSV, DataFrames
#CFfile = joinpath("/storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/PhyloNetworks/SNPs2CF_allquartets_bootstrap.csv");
#net1 = readTopology("/storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v6/PhyloNetworks/net1.networks")
#rootatnode!(net1, "trichosperma")
#CF = CSV.read(CFfile, DataFrame)
#bootnet = bootsnaq(net1, CF, hmax=1, nrep=1, runs=10,filename="bootsnaq_h1_rep")
#exit()

writenewick(tree1, "net1_backbone.nw")
tree1
