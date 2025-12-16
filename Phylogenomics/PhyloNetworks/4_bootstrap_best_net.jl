using PhyloNetworks
using PhyloPlots
using CSV, DataFrames
using RCall


cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/2alleles/")

#read nets, root and get the best
nets = readMultiTopology("allnets_h0_to_h5.nwk")
[rootatnode!(n, "trichosperma") for n in nets]
net = nets[5]
#read bootstrap networks (no ned to root?)
bootnets = readMultiTopology("bootstap_best_network/bootstrap_all.txt")
[rootatnode!(n, "trichosperma") for n in bootnets]

#Map the bs support values on tree
BSe_tree, tree1 = treeedges_support(bootnets,net);
show(BSe_tree, allrows=true, allcols=true)
#plot BS values < 100
plot(net, edgelabel=BSe_tree)#filter(row -> row[:proportion] < 100, BSe_tree));
plot(tree1, edgelabel=BSe_tree);

#support for hybrid edges
BSn, BSe, BSc, BSgam, BSedgenum = hybridclades_support(bootnets, net);

#We can plot the support values of the 2 hybrid edges in the best network:
plot(net,edgelabel=BSe[:,[:edge,:BS_hybrid_edge]]);
#This is showing the support for each hybrid edge: the percentage of networks in the sample, with an edge from the same sister clade to the same hybrid clade. 
#Alternatively, we could show the support for the full reticulation relationships in the network, one at each hybrid node (support for same hybrid with same sister clades).
plot(net, nodelabel=BSn[!,[:hybridnode,:BS_hybrid_samesisters]]);

#place tree edge support and hybrid edge support on the same plot.
tmp = filter(row -> !ismissing(row[:edge]), BSe) # filter rows
select!(tmp, [:edge,:BS_hybrid_edge])            # select 2 columns only
rename!(tmp, :BS_hybrid_edge => :proportion)     # rename those columns, to match names in BSe_tree
rename!(tmp, :edge => :edgeNumber)
tmp = vcat(BSe_tree, tmp)
plot(net, edgelabel=filter(row -> row[:proportion] < 100, BSe_tree), nodelabel=BSn[:, [:hybridnode,:BS_hybrid_samesisters]])


#support for the origin of gene flow
#We can plot the support for the various placements of the gene flow origin (minor sister clade), first mapped to each node with positive support for being the origin of gene flow, and then mapped along the parent edge of these nodes.
# We filtered clades to show those with sister support > 5%:

plot(net, nodelabel=filter(r->r[:BS_minor_sister]>5, BSn)[!,[:node,:BS_minor_sister]]);
plot(net, edgelabel=filter(r->r[:BS_minor_sister]>5, BSn)[!,[:edge,:BS_minor_sister]]);

#
BSgam

print(BSgam)


minimum(BSgam[:,2])

 maximum(BSgam[:,1])
 maximum(BSgam[:,2])

using Statistics
# For 1st admix event edge 1
median(BSgam[:,1])
std(BSgam[:,1])
quantile(BSgam[:,1],0.975)
quantile(BSgam[:,1],0.025)

median(BSgam[:,2])
std(BSgam[:,2])
quantile(BSgam[:,2],0.975)
quantile(BSgam[:,2],0.025)

# For 1st admix event edge 1
median(BSgam[:,3])
std(BSgam[:,3])
quantile(BSgam[:,3],0.975)
quantile(BSgam[:,3],0.025)

median(BSgam[:,4])
std(BSgam[:,4])
quantile(BSgam[:,4],0.975)
quantile(BSgam[:,4],0.025)