using PhyloNetworks

cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/")
net1 = readTopology("net1.networks")
rootatnode!(net1, "trichosperma")
dist = pairwisetaxondistancematrix(net1; keepInternal=false,
                            checkpreorder=true)
tiplabels(net1)


using SNaQ
using CSV, DataFrames
CFfile = joinpath("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/SNPs2CF_allquartets_bootstrap.csv");
CF = readtableCF(CFfile)

net1_BL = topologymaxQpseudolik!(net1, CF)
rootatnode!(net1_BL, "trichosperma")
dist1 = pairwisetaxondistancematrix(net1_BL; keepInternal=false,
                            checkpreorder=true)


net1_BL2 = topologymaxQpseudolik!(net1_BL, CF)
rootatnode!(net1_BL2, "trichosperma")
dist2 = pairwisetaxondistancematrix(net1_BL2; keepInternal=false,
                            checkpreorder=true)
tiplabels(net1_BL2)

dist2[10,11]


# In PhyloNetworks, when working with a phylogenetic network (rather than a tree), calculating pairwise phylogenetic distances and interpreting branch lengths becomes more nuanced due to the possibility of reticulation events (e.g., hybridization or introgression).
# What Do Branch Lengths Mean in a PhyloNetworks Net?
# In PhyloNetworks (Julia package), the branch lengths in a network estimated with methods like SNaQ are:

# In coalescent units (time scaled by effective population size), just like in the multispecies coalescent model.

# For tree-like branches, these are the same as in a species tree: expected coalescent time between lineages.

# For reticulation edges (hybrid edges), there are:

# Inheritance probabilities (γ) that indicate the proportion of genetic material inherited from a parental lineage.

# Two branches entering the hybrid node: one has length 0 (by default), the other can be positive.

# The network is not ultrametric in general, because different paths can represent different histories.



test1 = readTopology("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/scripts/Phylogenomics/PhyloNetworks/example.networks")
test1_dist = pairwisetaxondistancematrix(test1; keepInternal=false,
                            checkpreorder=true)


net1.edge