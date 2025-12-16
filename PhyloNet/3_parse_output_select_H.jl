using PhyloNetworks
using PhyloPlots
using DataFrames
using CSV

include("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/scripts/PhyloNet/PhyloNet_parser.jl")
phylonet_dir = "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNet/"
# net



net0_df = parsephylonetout(string(phylonet_dir, "net0.out"),1,phylonet_dir, "phylonet_h0", true, 10,5)
net1_df = parsephylonetout(string(phylonet_dir, "net1.out"),1,phylonet_dir, "phylonet_h1", true, 10,50)
net2_df = parsephylonetout(string(phylonet_dir, "net2.out"),1,phylonet_dir, "phylonet_h2", true, 10,50)
net3_df = parsephylonetout(string(phylonet_dir, "net3.out"),1,phylonet_dir, "phylonet_h3", true, 5,50)
net4_df = parsephylonetout(string(phylonet_dir, "net4_run1.out"),1,phylonet_dir, "phylonet_h4", true, 1,50)


#order the DataFrames, add method column and merge into one long
all_df = [net0_df;net1_df;net2_df;net3_df;net4_df]
#filter "degenerate" nets Likelihood=0.0
all_df = all_df[findall(all_df.Likelihood .< 0), :]
#For each h search lets extract the best networks found
best_nets = combine(groupby(all_df, :analysis_id)) do group
    group[argmax(group.Likelihood), :]
end
best_nets.Likelihood


#find best level1 networks
level1_nets = all_df[findall(all_df.network_level .< 2), :]
unique(level1_nets.number_reticulations)
unique(level1_nets.analysis_id)
# here we can see that there is no level1 nets in h = 3 so we will just use the overall best
best_level1_nets = combine(groupby(level1_nets, :number_reticulations)) do group
    group[argmax(group.Likelihood), :]
end

best_level1_nets.Likelihood

#export string of nets as is from Phylonet (not to loose decimals, since its ultrametric) in df

CSV.write("Best_levelK_NetsDF.txt", best_nets, delim='\t', header=true)
CSV.write("Best_level1_NetsDF.txt", best_level1_nets, delim='\t', header=true)

#export major tree of the overall best net
best_nets[argmax(best_nets.Likelihood),:number_reticulations]

bestnet = readTopology(best_nets[argmax(best_nets.Likelihood),:Full_network_string])
rootatnode!(bestnet, "trichosperma")

plot(bestnet)

writenewick(majorTree(bestnet), string(phylonet_dir, "phylonet_bestnet_levelk_h3.majortree"))