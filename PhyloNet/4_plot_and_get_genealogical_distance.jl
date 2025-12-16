using PhyloNetworks
using PhyloPlots
using DataFrames

include("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/scripts/PhyloNet/PhyloNet_parser.jl")
phylonet_dir = "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNet/"
cd(phylonet_dir)
#net

phylonet_df  = parsephylonetout("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNet/using_snet_inference/net2.out",
2, "net2_snet", "net2_snet",false, 10,50)

#phylonet_df = CSV.read("Best_levelk_NetsDF.txt", DataFrame, delim="\t")

phylonet_df.Likelihood[argmin(phylonet_df.Likelihood)]


phylonet =  readnewick(phylonet_df.Full_network_string[argmax(phylonet_df.Likelihood)])
rootatnode!(phylonet, "trichosperma")

#export best network to be used
#get average distances between tips (this should represent theta (population mutation rates))

preorder!(phylonet)
CDI = pairwisetaxondistancematrix(phylonet) ./  Matrix(vcv(phylonet))
CDI = DataFrame(CDI, tipLabels(phylonet))
CDI.taxa = tipLabels(phylonet)

major_tree = majorTree(phylonet) 
preorder!(major_tree)
CDI_mt = pairwisetaxondistancematrix(major_tree) ./  Matrix(vcv(major_tree))
CDI_mt = DataFrame(CDI_mt, tipLabels(major_tree))
CDI_mt.taxa = tipLabels(major_tree)

plot(phylonet)

using CSV
CSV.write( joinpath(phylonet_dir, "net2_CDI.csv"), CDI)
CSV.write( joinpath(phylonet_dir, "net2_CDI_major_tree.csv"), CDI_mt)

getparents(phylonet.vec_node[2])
sharedpathmatrix(phylonet)

