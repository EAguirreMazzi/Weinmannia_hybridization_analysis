using PhyloNetworks
using PhyloPlots
using SNaQ
using CSV, DataFrames

# admixtools level-1 networks
cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/admixtools/automated_level1")
admixtools = readmultinewick(
   ["admixtools_max0_snaq_h0.nwk",
    "admixtools_max1_snaq_h1.nwk",
    "admixtools_max2_snaq_h2.nwk",
    "admixtools_max3_snaq_h2.nwk",
    "admixtools_max4_snaq_h1.nwk",
    "admixtools_max5_snaq_h3.nwk"])

#read Networks from PhyloNet
cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNet")


phylonet_df = CSV.read("Best_level1_NetsDF.txt", DataFrame, delim="\t")
phylonet =  readmultinewick(phylonet_df.Full_network_string)
[rootatnode!(x, "trichosperma") for x in phylonet]

#Read networks inferred in SNaQ
cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/2alleles")
snaq = readmultinewick(["net0.out","net1.out","net2.out","net3.out","net4.out"])
[rootatnode!(x, "trichosperma") for x in snaq]



#Read trees inferred using RAxML and SVDQuartets
raxml = readTopology("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/Dsuite/raxml/tree_figtree.nwk")
svdq = readTopology("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/Dsuite/svdq/tree_figtree.nwk")
raxml.node[1].name = "trichosperma"
svdq.node[1].name = "trichosperma"
rootatnode!(raxml, "trichosperma")
rootatnode!(svdq, "trichosperma")


#Load concordance factors
CFfile = joinpath("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/2alleles/SNPs2CF_2alleles_allQ_bootstrap.csv");
CF = readtableCF(CFfile)

#optimize branch lengths

snaq_opt = [topologymaxQpseudolik!(x, CF, ftolRel = 1e-10, xtolAbs = 1e-10) for x in snaq]
admixtools_opt = [topologymaxQpseudolik!(x, CF, ftolRel = 1e-10, xtolAbs = 1e-10) for x in admixtools]
phylonet_opt = [topologymaxQpseudolik!(x, CF, ftolRel = 1e-10, xtolAbs = 1e-10) for x in phylonet]
raxml_opt = topologymaxQpseudolik!(raxml, CF, ftolRel = 1e-10, xtolAbs = 1e-10) 
svdq_opt = topologymaxQpseudolik!(svdq, CF, ftolRel = 1e-10, xtolAbs = 1e-10)

#put all networks in one vector
all_nets = [snaq_opt; admixtools_opt; phylonet_opt; raxml_opt; svdq_opt]
[topologyQpseudolik!(x,CF) for x in all_nets]
Ploglik = [loglik(x) for x in all_nets]


Ploglik


method = [[string("snaq_h",x ) for x in collect(0:4)];
[string("admixtools_h",x ) for x in collect(0:5)];
[string("phylonet_h",x ) for x in collect(0:2)];
["raxml_h0", "svdq_h0"]]

using DataFrames
using CSV

all_df = DataFrame(method=method, Ploglik=Ploglik, newick_string=[writenewick(x) for x in all_nets])
sort!(all_df, "Ploglik")

CSV.write("all_level1_nets_with_likelihoods.txt",all_df,delim="\t")
using RCall

ordered_nets =  readmultinewick(all_df.newick_string)
[rootatnode!(x,"trichosperma") for x in ordered_nets]

R"pdf"("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/FIGURES/Best_level1_topologies_SNaQ_fits.pdf")
for i in collect(1:length(ordered_nets))
 plot(ordered_nets[i], showgamma=true, xlim=[0,20])
 R"mtext"(string(all_df.method[i], "; Pseudo-deviance=", round.(all_df.Ploglik[i])))
end
R"dev.off"()