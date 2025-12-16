using PhyloNetworks
using DataFrames
using CSV

# export edges to a file(this was easier thatn extracting childrens and parents for nodes/edges), then read it back to match with node_labels
function net2edges(net::HybridNetwork,prefix::String )
    outfile = "$(prefix)_edges.txt"
    file = open(outfile, "w")
    printedges(file,net)
    close(file)
    df = CSV.read(outfile, header=1, delim=" ", ignorerepeated=true, DataFrame)
    # get node names: Each node has a label, but internal nodes are numbered.
    node_labels = DataFrame(
        child = [n.number  for n in net.node],
        node_labels = [n.name  for n in net.node]
    )
    df = innerjoin(df, node_labels, on = :child)
    CSV.write(outfile, df)
end



#read Networks from PhyloNet
cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNet")
phylonet_level1 = CSV.read("Best_level1_NetsDF.txt",DataFrame, delim='\t')
phylonet_levelk = CSV.read("Best_levelk_NetsDF.txt",DataFrame, delim='\t')


phylonet_level1 = readmultinewick(phylonet_level1.Full_network_string)
phylonet_levelk = readmultinewick(phylonet_levelk.Full_network_string)

[rootatnode!(x, "trichosperma") for x in phylonet_level1]
[rootatnode!(x, "trichosperma") for x in phylonet_levelk]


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

#export edge dataframes
cd("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/admixtools/phylo2edges")
[net2edges(x, string("phylonet_level1_h",h)) for (x,h) in zip(phylonet_level1, collect(0:2)) ]
[net2edges(x, string("phylonet_levelk_h",h)) for (x,h) in zip(phylonet_levelk, collect(0:4)) ]
[net2edges(x, string("snaq_h",h)) for (x,h) in zip(snaq, collect(0:4)) ]
net2edges(raxml, "raxml_h0")
net2edges(svdq, "svdq_h0")