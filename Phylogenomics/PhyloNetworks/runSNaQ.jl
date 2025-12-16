#!/usr/bin/env julia
#example run
# /usr/local/julia/bin/julia ./runSNaQ.jl 0 10

#read arguments passed to script
h = parse(Int, ARGS[1])
nproc = parse(Int, ARGS[2])
#Configure one processor per run
using Distributed
addprocs(nproc)
@everywhere using PhyloNetworks
#for h=0 use Raxml as initial tree
if h == 0
    previous_net = readTopologyLevel1("RAxML_bestTree_pruned.nw")
end
#for h>0 use the nt inferred at h-1
if h > 0
    previous_net = readTopology(string("net", h, ".out"))
end
#Load concordance factor data
CFfile = joinpath("SNPs2CF_2alleles_allQ_bootstrap.csv");
CF = readTableCF(CFfile)
seed = 1234 + h
outputfile = string("net", h)
net = snaq!(previous_net,CF, hmax=h, filename=outputfile, seed=seed)
exit()

