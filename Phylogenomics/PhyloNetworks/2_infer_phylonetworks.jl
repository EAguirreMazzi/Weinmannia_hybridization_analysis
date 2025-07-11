

#!/bin/sh
## Export these variables ##
#BSUB -G compute-christine.e.edwards
#BSUB -q general
#BSUB -R "rusage[mem=128GB]"
#BSUB -a "docker(eduar2/phylonetworks:0)"

# Set up runtime environment
set -x # Print executed commands
ulimit -c 0 # coredumpsize
ulimit -l unlimited # memorylocked
ulimit -v unlimited # vmemoryuse
ulimit -s unlimited # stacksize

export JULIA_PKGDIR=/home/a.eduardo/.julia
/usr/local/julia/bin/julia phylonetworks.jl


using PhyloNetworks
CFfile = joinpath("SNPs2CF_phy10X_3905snps_allquarts.csv");
CF = readTableCF(CFfile)
#hmax=0
treefile = joinpath("RAxML_bestTree.phy_10_species")
tree = readTopologyLevel1(treefile)
net0 = snaq!(tree,CF, hmax=0, filename="net0", seed=1234)
#for hmax 0-10
net0 = readTopology("net0.out")
net1 = snaq!(net0,CF, hmax=1, filename="net1", seed=1234)
net2 = snaq!(net1,CF, hmax=2, filename="net2", seed=1234)
net3 = snaq!(net2,CF, hmax=3, filename="net3", seed=1234)
net4 = snaq!(net3,CF, hmax=4, filename="net4", seed=1234)
net5 = snaq!(net4,CF, hmax=5, filename="net5", seed=1234)
net6 = snaq!(net5,CF, hmax=6, filename="net6", seed=1234)
net7 = snaq!(net6,CF, hmax=7, filename="net7", seed=1234)
net8 = snaq!(net7,CF, hmax=8, filename="net8", seed=1234)
net9 = snaq!(net8,CF, hmax=9, filename="net9", seed=1234)
net10 = snaq!(net9,CF, hmax=10, filename="net10", seed=1234)



net4 = readTopology("net4.networks")
