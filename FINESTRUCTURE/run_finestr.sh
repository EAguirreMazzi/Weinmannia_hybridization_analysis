#!/bin/bash
## Export these variables ##
#BSUB -G compute-christine.e.edwards
#BSUB -q general
#BSUB -R "rusage[mem=8GB]"
#BSUB -a "docker(eduar2/fineradstr)"
# Set up runtime environment
set -x # Print executed commands
ulimit -c 0 # coredumpsize
ulimit -l unlimited # memorylocked
ulimit -v unlimited # vmemoryuse
ulimit -s unlimited # stacksize
PREFIX=W239
/fineRADstructure/RADpainter paint ${PREFIX}.radpainter > finerad.log
/fineRADstructure/finestructure -x 100000 -y 100000 -z 1000 ${PREFIX}_chunks.out ${PREFIX}_chunks.mcmc.xml >> finerad.log
/fineRADstructure/finestructure -m T -x 10000 ${PREFIX}_chunks.out ${PREFIX}_chunks.mcmc.xml ${PREFIX}_chunks.mcmcTree.xml >> finerad.log
