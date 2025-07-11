#!/bin/bash

## Export these variables ##

#BSUB -G compute-christine.e.edwards
#BSUB -q general
#BSUB -R "rusage[mem=64GB]"
#BSUB -a "docker(gcc:12.2.0)" 

# Set up runtime environment

set -x # Print executed commands
ulimit -c 0 # coredumpsize
ulimit -l unlimited # memorylocked
ulimit -v unlimited # vmemoryuse
ulimit -s unlimited # stacksize

/storage1/fs1/christine.e.edwards/Active/aguirre/bpp/src --cfile gdi_analysis_indiv.ctl > A00.log