

execute svd.tre
outgroup trichosperma tinctoria mauritiana
roottree rootmethod=outgroup outroot=monophyletic
savetrees file=svd.nw format=Newick root=yes treeWts=yes supportValues=both trees=all
#before computing bootstraps will get some branch lengths to improve visualization

alg="/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/RAxML/filt_10X/species_tree/populations.all.phylip"
/home/antares/standard-RAxML/raxmlHPC-AVX -f e -t svd_boot.nw -m GTRGAMMAI -s ${alg} -n svd_boot_ML_BL
/home/antares/booster/src/booster -i RAxML_result.svd_boot_ML_BL -b svd.nw -o RAxML_result.svd_boot_ML_BL_booster