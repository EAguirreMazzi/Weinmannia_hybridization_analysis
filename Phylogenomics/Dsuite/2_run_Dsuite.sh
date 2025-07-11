#data and WD
vcf="/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/Dsuite/phyall_SNPfiltr.usnps.vcf.gz"
PREFIX="SVDtopology"
species_tree=$PREFIX.nwk

WD="/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/Dsuite/phyALL"
#scripts and program
Dsuite="/home/antares/Dsuite/Build/Dsuite"
plot_d="/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/scripts/Dsuite/plot_d.rb"
plot_f4="/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/scripts/Dsuite/plot_f4ratio.rb"
plot_fb="/home/antares/Dsuite/utils/dtools.py"
#mv to WD
cd $WD/$PREFIX
#RUN DSUITE
$Dsuite Dtrios -c -n $PREFIX -t $species_tree $vcf ../SETS.txt > dsuite.log
#check differences between different arrangements
#diff SETS_${PREFIX}_BBAA.txt SETS_${PREFIX}_tree.txt
#diff SETS_${PREFIX}_Dmin.txt SETS_${PREFIX}_tree.txt
#PLOT PAIRWISE MATRIX
ruby $plot_d SETS_${PREFIX}_tree.txt ${PREFIX}_order.txt 0.27 ${PREFIX}_tree_D.svg
ruby $plot_f4 SETS_${PREFIX}_tree.txt ${PREFIX}_order.txt 0.27 ${PREFIX}_tree_f4ratio.svg
# do the fbranch stuff with and without Zscores should be the same bu the second also contains zscore table
#note tree for fbranch must be rooted, R write tree does something unexpected despite rotting just open in figtree and root it then save it as newick
$Dsuite Fbranch ${species_tree}.fb ADJ_005_${PREFIX}_tree.txt > ${PREFIX}_Fbranch.txt
$Dsuite Fbranch -Z ${species_tree}.fb ADJ_005_${PREFIX}_tree.txt > ${PREFIX}_Fbranch_zscores.txt


#plot fbranch heatmap use the result that does not contain the zscore tabla
python3 $plot_fb --tree-label-size 18 --dpi 300 ${PREFIX}_Fbranch.txt ${species_tree}.fb

