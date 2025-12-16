#scripts and program
Dsuite="/home/antares/Dsuite/Build/Dsuite"
plot_d="/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/scripts/Phylogenomics/Dsuite/plot_d.rb"
plot_f4="/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/scripts/Phylogenomics/Dsuite/plot_f4ratio.rb"
plot_fb="/home/antares/Dsuite/utils/dtools.py"



#data and WD
WD="/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/Dsuite/"
vcf="/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/Dsuite/phyall_SNPfiltr.usnps.vcf.gz"
SETS="/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/Dsuite/SETS.txt"


for topology in raxml svdq snaqma
do
cd $WD/$topology
#RUN DSUITE
$Dsuite Dtrios -c -n $topology -t tree_figtree.nwk $vcf ../SETS.txt -o $WD/$topology/ > dsuite.log
done


#check differences between different arrangements
#diff SETS_${PREFIX}_BBAA.txt SETS_${PREFIX}_tree.txt
#diff SETS_${PREFIX}_Dmin.txt SETS_${PREFIX}_tree.txt
#PLOT PAIRWISE MATRIX
#ruby $plot_d SETS_${PREFIX}_tree.txt ${PREFIX}_order.txt 0.27 ${PREFIX}_tree_D.svg
#ruby $plot_f4 SETS_${PREFIX}_tree.txt ${PREFIX}_order.txt 0.27 ${PREFIX}_tree_f4ratio.svg

for topology in raxml svdq snaqma
do
cd $WD/$topology
#Note: tree for fbranch must be rooted, R write tree does something unexpected despite rotting just open in figtree and root it then save it as newick
#Run fbranch with and without -Z Zscores should be the same but the second also contains zscore table
$Dsuite Fbranch tree_figtree.nwk adjusted_${topology}_tree.txt > ${topology}_Fbranch.txt
$Dsuite Fbranch -Z tree_figtree.nwk adjusted_${topology}_tree.txt > ${topology}_Fbranch_zscores.txt
#To plot fbranch heatmap use the result that does not contain the zscore table
python3 $plot_fb --tree-label-size 18 --dpi 300 --use_distances ${topology}_Fbranch.txt tree_figtree.nwk
#plot also f4 and Dmin 
ruby $plot_d _${topology}_tree.txt tree_order.txt 0.27 ${topology}_tree_D.svg
ruby $plot_f4 _${topology}_tree.txt tree_order.txt 0.27 ${topology}_tree_f4ratio.svg
ruby $plot_d _${topology}_Dmin.txt tree_order.txt 0.35 ${topology}_Dmin_D.svg
ruby $plot_f4 _${topology}_Dmin.txt tree_order.txt 0.27 ${topology}_Dmin_f4ratio.svg

done
