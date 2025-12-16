#define a color palette to work with
set.seed(2021)
paleta <- RColorBrewer::brewer.pal(12, "Paired")  # Use Dark2 for sober colors
#pie(rep(1,12), col=paleta)
paleta <- paleta[-11]#remove_yellow
#pie(rep(1,11), col=paleta)
paleta <- c(paleta,"#535b00", "darkgray", "#FC47FF", "#000031" )  # Add 4 more colors (13 assigned to hybrids will be gray)
#pie(rep(1,15), col=paleta)
#barplot(rep(1, 15), col = paleta, border = "white", space = 0.5,main = "15 Sober and Distinctive Colors")
print("# Loaded object 'paleta': contains 15 color pallete for plotting etc")
# Assign color pallete to species groups found in NGSasmix (k=12)
# WCA470_min50 Matching group numbers found in 4_interpret_q_matrix3.R
group_species<- data.frame(group=c(paste0("group",1:12),"hybrid", rep("outgroup", 4)),
  species=c("crassifolia",
            "ovata",
            "sorbifolia",
            "auriculata",
            "yungasensis",
            "reticulata",
            "subsessiliflora",
            "hirtella",
            "sp1",
            "fagaroides",
            "lechleriana",
            "bangii",
            "hybrid",
            "trichosperma",
            "boliviensis",
            "tinctoria",
            "mauritiana"
))

group_species$color        <-  c(paleta[1:13], rep(paleta[15], 4))#paleta[c(1:3, 4:15)][c(-4,-10)]
group_species$abbreviation <-  substr(group_species$species,1,4)
print("# Loaded object 'group_species': contains color pallete for species")
# make a color pallete (use our standart for the paper)
species_colors<- setNames(group_species$color, group_species$species)  # Assign custom colors

print("# Loaded object 'species_colors': named color pallete vector for species")
#load db
db<-read.table("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/NGSadmix/WCA470_min50/DB_NGSAdmix_K12_categories_with_names.txt", header = TRUE)
print("# Loaded object 'db' : database loaded from C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/NGSadmix/WCA470_min50/DB_NGSAdmix_K12_categories_with_names.txt")
#make an outgroups db for use
#outgroup_map <- read.table(paste0(fpath,"phy10X_species_tree_popmap.txt")); names(specimen_popmap)<- c("Sequence_ID", "abbreviation")
#outgroup_map <-merge(specimen_popmap, group_species, by= "abbreviation")
#outgroup_map<- outgroup_map[outgroup_map$group == "outgroup",]
#print("loaded outgroup map with specimen ID and species for them")
path_to_usnps_vcf<- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/v1/WCA470.SNPfiltr.usnps.vcf.gz"
print("# Loaded object 'path_to_usnps_vcf': WCA470 filtered with snpfiltr")
figures <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/FIGURES/"
#
MLtopology<-"(trichosperma:0.002325,(sorbifolia:0.000471,((hirtella:0.000543,(sp1:0.001362,fagaroides:0.000937):0.000535)0.070000:0.000674,(auriculata:0.000774,((lechleriana:0.00069,(ovata:0.0004,subsessiliflora:0.000253)0.645000:0.000245)0.952500:0.000485,((yungasensis:0.000724,reticulata:0.000329)0.915000:0.00043,(bangii:0.000186,crassifolia:0.000174)0.320000:0.000165)0.956667:0.000507)1.000000:0.000877)0.983571:0.000606)0.937500:0.000566)0.998750:0.000763)1.000000;"
SVDtopology<-"(trichosperma:156.4,(sorbifolia:100,(((auriculata:100,fagaroides:100):87.8,(hirtella:100,sp1:100)0.814000:81.4)0.878000:56.4,((ovata:100,(lechleriana:100,subsessiliflora:100)0.558000:55.8)0.647000:36.2,(reticulata:100,(crassifolia:100,(bangii:100,yungasensis:100)0.928000:92.8)0.813000:63.2)0.708667:25.4)0.933333:71.6)0.778000:72.8)0.931000:95.2)0.982667;"
PNMTtopology<-"(trichosperma,(((((fagaroides,auriculata):0.113,hirtella):0.177,sorbifolia):0.118,sp1):0.024,(lechleriana,(subsessiliflora,((((yungasensis,reticulata):0.12,crassifolia):0.055,bangii):0.119,ovata):0.008):0.286):0.243));"
print("Loaded MLTopology and SVDtopology, rooted species trees with one outgroup sp in text (nw) format")

MLtopology_all_outgroups <- "((trichosperma:0.001656,boliviensis:0.000951)0.980000:0.000669,(tinctoria:0.000614,mauritiana:0.001312)1.000000:0.001861,(sorbifolia:0.000471,((hirtella:0.000543,(sp1:0.001362,fagaroides:0.000937):0.000535)0.070000:0.000674,(auriculata:0.000774,((lechleriana:0.00069,(ovata:0.0004,subsessiliflora:0.000253)0.645000:0.000245)0.952500:0.000485,((yungasensis:0.000724,reticulata:0.000329)0.915000:0.00043,(bangii:0.000186,crassifolia:0.000174)0.320000:0.000165)0.956667:0.000507)1.000000:0.000877)0.983571:0.000606)0.937500:0.000566)0.998750:0.000763)1.000000;"
SVDtopology_all_outgroups <- "((boliviensis:100,trichosperma:100)0.564000:56.4,(mauritiana:100,tinctoria:100)1.000000:100,(sorbifolia:100,(((auriculata:100,fagaroides:100):87.8,(hirtella:100,sp1:100)0.814000:81.4)0.878000:56.4,((ovata:100,(lechleriana:100,subsessiliflora:100)0.558000:55.8)0.647000:36.2,(reticulata:100,(crassifolia:100,(bangii:100,yungasensis:100)0.928000:92.8)0.813000:63.2)0.708667:25.4)0.933333:71.6)0.778000:72.8)0.931000:95.2)0.982667;"



if(NGSAdmixture_version == "min80"){
  group_species<-read.csv("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/NGSadmix/WCA470_min80/group_species_colors.txt", header = T, sep="\t")
  db<-read.table("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/NGSadmix/WCA470_min80/DB_NGSAdmix_K10_categories_with_names.txt", header=TRUE)
  species_colors<- setNames(group_species$color[1:10],group_species$species[1:10])

}
