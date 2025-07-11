rm(list=ls())
# Load db with admixture results (putative genetic groups)
NGSAdmixture_version <- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
#load results from hy_MLC (with curated assignmets for those that had distinc assignment in different tests (category column))
test_info <- read.table("2_hybridization/central_andes/v6/gghybrid/empirical_test_info_min80.txt", header = T)
full_class_df <- readRDS(paste0(fpath, "Hy-MLC_curated_classification.RDS"))
#merge final classification one assignment per specimen
final_class<-aggregate(full_class_df$category, by=list(full_class_df$INDLABEL), FUN=unique)
names(final_class)<-c("Sequence_ID","Hybrid_generation")
#here we are missing those 3wayhybrids
443+27 == 470

#make a table of specimens with determinations and original dets
#retrieve original determinations from tropicos (challenge)
raw_tropicos <- read.csv("C:/Users/aedua/Documents/Weinmannia/DATABASE/tropicos/TropicosQuery_weinmannia_jun2014_TD_UTF8.dat", sep = "\t")
raw_tropicos$Project_ID <-paste(tolower(substr(raw_tropicos$SeniorCollector,1,4)), raw_tropicos$CollectionNumber, sep = "_")
raw_tropicos$Project_ID<- gsub("quiñ", "quin", raw_tropicos$Project_ID)
#subset the tropicos with our specimens
db_tropicos <-raw_tropicos[match(db$Project_ID, raw_tropicos$Project_ID),]
(db_tropicos$Project_ID == db$Project_ID)
#get field from tropicos to db
db$field_determination <- db_tropicos$X.FullName  
#assign field hybrids
index_tropicos_hybrids<-union(grep(" x ", db_tropicos$Generic.Note,ignore.case = TRUE),grep("Hybrid", db_tropicos$Generic.Note,ignore.case = TRUE))

db$qualifier <- rep("no_qualifier", nrow(db))
db$qualifier[index_tropicos_hybrids] <- rep("x", length(index_tropicos_hybrids))
db$qualifier[grep("cf.",db$field_determination)] <- "cf."
db$qualifier[grep("vel sp. nov.",db$field_determination)] <- "vel sp. nov."
db$qualifier[grep("aff.",db$field_determination)] <- "aff."
db$qualifier[grep("\\?" , db$field_determination)] <- "?"
db$qualifier[db$field_determination == "Weinmannia L." & db$qualifier == "no_qualifier"] <- "sp."
#
xtabs(~qualifier + admix_category, data= db)
#genetic lineage
db$genetic_lineage <- db$g1
db$genetic_lineage<- ifelse(db$admix_category== "hybrid", paste0(db$g1," x ",db$g2), db$g1)
db$genetic_lineage<- ifelse(db$admix_category== "exclude", paste0(db$g1," x ",db$g2, " x ",db$g3, "?"), db$genetic_lineage)
db$admix_category[db$admix_category== "exclude"] <- "uncertain parentals"

#hybrid generation
hybrid_generation<-rbind.data.frame(final_class,
  cbind(Sequence_ID=db$Sequence_ID[db$admix_category == "uncertain parentals"],
        Hybrid_generation=rep("not_evaluated",length(db$Sequence_ID[db$admix_category == "uncertain parentals"]))
    )
)


hybrid_generation$Sequence_ID[match( db$Sequence_ID,hybrid_generation$Sequence_ID)] == db$Sequence_ID

appendix1<-
data.frame(
db$Project_ID,
db_tropicos$X.Institutions,
db$field_determination,
db$qualifier,
db$genetic_lineage,
db$admix_category,
hybrid_generation$Hybrid_generation[match( db$Sequence_ID,hybrid_generation$Sequence_ID)],
db$CountryName,
db$UpperName,
db$LowerName,
db$LatitudeDecimal,
db$LongitudeDecimal,
gsub(" m","", db_tropicos$ElevationDisplay),
db$g1,db$g2 # these should not go in the file
)
colnames(appendix1) <- c("Specimen Number", "Museum", "Field determination", "Determination qualifier",
    "Lineage", "NGSAdmixture category", "Inferred hybrid generation", "Country", "Locality upper", "Locality lower", "Latitude", "Longitude","Altitude", "g1", "g2")

# Check if each lineage is found in the corresponding field determination
matches_g1 <- mapply(function(x, y) grepl(x, y, ignore.case = TRUE), appendix1$g1, appendix1$`Field determination`)
matches_g2 <- mapply(function(x, y) grepl(x, y, ignore.case = TRUE), appendix1$g2, appendix1$`Field determination`)
colSums(cbind(matches_g1, matches_g2))
##
unique(appendix1$`Field determination`)

field_names_no_qual <- appendix1$`Field determination`
for (qualifier in c("cf\\.", "aff\\.", "\\?")) {
  field_names_no_qual <- gsub(paste0(qualifier, "\\s+"), "", field_names_no_qual)
}
write.table(appendix1, file=paste0(figures, "Appendix_1_Specimen_table_min80.txt"), quote = F, row.names = F, sep="\t")


taxa_per_lineage<-aggregate(field_names_no_qual[appendix1$`NGSAdmixture category`== "pure" & appendix1$`Inferred hybrid generation`=="Pure"], 
    by= list(appendix1$Lineage[appendix1$`NGSAdmixture category`== "pure" & appendix1$`Inferred hybrid generation`=="Pure"]),
    FUN= c)

taxa_per_lineage2<-aggregate(field_names_no_qual, 
    by= list(appendix1$Lineage),
    FUN= c)

write.table(taxa_per_lineage2,file="taxa_per_lineage.txt", row.names = F)



for( i in seq_along(taxa_per_lineage$x)){
tmp <-aggregate(taxa_per_lineage$x[[i]],by=list(taxa_per_lineage$x[[i]]), FUN=length)
tmp <- tmp[order(tmp$x, decreasing = TRUE),]
tmp$count <- paste0(tmp$Group.1, " (" ,tmp$x, ")")
taxa_per_lineage$count[i] <- paste(tmp$count, collapse = "; ")
taxa_per_lineage$matches[i]<- tmp$x[1]/sum(tmp$x)
}


for( i in seq_along(taxa_per_lineage2$x)){
tmp <-aggregate(taxa_per_lineage2$x[[i]],by=list(taxa_per_lineage2$x[[i]]), FUN=length)
tmp <- tmp[order(tmp$x, decreasing = TRUE),]
tmp$count <- paste0(tmp$Group.1, " (" ,tmp$x, ")")
taxa_per_lineage2$count[i] <- paste(tmp$count, collapse = "; ")
taxa_per_lineage2$matches[i]<- tmp$x[1]/sum(tmp$x)
}





write.table(taxa_per_lineage[, c(1,3)], file = paste0(figures, "/Taxa_per_lineage_table_min80.txt"), quote=F, row.names = F, sep = "\t")
write.table(taxa_per_lineage2[, c(1,3)], file = paste0(figures, "/Taxa_per_lineage_with_hybrids_table_min80.txt"), quote=F, row.names = F, sep = "\t")

summary(taxa_per_lineage$matches, 2)
aggregate(db$admix_category, list(db$admix_category), FUN=length)
sum(appendix1$`NGSAdmixture category`== "pure" & appendix1$`Inferred hybrid generation`=="Pure")


compare_NGS_hybridifier<- merge(db[,c("Sequence_ID","admix_category","g1", "p1")],hybrid_generation, by="Sequence_ID")
compare_NGS_hybridifier$hybridifier_category<-gsub("Pure","pure",compare_NGS_hybridifier$Hybrid_generation)
compare_NGS_hybridifier$hybridifier_category<-gsub("BX0","hybrid",compare_NGS_hybridifier$hybridifier_category)
compare_NGS_hybridifier$hybridifier_category<-gsub("BX1","hybrid",compare_NGS_hybridifier$hybridifier_category)
compare_NGS_hybridifier$hybridifier_category<-gsub("F1_F2","hybrid",compare_NGS_hybridifier$hybridifier_category)

failures <- compare_NGS_hybridifier[!compare_NGS_hybridifier$admix_category == compare_NGS_hybridifier$hybridifier_category,]
failures <- failures[!failures$Hybrid_generation == "not_evaluated",]
failures<- failures[!duplicated(failures$Sequence_ID),]
dim(failures)

write.table(failures, file = paste0(fpath, "compare_NGSadmix_Hy-MLC.txt"), row.names = F)


aggregate(failures$admix_category, by=list(failures$admix_category), FUN=length)