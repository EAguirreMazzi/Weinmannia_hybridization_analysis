#perform mantel test
mantel_tests<- list(); count<-0;for(dataset in list(m_hybr, m_f12, m_bx) ){
count<- count+1
mantel <- mantel.test(m_fst,dataset)
mantel_tests[[count]] <- cbind(z.stat= mantel$z.stat,p_val=mantel$p)
}; mantel_tests <- do.call(rbind, mantel_tests)

mantel_tests <- data.frame(lapply(data.frame(mantel_tests), as.numeric))
subsets <- c("(F1/F2 + BX)","(F1/F2)","(BX)")
rownames(mantel_tests)<-subsets

svg(paste0(figures, "mantel_tests_vsFST.svg"))
ggarrange(tableGrob(mantel_tests))
dev.off()