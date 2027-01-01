library(pheatmap)

setwd("/Users/jiezhou/Library/CloudStorage/Box-Box/J_Zhou_Lab/projects/Ab_library/BCR_Seq_Nature/Dataset/all_raw_data/bcr_hc/H3_combined/unique_distr")
perc= read.csv("/Users/jiezhou/Library/CloudStorage/Box-Box/J_Zhou_Lab/projects/Ab_library/BCR_Seq_Nature/Dataset/all_raw_data/bcr_hc/H3_combined/unique_distr/combined.csv",stringsAsFactors = F)
perc$ID =paste0(perc$AA_length,"AA_", perc$position)
rownames(perc)= perc$ID
perc1= perc[, c(-1, -2, -23)] 

## cluster to check the heatmap
png("heatmap_average.png", width = 6000, height = 3000)
pheatmap(as.matrix(t(perc1)),
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         clustering_method = "average", # This is the clustering method, can be "average", "single", etc.
         scale = "column", # Scale rows to have zero mean and unit variance
         color = colorRampPalette(c("blue", "white", "red"))(255), # Custom color scale
         annotation_legend = TRUE,
         fontsize = 24)
dev.off()


mix1= perc[perc$position==3,]
mix2= perc[perc$position==4 | perc$position==5,]
write.csv(mix1, "mix1.csv")
write.csv(mix2, "mix2.csv")
mix3=perc[perc$position== (perc$AA_length-2),]
write.csv(mix3, "mix3.csv")
mix4=perc[perc$position== (perc$AA_length-3),]
write.csv(mix4, "mix4.csv")
mix5=perc[(perc$position!= 1 )
          & (perc$position!= 2)
          & (perc$position!= 3)
          & (perc$position!= 4)
          & (perc$position!= perc$AA_length)
          & (perc$position!= perc$AA_length-1)
          & (perc$position!= perc$AA_length-2)
          & (perc$position!= perc$AA_length-3)
          & (perc$position!= perc$AA_length-4)
          ,]
write.csv(mix5,"mix5.csv")


mix6=perc[perc$position== (perc$AA_length-4),]
write.csv(mix6, "mix6.csv")
