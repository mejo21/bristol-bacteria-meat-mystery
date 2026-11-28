library(ape)
library(ggplot2)
library(cluster)
dna <- read.dna("alignment_clustalo.fasta", format = "fasta")
jc_dist <- ape::dist.dna(dna, model = "JC69")
pcoa <- cmdscale(jc_dist, k = 10, eig = TRUE)
pcoa_df <- data.frame(PCoA1 = pcoa$points[,1],
  PCoA2 = pcoa$points[,2],
  Outlet = substr(rownames(pcoa$points), 1, 9))
ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Outlet)) + geom_point() + theme_bw()
ggsave("PCoA_outlets_clustalo.png", width = 8, height = 6, dpi = 300)
set.seed(123)
km <- kmeans(pcoa$points, centers = 3, nstart = 25)
sil_scores <- numeric(9)
for (k in 2:10) {
  km_test <- kmeans(pcoa$points, centers = k, nstart = 25)
  sil <- silhouette(km_test$cluster, dist(pcoa$points))
  sil_scores[k - 1] <- mean(sil[, 3])
}
km_final <- kmeans(pcoa$points, centers = 5, nstart = 25)
pcoa_df$Cluster <- factor(km_final$cluster)
ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Cluster)) + geom_point() + theme_bw()
ggsave("PCoA_clusters_clustalo.png", width = 8, height = 6, dpi = 300)
sil_df <- data.frame(k = 2:10, Silhouette = sil_scores)
ggplot(sil_df, aes(x = k, y = Silhouette)) + geom_line() + geom_point() + theme_bw()
ggsave("Silhouette_clustalo.png", width = 8, height = 6, dpi = 300)
write.csv(as.matrix(table(pcoa_df$Outlet, pcoa_df$Cluster)), "outlet_clusters_clustalo.csv")
write.csv(pcoa_df, "sequence_clusters_clustalo.csv")
write.csv(sil_df, "silhouette_scores_clustalo.csv", row.names = FALSE)
# Step 3: Selecting representative sequences

pcoa_coords <- pcoa$points

dist_to_center <- sqrt(rowSums(
  (pcoa_coords - km_final$centers[km_final$cluster, ])^2
))

rep_indices <- tapply(seq_along(dist_to_center),
                      km_final$cluster,
                      function(i) i[which.min(dist_to_center[i])])

rep_names <- rownames(pcoa_coords)[rep_indices]

original_dna <- ape::read.dna("all_sequences.fasta",
                             format = "fasta",
                             as.matrix = FALSE)

representative_dna <- original_dna[rep_names]

ape::write.dna(representative_dna,
               file = "representative_sequences.fasta",
               format = "fasta")

representative_table <- data.frame(
  Cluster = 1:5,
  Sequence = rep_names,
  Distance = dist_to_center[rep_indices]
)

write.csv(representative_table,
          "representative_sequences.csv",
          row.names = FALSE)