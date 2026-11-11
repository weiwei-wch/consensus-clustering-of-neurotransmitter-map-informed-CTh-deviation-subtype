library('NbClust')
library('ggplot2')
library('cluster')
library('factoextra')
library('cola')
library('caret')
library('skmeans')
library('flexclust')
library('umap')
library('dplyr')
library('xlsx')
library('readxl')
library('Rtsne')
library('ggplot2')
library('mclust')

################################# read the data ########################################
setwd("the data dir path")
WCH1_corrpet <- read_excel("WCH1_corrpet_Spearman.xlsx")
WCH2_corrpet <- read_excel("WCH2_corrpet_Spearman.xlsx")

data_clust=t(WCH2_corrpet)

################################# Consensus clustering ###########################################
umap_out = umap(data_clust, n_components=3, n_neighbors=30, min_dist=0.000000001, random_state=42, e_epochs=10000)
umap_result = umap_out[["layout"]]
df <- as.data.frame(umap_result)
df=t(df)
rl = run_all_consensus_partition_methods(df, max_k = 8,top_n=c(3),
                                         partition_method = c('kmeans'), scale_rows = FALSE,
                                         p_sampling = 0.8, partition_repeat = 100,
                                         top_value_method='ATC', cores = 20, sample_by = 'column')


res=rl["ATC", "kmeans"]
select_partition_number(res, mark_best = FALSE)
consensus_heatmap(res, k=3)

obs=get_stats(rl, k = 3)[, c("mean_silhouette")]

############################## null testing ########################################
library(MASS); library(umap); library(cola); library(parallel)

run_pipeline <- function(D, k = 3) {
  cfg <- umap.defaults
  cfg$n_neighbors <- 30
  cfg$min_dist <- 0.000000001
  cfg$n_components <- 3
  cfg$random_state=42
  cfg$e_epochs=10000
  U   <- umap(D, config = cfg)$layout
  cp  <- consensus_partition(t(U), max_k = 3,top_n=c(3),
                             partition_method = c('kmeans'), scale_rows = FALSE,
                             p_sampling = 0.8, partition_repeat = 100,
                             top_value_method='ATC', cores = 1, sample_by = 'column')
  get_stats(cp, k = k)[, c("mean_silhouette")]
}
mu   <- colMeans(data_clust); S <- cov(data_clust)
n_null  <- 1000
n_cores <- max(1, detectCores() - 1)          

cl <- makeCluster(n_cores)
clusterEvalQ(cl, {                            
  suppressMessages({ library(MASS); library(umap); library(cola) })
})
clusterExport(cl, c("run_pipeline", "data_clust", "mu", "S"))
clusterSetRNGStream(cl, iseed = 2024)         

null_list <- parLapply(cl, seq_len(n_null), function(i) {
  tryCatch(
    run_pipeline(mvrnorm(nrow(data_clust), mu, S)),
    error = function(e) c(mean_silhouette = NA)   
  )
})
stopCluster(cl)

null <- do.call(rbind, null_list)
sum(is.na(null[, 1]))                         
null <- null[complete.cases(null), , drop = FALSE]

p_sil <- (sum(null >= obs) + 1) / (nrow(null) + 1)

get_sil <- function(x) if (is.null(dim(x))) {
  if (!is.null(names(x)) && "mean_silhouette" %in% names(x)) x[["mean_silhouette"]] else x
} else x[, "mean_silhouette"]

make_df <- function(null, obs, cohort) {
  null <- get_sil(null); obs <- get_sil(obs)
  p <- (sum(null >= obs) + 1) / (length(null) + 1)
  list(
    null = data.frame(cohort = cohort, value = null),
    obs  = data.frame(cohort = cohort, value = obs,
                      label = sprintf("observed = %.3f\nP = %s", obs,
                                      ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))))
  )
}

d1 <- make_df(null, obs, "WCH2")
null_df <- rbind(d1$null)
obs_df  <- rbind(d1$obs)

p <- ggplot(null_df, aes(x = value)) +
  geom_histogram(bins = 30, fill = "grey75", colour = "white") +
  geom_vline(data = obs_df, aes(xintercept = value), colour = "#C0392B",
             linewidth = 0.9, linetype = "dashed") +
  geom_text(data = obs_df, aes(x = value, y = Inf, label = label),
            hjust = 1.05, vjust = 1.3, size = 7, colour = "#C0392B") +
  labs(x = "Mean silhouette at k = 3", y = "Number of null datasets") +
  theme_classic(base_size = 11) +
  theme(
    axis.title.x = element_text(size = 18, face = "bold", margin = margin(t = 6)),
    axis.title.y = element_text(size = 18, face = "bold", margin = margin(r = 6)),
    axis.text    = element_text(size = 14, colour = "black"),     # 刻度数字
    strip.background = element_blank(),
  ) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold"))

p

###################################### save the result #################################################
label_kmeans <- res@object_list[["3"]][["class_df"]][["class"]]
labels_kmeans <- as.data.frame(label_kmeans)
write.csv(labels_kmeans,'label_3kmeans_WCH2_dimension2.csv', row.names=F, quote=F)
