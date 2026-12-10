config <- list(seed=20261209, n_16s=600L, n_shotgun=240L,
  matching_repeats=50L, nearest_controls=5L, vif_limit=5,
  cluster_k=2:10, cluster_bootstraps=100L, permutations=999L,
  mediation_sims=1000L, fdr=0.05, mediation_p=0.10,
  network_r=0.35, network_p=0.001, pathway_log2fc=0.5,
  covariates=c('age','sex','ethnicity','province','high_salt_fat',
    'smoking','alcohol','exercise','education','income','pm25'))
