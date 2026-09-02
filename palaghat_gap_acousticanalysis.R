# =============================================================================
# ACOUSTIC DIVERGENCE ANALYSIS
# PAM (Gower distance) + MDS + Δp
# =============================================================================

library(tidyverse)
library(cluster)
library(coin)
library(nortest)
library(PCAmixdata)
library(janitor)

# =============================================================================
# NOTE-LEVEL ACOUSTIC FEATURES
# =============================================================================
# These are the possible acoustic variables in the new note-level files.
# If a feature is missing from a particular CSV, it is simply ignored.
# Metadata/grouping columns are not included.

feature_cols <- c(
  "BW 50% (Hz)",
  "BW 90% (Hz)",
  "Center Freq (Hz)",
  "Center Time Rel.",
  "Delta Freq (Hz)",
  "Delta Time (s)",
  "Dur 90% (s)",
  "Freq 25% (Hz)",
  "Freq 5% (Hz)",
  "Freq 75% (Hz)",
  "Freq 95% (Hz)",
  "High Freq (Hz)",
  "Inband Power (dB FS)",
  "Low Freq (Hz)",
  "Max Freq (Hz)",
  "Peak Freq (Hz)",
  "Peak Freq Contour (Hz)",
  "Peak Power Density (dB FS/Hz)",
  "Time 25% Rel.",
  "Time 5% Rel.",
  "Time 75% Rel.",
  "Time 95% Rel.",
  "Dur 50% (s)",
  "Internote distance (s)",
  "notes/mili-sec in a bout",
  "Notes/sec"
)

# =============================================================================
# PARSE SPECIES + LEVEL FROM FILENAME
# =============================================================================

parse_species_level <- function(filepath) {
  fname <- basename(filepath)
  
  m <- regmatches(
    fname,
    regexec(
      "- ([A-Za-z0-9]+)_(motif|note|call)lvl(?:_PG)?\\.csv$",
      fname
    )
  )[[1]]
  
  if(length(m) == 3) {
    list(
      species = m[2],
      level = m[3],
      label = paste0(m[2], "-", m[3])
    )
  } else {
    warning(
      "Could not parse species/level from: ",
      fname
    )
    list(
      species = NA_character_,
      level = NA_character_,
      label = tools::file_path_sans_ext(fname)
    )
  }
}

# =============================================================================
# ANDERSON-DARLING NORMALITY
# =============================================================================

ad_fun <- function(x) {
  x <- x[is.finite(x)]
  
  if(length(x) < 8)
    return(tibble(statistic=NA_real_,p_value=NA_real_))
  
  if(length(unique(x)) < 2)
    return(tibble(statistic=NA_real_,p_value=NA_real_))
  
  res <- tryCatch(
    nortest::ad.test(x),
    error=function(e) NULL
  )
  
  if(is.null(res)) {
    tibble(statistic=NA_real_,p_value=NA_real_)
  } else {
    tibble(
      statistic=unname(res$statistic),
      p_value=res$p.value
    )
  }
}

# =============================================================================
# CONVERT VARIABLE TO PERCENTILES
# =============================================================================

to_percentile <- function(x) {
  out <- rep(NA_real_,length(x))
  ok <- is.finite(x)
  
  if(sum(ok)<2 || dplyr::n_distinct(x[ok])<2)
    return(out)
  
  f <- stats::ecdf(x[ok])
  out[ok] <- f(x[ok])
  out
}

# =============================================================================
# DELTA-P
# =============================================================================

delta_p_calc <- function(dat,
                         group_col="group",
                         feature_cols,
                         lev1="NPG",
                         lev2="SPG") {
  
  dat_pct <- dat %>%
    filter(.data[[group_col]] %in% c(lev1,lev2)) %>%
    mutate(across(all_of(feature_cols),to_percentile))
  
  med <- dat_pct %>%
    group_by(.data[[group_col]]) %>%
    summarise(
      across(all_of(feature_cols),~median(.x,na.rm=TRUE)),
      .groups="drop"
    )
  
  if(!all(c(lev1,lev2) %in% med[[group_col]]))
    return(list(
      delta_p=NA_real_,
      medians=med,
      percentile_data=dat_pct,
      features_used=character(0)
    ))
  
  v1 <- med %>%
    filter(.data[[group_col]]==lev1) %>%
    select(all_of(feature_cols)) %>%
    unlist(use.names=FALSE)
  
  v2 <- med %>%
    filter(.data[[group_col]]==lev2) %>%
    select(all_of(feature_cols)) %>%
    unlist(use.names=FALSE)
  
  keep <- is.finite(v1) & is.finite(v2)
  
  if(!any(keep))
    return(list(
      delta_p=NA_real_,
      medians=med,
      percentile_data=dat_pct,
      features_used=character(0)
    ))
  
  dp <- sqrt(sum((v1[keep]-v2[keep])^2))
  
  list(
    delta_p=dp,
    medians=med,
    percentile_data=dat_pct,
    features_used=feature_cols[keep]
  )
}

# =============================================================================
# DELTA-P BOOTSTRAP
# =============================================================================

delta_bootstrap <- function(dat,
                            group_col="group",
                            feature_cols,
                            lev1="NPG",
                            lev2="SPG",
                            B=1000,
                            seed=123) {
  
  set.seed(seed)
  
  d <- dat %>%
    filter(.data[[group_col]] %in% c(lev1,lev2))
  
  n1 <- sum(d[[group_col]]==lev1,na.rm=TRUE)
  n2 <- sum(d[[group_col]]==lev2,na.rm=TRUE)
  
  if(n1<2 || n2<2)
    return(tibble(rep=integer(),delta_p=numeric()))
  
  reps <- replicate(B,{
    
    b1 <- d %>%
      filter(.data[[group_col]]==lev1) %>%
      slice_sample(n=n1,replace=TRUE)
    
    b2 <- d %>%
      filter(.data[[group_col]]==lev2) %>%
      slice_sample(n=n2,replace=TRUE)
    
    delta_p_calc(
      bind_rows(b1,b2),
      group_col=group_col,
      feature_cols=feature_cols,
      lev1=lev1,
      lev2=lev2
    )$delta_p
  })
  
  tibble(
    rep=seq_along(reps),
    delta_p=as.numeric(reps)
  )
}

# =============================================================================
# GOWER + PAM + MDS + TESTS + Δp
# =============================================================================

run_song_analysis <- function(input_file,
                              outdir,
                              group_col="Region",
                              groups_keep=c("NPG","SPG"),
                              feature_cols,
                              plot_label=outdir,
                              seed=123,
                              B_coin=10000,
                              B_boot=1000) {
  
  dir.create(
    outdir,
    showWarnings=FALSE,
    recursive=TRUE
  )
  
  set.seed(seed)
  
  df <- readr::read_csv(
    input_file,
    show_col_types=FALSE,
    trim_ws=TRUE
  )
  
  # ---------------------------------------------------------------------------
  # Check Region
  # ---------------------------------------------------------------------------
  
  if(!group_col %in% names(df)) {
    warning(
      "Region column missing in ",
      basename(input_file)
    )
    return(NULL)
  }
  
  df[[group_col]] <- trimws(as.character(df[[group_col]]))
  
  # ---------------------------------------------------------------------------
  # Check that NPG and SPG are present
  # ---------------------------------------------------------------------------
  
  if(!all(groups_keep %in% unique(df[[group_col]]))) {
    warning(
      "NPG or SPG missing in ",
      basename(input_file),
      ". Found: ",
      paste(unique(df[[group_col]]),collapse=", ")
    )
    return(NULL)
  }
  
  # ---------------------------------------------------------------------------
  # Automatically keep only columns that exist in this file
  # ---------------------------------------------------------------------------
  
  available_features <- intersect(
    feature_cols,
    names(df)
  )
  
  missing_features <- setdiff(
    feature_cols,
    names(df)
  )
  
  # Save feature availability.
  write_csv(
    tibble(
      feature=feature_cols,
      available=feature_cols %in% names(df)
    ),
    file.path(outdir,"feature_availability.csv")
  )
  
  if(length(available_features)==0) {
    warning(
      "No acoustic features found in ",
      basename(input_file)
    )
    return(NULL)
  }
  
  # ---------------------------------------------------------------------------
  # Convert acoustic variables to numeric
  # ---------------------------------------------------------------------------
  
  df <- df %>%
    mutate(
      across(
        all_of(available_features),
        ~suppressWarnings(as.numeric(.x))
      )
    )
  
  # ---------------------------------------------------------------------------
  # Remove features with no useful variation
  # ---------------------------------------------------------------------------
  
  usable_features <- available_features[
    sapply(
      df[available_features],
      function(x) {
        x <- x[is.finite(x)]
        length(x)>=2 &&
          dplyr::n_distinct(x)>=2
      }
    )
  ]
  
  write_csv(
    tibble(
      feature=feature_cols,
      present=feature_cols %in% names(df),
      used=feature_cols %in% usable_features
    ),
    file.path(outdir,"feature_use.csv")
  )
  
  if(length(usable_features)==0) {
    warning(
      "No usable acoustic features in ",
      basename(input_file)
    )
    return(NULL)
  }
  
  # ---------------------------------------------------------------------------
  # Create unique observation IDs
  # ---------------------------------------------------------------------------
  
  if("Begin File" %in% names(df)) {
    
    ids <- paste0(
      make_clean_names(
        as.character(df[["Begin File"]])
      ),
      "_",
      seq_len(nrow(df))
    )
    
  } else if("Begin.File" %in% names(df)) {
    
    ids <- paste0(
      make_clean_names(
        as.character(df[["Begin.File"]])
      ),
      "_",
      seq_len(nrow(df))
    )
    
  } else {
    
    ids <- paste0(
      "obs_",
      seq_len(nrow(df))
    )
  }
  
  df$analysis_id <- ids
  
  # ---------------------------------------------------------------------------
  # Remove rows with no usable acoustic data at all
  # ---------------------------------------------------------------------------
  
  keep_rows <- apply(
    df[,usable_features,drop=FALSE],
    1,
    function(x) any(is.finite(x))
  )
  
  df <- df[keep_rows,,drop=FALSE]
  
  # ---------------------------------------------------------------------------
  # Sample size
  # ---------------------------------------------------------------------------
  
  n_npg <- sum(df[[group_col]]=="NPG",na.rm=TRUE)
  n_spg <- sum(df[[group_col]]=="SPG",na.rm=TRUE)
  
  if(n_npg<2 || n_spg<2) {
    warning(
      "Too few observations in ",
      basename(input_file)
    )
    return(NULL)
  }
  
  # ---------------------------------------------------------------------------
  # Save NA report
  # ---------------------------------------------------------------------------
  
  na_counts <- sapply(
    df[usable_features],
    function(x) sum(is.na(x))
  )
  
  write_csv(
    tibble(
      feature=names(na_counts),
      n_na=as.integer(na_counts),
      n_non_na=nrow(df)-as.integer(na_counts)
    ),
    file.path(outdir,"na_report.csv")
  )
  
  # ---------------------------------------------------------------------------
  # Normality summary
  # ---------------------------------------------------------------------------
  
  normality_results <- df %>%
    pivot_longer(
      cols=all_of(usable_features),
      names_to="feature",
      values_to="value"
    ) %>%
    group_by(.data[[group_col]],feature) %>%
    summarise(
      n=sum(is.finite(value)),
      mean=mean(value,na.rm=TRUE),
      sd=sd(value,na.rm=TRUE),
      skewness={
        x <- value[is.finite(value)]
        if(length(x)<2 || sd(x)==0) NA_real_
        else mean(((x-mean(x))/sd(x))^3)
      },
      kurtosis={
        x <- value[is.finite(value)]
        if(length(x)<2 || sd(x)==0) NA_real_
        else mean(((x-mean(x))/sd(x))^4)-3
      },
      ad_stat=ad_fun(value)$statistic,
      ad_p=ad_fun(value)$p_value,
      .groups="drop"
    )
  
  write_csv(
    normality_results,
    file.path(outdir,"normality_ad_summary.csv")
  )
  
  # ===========================================================================
  # GOWER DISTANCE
  # ===========================================================================
  
  gower_input <- df %>%
    select(all_of(usable_features))
  
  gower_dist <- cluster::daisy(
    gower_input,
    metric="gower"
  )
  
  D <- as.matrix(gower_dist)
  
  rownames(D) <- df$analysis_id
  colnames(D) <- df$analysis_id
  
  # ===========================================================================
  # PAIRWISE DISTANCES
  # ===========================================================================
  
  idx <- which(
    upper.tri(D),
    arr.ind=TRUE
  )
  
  g1 <- df[[group_col]][idx[,1]]
  g2 <- df[[group_col]][idx[,2]]
  
  comp <- case_when(
    g1==groups_keep[1] & g2==groups_keep[1] ~ "Within_NPG",
    g1==groups_keep[2] & g2==groups_keep[2] ~ "Within_SPG",
    g1!=g2 ~ "Between",
    TRUE ~ NA_character_
  )
  
  pairwise_tbl <- tibble(
    obs_i=rownames(D)[idx[,1]],
    obs_j=rownames(D)[idx[,2]],
    distance=D[idx],
    comparison=factor(
      comp,
      levels=c(
        "Within_NPG",
        "Within_SPG",
        "Between"
      )
    )
  ) %>%
    filter(is.finite(distance))
  
  write_csv(
    pairwise_tbl,
    file.path(outdir,"pairwise_distances.csv")
  )
  
  # ===========================================================================
  # GOWER SUMMARY
  # ===========================================================================
  
  gower_summary <- pairwise_tbl %>%
    group_by(comparison) %>%
    summarise(
      Mean_Gower=mean(distance,na.rm=TRUE),
      Median_Gower=median(distance,na.rm=TRUE),
      N_pairs=n(),
      .groups="drop"
    )
  
  write_csv(
    gower_summary,
    file.path(outdir,"gower_distance_summary.csv")
  )
  
  # ===========================================================================
  # PERMUTATION WILCOXON TESTS
  # ===========================================================================
  
  test_pair <- function(a,b) {
    
    d <- pairwise_tbl %>%
      filter(comparison %in% c(a,b)) %>%
      mutate(
        comparison=factor(
          comparison,
          levels=c(a,b)
        )
      )
    
    if(nrow(d)<2)
      return(NA_real_)
    
    tryCatch(
      pvalue(
        coin::wilcox_test(
          distance~comparison,
          data=d,
          distribution=coin::approximate(
            nresample=B_coin
          )
        )
      ),
      error=function(e) NA_real_
    )
  }
  
  coin_results <- tibble(
    comparison=c(
      "Between vs Within_NPG",
      "Between vs Within_SPG",
      "Within_NPG vs Within_SPG"
    ),
    p_value=c(
      test_pair(
        "Within_NPG",
        "Between"
      ),
      test_pair(
        "Within_SPG",
        "Between"
      ),
      test_pair(
        "Within_NPG",
        "Within_SPG"
      )
    )
  ) %>%
    mutate(
      p_fdr=p.adjust(
        p_value,
        method="fdr"
      )
    )
  
  write_csv(
    coin_results,
    file.path(outdir,"coin_pairwise_results.csv")
  )
  
  # ===========================================================================
  # PAM CLUSTERING
  # ===========================================================================
  
  max_k <- min(
    8,
    nrow(df)-1
  )
  
  if(max_k>=2) {
    
    sil_table <- map_dfr(
      2:max_k,
      function(k) {
        
        fit <- tryCatch(
          cluster::pam(
            gower_dist,
            k=k,
            diss=TRUE
          ),
          error=function(e) NULL
        )
        
        if(is.null(fit)) {
          return(
            tibble(
              k=k,
              mean_sil_width=NA_real_,
              median_sil_width=NA_real_
            )
          )
        }
        
        sil <- cluster::silhouette(
          fit$clustering,
          gower_dist
        )
        
        tibble(
          k=k,
          mean_sil_width=mean(
            sil[,"sil_width"],
            na.rm=TRUE
          ),
          median_sil_width=median(
            sil[,"sil_width"],
            na.rm=TRUE
          )
        )
      }
    )
    
  } else {
    
    sil_table <- tibble(
      k=integer(),
      mean_sil_width=numeric(),
      median_sil_width=numeric()
    )
  }
  
  write_csv(
    sil_table,
    file.path(outdir,"pam_silhouette_table.csv")
  )
  
  if(
    nrow(sil_table)>0 &&
    any(is.finite(sil_table$mean_sil_width))
  ) {
    
    best_k <- sil_table$k[
      which.max(
        sil_table$mean_sil_width
      )
    ]
    
  } else {
    
    best_k <- NA_integer_
  }
  
  # ===========================================================================
  # PAM
  # ===========================================================================
  
  if(
    is.finite(best_k) &&
    best_k>=2 &&
    nrow(df)>best_k
  ) {
    
    pam_fit <- cluster::pam(
      gower_dist,
      k=best_k,
      diss=TRUE
    )
    
    df$pam_cluster <- factor(
      pam_fit$clustering
    )
    
  } else {
    
    df$pam_cluster <- NA
  }
  
  # ===========================================================================
  # SILHOUETTE PLOT
  # ===========================================================================
  
  p_sil <- ggplot(
    sil_table,
    aes(
      x=k,
      y=mean_sil_width
    )
  ) +
    geom_line() +
    geom_point(size=2) +
    theme_bw(base_size=12) +
    labs(
      title=paste0(
        plot_label,
        " — Silhouette Width Across k"
      ),
      x="k",
      y="Mean silhouette width"
    )
  
  ggsave(
    file.path(outdir,"pam_silhouette.png"),
    p_sil,
    width=7,
    height=5,
    dpi=900
  )
  
  # ===========================================================================
  # MDS
  # ===========================================================================
  
  if(nrow(df)>=3) {
    
    mds <- tryCatch(
      cmdscale(
        gower_dist,
        k=2,
        eig=TRUE
      ),
      error=function(e) NULL
    )
    
    if(!is.null(mds)) {
      
      mds_df <- tibble(
        MDS1=mds$points[,1],
        MDS2=mds$points[,2],
        Region=df[[group_col]],
        PAM=df$pam_cluster
      )
      
      p_mds <- ggplot(
        mds_df,
        aes(
          MDS1,
          MDS2,
          color=PAM,
          shape=Region
        )
      ) +
        geom_point(
          size=2.2,
          alpha=0.85
        ) +
        theme_bw(base_size=12) +
        labs(
          title=paste0(
            plot_label,
            " — PAM Clustering on Gower Distance"
          ),
          x="MDS1",
          y="MDS2",
          color="PAM cluster",
          shape="Population"
        )
      
      ggsave(
        file.path(outdir,"pam_mds.png"),
        p_mds,
        width=8,
        height=6,
        dpi=900
      )
    }
  }
  
  # ===========================================================================
  # GOWER DISTANCE BOXPLOT
  # ===========================================================================
  
  box_summary <- pairwise_tbl %>%
    group_by(comparison) %>%
    summarise(
      med_dist=median(
        distance,
        na.rm=TRUE
      ),
      max_dist=max(
        distance,
        na.rm=TRUE
      ),
      .groups="drop"
    )
  
  sig_stars <- function(p) {
    case_when(
      is.na(p) ~ "ns",
      p<0.001 ~ "***",
      p<0.01 ~ "**",
      p<0.05 ~ "*",
      TRUE ~ "ns"
    )
  }
  
  get_p <- function(label) {
    coin_results$p_fdr[
      coin_results$comparison==label
    ]
  }
  
  y_base <- max(
    pairwise_tbl$distance,
    na.rm=TRUE
  )
  
  y_range <- y_base-min(
    pairwise_tbl$distance,
    na.rm=TRUE
  )
  
  if(!is.finite(y_range) || y_range==0)
    y_range <- 0.1
  
  bracket_specs <- tibble(
    comparison=c(
      "Within_NPG vs Within_SPG",
      "Between vs Within_SPG",
      "Between vs Within_NPG"
    ),
    x_start=c(1,2,1),
    x_end=c(2,3,3),
    tier=c(1,2,3),
    p_fdr=c(
      get_p("Within_NPG vs Within_SPG"),
      get_p("Between vs Within_SPG"),
      get_p("Between vs Within_NPG")
    )
  ) %>%
    mutate(
      label=sig_stars(p_fdr),
      y=y_base+y_range*(0.12+0.10*(tier-1)),
      tick_h=y_range*0.02
    )
  
  box_colors <- c(
    Within_NPG="#D9C2EC",
    Within_SPG="#C3E8C3",
    Between="#F2BFC0"
  )
  
  p_dist <- ggplot(
    pairwise_tbl,
    aes(
      x=comparison,
      y=distance,
      fill=comparison
    )
  ) +
    geom_boxplot(
      outlier.size=0.4,
      alpha=0.9
    ) +
    geom_jitter(
      width=0.15,
      alpha=0.08,
      size=0.4
    ) +
    geom_text(
      data=box_summary,
      aes(
        x=comparison,
        y=max_dist,
        label=sprintf("%.3f",med_dist)
      ),
      inherit.aes=FALSE,
      vjust=-0.8,
      fontface="bold",
      size=3.8,
      color="grey20"
    ) +
    geom_segment(
      data=bracket_specs,
      aes(
        x=x_start,
        xend=x_end,
        y=y,
        yend=y
      ),
      inherit.aes=FALSE,
      linewidth=0.5
    ) +
    geom_segment(
      data=bracket_specs,
      aes(
        x=x_start,
        xend=x_start,
        y=y,
        yend=y-tick_h
      ),
      inherit.aes=FALSE,
      linewidth=0.5
    ) +
    geom_segment(
      data=bracket_specs,
      aes(
        x=x_end,
        xend=x_end,
        y=y,
        yend=y-tick_h
      ),
      inherit.aes=FALSE,
      linewidth=0.5
    ) +
    geom_text(
      data=bracket_specs,
      aes(
        x=(x_start+x_end)/2,
        y=y,
        label=label
      ),
      inherit.aes=FALSE,
      vjust=-0.4,
      size=4.2,
      fontface="bold"
    ) +
    scale_fill_manual(
      values=box_colors
    ) +
    scale_y_continuous(
      expand=expansion(
        mult=c(0.05,0.45)
      )
    ) +
    theme_bw(base_size=12) +
    theme(
      legend.position="none"
    ) +
    labs(
      title=paste0(
        plot_label,
        " — Pairwise Gower Distances"
      ),
      x=NULL,
      y="Distance",
      caption="*** p<0.001   ** p<0.01   * p<0.05   ns = not significant (FDR-corrected)"
    )
  
  ggsave(
    file.path(
      outdir,
      "pairwise_distance_boxplot.png"
    ),
    p_dist,
    width=8,
    height=6.5,
    dpi=900
  )
  
  # ===========================================================================
  # DELTA-P
  # ===========================================================================
  
  dp_result <- delta_p_calc(
    df,
    group_col=group_col,
    feature_cols=usable_features,
    lev1="NPG",
    lev2="SPG"
  )
  
  writeLines(
    paste(
      "Delta_p =",
      dp_result$delta_p
    ),
    file.path(
      outdir,
      "delta_p.txt"
    )
  )
  
  # ===========================================================================
  # DELTA-P BOOTSTRAP
  # ===========================================================================
  
  dp_boot <- delta_bootstrap(
    df,
    group_col=group_col,
    feature_cols=usable_features,
    lev1="NPG",
    lev2="SPG",
    B=B_boot,
    seed=seed
  )
  
  write_csv(
    dp_boot,
    file.path(
      outdir,
      "delta_p_bootstrap.csv"
    )
  )
  
  # ===========================================================================
  # DELTA-P SUMMARY
  # ===========================================================================
  
  if(nrow(dp_boot)>0) {
    
    boot_med <- median(
      dp_boot$delta_p,
      na.rm=TRUE
    )
    
    boot_low <- quantile(
      dp_boot$delta_p,
      0.025,
      na.rm=TRUE
    )
    
    boot_high <- quantile(
      dp_boot$delta_p,
      0.975,
      na.rm=TRUE
    )
    
  } else {
    
    boot_med <- NA_real_
    boot_low <- NA_real_
    boot_high <- NA_real_
  }
  
  delta_summary <- tibble(
    Analysis=plot_label,
    N_NPG=n_npg,
    N_SPG=n_spg,
    N_Features=length(
      usable_features
    ),
    Delta_p=dp_result$delta_p,
    Bootstrap_Median=boot_med,
    Bootstrap_Lower_95=boot_low,
    Bootstrap_Upper_95=boot_high
  )
  
  write_csv(
    delta_summary,
    file.path(
      outdir,
      "delta_p_summary.csv"
    )
  )
  
  # ===========================================================================
  # FINAL ANALYSIS SUMMARY
  # ===========================================================================
  
  analysis_summary <- tibble(
    Analysis=plot_label,
    N_NPG=n_npg,
    N_SPG=n_spg,
    Features_Available=length(
      available_features
    ),
    Features_Used=length(
      usable_features
    ),
    Features_Missing=length(
      missing_features
    ),
    Between_Gower=ifelse(
      any(gower_summary$comparison=="Between"),
      gower_summary$Mean_Gower[
        match(
          "Between",
          gower_summary$comparison
        )
      ],
      NA_real_
    ),
    Delta_p=dp_result$delta_p,
    PAM_Best_k=best_k
  )
  
  write_csv(
    analysis_summary,
    file.path(
      outdir,
      "analysis_summary.csv"
    )
  )
  
  message(
    "Done: ",
    plot_label,
    " | features used = ",
    length(usable_features),
    " | Δp = ",
    round(dp_result$delta_p,4)
  )
  
  invisible(
    list(
      pairwise_tbl=pairwise_tbl,
      coin_results=coin_results,
      gower_summary=gower_summary,
      delta_p=dp_result$delta_p,
      between_gower=analysis_summary$Between_Gower,
      features_used=usable_features
    )
  )
}

# =============================================================================
# FIND ALL NOTE-LEVEL FILES
# =============================================================================

files <- list.files(
  pattern="^Vibhav_thesis_acoustics - .*_notelvl(?:_PG)?\\.csv$",
  full.names=TRUE
)

cat(
  "Found",
  length(files),
  "note-level files:\n"
)

print(
  basename(files)
)

# =============================================================================
# STORAGE
# =============================================================================

results <- list()

grtd_gower <- list()

# =============================================================================
# RUN ALL FILES
# =============================================================================

for(f in files) {
  
  parsed <- parse_species_level(f)
  
  species <- parsed$species
  
  level <- parsed$level
  
  message(
    "\n==================================================="
  )
  
  message(
    "Running: ",
    basename(f)
  )
  
  message(
    "Species: ",
    species
  )
  
  message(
    "==================================================="
  )
  
  # ===========================================================================
  # GRTD SPECIAL CASE
  # ===========================================================================
  
  if(
    toupper(species)=="GRTD"
  ) {
    
    df <- readr::read_csv(
      f,
      show_col_types=FALSE,
      trim_ws=TRUE
    )
    
    # -------------------------------------------------------------------------
    # GRTD must have LABEL
    # -------------------------------------------------------------------------
    
    if(!"LABEL" %in% names(df)) {
      
      warning(
        "GRTD file has no LABEL column. Skipping: ",
        basename(f)
      )
      
      next
    }
    
    labels <- tolower(
      trimws(
        as.character(
          df$LABEL
        )
      )
    )
    
    # -------------------------------------------------------------------------
    # GRTD CALLS
    # LABEL = c
    # -------------------------------------------------------------------------
    
    grtd_calls <- df[
      labels=="c",
      ,
      drop=FALSE
    ]
    
    # -------------------------------------------------------------------------
    # GRTD SONGS
    # LABEL = s
    # -------------------------------------------------------------------------
    
    grtd_songs <- df[
      labels=="s",
      ,
      drop=FALSE
    ]
    
    # -------------------------------------------------------------------------
    # Analyse GRTD calls
    # -------------------------------------------------------------------------
    
    if(nrow(grtd_calls)>=2) {
      
      r <- tryCatch(
        
        run_song_analysis(
          input_file={
            temp <- tempfile(
              fileext=".csv"
            )
            readr::write_csv(
              grtd_calls,
              temp
            )
            temp
          },
          outdir="GRTD_note_call",
          group_col="Region",
          groups_keep=c("NPG","SPG"),
          feature_cols=feature_cols,
          plot_label="GRTD-Call",
          seed=123,
          B_coin=10000,
          B_boot=1000
        ),
        
        error=function(e) {
          
          warning(
            "GRTD call analysis failed: ",
            conditionMessage(e)
          )
          
          NULL
        }
      )
      
      if(!is.null(r)) {
        
        results[["GRTD_note_call"]] <- r
        
        grtd_gower[["Call"]] <-
          as.numeric(
            r$between_gower
          )
      }
    }
    
    # -------------------------------------------------------------------------
    # Analyse GRTD songs
    # -------------------------------------------------------------------------
    
    if(nrow(grtd_songs)>=2) {
      
      r <- tryCatch(
        
        run_song_analysis(
          input_file={
            temp <- tempfile(
              fileext=".csv"
            )
            readr::write_csv(
              grtd_songs,
              temp
            )
            temp
          },
          outdir="GRTD_note_song",
          group_col="Region",
          groups_keep=c("NPG","SPG"),
          feature_cols=feature_cols,
          plot_label="GRTD-Song",
          seed=123,
          B_coin=10000,
          B_boot=1000
        ),
        
        error=function(e) {
          
          warning(
            "GRTD song analysis failed: ",
            conditionMessage(e)
          )
          
          NULL
        }
      )
      
      if(!is.null(r)) {
        
        results[["GRTD_note_song"]] <- r
        
        grtd_gower[["Song"]] <-
          as.numeric(
            r$between_gower
          )
      }
    }
    
    next
  }
  
  # ===========================================================================
  # ALL OTHER NOTE-LEVEL SPECIES
  # ===========================================================================
  
  outdir <- paste0(
    parsed$species,
    "_note"
  )
  
  r <- tryCatch(
    
    run_song_analysis(
      input_file=f,
      outdir=outdir,
      group_col="Region",
      groups_keep=c("NPG","SPG"),
      feature_cols=feature_cols,
      plot_label=paste0(
        parsed$species,
        "-note"
      ),
      seed=123,
      B_coin=10000,
      B_boot=1000
    ),
    
    error=function(e) {
      
      warning(
        "Analysis failed for ",
        basename(f),
        ": ",
        conditionMessage(e)
      )
      
      NULL
    }
  )
  
  if(!is.null(r)) {
    
    results[[
      paste0(
        parsed$species,
        "_note"
      )
    ]] <- r
  }
}

# =============================================================================
# MASTER SUMMARY
# =============================================================================

if(length(results)>0) {
  
  master_summary <- map_dfr(
    results,
    ~.x$summary
  )
  
  write_csv(
    master_summary,
    "ALL_NOTE_LEVEL_ANALYSIS_SUMMARY.csv"
  )
  
  print(
    master_summary
  )
}

# =============================================================================
# GRTD OVERALL GOWER
# =============================================================================
# Calls and songs were analysed separately.
#
# Only after getting their BETWEEN-population Gower distances do we combine
# them.
#
# Overall Gower = mean(Call Gower, Song Gower)
# =============================================================================

if(
  all(
    c("Call","Song") %in%
    names(grtd_gower)
  )
) {
  
  grtd_overall_gower <- tibble(
    Species="GRTD",
    Call_Gower=grtd_gower[["Call"]],
    Song_Gower=grtd_gower[["Song"]],
    Overall_Gower=mean(
      c(
        grtd_gower[["Call"]],
        grtd_gower[["Song"]]
      ),
      na.rm=TRUE
    )
  )
  
  write_csv(
    grtd_overall_gower,
    "GRTD_OVERALL_GOWER.csv"
  )
  
  print(
    grtd_overall_gower
  )
}

# =============================================================================
# GRTD DELTA-P
# =============================================================================
# IMPORTANT:
# Call and song Δp remain separate.
# They are NOT averaged.
# =============================================================================

grtd_delta_p <- list()

if(
  "GRTD_note_call" %in%
  names(results)
) {
  
  grtd_delta_p[["Call"]] <- tibble(
    Species="GRTD",
    Type="Call",
    Delta_p=
      results[
        ["GRTD_note_call"]
      ]$delta_p
  )
}

if(
  "GRTD_note_song" %in%
  names(results)
) {
  
  grtd_delta_p[["Song"]] <- tibble(
    Species="GRTD",
    Type="Song",
    Delta_p=
      results[
        ["GRTD_note_song"]
      ]$delta_p
  )
}

if(
  length(grtd_delta_p)>0
) {
  
  grtd_delta_p_table <- bind_rows(
    grtd_delta_p
  )
  
  write_csv(
    grtd_delta_p_table,
    "GRTD_DELTA_P_RESULTS.csv"
  )
  
  print(
    grtd_delta_p_table
  )
}

# =============================================================================
# DONE
# =============================================================================

cat(
  "\n===================================================\n",
  "ALL NOTE-LEVEL ANALYSES COMPLETE\n",
  "===================================================\n",
  "Master summary:\n",
  "ALL_NOTE_LEVEL_ANALYSIS_SUMMARY.csv\n\n",
  "GRTD overall Gower:\n",
  "GRTD_OVERALL_GOWER.csv\n\n",
  "GRTD separate Delta-p:\n",
  "GRTD_DELTA_P_RESULTS.csv\n",
  "===================================================\n"
)
