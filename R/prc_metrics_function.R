summary_stats_func <- function(PrC_df) {
  tib <- tibble::tibble(
    max_PrC = max(PrC_df$PrC),
    min_PrC = min(PrC_df$PrC),
    range_PrC = max_PrC - min_PrC,
    mid_range = (max_PrC + min_PrC) / 2,
    mu = mean(PrC_df$PrC),
    std = sd(PrC_df$PrC),
    std_mean_ratio = std/mu,
    variance = var(PrC_df$PrC),
    skew = moments::skewness(PrC_df$PrC),
    kurt = moments::kurtosis(PrC_df$PrC),
    mad = median(abs(PrC_df$PrC - median(PrC_df$PrC))), # Median Absolute Deviation

    max_percent_diff_from_median = max(PrC_df$PrC - median(PrC_df$PrC)) / median(PrC_df$PrC),
    min_percent_diff_from_median = min(PrC_df$PrC[PrC_df$PrC != 0] - median(PrC_df$PrC)) / median(PrC_df$PrC),
    abs_percent_diff_from_median = max(abs(PrC_df$PrC - median(PrC_df$PrC))) / median(PrC_df$PrC),

    max_percent_diff_from_mean = max(PrC_df$PrC - mean(PrC_df$PrC)) / mean(PrC_df$PrC),
    min_percent_diff_from_mean = min(PrC_df$PrC[PrC_df$PrC != 0] - mean(PrC_df$PrC)) / mean(PrC_df$PrC),
    abs_percent_diff_from_mean = max(abs(PrC_df$PrC - mean(PrC_df$PrC))) / mean(PrC_df$PrC),
  )
  tib
}

#' summary_stats_func
#' Calculates percent rate of change and slope between two consecutive points
##### percent rate of change and slope
slope_rates_func <- function(PrC_df) {
  percent_roc = 100 * diff(PrC_df$PrC) / PrC_df[-nrow(PrC_df), ]$PrC
  percent_roc[is.na(percent_roc)] <- 0
  percent_roc[is.infinite(percent_roc)] <- 0
  slope = diff(PrC_df$PrC) / diff(PrC_df$sim_time)
  tib <- tibble::tibble(
    abs_roc = abs(max(percent_roc)),
    max_pos_roc = max(percent_roc),
    min_neg_roc = min(percent_roc),
    timeof_max_pos_roc = PrC_df$sim_time[which.max(percent_roc)],
    timeof_min_neg_roc = PrC_df$sim_time[which.min(percent_roc)],
    timeof_abs_pos_roc = PrC_df$sim_time[which.max(abs(percent_roc))],
    max_run_of_roc_increase = max(rle(sign(percent_roc))[[1]][rle(sign(percent_roc))[[2]] == 1]),
    max_run_of_roc_decrease = max(rle(sign(percent_roc))[[1]][rle(sign(percent_roc))[[2]] == -1]),
    max_slope = max(slope),
    min_slope =  min(slope),
    max_abs_slope =  max(abs(slope)),
    timeof_max_slope = PrC_df$sim_time[which.max(slope)],
    timeof_min_slope = PrC_df$sim_time[which.min(slope)],
    timeof_abs_slope = PrC_df$sim_time[which.max(abs(slope))],
    max_run_of_slope_increase = max(rle(sign(slope))[[1]][rle(sign(slope))[[2]] == 1]),
    max_run_of_slope_decrease = max(rle(sign(slope))[[1]][rle(sign(slope))[[2]] == -1]),

    run_of_increase = max(rle(sign(diff(PrC_df$PrC)))[[1]][rle(sign(diff(PrC_df$PrC)))[[2]] == 1]),
    run_of_decrease = max(rle(sign(diff(PrC_df$PrC)))[[1]][rle(sign(diff(PrC_df$PrC)))[[2]] == -1])
  )
  tib
}

#' changepoint_func
##### Changepoint parameters for normal distribution and empirical distribution
# Changepoints: http://members.cbio.mines-paristech.fr/~thocking/change-tutorial/RK-CptWorkshop.html
changepoint_func <- function(PrC_df){
  cpt_pelt <- changepoint::cpt.meanvar(PrC_df$PrC, method = 'PELT')
  cpt_pelt_param <- changepoint::param.est(cpt_pelt)
  no_cpt_pelt <- length(changepoint::cpts(cpt_pelt))
  max_mean_cpt <- max(cpt_pelt_param[[1]])
  min_mean_cpt <- min(cpt_pelt_param[[1]])
  range_mean_cpt <- max_mean_cpt - min_mean_cpt
  max_pos_mean_cpt_in_seq <- max(diff(cpt_pelt_param[[1]]))
  max_neg_mean_cpt_in_seq <- min(diff(cpt_pelt_param[[1]]))
  max_var_cpt <- max(cpt_pelt_param[[2]])
  min_var_cpt <- min(cpt_pelt_param[[2]])
  range_var_cpt <- max_var_cpt - min_var_cpt
  max_pos_var_cpt_in_seq <- max(diff(cpt_pelt_param[[2]]))
  max_neg_var_cpt_in_seq <- min(diff(cpt_pelt_param[[2]]))

  cpt_pelt_np <-  changepoint.np::cpt.np(PrC_df$PrC, nquantiles = 4*log(length(PrC_df$PrC)))
  no_cpt_np <- length(changepoint::cpts(cpt_pelt_np))
  tib <- tibble::tibble(
    no_cpt_pelt = no_cpt_pelt,
    max_mean_cpt = max_mean_cpt,
    min_mean_cpt = min_mean_cpt,
    range_mean_cpt = range_mean_cpt,
    max_pos_mean_cpt_in_seq = max_pos_mean_cpt_in_seq,
    max_neg_mean_cpt_in_seq = max_neg_mean_cpt_in_seq,
    max_var_cpt = max_var_cpt,
    min_var_cpt = min_var_cpt,
    range_var_cpt = range_var_cpt,
    max_pos_var_cpt_in_seq = max_pos_var_cpt_in_seq,
    max_neg_var_cpt_in_seq = max_neg_var_cpt_in_seq,
    no_cpt_np = no_cpt_np)
}


#' magnitude_change_func
#' Calculates the differences between two point with a lag of 1:lags
##### Biggest increase and decrease up to a lag

magnitude_change_func <- function(PrC_df, lags = 10) {
  largest_change_lag_multi <- mapply(diff, lag = 1:(lags-1), MoreArgs = list(PrC_df$PrC), SIMPLIFY = F)
  max_inc <- max(unlist(lapply(largest_change_lag_multi, max)))
  max_dec <- min(unlist(lapply(largest_change_lag_multi, min)))
  tibble::tibble(max_inc = max_inc,
                 max_dec = max_dec)
}




########## From astrophysics:
# https://isadoranun.github.io/tsfeat/FeaturesDocumentation.html#Range-of-a-cumulative-sum-$R_{cs}$
### https://arxiv.org/pdf/1506.00010.pdf        same as above^
# https://iopscience.iop.org/article/10.1088/0004-637X/735/2/68/meta#apj391424fd11
# https://academic.oup.com/mnras/article/400/4/1897/1079176
# https://iopscience.iop.org/article/10.1088/0004-637X/733/1/10/meta#apj387614s2
# https://www.aanda.org/articles/aa/pdf/2016/03/aa27188-15.pdf

# Following metrics are NOT included (mostly applicable to periodic features / waves):
### Stetson K, Stetson AC, Stetson J, Stetson L (https://academic.oup.com/mnras/article/400/4/1897/1079176, does provide single band stetson indices),
### slotted autocorrelation, Amplitude, Con (consecutive points), Anderson-Darling (normality), Linear trend, CAR (continuous time auto regressive model),
### color, ΨCS (cumulative sum), period fit, Lomb periodic features, Ψη (psi von neumann),


#' rcs_func
#' Calculates the range of the cumulative sum divided by number of observations multiplied by the standard deviation
##### Range of cumulative sum / N * sd
rcs_func <- function(PrC_df) {
  s <- cumsum(PrC_df$PrC - mean(PrC_df$PrC)) / (length(PrC_df$PrC) * sd(PrC_df$PrC)) # Range of cumulative sum (over N*sd apparently...)
  tib <- tibble::tibble(rcs_max = max(s),
                        rcs_min = min(s),
                        rcs = rcs_max - rcs_min)
  tib
}


#' von_neumann_func
##### Von_Neumann variance index η
von_neumann_func <- function(PrC_df) {
  tibble::tibble(
    # von newmann variance index
    # vi_von_neumann <- sum(diff(x)^2)/((length(x)-1)*var(x)) ## Eta. Removed, it is not invariant to time sampling: https://iopscience.iop.org/article/10.1088/0004-637X/735/2/68/meta#apj391424f10
    vi_von_neumann = psych::mssd(PrC_df$PrC)/var(PrC_df$PrC)
    # vi_von_neumann <- 1/((length(x)-1)*var(x)) * sum(diff(x)^2) # https://github.com/isadoranun/FATS/blob/master/FATS/FeatureFunctionLib.py
  )
}
#x6 <- von_neumann_func(PrC_df)


#' von_neumann_time_invariant_func
#'
# Although η is a powerful index for quantifying variability characteristics of a time series, it does not take
# into account unequal sampling.
#Thus we use η^e, which is defined as:
##### Von Neumann variance index time invariant
von_neumann_time_invariant_func <- function(PrC_df) {
  wi <- 1 / (diff(PrC_df$sim_time) ^ 2)
  w_mean <- mean(wi)
  N = length(PrC_df$sim_time)
  sig2 <- var(PrC_df$PrC)
  s1 <-  sum(wi * (diff(PrC_df$PrC) ^ 2))
  s2 <- sum(wi)

  ne <- w_mean * (((length(PrC_df$sim_time)-1) - PrC_df$sim_time[1]) ^ 2)  * s1 / (sig2 * s2 * N ^ 2)
  #w_mean *  ((length(PrC_df$sim_time)-1 - PrC_df$sim_time[1])^2)  * s1 / (sig2 *s2)
  tibble::tibble(von_neumann_time_invariant = ne)
}
#x7 <- von_neumann_time_invariant_func(PrC_df)


#' acf_length_func
#' Calculates the autocorrelation function where its value is smaller than  e^−1
##### Autocorrelation length
acf_length_func <- function(PrC_df) {
  lag = 0
  #print(lag)
  k = NA
  #print(k)
  # ac = acf(PrC_df$PrC, lag.max = lag)
  # ac_lags <- ac[[1]]
  # k <- which(ac_lags < exp(-1))[1]-1 #acf function indexes from 0 so don't forget the -1 on the index!
  #k <- ac[[1]][2:length(ac[[1]])][which(ac[[1]] > exp(-1))[1]]
  #print(k)
  while (is.na(k)) {
    lag = lag + 100
    # print(lag)
    ac = acf(PrC_df$PrC, lag.max = lag, plot = F)
    #print(ac[[1]])
    ac_lags <- ac[[1]]
    k <-  which(ac_lags < exp(-1))[1] - 1 #acf function indexes from 0 so don't forget the -1 on the index!
    #k <- ac[[1]][2:length(ac[[1]])][which(ac[[1]] > exp(-1))[1]]
    k
    #print(k)
  }
  tibble::tibble(lag_k = k)
}


#' median_brp_func
# R version:
median_BRP_func <- function(PrC_df) {
  med <- median(PrC_df$PrC)
  amp <- (max(PrC_df$PrC) - min(PrC_df$PrC)) / 10
  #count_above <- PrC_df$PrC > med + amp
  count_below <- PrC_df$PrC < med + amp
  if (any(count_below == T)) {
  count <- table(count_below)[["TRUE"]] / length(PrC_df$PrC)
  tibble::tibble(median_brp = count)
  } else {
    tibble::tibble(median_brp = 0)
    
  }
}


#' beyond_std_func
##### Beyond 1 SD
# Percentage of points beyond one df from mean. Original uses weighted mean by photometric error
beyond_std_func <- function(PrC_df, sds = 1) {
  mu <- mean(PrC_df$PrC)
  std <- sd(PrC_df$PrC) * sds
  count_above <- PrC_df$PrC > mu + std
  #count_below <- PrC_df$PrC < med + amp
  if (any(count_above == T)) {
    percent_greater_than_sd <- table(count_above)[["TRUE"]] / length(PrC_df$PrC)
    tibble::tibble(beyond_sd = percent_greater_than_sd)
  } else {
    tibble::tibble(beyond_sd = 0)
  }
}

#Fraction of increasing and decreasing first differences
# altered to total fraction rather than lase 30 points

frac_func <- function(PrC_df){
  frac <- table(diff(PrC_df$PrC) > 0)
  if(length(names(frac)) == 1) { frac[["TRUE"]] <- 0}
  frac_inc <- frac[["TRUE"]] / length(PrC_df$PrC)
  frac_dec <- frac[["FALSE"]] / length(PrC_df$PrC)
  (frac[["TRUE"]] - frac[["FALSE"]]) / length(PrC_df$PrC)
  frac_ratio <- frac_dec / frac_inc
  tibble::tibble(frac_inc = frac_inc,
                 frac_dec = frac_dec,
                 frac_ratio = frac_ratio)
}


#' small_kurtosis_func
#' Calculates the kurtosis for small sample sizes
##### Small kurtosis. Kurtosis calculation for small samples. Different from the kurtosis() function from moments package used in summary statistics func
small_kurtosis_func <- function(PrC_df) {
  n <- length(PrC_df$PrC)
  mean <- mean(PrC_df$PrC)
  std <- sd(PrC_df$PrC)
  S = sum(((PrC_df$PrC - mean) / std) ** 4)
  c1 = (n * (n + 1)) / ((n - 1) * (n - 2) * (n - 3))
  c2 = (3 * (n - 1) ** 2) / ((n - 2) * (n - 3))
  result <- c1 * S - c2
  tibble::tibble(small_kurt = result)
}

#' percentile_ratio_mid_20
#' Calculates the mid 20 percentile ratio: percentile40,60 / percentileF5,95
##### Flux percentile ratios:
### mid 20
percentile_ratio_mid_20 <- function(PrC_df) {
  f_60 <- quantile(PrC_df$PrC, .60)[["60%"]]
  f_40 <- quantile(PrC_df$PrC, .40)[["40%"]]
  f_05 <- quantile(PrC_df$PrC, .05)[["5%"]]
  f_95 <- quantile(PrC_df$PrC, .95)[["95%"]]

  f_40_60 <- f_60 - f_40
  f_5_95 <- f_95 - f_05
  f_mid_20 <- f_40_60 / f_5_95
  tibble::tibble(f_mid_20 = f_mid_20)
}

#' percentile_ratio_mid_35
### mid 35:
percentile_ratio_mid_35 <- function(PrC_df) {
  f_325 <- quantile(PrC_df$PrC, .325)[["32.5%"]]
  f_675 <- quantile(PrC_df$PrC, .675)[["67.5%"]]
  f_05 <- quantile(PrC_df$PrC, .05)[["5%"]]
  f_95 <- quantile(PrC_df$PrC, .95)[["95%"]]

  f_325_675 <- f_675 - f_325
  f_5_95 <- f_95 - f_05
  f_mid_35 <- f_325_675 / f_5_95
  tibble::tibble(f_mid_35 = f_mid_35)
}

#' percentil_ratio_mid_50
### mid 50:
percentile_ratio_mid_50 <- function(PrC_df) {
  f_25 <- quantile(PrC_df$PrC, .25)[["25%"]]
  f_75 <- quantile(PrC_df$PrC, .75)[["75%"]]
  f_05 <- quantile(PrC_df$PrC, .05)[["5%"]]
  f_95 <- quantile(PrC_df$PrC, .95)[["95%"]]

  f_25_75 <- f_75 - f_25
  f_5_95 <- f_95 - f_05
  f_mid_50 <- f_25_75 / f_5_95
  tibble::tibble(f_mid_50 = f_mid_50)
}
#f_mid_50 <- percentile_ratio_mid_50(PrC_df)


#' percentil_ratio_mid_65
#' Calculates the mid 65 percentile ratio: percentile17.5,82.5 / percentileF5,95

### mid 65:
percentile_ratio_mid_65 <- function(PrC_df) {
  f_175 <- quantile(PrC_df$PrC, .175)[["17.5%"]]
  f_825 <- quantile(PrC_df$PrC, .825)[["82.5%"]]
  f_05 <- quantile(PrC_df$PrC, .05)[["5%"]]
  f_95 <- quantile(PrC_df$PrC, .95)[["95%"]]

  f_175_825 <- f_825 - f_175
  f_5_95 <- f_95 - f_05
  f_mid_65 <- f_175_825 / f_5_95
  tibble::tibble(f_mid_65 = f_mid_65)
}

#' percentil_ratio_mid_80
#' Calculates the mid 80 percentile ratio: percentile10,90 / percentileF5,95
### mid 80:
percentile_ratio_mid_80 <- function(PrC_df) {
  f_10 <- quantile(PrC_df$PrC, .10)[["10%"]]
  f_90 <- quantile(PrC_df$PrC, .90)[["90%"]]
  f_05 <- quantile(PrC_df$PrC, .05)[["5%"]]
  f_95 <- quantile(PrC_df$PrC, .95)[["95%"]]

  f_10_90 <- f_90 - f_10
  f_5_95 <- f_95 - f_05
  f_mid_80 <- f_10_90 / f_5_95
  tibble::tibble(f_mid_80 = f_mid_80)
}

#' percent_diff_percentile
#' Calculates the difference between the 95th and 5th percentile over the median
### percent difference flux percentile
percent_diff_percentile <- function(PrC_df) {
  f_05 <- quantile(PrC_df$PrC, .05)[["5%"]]
  f_95 <- quantile(PrC_df$PrC, .95)[["95%"]]
  f_5_95 <- f_95 - f_05

  percent_diff <- f_5_95 / median(PrC_df$PrC)
  tibble::tibble(percent_diff = percent_diff)
}
#percent_diff <- percent_diff_percentile(PrC_df)

#' Q3-1
#' Calculates the difference  between the third quartile, Q3, and the first quartile, Q1
##### Q3−1
# Q3−1 is the difference between the third quartile, Q3, and the first quartile, Q1, of a raw light curve.
# Q1 is a split between the lowest 25% and the highest 75% of data.
# Q3 is a split between the lowest 75% and the highest 25% of data.
q31_func <- function(PrC_df) {
  q31 <- quantile(PrC_df$PrC, .75)[["75%"]] - quantile(PrC_df$PrC, .25)[["25%"]]
  tibble::tibble(q31 = q31)
}

#' metrics_function
#'
#' Wrapper for all the metrics to calculate each one and return a single row tibble

prc_metrics_function <- function(PrC_df, stds = 1, lags = 10) {
  tib <- dplyr::bind_cols(
    summary_stats <- summary_stats_func(PrC_df),
    slope_rate <- slope_rates_func(PrC_df),
    changepoints <- changepoint_func(PrC_df),
    mag_change <- magnitude_change_func(PrC_df, lags = lags),
    rcs <- rcs_func(PrC_df),
    vi_vn <- von_neumann_func(PrC_df),
    vi_time_inv <- von_neumann_time_invariant_func(PrC_df),
    acf_length <- acf_length_func(PrC_df),
    med_brp <- median_BRP_func(PrC_df),
    beyond_std <- beyond_std_func(PrC_df, sds = stds),
    fracs <- frac_func(PrC_df),
    small_kurt <- small_kurtosis_func(PrC_df),
    percentile_ratio_mid_20 <- percentile_ratio_mid_20(PrC_df),
    percentile_ratio_mid_35 <- percentile_ratio_mid_35(PrC_df),
    percentile_ratio_mid_50 <- percentile_ratio_mid_50(PrC_df),
    percentile_ratio_mid_65 <- percentile_ratio_mid_65(PrC_df),
    percentile_ratio_mid_80 <- percentile_ratio_mid_80(PrC_df),
    percent_diff_percentile <- percent_diff_percentile(PrC_df),
    q31 <- q31_func(PrC_df)
  )
  tib
}
