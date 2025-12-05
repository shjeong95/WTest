simulation_mean_unbalanced <- function(arg1, arg2, arg3, arg4, arg5, arg6){
 
 m <- 101
 u <- seq(0, 1, length = m)
 N <- arg3
 subject_n <- N / (1 + arg5)
 subject_m <- N - subject_n
 
 beta_ls_raw <- list()
 beta_ls_raw[[1]] <- 8 * (u - 0.5)^2 # beta1
 beta_ls_raw[[2]] <- cos(2 * pi * u) # beta2
 beta_ls_raw[[3]] <- 2 * sin(3 * pi * u) # beta3
 beta_ls <- beta_ls_raw %>% {list(.[[arg1]], .[[arg2]])}
 beta_grid <- u
 
 # coef + err gen
 
 C <- 1
 Z_ls <- Z_true_ls <- list()
 
 for (i in 1:length(beta_ls)){
  n <- ifelse(i == 1, subject_n, subject_m)
  tmp <- matrix(NA, nrow = n, ncol = length(u))
  for (ii in 1:n){
   tmp[ii, ] <- (beta_ls[[i]] + rnorm(n = length(u), mean = 0, sd = arg6))
  }
  Z_ls[[i]] <- tmp
  
  Z_true_ls[[i]] <- beta_ls[[i]]
 }
 Z_grid <- u
 
 # coef2quantile 
 
 Q_ls <- Q_true_ls <- list()
 
 for (i in 1:length(beta_ls)){
  n <- ifelse(i == 1, subject_n, subject_m)
  tmp <- matrix(NA, nrow = n, ncol = length(u))
  for (ii in 1:n){
   alpha_i <- trapzRcpp(u, exp(Z_ls[[i]][ii, ]))
   for (iii in 1:length(u)){
    tmp[ii, iii] <- trapzRcpp(u[1:iii], exp(Z_ls[[i]][ii, ])[1:iii]) / alpha_i
   }
  }
  Q_ls[[i]] <- tmp
  
  alpha_i <- trapzRcpp(u, exp(Z_true_ls[[i]]))
  tmp <- rep(NA, length(u))
  for (iii in 1:length(u)){
   tmp[iii] <- trapzRcpp(u[1:iii], exp(Z_true_ls[[i]])[1:iii]) / alpha_i
  }
  Q_true_ls[[i]] <- tmp
 }
 Q_grid <- u
 
 # subj spec sample gen
 
 subject_specific_sample_ls <- subject_specific_sample_true_ls <- list(ls_1 = list(), ls_2 = list())
 subject_specific_sample_size <- arg4
 for (i in 1:length(beta_ls)){
  n <- ifelse(i == 1, subject_n, subject_m)
  for (ii in 1:n){
   subject_specific_sample_ls[[i]][[ii]] <- Q_ls[[i]][ii, sample(1:m, size = subject_specific_sample_size, replace = TRUE)]
  }
  subject_specific_sample_true_ls[[i]][[1]] <- Q_true_ls[[i]]
 }
 
 # sss2dens
 
 density_ls <- list()
 for (i in 1:length(beta_ls)){
  tmp <- density_estimation(subject_specific_sample_ls[[i]], 101, band_choice = "Silverman", kernel = "gaussian")
  density_ls[[i]] <- tmp[[1]] %>% t
 }
 density_grid <- tmp[[2]]
 
 # dnes2quan
 
 quantile_ls <- list()
 for (i in 1:length(beta_ls)){
  quantile_ls[[i]] <- t(apply(t(density_ls[[i]]), 2, function(xx) dens2quantile(dens = xx, dSup = density_grid))) 
 }
 quantile_grid <- seq(0, 1, length.out = length(density_grid))
 
 # cdf oplus
 
 F_plus_ls <- list()
 for (i in 1:length(beta_ls)){
  F_plus_ls[[i]] <- quantile_ls[[i]] %>% apply(2, mean) %>% {approx(x = ., y = quantile_grid, xout = u, yleft = 0, yright = 1)$y}
 }
 F_plus_grid <- u
 
 # tf subj
 transfromed_ls <- list()
 for (i in 1:length(beta_ls)){
  n <- ifelse(i == 1, subject_n, subject_m)
  tmp <- matrix(NA, nrow = n, ncol = length(u))
  for (ii in 1:n){
   tmp[ii, ] <- approx(x = quantile_grid, y = quantile_ls[[i]][ii, ], xout = F_plus_ls[[i]])$y - u
  }
  transfromed_ls[[i]] <- tmp
 }
 
 theta <-  subject_n / (N)
 Sigma <- (1 - theta) * cov(quantile_ls[[1]]) + theta * cov(quantile_ls[[2]])
 eigen_Sigma <- eigen(Sigma)
 
 A_bar <- quantile_ls[[1]] %>% apply(2, mean) # F_plus_ls[[1]]
 B_bar <- quantile_ls[[2]] %>% apply(2, mean) # F_plus_ls[[2]]
 a <- (A_bar - B_bar) %*% eigen_Sigma$vectors
 tau <- eigen_Sigma$values
 d <- which(tau %>% {cumsum(.) / sum(.)} >= 0.99)[1]
 T_nm1 <- (subject_n * subject_m) / (N) * sum(a[1:d]^2 / tau[1:d])
 p_nm <- 1 - pchisq(T_nm1, df = d)
 
 return(p_nm)
}