source("kbsd.R")
# Load MASS for multivariate normal
library(MASS)
library(RISCA)
library(ggnewscale)
library(fields)
library(mgcv)

##############################
# DATA GENERATION
##############################

# continuous treatment: two bivariate normal distributions
gaussian_data_gen <- function(data_size){
  set.seed(1)
  # Sample size
  n <- data_size
  # Mixing proportion
  pi <- 0.4
  # Component labels
  z <- rbinom(n, 1, pi)
  # Means
  mu1 <- c(0, 0)
  mu2 <- c(3, 3)
  # Covariance matrices
  Sigma1 <- matrix(c(1, 0.25,
                     0.25, 1), nrow = 2)
  
  Sigma2 <- matrix(c(1, -0.15,
                     -0.15, 1), nrow = 2)
  # Generate data
  x <- matrix(NA, n, 2)
  x[z == 0, ] <- mvrnorm(sum(z == 0), mu = mu1, Sigma = Sigma1)
  x[z == 1, ] <- mvrnorm(sum(z == 1), mu = mu2, Sigma = Sigma2)
  # Convert to data frame
  data.frame(
    x1 = x[,1],
    x2 = x[,2],
    x3 = z
  )
}
df_big <- gaussian_data_gen(250)
df_small <- gaussian_data_gen(25)

# binary treatment: same as before, but the centers are closer together
binary_data_gen <- function(data_size){
  # simulation data
  set.seed(1)
  # Sample size
  n_bin <- data_size
  # Mixing proportion
  pi_bin <- 0.4
  # Component labels
  z_bin <- rbinom(n_bin, 1, pi_bin)
  # Means
  mu1_bin <- c(0, 0)
  mu2_bin <- c(1, 1)
  # Covariance matrices
  Sigma1_bin <- matrix(c(1, 0.25,
                         0.25, 1), nrow = 2)
  
  Sigma2_bin <- matrix(c(1, -0.15,
                         -0.15, 1), nrow = 2)
  # Generate data
  x_bin <- matrix(NA, n_bin, 2)
  x_bin[z_bin == 0, ] <- mvrnorm(sum(z_bin == 0), mu = mu1_bin, Sigma = Sigma1_bin)
  x_bin[z_bin == 1, ] <- mvrnorm(sum(z_bin == 1), mu = mu2_bin, Sigma = Sigma2_bin)
  # Convert to data frame
  data.frame(
    x1 = x_bin[,1],
    x2 = x_bin[,2],
    x3 = z_bin
  )
}
df_bin_small <- binary_data_gen(25)
df_bin_big <- binary_data_gen(250)


##############################
# PLOTTING FUNCTION
##############################

# a function to plot and save data with a given function heatmap
plot_func <- function(data, func, filename, legend=FALSE, binary=FALSE, kbsd=TRUE, contour=FALSE){
  # create grid over observed range
  x1_seq <- seq(min(data$x1)-1, max(data$x1)+1, length.out = 250)
  x2_seq <- seq(min(data$x2)-1, max(data$x2)+1, length.out = 250)
  grid <- expand.grid(x1 = x1_seq,
                      x2 = x2_seq)
  # calculate the function on the grid
  if (binary && kbsd){
    grid$bin1 <- mapply(func, grid$x1, grid$x2, 1)
    grid$bin0 <- mapply(func, grid$x1, grid$x2, 0)
  }else{
    grid$z <- mapply(func, grid$x1, grid$x2)
  }
  # plot the background gradient(s)
  if (binary && kbsd){
    print(paste("Max green: ", max(grid$bin0)))
    print(paste("Max blue: ", max(grid$bin1)))
    if (contour){
      plot <- ggplot() +
        geom_contour(
          data = grid,
          aes(x = x1, y = x2, z = bin1),
          color = "steelblue",
          bins = 10
        ) +
        geom_contour(
          data = grid,
          aes(x = x1, y = x2, z = bin0),
          color = "darkseagreen",
          bins = 10
        )
    } else {
      plot <- ggplot() +
        geom_raster(
          data = grid,
          aes(x = x1, y = x2, fill = bin1),
          alpha = 0.8
        ) +
        scale_fill_gradient(low = "black", high = "steelblue", transform = "pseudo_log", name = "A=1",
                            guide = if (legend) guide_colorbar(barheight = 10) else "none") +
        new_scale_fill() +
        geom_raster(
          data = grid,
          aes(x = x1, y = x2, fill = bin0),
          alpha = 0.5
        ) +
        scale_fill_gradient(low = "black", high = "darkseagreen", transform = "pseudo_log", name = "A=0",
                            guide = if (legend) guide_colorbar(barheight = 10) else "none")
    }
  }else{
    print(paste("Max: ", max(grid$z)))
    plot <- ggplot() +
      geom_raster(
        data = grid,
        aes(x = x1, y = x2, fill = z),
        #interpolate = TRUE,
        alpha = 0.5
      )  +
      scale_fill_gradient(
        low = "black",
        high = "white",
        transform = "pseudo_log",
        guide = if (legend) guide_colorbar(barheight = 10) else "none")
  }
  # plot the data points
  if (binary){
    plot <- plot +
      geom_point(data = data,
                 aes(x = x1, y = x2, color = factor(x3), shape = factor(x3)),
                 #size = 2,
                 show.legend = FALSE) + #maybe add legend later, just position and title need to be changed
      scale_color_manual(values = c("darkgreen", "darkblue")) +
      scale_shape_manual(values = c(16, 17)) +
      labs(x = "confounder 1", y = "confounder 2")
  } else {
    plot <- plot +
      geom_point(data = data,
                 aes(x = x1, y = x2),
                 #size = 2,
                 show.legend = FALSE) +
      labs(x = "confounder", y = "treatment")
  } 
  # plot aesthetics
  plot <- plot + coord_equal() + theme_minimal() + theme(
    axis.title = element_text(size = 12),  # axis labels
    axis.text = element_text(size = 11)    # tick labels
  ) + 
    coord_cartesian(xlim = c(min(data$x1)-1, max(data$x1)+1),
                    ylim = c(min(data$x2)-1, max(data$x2)+1)) +
    scale_x_continuous(expand = c(0,0)) +
    scale_y_continuous(expand = c(0,0))
  # save and return the plot
  ggsave(filename=filename, plot=plot, width = 4, height = 4)
  plot
}

# data plots
aesthetics_save <- function(plot, data, filename){
  x1_seq <- seq(min(data$x1)-1, max(data$x1)+1, length.out = 250)
  x2_seq <- seq(min(data$x2)-1, max(data$x2)+1, length.out = 250)
  plot <- plot + coord_equal() + theme_minimal() + theme(
    axis.title = element_text(size = 12),  # axis labels
    axis.text = element_text(size = 11)    # tick labels
  ) + 
    coord_cartesian(xlim = c(min(data$x1)-1, max(data$x1)+1),
                    ylim = c(min(data$x2)-1, max(data$x2)+1)) +
    scale_x_continuous(expand = c(0,0)) +
    scale_y_continuous(expand = c(0,0))
  ggsave(filename=filename, plot=plot, width = 4, height = 4)
  plot
} 

# cont small    
plot <- ggplot() +
        geom_point(data = df_small,
                   aes(x = x1, y = x2),
                   #size = 2,
                   show.legend = FALSE) +
          labs(x = "confounder", y = "treatment")
aesthetics_save(plot, df_small, "plots/data_cont_small.pdf")


# cont big
plot <- ggplot() +
  geom_point(data = df_big,
             aes(x = x1, y = x2),
             #size = 2,
             show.legend = FALSE) +
  labs(x = "confounder", y = "treatment")
aesthetics_save(plot, df_big, "plots/data_cont_big.pdf")


# bin small
plot <- ggplot() +
        geom_point(data = df_bin_small,
                   aes(x = x1, y = x2, color = factor(x3), shape = factor(x3)),
                   #size = 2,
                   show.legend = FALSE) + #maybe add legend later, just position and title need to be changed
        scale_color_manual(values = c("darkgreen", "darkblue")) +
        scale_shape_manual(values = c(16, 17)) +
        labs(x = "confounder 1", y = "confounder 2")
aesthetics_save(plot, df_bin_small, "plots/data_bin_small.pdf")



# bin big
plot <- ggplot() +
  geom_point(data = df_bin_big,
             aes(x = x1, y = x2, color = factor(x3), shape = factor(x3)),
             #size = 2,
             show.legend = FALSE) + #maybe add legend later, just position and title need to be changed
  scale_color_manual(values = c("darkgreen", "darkblue")) +
  scale_shape_manual(values = c(16, 17)) +
  labs(x = "confounder 1", y = "confounder 2")
aesthetics_save(plot, df_bin_big, "plots/data_bin_big.pdf")




##################################
# (GENERALIZED) PROPENSITY SCORE
##################################

# calculate the kernel densities
lims_kde <- c(c(-20,20),c(-20,20))

cat0_small <- mean(df_bin_small$x3 == 0)
cat1_small <- mean(df_bin_small$x3 == 1)
cat0_big <- mean(df_bin_big$x3 == 0)
cat1_big <- mean(df_bin_big$x3 == 1)

kde_df_small <- kde2d(df_small$x1, df_small$x2, n = 1000, lims = lims_kde)
kde_df_big   <- kde2d(df_big$x1, df_big$x2, n = 1000, lims = lims_kde)

kde_df_bin_small_0 <- kde2d(df_bin_small[df_bin_small$x3==0,]$x1, df_bin_small[df_bin_small$x3==0,]$x2, n = 1000, lims = lims_kde)
kde_df_bin_small_0$z <- kde_df_bin_small_0$z * cat0_small # I could normalize like this, not sure if I should
kde_df_bin_small_1 <- kde2d(df_bin_small[df_bin_small$x3==1,]$x1, df_bin_small[df_bin_small$x3==1,]$x2, n = 1000, lims = lims_kde)
kde_df_bin_small_1$z <- kde_df_bin_small_1$z * cat1_small
kde_df_bin_big_0   <- kde2d(df_bin_big[df_bin_big$x3==0,]$x1, df_bin_big[df_bin_big$x3==0,]$x2, n = 1000, lims = lims_kde)
kde_df_bin_big_0$z <- kde_df_bin_big_0$z * cat0_big
kde_df_bin_big_1   <- kde2d(df_bin_big[df_bin_big$x3==1,]$x1, df_bin_big[df_bin_big$x3==1,]$x2, n = 1000, lims = lims_kde)
kde_df_bin_big_1$z <- kde_df_bin_big_1$z * cat1_big

# find thresholds based on Bao and Schomaker (2026)

get_threshold <- function(kde, prob = 0.95) {
  
  dx <- diff(kde$x)[1]
  dy <- diff(kde$y)[1]
  
  z <- as.vector(kde$z)
  mass <- z * dx * dy
  
  # Normalize in case the finite grid does not integrate exactly to 1
  mass <- mass / sum(mass)
  
  # Sort by density, from highest to lowest
  ord <- order(z, decreasing = TRUE)
  
  # Cumulative mass
  cum_mass <- cumsum(mass[ord])
  
  # Density cutoff containing the desired probability mass
  z[ord][which(cum_mass >= prob)[1]]
}

thresh_small <- get_threshold(kde_df_small)
thresh_big <- get_threshold(kde_df_big)

thresh_bin_small_0 <- get_threshold(kde_df_bin_small_0)
thresh_bin_small_1 <- get_threshold(kde_df_bin_small_1)
thresh_bin_small <- thresh_bin_small_0/2 + thresh_bin_small_1/2

thresh_bin_big_0 <- get_threshold(kde_df_bin_big_0)
thresh_bin_big_1 <- get_threshold(kde_df_bin_big_1)
thresh_bin_big <- thresh_bin_big_0/2 + thresh_bin_big_1/2

# Gruber bound for binary data 5/(\sqrt{n}\ln n/5)

gruber_25  <- 5/(sqrt(25)*log(25/5))
gruber_250 <- 5/(sqrt(250)*log(250/5))

#thresh_bin_small <- gruber_25 
#thresh_bin_big <- gruber_250
# yeah doesn't really make sense


density_fun_cont <- function(point, kde) {
  interp.surface(list(x = kde$x, y = kde$y, z = kde$z), point)
}

density_fun_bin <- function(point, bin, kde0, kde1) {
  if(bin==0){
    return(interp.surface(list(x = kde0$x, y = kde0$y, z = kde0$z), point))
  }else{
    return(interp.surface(list(x = kde1$x, y = kde1$y, z = kde1$z), point))
  }
}

# TARGET
# gps plot continuous data
plot_func(data = df_small, 
          func =  function(x,y) if(density_fun_cont(cbind(x,y), kde_df_small)>thresh_small) 1 else 0, 
          filename = "plots/gps_target_cont_small.pdf", 
          legend=FALSE, binary=FALSE, kbsd=FALSE)
plot_func(data = df_big, 
          func =  function(x,y) if(density_fun_cont(cbind(x,y), kde_df_big)>thresh_big) 1 else 0, 
          filename = "plots/gps_target_cont_big.pdf", 
          legend=FALSE, binary=FALSE, kbsd=FALSE)

# gps plot binary data
plot_func(data = df_bin_small, 
          func =  function(x,y,bin) if(density_fun_bin(cbind(x,y), bin, kde_df_bin_small_0, kde_df_bin_small_1)>thresh_bin_small) 1 else 0, 
          filename = "plots/gps_target_bin_small.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE)
plot_func(data = df_bin_big, 
          func =  function(x,y,bin) if(density_fun_bin(cbind(x,y), bin, kde_df_bin_big_0, kde_df_bin_big_1)>thresh_bin_big) 1 else 0, 
          filename = "plots/gps_target_bin_big.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE)

# ESTIMATION
# gps plot continuous data
plot_func(data = df_small, 
          func =  function(x,y) density_fun_cont(cbind(x,y), kde_df_small), 
          filename = "plots/gps_estimation_cont_small.pdf", 
          legend=FALSE, binary=FALSE, kbsd=FALSE)
plot_func(data = df_big, 
          func =  function(x,y) density_fun_cont(cbind(x,y), kde_df_big), 
          filename = "plots/gps_estimation_cont_big.pdf", 
          legend=FALSE, binary=FALSE, kbsd=FALSE)

# gps plot binary data
plot_func(data = df_bin_small, 
          func =  function(x,y,bin) density_fun_bin(cbind(x,y), bin, kde_df_bin_small_0, kde_df_bin_small_1), 
          filename = "plots/gps_estimation_bin_small.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE)
plot_func(data = df_bin_big, 
          func =  function(x,y,bin) density_fun_bin(cbind(x,y), bin, kde_df_bin_big_0, kde_df_bin_big_1), 
          filename = "plots/gps_estimation_bin_big.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE)
# contour variant
plot_func(data = df_bin_small, 
          func =  function(x,y,bin) density_fun_bin(cbind(x,y), bin, kde_df_bin_small_0, kde_df_bin_small_1), 
          filename = "plots/gps_estimation_bin_small_contour.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE, contour=TRUE)
plot_func(data = df_bin_big, 
          func =  function(x,y,bin) density_fun_bin(cbind(x,y), bin, kde_df_bin_big_0, kde_df_bin_big_1), 
          filename = "plots/gps_estimation_bin_big_contour.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE, contour=TRUE)



##############################
# PORT
##############################



# target issue port
#small
port(group="x3", cov.quanti=c("x1", "x2"), cov.quali = NULL, data=df_bin_small, 
     # alpha and beta are swapped and the documentation is wrong, I will file a bug report
     alpha=0.0001, beta=0.2, gamma=2,
     minsplit = 2, minbucket=5, maxdepth=20) 

#translate to function
port_f_target_small <- function(x1, x2){
  result <- 0
  # if (x1 > -1.409 && x1 < 0.0817) {
  #   result <- result - 1
  # }
  if (x1 > 0.8118 + 0.03) {
    result <- result - 1
  }
  if (x2 < -0.2979 ) {
    result <- result - 1
  }
  if (x1 < 0.8118 && x1 > 0.153) {
    result <- result - 1
  }
  if (x2 > 1.254) {
    result <- result - 1
  } 
  return(result)
}
# port
plot_func(data = df_bin_small, 
          func = port_f_target_small, 
          filename = "plots/port_target_bin_small.pdf", 
          legend=FALSE, binary=TRUE, kbsd=FALSE)
#big
port(group="x3", cov.quanti=c("x1", "x2"), cov.quali = NULL, data=df_bin_big, 
     # alpha and beta are swapped and the documentation is wrong, I will file a bug report
     alpha=0.0001, beta=0.05, gamma=2,
     minsplit = 2, minbucket=5, maxdepth=20) 
#translate to function
port_f_target_big <- function(x1,x2){
  result <- 0
  if (x2 > -0.8003 && x2 < -0.4075) {
    result <- result - 1
  } 
  if (x1 > -1.804 && x1 < -0.7477) {
    result <- result - 1
  } 
  if (x1 > 2.084) {
    result <- result - 1
  }
  return(result)
}
# port
plot_func(data = df_bin_big, 
          func = port_f_target_big, 
          filename = "plots/port_target_bin_big.pdf", 
          legend=FALSE, binary=TRUE, kbsd=FALSE)


# estimation issue port
#small
port(group="x3", cov.quanti=c("x1", "x2"), cov.quali = NULL, data=df_bin_small,
     # alpha and beta are swapped and the documentation is wrong, I will file a bug report
     alpha=0.05, beta=0.2, gamma=2,
     minsplit = 2, minbucket=5, maxdepth=20) 
#translate to function
port_f_estimation_small <- function(x1, x2){
  result <- 0
  # if (x1 > -1.409 && x1 < 0.0817) {
  #   result <- result - 1
  # }
  if (x1 > 0.8118 + 0.03) {
    result <- result - 1
  }
  if (x2 < -0.2979 ) {
    result <- result - 1
  }
  if (x1 < 0.8118 && x1 > 0.153) {
    result <- result - 1
  }
  if (x2 > 1.254) {
    result <- result - 1
  } 
  return(result)
}
# port
plot_func(data = df_bin_small, 
          func = port_f_estimation_small, 
          filename = "plots/port_estimation_bin_small.pdf", 
          legend=FALSE, binary=TRUE, kbsd=FALSE)
#big
port(group="x3", cov.quanti=c("x1", "x2"), cov.quali = NULL, data=df_bin_big,
     # alpha and beta are swapped and the documentation is wrong, I will file a bug report
     alpha=0.05, beta=0.05, gamma=2,
     minsplit = 2, minbucket=5, maxdepth=20) 
#translate to function
port_f_estimation_big <- function(x1,x2){
  result <- 0
  if (x1 > -1.804 && x1 < -0.5695) {
    result <- result - 1
  } 
  if (x1 > 1.923) {
    result <- result - 1
  }
  if (x2 > -0.8003 && x2 < -0.4075) {
    result <- result - 1
  } 
  return(result)
}
# port
plot_func(data = df_bin_big, 
          func = port_f_estimation_big, 
          filename = "plots/port_estimation_bin_big.pdf", 
          legend=FALSE, binary=TRUE, kbsd=FALSE)

#########################
# HAT VALUE DIAGNOSTIC
#########################

# function to calculate hat values
func_hat_value <- function(x_new, X){
  t(x_new) %*% solve(t(X) %*% X) %*% x_new
}
# hat value plot continuous data
plot_func(data = df_small, 
          func =  function(x,y) 1/func_hat_value(c(1,x,y), cbind(1, as.matrix(df_small[,1:2]))), 
          filename = "plots/hat_val_cont_small.pdf", 
          legend=FALSE, binary=FALSE, kbsd=FALSE)
plot_func(data = df_big, 
          func =  function(x,y) 1/func_hat_value(c(1,x,y), cbind(1, as.matrix(df_big[,1:2]))), 
          filename = "plots/hat_val_cont_big.pdf", 
          legend=FALSE, binary=FALSE, kbsd=FALSE)

# hat value plot binary data
plot_func(data = df_bin_small, 
          func =  function(x,y,bin) 1/func_hat_value(c(1,x,y,bin), cbind(1, as.matrix(df_bin_small))), 
          filename = "plots/hat_val_bin_small.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE)
plot_func(data = df_bin_big, 
          func =  function(x,y,bin) 1/func_hat_value(c(1,x,y,bin), cbind(1, as.matrix(df_bin_big))), 
          filename = "plots/hat_val_bin_big.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE)
#contour variant
plot_func(data = df_bin_small, 
          func =  function(x,y,bin) 1/func_hat_value(c(1,x,y,bin), cbind(1, as.matrix(df_bin_small))), 
          filename = "plots/hat_val_bin_small_contour.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE, contour=TRUE)
plot_func(data = df_bin_big, 
          func =  function(x,y,bin) 1/func_hat_value(c(1,x,y,bin), cbind(1, as.matrix(df_bin_big))), 
          filename = "plots/hat_val_bin_big_contour.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE, contour=TRUE)



#########################
# KBSD
#########################

### with 0.5

# continuous data

# target issue kbsd
plot_func(data = df_small,
          func = function(x,y) min(1, singlediagnostic(df_small, c(x1=x,x2=y), disthalf_vec=c(x1=0.5,x2=0.5), kernel=uniform.kernel)),
          filename = "plots/kbsd_target_cont_small.pdf",
          legend=FALSE)
plot_func(data = df_big,
          func = function(x,y) min(1, singlediagnostic(df_big, c(x1=x,x2=y), disthalf_vec=c(x1=0.5,x2=0.5), kernel=uniform.kernel)),
          filename = "plots/kbsd_target_cont_big.pdf",
          legend=FALSE)

# estimation issue kbsd
plot_func(data = df_small,
          func = function(x,y) singlediagnostic(df_small, c(x1=x,x2=y), disthalf_vec=c(x1=0.5*sd(df_small$x1),x2=0.5*0.5*sd(df_small$x2)), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_cont_small.pdf",
          legend=FALSE)
plot_func(data = df_big,
          func = function(x,y) singlediagnostic(df_big, c(x1=x,x2=y), disthalf_vec=c(x1=0.5*sd(df_big$x1),x2=0.5*0.5*sd(df_big$x2)), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_cont_big.pdf",
          legend=FALSE)

# binary data

# target issue kbsd
plot_func(data = df_bin_small,
          func = function(x,y,bin) min(1, singlediagnostic(df_bin_small, c(x1=x,x2=y,x3=bin), disthalf_vec=c(x1=0.5,x2=0.5,x3=0.0001), kernel=uniform.kernel)),
          filename = "plots/kbsd_target_bin_small.pdf",
          legend=FALSE, binary=TRUE)
plot_func(data = df_bin_big,
          func = function(x,y,bin) min(1, singlediagnostic(df_bin_big, c(x1=x,x2=y,x3=bin), disthalf_vec=c(x1=0.5,x2=0.5,x3=0.0001), kernel=uniform.kernel)),
          filename = "plots/kbsd_target_bin_big.pdf",
          legend=FALSE, binary=TRUE)

# estimation issue kbsd
plot_func(data = df_bin_small,
          func = function(x,y,bin) singlediagnostic(df_bin_small, c(x1=x,x2=y,x3=bin), disthalf_vec=c(x1=0.5*sd(df_small$x1),x2=0.5*sd(df_small$x2),x3=0.0001), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_bin_small.pdf",
          legend=FALSE, binary=TRUE)
plot_func(data = df_bin_big,
          func = function(x,y,bin) singlediagnostic(df_bin_big, c(x1=x,x2=y,x3=bin), disthalf_vec=c(x1=0.5*sd(df_big$x1),x2=0.5*sd(df_big$x2),x3=0.0001), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_bin_big.pdf",
          legend=FALSE, binary=TRUE)
# contour variant
plot_func(data = df_bin_small,
          func = function(x,y,bin) singlediagnostic(df_bin_small, c(x1=x,x2=y,x3=bin), disthalf_vec=c(x1=0.5*sd(df_small$x1),x2=0.5*sd(df_small$x2),x3=0.0001), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_bin_small_contour.pdf",
          legend=FALSE, binary=TRUE, contour=TRUE)
plot_func(data = df_bin_big,
          func = function(x,y,bin) singlediagnostic(df_bin_big, c(x1=x,x2=y,x3=bin), disthalf_vec=c(x1=0.5*sd(df_big$x1),x2=0.5*sd(df_big$x2),x3=0.0001), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_bin_big_contour.pdf",
          legend=FALSE, binary=TRUE, contour=TRUE)



###### Estimation Issue with rule of thumb normal case

# recommended rules of thumb
#stdev for covariates
#half stdev for treatment
sd_small1 <- sd(df_small$x1)
sd_small2 <- sd(df_small$x2)

sd_big1 <- sd(df_big$x1)
sd_big2 <- sd(df_big$x2)

# continuous data
plot_func(data = df_small,
          func = function(x,y) singlediagnostic(df_small, c(x1=x,x2=y), disthalf_vec=c(x1=sd_small1,x2=0.5*sd_small2), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_cont_small_nc.pdf",
          legend=FALSE)
plot_func(data = df_big,
          func = function(x,y) singlediagnostic(df_big, c(x1=x,x2=y), disthalf_vec=c(x1=sd_big1,x2=0.5*sd_big2), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_cont_big_nc.pdf",
          legend=FALSE)

# binary data
plot_func(data = df_bin_small,
          func = function(x,y,bin) singlediagnostic(df_bin_small, c(x1=x,x2=y,x3=bin), disthalf_vec=c(x1=sd_small1,x2=sd_small2,x3=0.0001), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_bin_small_nc.pdf",
          legend=FALSE, binary=TRUE)
plot_func(data = df_bin_big,
          func = function(x,y,bin) singlediagnostic(df_bin_big, c(x1=x,x2=y,x3=bin), disthalf_vec=c(x1=sd_big1,x2=sd_big2,x3=0.0001), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_bin_big_nc.pdf",
          legend=FALSE, binary=TRUE)
# contour variant
plot_func(data = df_bin_small,
          func = function(x,y,bin) singlediagnostic(df_bin_small, c(x1=x,x2=y,x3=bin), disthalf_vec=c(x1=sd_small1,x2=sd_small2,x3=0.0001), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_bin_small_contour_nc.pdf",
          legend=FALSE, binary=TRUE, contour=TRUE)
plot_func(data = df_bin_big,
          func = function(x,y,bin) singlediagnostic(df_bin_big, c(x1=x,x2=y,x3=bin), disthalf_vec=c(x1=sd_big1,x2=sd_big2,x3=0.0001), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_bin_big_contour_nc.pdf",
          legend=FALSE, binary=TRUE, contour=TRUE)

###### Estimation Issue with rule of thumb worst case

# recommended rules of thumb
# half stdev for covariates
# quarter stdev for treatment
sd_small1 <- sd(df_small$x1)
sd_small2 <- sd(df_small$x2)

sd_big1 <- sd(df_big$x1)
sd_big2 <- sd(df_big$x2)

# continuous data
plot_func(data = df_small,
          func = function(x,y) singlediagnostic(df_small, c(x1=x,x2=y), disthalf_vec=c(x1=0.5*sd_small1,x2=0.25*sd_small2), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_cont_small_wc.pdf",
          legend=FALSE)
plot_func(data = df_big,
          func = function(x,y) singlediagnostic(df_big, c(x1=x,x2=y), disthalf_vec=c(x1=0.5*sd_big1,x2=0.25*sd_big2), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_cont_big_wc.pdf",
          legend=FALSE)

# binary data
plot_func(data = df_bin_small,
          func = function(x,y,bin) singlediagnostic(df_bin_small, c(x1=x,x2=y,x3=bin), disthalf_vec=c(x1=0.5*sd_small1,x2=0.5*sd_small2,x3=0.0001), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_bin_small_wc.pdf",
          legend=FALSE, binary=TRUE)
plot_func(data = df_bin_big,
          func = function(x,y,bin) singlediagnostic(df_bin_big, c(x1=x,x2=y,x3=bin), disthalf_vec=c(x1=0.5*sd_big1,x2=0.5*sd_big2,x3=0.0001), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_bin_big_wc.pdf",
          legend=FALSE, binary=TRUE)
# contour variant
plot_func(data = df_bin_small,
          func = function(x,y,bin) singlediagnostic(df_bin_small, c(x1=x,x2=y,x3=bin), disthalf_vec=c(x1=0.5*sd_small1,x2=0.5*sd_small2,x3=0.0001), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_bin_small_contour_wc.pdf",
          legend=FALSE, binary=TRUE, contour=TRUE)
plot_func(data = df_bin_big,
          func = function(x,y,bin) singlediagnostic(df_bin_big, c(x1=x,x2=y,x3=bin), disthalf_vec=c(x1=0.5*sd_big1,x2=0.5*sd_big2,x3=0.0001), kernel=rbf.normal),
          filename = "plots/kbsd_estimation_bin_big_contour_wc.pdf",
          legend=FALSE, binary=TRUE, contour=TRUE)





##################################
# (GENERALIZED) PROPENSITY SCORE, But like actually, not just the joint density
##################################


#####
# HAL
#####

library(sl3)
set.seed(123)

# conditional density function
get_cond_density_hal <- function(data, grid){
  # create task
  train_task <- sl3_Task$new(data = data, covariates = "x1", outcome = "x2")
  # create learner
  density_learner <- Lrnr_haldensify$new(grid_type = "equal_range", n_bins = c(3, 5), 
                                         lambda_seq = exp(seq(-1, -13, length.out = 100)))
  # fit
  density_fit <- density_learner$train(train_task)
  # predict
  prediction_task <- sl3_Task$new(data = grid, covariates = "x1", outcome = "x2")
  cat("Prediction started:", format(Sys.time(), "%H:%M:%S"), "\n")
  density_predictions <- density_fit$predict(task = prediction_task)
  cat("Prediction finished:", format(Sys.time(), "%H:%M:%S"), "\n")
  # make format
  density_surface <- list(
    x = sort(unique(grid$x1)),
    y = sort(unique(grid$x2)),
    z = matrix(
      as.numeric(density_predictions),
      nrow = length(unique(grid$x1)),
      ncol = length(unique(grid$x2))
    )
  )
}

# create a grid to predict for
prediction_grid_small <- expand.grid(x1 = seq(min(df_small$x1)-1,max(df_small$x1)+1, length.out=100), 
                                     x2 = seq(min(df_small$x2)-1,max(df_small$x2)+1, length.out=100))
prediction_grid_big <- expand.grid(x1 = seq(min(df_big$x1)-1,max(df_big$x1)+1, length.out=100), 
                                   x2 = seq(min(df_big$x2)-1,max(df_big$x2)+1, length.out=100))
prediction_grid_small_bin <- expand.grid(x1 = seq(min(df_bin_small$x1)-1,max(df_bin_small$x1)+1, length.out=100), 
                                         x2 = seq(min(df_bin_small$x2)-1,max(df_bin_small$x2)+1, length.out=100))
prediction_grid_big_bin <- expand.grid(x1 = seq(min(df_bin_big$x1)-1,max(df_bin_big$x1)+1, length.out=100), 
                                       x2 = seq(min(df_bin_big$x2)-1,max(df_bin_big$x2)+1, length.out=100))





# get densities

cde_df_small <- get_cond_density_hal(df_small[,c("x1", "x2")], prediction_grid_small)
cde_df_big   <- get_cond_density_hal(df_big[,c("x1", "x2")], prediction_grid_big)

cde_df_bin_small_0 <- get_cond_density_hal(df_bin_small[df_bin_small$x3==0,c("x1", "x2")], prediction_grid_small_bin)
cde_df_bin_small_0$z <- cde_df_bin_small_0$z * cat0_small
cde_df_bin_small_1 <- get_cond_density_hal(df_bin_small[df_bin_small$x3==1,c("x1", "x2")], prediction_grid_small_bin)
cde_df_bin_small_1$z <- cde_df_bin_small_1$z * cat1_small

cde_df_bin_big_0   <- get_cond_density_hal(df_bin_big[df_bin_big$x3==0,c("x1", "x2")], prediction_grid_big_bin)
cde_df_bin_big_0$z <- cde_df_bin_big_0$z * cat0_big
cde_df_bin_big_1   <- get_cond_density_hal(df_bin_big[df_bin_big$x3==1,c("x1", "x2")], prediction_grid_big_bin)
cde_df_bin_big_1$z <- cde_df_bin_big_1$z * cat1_big



# plotting
plot_func(data = df_small, 
          func =  function(x,y) density_fun_cont(cbind(x,y), cde_df_small),
          filename = "plots/hal_gps_cont_small.pdf", 
          legend=FALSE, binary=FALSE, kbsd=FALSE)
plot_func(data = df_big,
          func =  function(x,y) density_fun_cont(cbind(x,y), cde_df_big),
          filename = "plots/hal_gps_cont_big.pdf",
          legend=FALSE, binary=FALSE, kbsd=FALSE)
plot_func(data = df_bin_small, 
          func =  function(x,y,bin) density_fun_bin(cbind(x,y), bin, cde_df_bin_small_0, cde_df_bin_small_1), 
          filename = "plots/hal_gps_bin_small.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE)
plot_func(data = df_bin_big, 
          func =  function(x,y,bin) density_fun_bin(cbind(x,y), bin, cde_df_bin_big_0, cde_df_bin_big_1), 
          filename = "plots/hal_gps_bin_big.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE)


#####
# Location Scale
#####

get_cond_density_ls <- function(data, grid) {
  
  # Mean model
  mean_fit <- gam(x2 ~ s(x1), data = data) #gam instead lm
  mean_pred <- predict(mean_fit, newdata = grid)
  
  # Variance model
  data$residual_sq <- residuals(mean_fit)^2
  variance_fit <- gam(log(residual_sq + 1e-6) ~ s(x1), data = data) #gam and log
  variance_pred <- exp(predict(variance_fit, newdata = grid)) #exp

  
  # Ensure variance is positive
  variance_pred <- pmax(variance_pred, 1e-8)
  
  # Evaluate conditional normal density
  density_predictions <- dnorm(
    grid$x2,
    mean = mean_pred,
    sd = sqrt(variance_pred)
  )
  
  # Format as a density surface
  x_vals <- sort(unique(grid$x1))
  y_vals <- sort(unique(grid$x2))
  
  density_surface <- list(
    x = x_vals,
    y = y_vals,
    z = matrix(
      as.numeric(density_predictions),
      nrow = length(x_vals),
      ncol = length(y_vals)
    )
  )
  
  return(density_surface)
}

# get densities

cde2_df_small <- get_cond_density_ls(df_small[,c("x1", "x2")], prediction_grid_small)
cde2_df_big   <- get_cond_density_ls(df_big[,c("x1", "x2")], prediction_grid_big)

cde2_df_bin_small_0 <- get_cond_density_ls(df_bin_small[df_bin_small$x3==0,c("x1", "x2")], prediction_grid_small_bin)
cde2_df_bin_small_0$z <- cde2_df_bin_small_0$z * cat0_small
cde2_df_bin_small_1 <- get_cond_density_ls(df_bin_small[df_bin_small$x3==1,c("x1", "x2")], prediction_grid_small_bin)
cde2_df_bin_small_1$z <- cde2_df_bin_small_1$z * cat1_small

cde2_df_bin_big_0   <- get_cond_density_ls(df_bin_big[df_bin_big$x3==0,c("x1", "x2")], prediction_grid_big_bin)
cde2_df_bin_big_0$z <- cde2_df_bin_big_0$z * cat0_big
cde2_df_bin_big_1   <- get_cond_density_ls(df_bin_big[df_bin_big$x3==1,c("x1", "x2")], prediction_grid_big_bin)
cde2_df_bin_big_1$z <- cde2_df_bin_big_1$z * cat1_big



# plotting
plot_func(data = df_small, 
          func =  function(x,y) density_fun_cont(cbind(x,y), cde2_df_small),
          filename = "plots/ls_gps_cont_small.pdf", 
          legend=FALSE, binary=FALSE, kbsd=FALSE)
plot_func(data = df_big,
          func =  function(x,y) density_fun_cont(cbind(x,y), cde2_df_big),
          filename = "plots/ls_gps_cont_big.pdf",
          legend=FALSE, binary=FALSE, kbsd=FALSE)
plot_func(data = df_bin_small, 
          func =  function(x,y,bin) density_fun_bin(cbind(x,y), bin, cde2_df_bin_small_0, cde2_df_bin_small_1), 
          filename = "plots/ls_gps_bin_small.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE)
plot_func(data = df_bin_big, 
          func =  function(x,y,bin) density_fun_bin(cbind(x,y), bin, cde2_df_bin_big_0, cde2_df_bin_big_1), 
          filename = "plots/ls_gps_bin_big.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE)


###
# another approach
###


#install.packages("np")  # run once
library(np)

get_cond_density_np <- function(data, grid) {
  
  # Select bandwidths for the conditional density
  bw <- npcdensbw(
    xdat = data$x1,
    ydat = data$x2
  )
  
  # Estimate f(x2 | x1) at the grid points
  density_predictions <- npcdens(
    bws = bw,
    exdat = grid$x1,
    eydat = grid$x2
  )
  
  # Reshape predictions into a density surface
  x_vals <- sort(unique(grid$x1))
  y_vals <- sort(unique(grid$x2))
  
  density_surface <- list(
    x = x_vals,
    y = y_vals,
    z = matrix(
      as.numeric(fitted(density_predictions)),
      nrow = length(x_vals),
      ncol = length(y_vals)
    )
  )
  
  return(density_surface)
}

# get densities

cde3_df_small <- get_cond_density_np(df_small[,c("x1", "x2")], prediction_grid_small)
cde3_df_big   <- get_cond_density_np(df_big[,c("x1", "x2")], prediction_grid_big)

cde3_df_bin_small_0 <- get_cond_density_np(df_bin_small[df_bin_small$x3==0,c("x1", "x2")], prediction_grid_small_bin)
cde3_df_bin_small_0$z <- cde3_df_bin_small_0$z * cat0_small
cde3_df_bin_small_1 <- get_cond_density_np(df_bin_small[df_bin_small$x3==1,c("x1", "x2")], prediction_grid_small_bin)
cde3_df_bin_small_1$z <- cde3_df_bin_small_1$z * cat1_small

cde3_df_bin_big_0   <- get_cond_density_np(df_bin_big[df_bin_big$x3==0,c("x1", "x2")], prediction_grid_big_bin)
cde3_df_bin_big_0$z <- cde3_df_bin_big_0$z * cat0_big
cde3_df_bin_big_1   <- get_cond_density_np(df_bin_big[df_bin_big$x3==1,c("x1", "x2")], prediction_grid_big_bin)
cde3_df_bin_big_1$z <- cde3_df_bin_big_1$z * cat1_big



# plotting
plot_func(data = df_small, 
          func =  function(x,y) density_fun_cont(cbind(x,y), cde3_df_small),
          filename = "plots/np_gps_cont_small.pdf", 
          legend=FALSE, binary=FALSE, kbsd=FALSE)
plot_func(data = df_big,
          func =  function(x,y) density_fun_cont(cbind(x,y), cde3_df_big),
          filename = "plots/np_gps_cont_big.pdf",
          legend=FALSE, binary=FALSE, kbsd=FALSE)
plot_func(data = df_bin_small, 
          func =  function(x,y,bin) density_fun_bin(cbind(x,y), bin, cde3_df_bin_small_0, cde3_df_bin_small_1), 
          filename = "plots/np_gps_bin_small.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE)
plot_func(data = df_bin_big, 
          func =  function(x,y,bin) density_fun_bin(cbind(x,y), bin, cde3_df_bin_big_0, cde3_df_bin_big_1), 
          filename = "plots/np_gps_bin_big.pdf", 
          legend=FALSE, binary=TRUE, kbsd=TRUE)
plot_func(data = df_bin_small, 
          func =  function(x,y,bin) density_fun_bin(cbind(x,y), bin, cde3_df_bin_small_0, cde3_df_bin_small_1), 
          filename = "plots/np_gps_bin_small_contour.pdf", 
          legend=FALSE, binary=TRUE, contour=TRUE)
plot_func(data = df_bin_big, 
          func =  function(x,y,bin) density_fun_bin(cbind(x,y), bin, cde3_df_bin_big_0, cde3_df_bin_big_1), 
          filename = "plots/np_gps_bin_big_contour.pdf", 
          legend=FALSE, binary=TRUE, contour=TRUE)

