#' Create neutral landscape maps
#' 
#' Use standard methods to generate fractal maps. Binary and continuous surfaces may be produced.
#' 
#' @param k integer. The extent of the map (2^k+1)^2 pixels
#' @param h numeric. Level of aggregation in the map.
#' @param p numeric (0,1). The proportion of map in habitat 1
#' @param binary logical. If TRUE, a 0/1 categorical landscape is produced.
#' @param lobound numeric. lower bound (percentile) of values to be counted as habitat in a binary map
#' @param upbound numeric. upper bound (percentile) of values to be counted as habitat in a binary map
#' @param miny numeric. The minimum y coordinate of the raster.
#' @param cellsize integer. The number of spatial units per raster pixel. 
#' @param projstr string. The proj4string describing the spatial reference of the raster.
#' @author Shannon Pittman, James Forester
#' @export
#' @example examples/neutral.landscape_example.R
fracland <- function(k, h, p, binary = TRUE, lobound, upbound, minx = 562569, 
                     miny = 5230469, cellsize = 30, projstr = "+proj=utm +zone=15 +datum=NAD83",  range= NULL, ...) {
  ## Function for creating neutral landscapes Shannon Pittman University of Minnesota May, 2013 k = the extent of the map (2^k+1)^2 pixels h =
  ## how clumped the map should be (ranging from ?? to ??) -- weird behavior at higher values p = proportion of map in habitat 1 binary =
  ## plotflag == if TRUE will plot a filled contour version of the matrix
  
  ## function call: testmap=land(6,1,.5,FALSE,TRUE)
 library(sp)
  
  # k <- 6 # Scalar-determines size of landscape
  A <- 2^k + 1  # Scalar-determines length of landscape matrix
  
  # if(algorithm=="Gaussian"){
  #   if(is.null(range)) range = A*h
  #   B=ideal.map(A,A,p=p, range=range, binmap=binary, ...)
  #   
  # }else{
  
  B <- matrix(0, A, A)  # Creates landscape matrix
  #HabValue <- 0.5  # Determines value assigned to 'Habitat' points
  # h <- 0.9 # how clumped the landscape is
  #PixelsPerMeter <- 1  #set scale of landscape
  # p <- 0.5 #percentage of landscape that is 'Habitat'
  B[1, 1] <- 0
  B[1, A] <- 0
  B[A, 1] <- 0
  B[A, A] <- 0 #why these lines?
  
  
  iter <- 1
  for (iter in 1:k) {
    scalef <- (0.5 + (1 - h)/2)^(iter)
    
    d <- 2^(k - iter)
    
    # ALL SQUARE STEPS#
    for (i in seq(d + 1, A - d, 2 * d)) {
      for (j in seq(d + 1, A - d, 2 * d)) {
        B[i, j] <- mean(c(B[i - d, j - d], B[i - d, j + d], B[i + d, j - d], B[i + d, j + d])) + scalef * rnorm(n = 1)
      }
    }
    
    # OUTSIDE DIAMOND STEP#
    for (j in seq(d + 1, A - d, 2 * d)) {
      B[1, j] <- mean(c(B[1, j - d], B[1, j + d], B[1 + d, j])) + scalef * rnorm(n = 1)
      B[A, j] <- mean(c(B[A, j - d], B[A, j + d], B[A - d, j])) + scalef * rnorm(n = 1)
    }
    
    for (i in seq(d + 1, A - d, 2 * d)) {
      B[i, 1] <- mean(c(B[i - d, 1], B[i + d, 1], B[i, 1 + d])) + scalef * rnorm(n = 1)
      B[i, A] <- mean(c(B[i - d, A], B[i + d, A], B[i, A - d])) + scalef * rnorm(n = 1)
    }
    
    # INSIDE DIAMOND STEP#
    if (2 * d + 1 <= A - 2 * d) {
      for (i in seq(d + 1, A - d, 2 * d)) {
        for (j in seq(2 * d + 1, A - 2 * d, 2 * d)) {
          B[i, j] <- mean(c(B[i - d, j], B[i + d, j], B[i, j - d], B[i, j + d])) + scalef * rnorm(n = 1)
        }
      }
      
      for (i in seq(2 * d + 1, A - 2 * d, 2 * d)) {
        for (j in seq(d + 1, A - d, 2 * d)) {
          B[i, j] <- mean(c(B[i - d, j], B[i + d, j], B[i, j - d], B[i, j + d])) + scalef * rnorm(n = 1)
        }
      }
    }
    
    iter <- iter + 1
  }
  
  
  if (binary == T) {
    C <- matrix(nrow = nrow(B), ncol = ncol(B))
    lo_bound <- quantile(c(B), lobound)
    up_bound <- quantile(c(B), upbound)
    for (m in 1:nrow(C)){
      for (n in 1:ncol(C)) {
        if (B[m,n] < lobound) {
          C[m,n] <- 0} else if (B[m,n] > upbound) {
          C[m,n] <- 0} else {
            C[m,n] <- 1}
  }
}
  }
  #  }

  return(C)
  
}
