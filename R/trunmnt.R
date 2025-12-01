#' Moments of Truncated Multivariate Normal Distribution.
#' 
#' Based on the algorithm given by Lee (2021), it computes the product moment of 
#'     a truncated multivariate normal distribution using the multivariate 
#'     Gaussian quadrature.
#' 
#' Use \code{\link{mtrunmnt}} to generate a S3 objective and then use 
#'     \code{\link{prodmnt}} to compute arbitrary order of moments. It can also 
#'     calculate the mean and variance-covariance matrix of a truncated 
#'     multivariate normal distribution by \code{\link{meanvar}}. See also 
#'     \code{\link{probntrun}} and \code{\link{utrunmnt}} for computing the 
#'     probability of multivariate normal distribution for given limits, 
#'     and the moment of truncated univariate normal distribution. 
#' 
#' @name trunmnt-package
#' @aliases trunmnt trunmnt-package
#' @details
#'   The 'trunmnt' package computes the product moments of the Truncated 
#'   multivariate normal distribution by implementing the algorithm proposed by 
#'   Lee (2020). This approach relies on multivariate Gaussian quadrature for 
#'   numerical integration. 
#'   
#'   **Limitations:** While the package supports arbitrary positive-definite 
#'   matrices, the computational complexity scales poorly with the dimension 
#'   of the vector. For dimensions $D > 5$, using the pattern-specific functions 
#'   or considering approximation methods is highly recommended.
#'   
#' @seealso \code{\link[MomTrunc]{MomTrunc-package}}
#' @author Seung-Chun Lee, \email{seung@@hs.ac.kr}
#' @references Burkardt, J. (2014). The truncated normal distribution, 
#'   \emph{Online document}, Available from: 
#'\url{https://people.sc.fsu.edu/~jburkardt/presentations/truncated_normal.pdf}.
#' @references Jaeckel, P. (2005). \emph{A note on multivariate Gauss-Hermite 
#'  quadrature}. London: ABN-Amro. Avaiable from: 
#'  \url{http://www.jaeckel.org/ANoteOnMultivariateGaussHermiteQuadrature.pdf}.
#' @references Lee, S.-C. (2021). Moments Calculation for Truncated Multivariate 
#' Normal in Nonlinear Generalized Mixed Models. 
#' \emph{Communications for Statistical Applications and Methods, 27}, 377--383.
#' @examples
#' set.seed(123)
#' sigma2e <- 1
#' sigma2a <- 2
#' n <- 5
#' mu <- seq(-1,1, length.out = n)
#' y <- mu + rnorm(1, sd = sqrt(sigma2a)) + rnorm(n, sd = sqrt(sigma2e))
#' S <- matrix(sigma2a, ncol = n, nrow = n) + diag(sigma2e, n)
#' a  <- rep(-Inf, n)
#' b  <- rep(Inf, n)
#' a[y >= 0] <- 0
#' b[y <  0] <- 0
#' obj1 <- mtrunmnt(mu, lower = a, upper = b, Sigmae = sigma2e, D = sigma2a) 
#' obj2 <- mtrunmnt(mu, lower = a, upper = b, Sigma = S) 
#' probntrun(obj1)
#' probntrun(obj2)
#' prodmnt(obj1, c(2,2,0,0,0))
#' prodmnt(obj2, c(2,2,0,0,0))
#' meanvar(obj1)
#' meanvar(obj2)
#'
#' @useDynLib trunmnt, .registration = TRUE
#' @importFrom Rcpp evalCpp
"_PACKAGE"


