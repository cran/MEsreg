\name{MEkink}
\alias{MEkink}
\title{
Generalized Maximum Entropy Estimation for Kink Regression with Multiple Covariates
}

\description{
Estimates a kink (threshold) regression model using the Generalized Maximum Entropy (GME) framework.
The model allows for a nonlinear relationship in a primary regressor and linear effects from additional covariates.

The kink regression model is specified as:

\deqn{
y_i = \beta_0 + \beta_1 (x_i - \tau)^{-} + \beta_2 (x_i - \tau)^{+} + \mathbf{Z}_i' \gamma + \varepsilon_i,
}

where \eqn{(x_i - \tau)^{-} = (x_i - \tau)\mathbf{1}(x_i < \tau)} and
\eqn{(x_i - \tau)^{+} = (x_i - \tau)\mathbf{1}(x_i \geq \tau)} represent the negative and positive parts of the kink function, respectively.
The parameter \eqn{\tau} denotes the threshold (kink point).
}

\usage{
MEkink(y, x, Z = NULL,
       number = "3",
       entropy = "shannon",
       s1 = 10,
       s2 = 3,
       boot = FALSE, B = 100)
}

\arguments{

\item{y}{numeric vector; the dependent variable.}

\item{x}{numeric vector; the primary explanatory variable exhibiting a kink (threshold) effect.}

\item{Z}{optional numeric vector or matrix; additional explanatory variables entering the model linearly. If \code{NULL}, no additional covariates are included.}

\item{number}{character; the number of support points used in the entropy estimation.
Valid options are \code{"3"}, \code{"5"}, and \code{"7"}.}

\item{entropy}{character; the type of entropy measure used in estimation.
Options include \code{"shannon"}, \code{"tsallis"}, and \code{"renyi"}.}

\item{s1}{numeric; the bound for the coefficient support space.}

\item{s2}{numeric; the bound for the error support space.}

\item{boot}{logical; if \code{TRUE}, bootstrap resampling is used to compute standard errors of the estimated coefficients.}

\item{B}{integer; the number of bootstrap replications used when \code{boot = TRUE}.}

}

\details{

The Generalized Maximum Entropy (GME) approach estimates the unknown parameters by representing them as probability distributions over discrete support spaces.
These probabilities are obtained by maximizing an entropy measure (e.g., Shannon entropy) subject to the consistency constraints imposed by the regression model.

The argument \code{number} controls the number of support points used for discretization, while \code{s1} and \code{s2} define the bounds for the coefficient and error supports, respectively.

When \code{boot = TRUE}, standard errors are computed using bootstrap resampling, which is particularly useful in nonlinear and nonstandard estimation settings such as kink regression.

}

\value{

A list with the following components:

\item{beta}{numeric vector; estimated coefficients, including the intercept, kink slopes, and coefficients for additional covariates.}

\item{threshold}{numeric; the estimated kink (threshold) point.}

\item{se}{numeric vector; standard errors of the estimated coefficients (bootstrap-based if \code{boot = TRUE}).}

\item{pvalue}{numeric vector; p-values associated with the estimated coefficients.}

\item{RMSE}{numeric; root mean squared error of the fitted model.}

\item{RSS}{numeric; root of the sum of squared residuals.}

\item{R2}{numeric; coefficient of determination.}

}

\references{

Golan, A., Judge, G. G., & Miller, D. (1996).
Maximum entropy econometrics.
Iowa State University Press.

Jaynes, E. T. (1957).
Information theory and statistical mechanics.
\emph{Physical Review}, 106(4), 620--630.

Shannon, C. E. (1948).
A mathematical theory of communication.
\emph{Bell System Technical Journal}, 27, 379--423.

}

\author{
Woraphon Yamaka, Paravee Maneejuk, and Nuttaphong Kaewtathip
}

\examples{
## Simulated data
set.seed(1)
n <- 15
thres <- 3
x <-rnorm(n, thres, 5)
z1 <- rnorm(n)
z2 <- rnorm(n)

Z <- cbind(z1, z2)

y <- 0.5 +
     1*(x*(x < 3)) +
    -1*(x*(x >= 3)) +
     rnorm(n, sd=0.2)

## Estimate model
fit <- MEkink(y, x, Z,number="5", entropy="shannon",s1=10,s2=3,boot=FALSE)
fit

}
