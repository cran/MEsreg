\name{MEregress}
\alias{MEregress}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Generalized Maximum Entropy for estimating linear regression
}

\description{
Estimates a linear regression model using the Generalized Maximum Entropy (GME) framework.

The model is given by:
\deqn{y_i = \beta_0 + \sum_{j=1}^{k} \beta_j x_{ij} + \varepsilon_i}

The parameters are estimated by representing unknown coefficients and disturbances as probability distributions over discrete support spaces.
}

\usage{
MEregress(y,x,number,entropy,s1,s2,boot,B)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{y}{numeric vector; the dependent variable.}

  \item{x}{numeric vector or matrix; the explanatory variable(s).}

  \item{number}{character; the number of support points used in the estimation.
Valid options are \code{"3"}, \code{"5"}, and \code{"7"}.}

\item{entropy}{character; the type of entropy measure used in estimation.
Options include \code{"shannon"}, \code{"tsallis"}, and \code{"renyi"}.}

  \item{s1}{numeric; the upper bound for the coefficient support space.}

  \item{s2}{numeric; the upper bound for the error support space.}

  \item{boot}{logical; if \code{TRUE}, bootstrap resampling is performed to compute standard errors of the estimated coefficients.}
  \item{B}{integer; the number of bootstrap replications used when \code{boot = TRUE}.}
}

\details{
The GME approach represents unknown parameters and disturbances as probability distributions over discrete support spaces, and estimates them by maximizing Shannon entropy subject to the model constraints.

The number of support points is controlled by the \code{number} argument, which determines the discretization of the support space (e.g., \code{"3"}, \code{"5"}, or \code{"7"} points).
A larger number of support points provides greater flexibility in approximating the underlying distributions, but increases computational complexity.

The bounds of the support spaces are specified by \code{s1} for the coefficients and \code{s2} for the error term.
These bounds incorporate prior information and play an important role in shaping the estimated distributions.

Compared to traditional methods such as ordinary least squares, the GME estimator is particularly useful in ill-posed problems and settings with limited data, where distributional assumptions may be unreliable.
}

\value{
\item{beta}{numeric vector; estimated coefficients including the intercept.}
\item{Maxent}{numeric; the value of the maximized entropy.}
\item{se}{numeric vector; standard errors of the estimated coefficients (bootstrap-based if \code{boot = TRUE}).}
}

\references{
Golan, A., Judge, G. G., and Miller, D. (1996).
\emph{Maximum Entropy Econometrics}. Wiley.

Jaynes, E. T. (1957). Information theory and statistical mechanics.
\emph{Physical Review}, 106(4), 620--630.

Maneejuk, P., Yamaka, W., and Sriboonchitta, S. (2019).
Does the Kuznets curve exist in Thailand?
\emph{Annals of Operations Research}.

Maneejuk, P. and Yamaka, W. (2020).
Entropy inference in smooth transition kink regression.
}

\author{
Woraphon Yamaka, Paravee Maneejuk, and Nuttaphong Kaewtathip
}

\examples{
set.seed(1)
n=20
e=rnorm(n)
x0=rnorm(n)
x1=rnorm(n)
y=1+2*x0+3*x1+e
x=cbind(x0,x1)
MEregress(y,x,number="3",entropy = "shannon",s1=10,s2=5,boot=FALSE)

}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.

