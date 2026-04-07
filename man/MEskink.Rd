\name{MEskink}
\alias{MEskink}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Generalized Maximum Entropy Estimation for Smooth Transition Kink Regression
}

\description{
Estimates a smooth transition kink regression model using the Generalized Maximum Entropy (GME) framework.

The model is defined as:
\deqn{y_i = \beta_0 + \beta_1 x_i (1 - G(x_i; \gamma, \tau)) + \beta_2 x_i G(x_i; \gamma, \tau) + \varepsilon_i,}
where \eqn{G(x_i; \gamma, \tau) = \frac{1}{1 + \exp(-\gamma (x_i - \tau))}} is a logistic transition function.

Unknown parameters and disturbances are represented as probability distributions over discrete support spaces, providing robust estimation under ill-posed or ill-conditioned settings.
}

\usage{
MEskink(y,x,Z,number,entropy,s1,s2,boot,B)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{y}{numeric vector; the dependent variable.}

  \item{x}{numeric vector or matrix; the explanatory variable(s).}

  \item{Z}{optional numeric vector or matrix; additional explanatory variables entering the model linearly. If \code{NULL}, no additional covariates are included.}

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
The Generalized Maximum Entropy (GME) approach provides a flexible framework for estimating models in ill-posed or underdetermined settings.
The method is based on the principle of maximum entropy introduced by Jaynes (1957), which selects probability distributions that are maximally non-committal with respect to missing information.

In this framework, unknown parameters and disturbances are represented as discrete probability distributions over predefined support spaces.
These probabilities are estimated by maximizing Shannon entropy (Shannon, 1948) subject to the consistency constraints implied by the regression model.

The approach was further developed by Golan, Judge, and Miller (1996) for econometric applications, allowing for estimation without imposing strict distributional assumptions on the error term.
As a result, the GME estimator is robust to multicollinearity, small sample sizes, and ill-conditioned problems.

This implementation focuses on a smooth transition kink regression model with a single explanatory variable, where nonlinear behavior is captured through a logistic transition function.
}

\value{
\item{beta}{numeric vector; estimated coefficients including the intercept.}
\item{Maxent}{numeric; the value of the maximized entropy.}
\item{threshold}{numeric; the estimated kink (threshold) point that determines where the slope of the relationship changes.}
\item{smooth}{numeric; the smoothness parameter controlling the speed of transition between regimes. Larger values imply a sharper transition, while smaller values indicate a smoother change.}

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
n <- 20
thres <- 3
gam <- 1.2
e <- rnorm(n)
x <-rnorm(n, thres, 5)
z1 <- rnorm(n)
z2 <- rnorm(n)

Z <- cbind(z1, z2)
alpha <- c(0.5, 1, -1)

g <- 1/(1+exp(-gam*(x-thres)))

y <- alpha[1] +
     alpha[2]*(x*(1-g)) +
     alpha[3]*(x*g) + e

fit2=MEskink(y, x, Z,number = "7",entropy="tsallis", s1 = 10, s2 = 5,boot=FALSE)
fit2
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.

