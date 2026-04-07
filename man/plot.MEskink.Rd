\name{plot.MEskink}
\alias{plot.MEskink}
\title{Plot Method for Smooth Transition and Kink Regression Models}

\usage{
\method{plot}{MEskink}(x, type = c("smooth", "kink"), main = NULL, ...)
}

\arguments{
  \item{x}{An object of class \code{"MEskink"} returned by \code{\link{MEskink}}.}

  \item{type}{Character string indicating the type of fitted curve to plot.
  Use \code{"smooth"} for smooth transition kink regression or \code{"kink"} for standard kink regression.}

  \item{main}{Character string specifying the title of the plot. If \code{NULL}, a default title is automatically selected based on \code{type}.}

  \item{...}{Additional graphical arguments passed to \code{\link{plot}}.}
}

\description{
Plots the observed data together with the fitted regression curve from a Generalized Maximum Entropy kink or smooth transition kink regression model.
}

\details{
This function provides a graphical representation of the relationship between the dependent variable and the explanatory variable.

For \code{type = "smooth"}, the fitted curve is based on a smooth transition kink regression model using a logistic transition function, allowing the slope to change gradually around the estimated threshold.

For \code{type = "kink"}, the fitted curve corresponds to a standard kink (piecewise linear) regression, where the slope changes abruptly at the estimated threshold.

The function constructs a grid over the range of the explanatory variable and evaluates the fitted model to generate the regression curve.

For smooth models, the input object must contain a \code{smooth} parameter.
}

\value{
This function returns \code{NULL}. It is used for its side effect of producing a plot.
}

\examples{
set.seed(1)
n <- 20
thres <- 3
gam <- 1.2
e <- rnorm(n)
x <- rnorm(n, thres, 5)
z1 <- rnorm(n)
z2 <- rnorm(n)

Z <- cbind(z1, z2)
alpha <- c(0.5, 1, -1)

g <- 1 / (1 + exp(-gam * (x - thres)))

y <- alpha[1] +
     alpha[2] * (x * (1 - g)) +
     alpha[3] * (x * g) + e

fit2 <- MEskink(y, x, Z,
                number = "7",
                entropy = "tsallis",
                s1 = 10, s2 = 5,
                boot = FALSE)

plot(fit2, type = "smooth")
}

\author{
Woraphon Yamaka, Paravee Maneejuk, and Nuttaphong Kaewtathip
}
