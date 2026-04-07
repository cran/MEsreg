#' @export
#' @method plot MEskink
plot.MEskink <- function(x,
                         type = c("smooth", "kink"),
                         main = NULL,
                         ...) {

  type <- match.arg(type)

  y <- x$y
  X <- x$x
  beta <- x$beta
  thresh <- x$threshold

  ## default title
  if (is.null(main)) {
    main <- ifelse(type == "smooth",
                   "Smooth Transition Kink Regression",
                   "Kink Regression")
  }

  ## helper
  pos.part <- function(x) x*(x>0)
  neg.part <- function(x) x*(x<0)

  ## grid
  dx <- seq(min(X), max(X), length.out = 200)

  ## ==============================
  ## Smooth Transition
  ## ==============================
  if (type == "smooth") {

    if (is.null(x$smooth)) {
      stop("Smooth parameter not found in model object.")
    }

    gam <- x$smooth

    G <- function(g, x, t) {
      1 / (1 + exp(-g * (x - t)))
    }

    yf <- beta[1] +
      beta[2] * (dx * (1 - G(gam, dx, thresh))) +
      beta[3] * (dx * G(gam, dx, thresh))
  }

  ## ==============================
  ## Kink
  ## ==============================
  if (type == "kink") {

    G1 <- cbind(1,
                neg.part(dx - thresh),
                pos.part(dx - thresh))

    yf <- G1 %*% beta[1:3]
  }

  ## ==============================
  ## Plot
  ## ==============================
  plot(X, y,
       xlab = "X",
       ylab = "Y",
       xlim = c(min(X), max(X)),
       main = main,
       ...)

  graphics::lines(dx, yf,
                  col = "red",
                  lwd = 2)
}
