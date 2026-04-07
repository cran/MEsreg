

###----function------------
#' @keywords regression entropy econometrics
MEregress <- function(y, x, number,
                      entropy = "shannon",
                      s1 = 10, s2 = 13,
                      boot = TRUE, B = 100) {

  k <- ncol(as.matrix(x)) + 1
  n <- length(y)

  ## -------- support ----------
  if (number == "3") {
    z  <- cbind(rep(-s1, k), rep(0, k), rep(s1, k))
    v3 <- cbind(rep(-s2, n), rep(0, n), rep(s2, n))
  }

  if (number == "5") {
    z  <- cbind(rep(-s1, k), rep(-s1/2, k), rep(0, k),
                rep(s1/2, k), rep(s1, k))
    v3 <- cbind(rep(-s2, n), rep(-s2/2, n), rep(0, n),
                rep(s2/2, n), rep(s2, n))
  }

  if (number == "7") {
    z  <- cbind(rep(-s1, k), rep(-s1/2, k), rep(-s1/3, k),
                rep(0, k), rep(s1/3, k), rep(s1/2, k), rep(s1, k))
    v3 <- cbind(rep(-s2, n), rep(-s2/2, n), rep(-s2/3, n),
                rep(0, n), rep(s2/3, n), rep(s2/2, n), rep(s2, n))
  }

  c_support <- ncol(z)

  ## -------- objective ----------
  obj <- function(par) {

    par1 <- matrix(par, (n + k), c_support)

    p  <- par1[1:k, ]
    w3 <- par1[(k + 1):(n + k), ]

    if (entropy == "shannon") {
      H <- sum(p * log(p + 1e-12)) +
        sum(w3 * log(w3 + 1e-12))
    }

    if (entropy == "tsallis") {
      H <- sum(p * (p - 1)) +
        sum(w3 * (w3 - 1))
    }

    if (entropy == "renyi") {
      s <- 2
      H <- (1/(1 - s)) * (log(sum(p)) + log(sum(w3)))
    }

    return(H)
  }

  ## -------- estimation ----------
  MElm <- function(y, x) {

    p  <- matrix(1 / c_support, k, c_support)
    w3 <- matrix(1 / c_support, n, c_support)

    par <- c(rbind(p, w3))

    con <- function(par) {
      par1 <- matrix(par, (n + k), c_support)

      y_hat <- cbind(1, x) %*% (rowSums(z * par1[1:k, ])) +
        rowSums(v3 * par1[(k + 1):(n + k), ])

      p_sum <- rowSums(par1)

      return(c(y_hat, p_sum))
    }

    sol <- Rsolnp::solnp(
      par,
      fun   = obj,
      eqfun = con,
      eqB   = c(y, rep(1, n + k)),
      LB    = rep(0, (n + k) * c_support),
      UB    = rep(1, (n + k) * c_support)
    )

    return(sol)
  }

  ## -------- main estimation ----------
  Entreg <- MElm(y, x)

  param1 <- matrix(Entreg$par, (n + k), c_support)
  propp  <- param1[1:k, ]

  Bhat <- numeric(k)
  for (j in seq_len(k)) {
    Bhat[j] <- sum((propp * z)[j, ])
  }

  MaXent <- utils::tail(Entreg$values, 1)

  result <- list(
    beta  = Bhat,
    MaXent = MaXent
  )

  ## ==================================================
  ## Bootstrap
  ## ==================================================
  if (boot) {

    boot_mat <- matrix(NA, nrow = B, ncol = k)

    for (b in seq_len(B)) {

      idx  <- sample(seq_len(n), size = n, replace = TRUE)

      Yb <- y[idx]
      Xb <- x[idx, , drop = FALSE]

      fit_b <- MEregress(
        y = Yb,
        x = Xb,
        number = number,
        entropy = entropy,
        s1 = s1,
        s2 = s2,
        boot = FALSE
      )

      boot_mat[b, ] <- fit_b$beta
    }

    se <- apply(boot_mat, 2, stats::sd)

    result$boot_se <- se
    result$boot_samples <- boot_mat
  }

  return(result)
}


