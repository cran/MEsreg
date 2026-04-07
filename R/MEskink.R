#' @keywords regression entropy econometrics
#' @export
MEskink <- function(y, x, Z = NULL,
                    number = "3", entropy = "shannon",
                    s1 = 10, s2 = 3,
                    boot = FALSE, B = 100) {

  n <- length(y)

  ## ---------- handle Z ----------
  if (is.null(Z)) {
    Z <- NULL
    m <- 0
  } else {
    Z <- as.matrix(Z)
    m <- ncol(Z)
  }

  k <- 3 + m

  ## ---------- bounds ----------
  L <- min(x) + 0.5 * abs(mean(x))
  U <- max(x) - 0.5 * abs(mean(x))

  ## ---------- support ----------
  if (number == "3") {

    z  <- cbind(rep(-s1, k), rep(0, k), rep(s1, k))

    v1 <- cbind(L, mean(x), U)             # threshold
    v2 <- cbind(0, 1, 2)                   # smooth
    v3 <- cbind(rep(-s2, n), rep(0, n), rep(s2, n))
  }

  if (number == "5") {

    z  <- cbind(rep(-s1, k), rep(-s1/2, k), rep(0, k),
                rep(s1/2, k), rep(s1, k))

    v1 <- cbind(L, L+0.5, mean(x), U-0.5, U)
    v2 <- cbind(0, 0.5, 1, 1.5, 2)

    v3 <- cbind(rep(-s2, n), rep(-s2/2, n), rep(0, n),
                rep(s2/2, n), rep(s2, n))
  }

  if (number == "7") {

    z  <- cbind(rep(-s1, k), rep(-s1/2, k), rep(-s1/3, k),
                rep(0, k), rep(s1/3, k), rep(s1/2, k), rep(s1, k))

    v1 <- cbind(L, L+0.25, L+0.5, mean(x),
                U-0.5, U-0.25, U)

    v2 <- cbind(0, 0.5, 0.75, 1, 1.5, 1.75, 2)

    v3 <- cbind(rep(-s2, n), rep(-s2/2, n), rep(-s2/3, n),
                rep(0, n), rep(s2/3, n), rep(s2/2, n), rep(s2, n))
  }

  c_support <- ncol(z)

  ## ---------- logistic ----------
  logis_fun <- function(gamma, x, tau) {
    1 / (1 + exp(-gamma * (x - tau)))
  }

  ## ---------- objective ----------
  obj <- function(par)
  {
    par1 <- matrix(par, (n + k + 2), c_support)
    n1   <- nrow(par1)

    p  <- par1[1:3, ]
    th <- par1[4, ]
    w  <- par1[5:n1, ]

    ## ---------- entropy ----------
    if (entropy == "shannon") {
      H <- sum(p  * log(p  + 1e-12)) +
        sum(th * log(th + 1e-12)) +
        sum(w  * log(w  + 1e-12))
    }

    if (entropy == "tsallis") {
      q <- 2
      H <- sum((p^q  - p )/(q - 1)) +
        sum((th^q - th)/(q - 1)) +
        sum((w^q  - w )/(q - 1))
    }

    if (entropy == "renyi") {
      q <- 2
      H <- (1/(1 - q)) * log(
        sum(p^q) + sum(th^q) + sum(w^q)
      )
    }

    return(H)
  }

  ## ---------- initial ----------
  p  <- matrix(1/c_support, k, c_support)
  w1 <- matrix(1/c_support, 1, c_support)
  w2 <- matrix(1/c_support, 1, c_support)
  w3 <- matrix(1/c_support, n, c_support)

  par <- c(rbind(p, w1, w2, w3))

  ## ---------- constraint ----------
  con <- function(par) {

    par1 <- matrix(par, (n + k + 2), c_support)

    beta <- rowSums(z * par1[1:k, ])
    tau  <- sum(v1 * par1[k+1, ])
    gam  <- sum(v2 * par1[k+2, ])

    G <- logis_fun(gam, x, tau)

    ## 🔥 design matrix
    if (m == 0) {
      Xdesign <- cbind(1,
                       x*(1-G),
                       x*G)
    } else {
      Xdesign <- cbind(1,
                       x*(1-G),
                       x*G,
                       Z)
    }

    y_hat <- Xdesign %*% beta +
      rowSums(v3 * par1[(k+3):(n+k+2), ])

    p_sum <- rowSums(par1)

    return(c(y_hat, p_sum))
  }

  ## ---------- solve ----------
  sol <- Rsolnp::solnp(
    par,
    fun   = obj,
    eqfun = con,
    eqB   = c(y, rep(1, n + k + 2)),
    LB    = rep(0, (n + k + 2) * c_support),
    UB    = rep(1, (n + k + 2) * c_support)
  )

  ## ---------- extract ----------
  param1 <- matrix(sol$par, (n + k + 2), c_support)

  beta <- rowSums(z * param1[1:k, ])
  tau  <- sum(v1 * param1[k+1, ])
  gam  <- sum(v2 * param1[k+2, ])

  result <- list(
    beta      = beta,
    threshold = tau,
    smooth    = abs(gam),
    Maxent    = max(sol$values),
    x         = x,
    y         = y
  )

  class(result) <- "MEskink"

  ## ==================================================
  ## Bootstrap
  ## ==================================================
  if (boot) {

    boot_mat <- matrix(NA, nrow = B, ncol = length(beta))

    for (b in seq_len(B)) {

      idx <- sample(seq_len(n), n, replace = TRUE)

      yb <- y[idx]
      xb <- x[idx]

      if (m == 0) {
        Zb <- NULL
      } else {
        Zb <- Z[idx,,drop=FALSE]
      }

      fit_b <- MEskink(
        y = yb,
        x = xb,
        Z = Zb,
        number = number,
        s1 = s1,
        s2 = s2,
        boot = FALSE
      )

      boot_mat[b, ] <- fit_b$beta
    }

    result$boot_se <- apply(boot_mat, 2, stats::sd)
    result$boot_samples <- boot_mat
  }

  return(result)
}

