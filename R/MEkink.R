#' @keywords regression entropy econometrics
#' @export
MEkink <- function(y, x, Z = NULL,
                   number = "3",
                   entropy = "shannon",
                   s1 = 10,
                   s2 = 3,
                   boot = FALSE, B = 100) {

  #=====================================
  pos.part <- function(x) x*(x>0)
  neg.part <- function(x) x*(x<0)

  n = length(y)

  ## ---------- handle Z ----------
  if (is.null(Z)) {
    Z <- NULL
    m <- 0
  } else {
    Z <- as.matrix(Z)
    m <- ncol(Z)
  }

  k = 3 + m

  ## ---------- support ----------
  if (number=="3") {
    z=cbind(rep(-s1,k),rep(0,k),rep(s1,k))
    v=cbind(rep(-s2,n),rep(0,n),rep(s2,n))
    h=cbind(stats::quantile(x,0.1),mean(x),stats::quantile(x,0.9))
    c=ncol(z)
  }

  if (number=="5") {
    z=cbind(rep(-s1,k),rep(-s1/2,k),rep(0,k),rep(s1/2,k),rep(s1,k))
    v=cbind(rep(-s2,n),rep(-s2/2,n),rep(0,n),rep(s2/2,n),rep(s2,n))
    h=cbind(stats::quantile(x,0.1),stats::quantile(x,0.2),mean(x),
            stats::quantile(x,0.8),stats::quantile(x,0.9))
    c=ncol(z)
  }

  if (number=="7") {
    z=cbind(rep(-s1,k),rep(-s1/2,k),rep(-s1/3,k),rep(0,k),
            rep(s1/3,k),rep(s1/2,k),rep(s1,k))
    v=cbind(rep(-s2,n),rep(-s2/2,n),rep(-s2/3,n),rep(0,n),
            rep(s2/3,n),rep(s2/2,n),rep(s2,n))
    h=cbind(stats::quantile(x,0.1),stats::quantile(x,0.3),stats::quantile(x,0.4),mean(x),
            stats::quantile(x,0.6),stats::quantile(x,0.7),stats::quantile(x,0.9))
    c=ncol(z)
  }

  ## ---------- initial ----------
  p=matrix(1/c,k,c)
  w=matrix(1/c,n,c)
  th=matrix(1/c,1,c)

  par=c(rbind(p,th,w))

  ## ---------- objective ----------
  obj=function(par) {
    par1=matrix(par,(n+k+1),c)
    p=par1[(1:k),]
    th=par1[k+1,]
    w=par1[(k+2):(n+k+1),]

    if (entropy=="shannon") {
      H=sum(p*log(p))+sum(th*log(th))+sum(w*log(w))
    }

    if (entropy=="tsallis") {
      H=sum(c(p)*(c(p)-1))+sum(c(w)*(c(w)-1))+sum(c(th)*(c(th)-1))
    }

    if (entropy=="renyi") {
      s=2
      H=(1/(1-s))*(log(sum(p))+log(sum(th))+log(sum(w)))
    }

    return(H)
  }

  ## ---------- constraint ----------
  con=function(par){

    par1=matrix(par,(n+k+1),c)
    threshold = sum(h * par1[(k+1),])

    if (m == 0) {
      Xdesign = cbind(1,neg.part(x-threshold),pos.part(x-threshold))
    } else {
      Xdesign = cbind(1,neg.part(x-threshold),pos.part(x-threshold),Z)
    }

    beta = rowSums(z * par1[(1:k),])

    yhat = Xdesign %*% beta +
      rowSums(v * par1[(k+2):(n+k+1),])

    p=rowSums(par1)

    return(c(yhat,p))
  }

  ## ---------- estimation ----------
  powell=Rsolnp::solnp(
    par,
    fun = obj,
    eqfun = con,
    eqB = c(y,rep(1,n+k+1)),
    LB = rep(0,(n+k+1)*c),
    UB = rep(1,(n+k+1)*c)
  )

  param=powell$par
  param1=matrix(param,(n+k+1),c)

  propp=param1[(1:k),]
  proph=param1[(k+1),]

  beta=rowSums(propp*z)
  threshold=sum(proph*h)

  ## ==================================================
  ## Bootstrap SE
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

      fit_b <- MEkink(yb, xb, Zb,
                      number = number,
                      entropy = entropy,
                      s1 = s1, s2 = s2,
                      boot = FALSE)

      boot_mat[b, ] <- fit_b$beta
    }

    stder <- apply(boot_mat, 2, stats::sd)

  } else {

    ## fallback
    if (m == 0) {
      X1 = cbind(1,neg.part(x-threshold),pos.part(x-threshold))
    } else {
      X1 = cbind(1,neg.part(x-threshold),pos.part(x-threshold),Z)
    }

    res=y - X1 %*% beta
    e=as.matrix(res)

    var=1/(n-k)*as.numeric(t(e)%*%e)*solve(t(X1)%*%X1)
    stder=sqrt(diag(var))
  }

  ## p-value
  pvalue <- 2*(1 - stats::pnorm(abs(beta/stder)))

  ## fit stats
  if (m == 0) {
    X1 = cbind(1,neg.part(x-threshold),pos.part(x-threshold))
  } else {
    X1 = cbind(1,neg.part(x-threshold),pos.part(x-threshold),Z)
  }

  res=y - X1 %*% beta

  RMSE=sqrt(mean(res^2))
  RSS=sqrt(sum(res^2))
  R2=stats::cor(y,X1%*%beta)^2

  result <- list(
    beta = beta,
    threshold = threshold,
    se = stder,
    pvalue = pvalue,
    RMSE = RMSE,
    RSS = RSS,
    R2 = R2
  )

  class(result) <- "MEkink"

  return(result)
}

