# Matrix and constraint functions of kh_constraints.R (unchanged) plus a check that tolerates missing cells. The fitting function is left out; models are fitted only by kit_fit.R.
# Copy of the original kh_constraints.R, sha256 077cbe8b427e86d7
# kh_constraints.R: component-aware Knorr-Held type II, III and IV matrices and constraints (2026-11-04, generalised from an earlier internal implementation)
# rankdef: II = n, III = cT, IV = n + c(T-1); inla.scale.model per component. A single-node component stops the run.
# Pure matrix construction; never fits a model. Spatial order = saved graph order.
# time-major vectorization: st = (time - 1) * n + area.
kh_components <- function(g) {
  n <- g$n; nb <- lapply(g$nbs, as.integer)
  stopifnot(length(nb) == n)
  for (i in seq_len(n)) {
    stopifnot(length(nb[[i]]) == g$nnbs[i], !anyDuplicated(nb[[i]]),
              all(nb[[i]] >= 1 & nb[[i]] <= n), !i %in% nb[[i]])
    for (j in nb[[i]]) stopifnot(i %in% nb[[j]])
  }
  cc <- integer(n); k <- 0L
  for (i in seq_len(n)) if (cc[i] == 0L) {
    k <- k + 1L; todo <- i; cc[i] <- k
    while (length(todo)) {
      v <- todo[1]; todo <- todo[-1]
      new <- nb[[v]][cc[nb[[v]]] == 0L]
      cc[new] <- k; todo <- c(todo, new)
    }
  }
  list(id=cc, n=k, nodes=split(seq_len(n), cc))
}

kh_scale_connected <- function(R) {
  # Explicit per-component calls preserve installed INLA scaling convention,
  # including its numerical ridge for the constrained inverse (not added to Q).
  m <- nrow(R)
  if (m < 2L) stop("Singleton graph component requires a separately reviewed prior")
  INLA::inla.scale.model(R, constr=list(A=matrix(1, 1, m), e=0))
}

kh_matrices <- function(type, g, Tn) {
  type <- match.arg(type, c("II", "III", "IV"))
  stopifnot(length(Tn)==1L, is.finite(Tn), Tn>=2L, Tn==as.integer(Tn))
  n <- g$n; cc <- kh_components(g); cnum <- cc$n
  if (any(lengths(cc$nodes) < 2L)) stop("Singleton policy not authorized")
  C <- Matrix::sparseMatrix(i=cc$id, j=seq_len(n), x=1,
                           dims=c(cnum,n))
  B <- Matrix::sparseMatrix(i=rep(seq_len(Tn-1L), each=2L),
                           j=as.vector(rbind(seq_len(Tn-1L),2:Tn)),
                           x=rep(c(-1,1),Tn-1L), dims=c(Tn-1L,Tn))
  Rt0 <- crossprod(B)
  Rs0 <- Matrix::Diagonal(n,g$nnbs) - Matrix::sparseMatrix(
    i=rep(seq_len(n),g$nnbs), j=unlist(g$nbs), x=1, dims=c(n,n))
  Rs <- Rs0; Rt <- Rt0
  # II needs only temporal scaling; III needs only spatial scaling.
  if (type != "III") Rt <- kh_scale_connected(Rt0)
  if (type != "II") for (ii in cc$nodes)
    Rs[ii,ii] <- kh_scale_connected(Rs0[ii,ii,drop=FALSE])
  At <- kronecker(matrix(1,1,Tn), Matrix::Diagonal(n))
  Ac <- kronecker(Matrix::Diagonal(Tn), C)
  if (type == "II") {
    Q <- kronecker(Rt,Matrix::Diagonal(n)); A <- At; rd <- n
  } else if (type == "III") {
    Q <- kronecker(Matrix::Diagonal(Tn),Rs); A <- Ac; rd <- cnum*Tn
  } else {
    Q <- kronecker(Rt,Rs)
    # Omit the LAST time point for EVERY component, not one global row.
    A <- rbind(At,Ac[seq_len(cnum*(Tn-1L)),,drop=FALSE])
    rd <- n+cnum*(Tn-1L)
  }
  stopifnot(nrow(A)==rd,ncol(A)==n*Tn)
  list(Q=Q,A=as.matrix(A),rankdef=rd,rank=n*Tn-rd,
       Rs=Rs,Rt=Rt,Rs0=Rs0,Rt0=Rt0,C=C,components=cc,type=type,n=n,Tn=Tn)
}

