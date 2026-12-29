# Shared statistical calculations.

group_means <- function(x, g) {
  sapply(levels(droplevels(g)), function(k) colMeans(x[g==k,,drop=FALSE]))
}

log2_positive <- function(x) {
  apply(as.matrix(x), 2, function(v) {
    v[v==0] <- min(v[v>0])/2
    log2(v)
  })
}

welch_contrast <- function(y, group, weights) {
  cells <- split(y, group)[names(weights)]
  n <- lengths(cells)
  estimate <- sum(weights * vapply(cells, mean, 0.0))
  v <- weights^2 * vapply(cells, var, 0.0)/n
  se <- sqrt(sum(v))
  df <- sum(v)^2/sum(v^2/(n-1))
  c(Estimate=estimate, SE=se, DF=df,
    Lower=estimate-qt(.975,df)*se, Upper=estimate+qt(.975,df)*se,
    P=2*pt(-abs(estimate/se),df))
}

ordinary_contrast <- function(y, group, weights) {
  cells <- split(y, group)
  n <- lengths(cells)
  w <- setNames(numeric(length(n)),names(n))
  w[names(weights)] <- weights
  df <- sum(n)-length(n)
  s2 <- sum((n-1)*vapply(cells,var,0.0))/df
  estimate <- sum(w*vapply(cells,mean,0.0))
  se <- sqrt(s2*sum(w^2/n))
  c(Estimate=estimate, SE=se, DF=df,
    Lower=estimate-qt(.975,df)*se, Upper=estimate+qt(.975,df)*se,
    P=2*pt(-abs(estimate/se),df))
}

exact_difference <- function(y, treated) {
  n <- sum(treated)
  observed <- mean(y[treated])-mean(y[!treated])
  a <- colMeans(matrix(y[combn(length(y),n)],n))
  null <- a-(sum(y)-n*a)/(length(y)-n)
  mean(abs(null)>=abs(observed)-1e-12)
}

within_dose <- function(y, meta, exact=FALSE) {
  bind_rows(lapply(levels(meta$Dose),function(d) {
    w <- setNames(c(-1,1),paste0(d,c("B","R")))
    use <- meta$Dose==d
    bind_rows(lapply(colnames(y),function(v) {
      z <- welch_contrast(y[,v],meta$Group,w)
      if (exact) z["P"] <- exact_difference(y[use,v],meta$Plant[use]>0)
      data.frame(Dose=d,Feature=v,as.list(z))
    }))
  }))
}

welch_groups <- function(x, g) {
  g <- droplevels(g)
  list(overall=bind_rows(lapply(colnames(x),function(k) {
    z <- oneway.test(x[,k]~g)
    data.frame(Feature=k,F=unname(z$statistic),DF1=z$parameter[1],
               DF2=z$parameter[2],P=z$p.value,row.names=NULL)
  })), pairwise=bind_rows(lapply(colnames(x),function(k) {
    bind_rows(lapply(combn(levels(g),2,simplify=FALSE),function(p) {
      w <- setNames(c(-1,1),p)
      z <- welch_contrast(x[,k],g,w)
      p_value <- ptukey(sqrt(2)*abs(z["Estimate"]/z["SE"]),
                        length(levels(g)),z["DF"],lower.tail=FALSE)
      data.frame(Feature=k,Group1=p[1],Group2=p[2],Difference=z["Estimate"],
                 P=unname(p_value),row.names=NULL)
    }))
  })))
}

factorial_effects <- function(y, meta) {
  X <- model.matrix(~Plant*Dose,meta)
  A <- solve(crossprod(X))
  b <- A %*% crossprod(X,y)
  df <- nrow(X)-ncol(X)
  s2 <- colSums((y-X%*%b)^2)/df
  terms <- c("Plant","M-L","H-L","Plant x M-L","Plant x H-L")
  bind_rows(lapply(seq_along(terms),function(i) {
    j <- i+1
    se <- sqrt(A[j,j]*s2)
    p <- 2*pt(-abs(b[j,]/se),df)
    data.frame(Feature=colnames(y),Term=terms[i],Log2_fold=b[j,],SE=se,
               DF=df,P=p,Q=p.adjust(p,"BH"),
               Lower=b[j,]-qt(.975,df)*se,Upper=b[j,]+qt(.975,df)*se)
  }))
}

permanova_tests <- function(distance, g, lingoes=FALSE) {
  set.seed(20261124)
  fit <- adonis2(distance~g,permutations=9999)
  dispersion <- betadisper(distance,g,type="median",bias.adjust=TRUE,
                           add=if (lingoes) "lingoes" else FALSE)
  set.seed(20261211)
  list(PERMANOVA=fit,Dispersion=permutest(dispersion,permutations=9999))
}

permutation_test <- function(y,g,statistic,nperm,seed) {
  observed <- statistic(y,g)
  set.seed(seed)
  null <- replicate(nperm,statistic(y,sample(g)))
  c(Statistic=observed,P=(1+sum(null>=observed-1e-12))/(nperm+1))
}

pairwise_exact <- function(y,g,ranked=FALSE) {
  bind_rows(lapply(combn(levels(g),2,simplify=FALSE),function(p) {
    use <- g %in% p
    v <- y[use]
    if (ranked) v <- rank(v)
    data.frame(Group1=p[1],Group2=p[2],P=exact_difference(v,g[use]==p[2]))
  }))
}

bray_components <- function(x,pair) {
  t(apply(pair,2,function(k) {
    u <- x[k[1],]; v <- x[k[2],]
    A <- sum(pmin(u,v)); B <- sum(pmax(u-v,0)); C <- sum(pmax(v-u,0))
    total <- if (2*A+B+C>0) (B+C)/(2*A+B+C) else 0
    balanced <- if (A+min(B,C)>0) min(B,C)/(A+min(B,C)) else 0
    c(Total=total,Balanced=balanced,Gradient=max(0,total-balanced))
  }))
}

set_copies <- function(inventory,sets) {
  sapply(sets,function(k) rowSums(inventory[,k,drop=FALSE]))
}

module_coverage <- function(I) {
  all_of <- function(k) rowSums(I[,k,drop=FALSE]>0)==length(k)
  any_of <- function(k) rowSums(I[,k,drop=FALSE])>0
  cbind(M00551=all_of(c("K05549","K05550","K05784","K05783")),
        M00568=all_of(c("K03381","K01856","K03464")) &
          any_of(c("K01055","K14727")),
        M00569=any_of(c("K00446","K07104")) &
          (all_of(c("K10217","K01821","K01617")) | any_of("K10216")) &
          any_of(c("K18364","K02554")) & any_of(c("K18365","K01666")) &
          any_of(c("K18366","K04073")))
}

organization <- function(A,I,sets) {
  breadth <- rowSums(set_copies(I,sets)>0)
  p <- A[,breadth>0,drop=FALSE]
  p <- p/rowSums(p)
  cbind(Breadth=drop(p%*%breadth[breadth>0]),Effective_MAGs=1/rowSums(p^2))
}

rank_profile <- function(x, blocks) {
  for (i in blocks) x[i,] <- scale(apply(x[i,,drop=FALSE],2,rank),scale=FALSE)
  lengths <- sqrt(colSums(x^2))
  sweep(x[,lengths>0,drop=FALSE],2,lengths[lengths>0],"/")
}

rv_test <- function(x,y,blocks) {
  K <- tcrossprod(rank_profile(x,blocks))
  L <- tcrossprod(rank_profile(y,blocks))
  obs <- sum(K*L)
  den <- sqrt(sum(K^2)*sum(L^2))
  set.seed(2703)
  null <- replicate(19999,{
    idx <- seq_len(nrow(K))
    for (i in blocks) idx[i] <- sample(i)
    sum(K*L[idx,idx])
  })
  list(RV=obs/den,P=(1+sum(null>=obs-1e-12))/20000,Null=null/den)
}

spearman_permutation <- function(x,y,perms,exact=FALSE) {
  n <- nrow(x)
  a <- scale(apply(as.matrix(x),2,rank))
  b <- scale(apply(as.matrix(y),2,rank))
  bind_rows(lapply(seq_len(ncol(b)),function(j) {
    r <- drop(crossprod(a,b[,j]))/(n-1)
    null <- matrix(b[,j][perms],nrow(perms),n)%*%a/(n-1)
    hits <- colSums(sweep(abs(null),2,abs(r)-1e-12,">="))
    data.frame(Variable=colnames(a),Target=colnames(b)[j],R=r,
               P=if (exact) hits/nrow(perms) else (hits+1)/(nrow(perms)+1))
  }))
}

regression_summary <- function(fits) {
  bind_rows(lapply(names(fits),function(k) {
    f <- fits[[k]]
    z <- summary(f)
    ci <- confint(f)[2,]
    data.frame(Relation=k,N=nobs(f),R2=z$r.squared,Slope=z$coefficients[2,1],
               P=z$coefficients[2,4],Lower=unname(ci[1]),Upper=unname(ci[2]))
  }))
}
