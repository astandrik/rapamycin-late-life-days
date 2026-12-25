# Optional cross-language check. Run from the root of the software package.
suppressPackageStartupMessages(library(survival))
x <- read.csv("inputs/itp.csv", stringsAsFactors = FALSE)
cells <- read.csv("results/cells.csv", stringsAsFactors = FALSE)
p <- read.csv("results/blocks.csv", stringsAsFactors = FALSE)
check <- function(a,b,eps=1.1e-8) {
  stopifnot(length(a)==length(b), all(is.finite(a)), max(abs(a-b)) < eps)
}
years <- sort(unique(x$year))
tests <- c(2005,2006,2009,2015)
sites <- c("TJL","UM","UT")
key <- function(s,y,a) paste(s,y,a,sep=":")
group <- split(x,key(x$site,x$year,x$arm))
fits <- lapply(group,function(g) survfit(Surv(days,event) ~ 1, data=g))
S <- function(k,u) {
  f <- fits[[k]]
  stopifnot(!is.null(f))
  at <- findInterval(u,f$time)
  v <- c(1,f$surv)[at+1]
  stopifnot(!any(u>max(f$time) & v>1e-12))
  v
}
qkm <- function(s,ref) {
  t <- 850:1280
  f <- sapply(ref,function(y) {
    g <- fits[[key(s,y,"Control")]]
    c(1,g$surv)[findInterval(t,g$time)+1]
  })
  pos <- which(rowMeans(f) <= 0.1+1e-12)[1]
  stopifnot(pos>1)
  invisible(lapply(ref,function(y) S(key(s,y,"Control"),t[pos])))
  t[pos]
}
obs <- NULL
shifts <- numeric()
for (s in sites) for (y in tests) {
  r <- cells[cells$site==s & cells$year==y,]
  stopifnot(nrow(r)==1)
  q <- qkm(s,setdiff(years,y))
  qs <- qkm(s,setdiff(years,tests))
  check(q,r$q)
  shifts <- c(shifts,abs(q-qs))
  a <- setdiff(unique(x$arm[x$site==s & x$year==y]),"Control")
  kc <- key(s,y,"Control")
  xx <- sapply(a,function(k) S(key(s,y,k),q+0:149))
  yy <- S(kc,q+0:149)
  check(c(mean(colSums(xx)),sum(yy),mean(xx[1,]),yy[1]),
        c(r$active,r$control,r$p,r$s))
  for (k in c(a,"Control")) {
    g <- group[[key(s,y,k)]]
    w <- if (k=="Control") -1/(12*nrow(g)) else 1/(12*length(a)*nrow(g))
    z <- pmin(pmax(g$days-qs,0),150)/150
    if (w<0) z[g$event==0] <- 1
    obs <- rbind(obs,data.frame(w=w,z=z))
  }
}
check(mean(shifts),7/3)
check(sum(obs$w),0)
check(sum(abs(obs$w)),2)
stopifnot(nrow(obs)==1960)
bets <- expand.grid(a=seq(160,960,160),c=c(0,1/8,1/4,1/2))
ell <- apply(bets,1,function(v) sum(log(1+v[1]*obs$w*(obs$z-v[2]))))
for (i in which(p$series=="ITP")) {
  row <- p[i,]
  shift <- if (row$estimand=="translated") mean(shifts) else 0
  e <- function(theta) mean(exp((ell-bets$a*theta/150)/row$block))
  z <- uniroot(function(t) e(t)-row$inverse_level, c(-60,50),tol=1e-11)$root
  day <- 150*sum(obs$w*obs$z)
  check(row$lower,z-shift)
  check(row$hoeffding,day-shift-150*sqrt(row$block*sum(obs$w^2)*log(row$inverse_level)/2))
  check(row$product_at_zero/e(shift),1)
}
ext <- read.csv("inputs/c3.csv")
er <- read.csv("results/external.csv")
for (sex0 in c("f","m")) for(arm0 in c("R","A")) {
  r <- er[er$sex==sex0 & er$arm==arm0,]
  tx <- ext$day[ext$sex==sex0 & ext$arm==arm0]
  co <- sort(ext$day[ext$sex==sex0 & ext$arm=="C"])
  w <- function(t,q) pmin(150,pmax(0,t-q))
  gain <- function(q) mean(w(tx,q))-mean(w(co,q))
  check(mean(vapply(cells$q,gain,numeric(1))),r$ITP_D)
  check(gain(quantile(co,.90,type=1)),r$same_D)
  # Training's first 24 ranks have score zero, the last two are deleted.
  triples <- combn(24:52,3)
  delta <- apply(triples,2,function(v) {
    q <- co[v[1]]
    mean(w(tx,q))-sum(w(co[-v[2:3]],q))/26
  })
  mult <- round(choose(triples[1,]-1,23))
  check(c(min(delta),max(delta),weighted.mean(delta,mult)),
        c(r$split_min,r$split_max,r$split_avg))
  stopifnot(sum(mult)==495918532948104, sum(mult[delta<=0])==r$nonpositive)
}
small <- read.csv("results/external_caps.csv")
co <- sort(ext$day[ext$sex=="f" & ext$arm=="C"])
tx <- ext$day[ext$sex=="f" & ext$arm=="R"]
for (i in 1:2) {
  H <- small$cap[i]
  d <- apply(triples,2,function(v) {
    q <- co[v[1]]
    mean(pmin(H,pmax(tx-q,0)))-sum(pmin(H,pmax(co[-v[2:3]]-q,0)))/26
  })
  stopifnot(sum(mult[d<=0])==small$nonpositive[i])
  check(min(d),c(-851/1326,12851/1326)[i])
}
cat("PASS R survival",as.character(packageVersion("survival")),
    "12 KM cells, 48 model rows, four external contrasts, 14616 split classes plus 120- and 150-day negative controls\n")
