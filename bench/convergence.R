# Does trust_fast converge? The invented problems behind section 12 of SPEC.md.
# One R process; set OPENBLAS_NUM_THREADS=1. Each part takes seconds to a minute.
#   Rscript bench/convergence.R random           1,500 convex functions, very mixed scales
#   Rscript bench/convergence.R random 441       one of them, with its path
#   Rscript bench/convergence.R random 1501 4500   others
#   Rscript bench/convergence.R kinds            31 kinds of problem, 60 each
#   Rscript bench/convergence.R noise            8 kinds, 200 each: gradients that are all
#                                                rounding error, hidden values
#   Rscript bench/convergence.R ordinary a.rds   600 ordinary problems: saves every point
#                                                and result. Run it with two versions
#                                                (R_LIBS) and compare with identical().
#   Rscript bench/convergence.R nonlinear b.rds  6,000 ordinary convex problems with narrow
#                                                and broad directions: saves as above
# A failure is no error: many of the problems go beyond what the numbers can resolve.
suppressMessages(library(trustFast))
arg <- commandArgs(TRUE)

## Random convex functions: C + K * sum(A * d * logcosh(Q'(x - m) / d)). Minimum at m.
logcosh <- function(z) abs(z) + log1p(exp(-2 * abs(z))) - log(2)
random <- function(s) {
  set.seed(s)
  p <- sample(c(1, 2, 5), 1)
  m <- rnorm(p) * 10^runif(p, -6, 2)
  d <- pmax(abs(m), 1e-8) * 10^runif(p, -4, 1)
  A <- 10^runif(p, -9, -1)
  C <- sample(c(0, 0, 1, 1e5, 1e10), 1)
  K <- 10^sample(c(0, 0, -6, -12), 1)
  Q <- if (p > 1) qr.Q(qr(matrix(rnorm(p^2), p))) else matrix(1)
  if (s %% 2) Q <- diag(p)
  fn <- function(x) {
    u <- drop(crossprod(Q, x) - crossprod(Q, m)) / d
    list(value = C + K * sum(A * d * logcosh(u)), gradient = K * drop(Q %*% (A * tanh(u))),
         hessian = Q %*% (K * A / d / cosh(pmin(abs(u), 300))^2 * t(Q)))
  }
  list(fn = fn, p = p, gterm = 1e-4 * K * min(A), m = m, d = d, A = A, C = C, K = K, Q = Q)
}
solve_random <- function(P, ...)
  trust_fast(P$fn, function(x, out) (out$hessian + t(out$hessian)) / 2, rep(0, P$p), 1, 1e6,
             iterlim = 1000, gterm = P$gterm, ...)

## The kinds: each gives function, start, rinit, rmax, gterm for a seed
ros <- function(x) list(value=100*(x[2]-x[1]^2)^2+(1-x[1])^2,gradient=c(-400*x[1]*(x[2]-x[1]^2)-2*(1-x[1]),200*(x[2]-x[1]^2)),hessian=matrix(c(1200*x[1]^2-400*x[2]+2,-400*x[1],-400*x[1],200),2))
lg<-function(p,s,n,pen=1){set.seed(s);X<-cbind(1,matrix(rnorm(n*(p-1)),n));y<-rbinom(n,1,plogis(drop(X%*%(rnorm(p)/sqrt(p)))))
 function(b){e<-drop(X%*%b);pr<-plogis(e);list(value=sum(log1p(exp(e))-y*e)+pen*sum(b^2)/2,gradient=drop(crossprod(X,pr-y))+pen*b,hessian=crossprod(X*sqrt(pr*(1-pr)))+diag(pen,p))}}
eb<-function(n,p,s,pen=0){set.seed(s);H<-matrix(rnorm(n*p),n);H<-sweep(H,2,rnorm(p,0,.15));function(l){e<-drop(H%*%l);M<-max(e);w<-exp(e-M);S<-sum(w);w<-w/S;g<-drop(crossprod(H,w));B<-crossprod(H*sqrt(w))-tcrossprod(g);diag(B)<-diag(B)+pen;list(value=M+log(S/n)+sum(pen*l^2)/2,gradient=g+pen*l,hessian=B)}}
qd<-function(p,s,ex,sc=0){set.seed(s);Q<-qr.Q(qr(matrix(rnorm(p^2),p)));B<-Q%*%(10^(sc+seq(0,-ex,length.out=p))*t(Q));B<-(B+t(B))/2;xs<-rnorm(p)*10;b<- -drop(B%*%xs);function(x){z<-drop(B%*%x);list(value=sum(x*z)/2+sum(b*x),gradient=z+b,hessian=B)}}
ind<-function(p,s){set.seed(s);Q<-qr.Q(qr(matrix(rnorm(p^2),p)));A<-Q%*%(seq(-2,2,length.out=p)*t(Q));A<-(A+t(A))/2;b<-rnorm(p);function(x){z<-drop(A%*%x);list(value=sum(x^4)/4+sum(x*z)/2+sum(b*x),gradient=x^3+z+b,hessian=A+diag(3*x^2,p))}}
ch<-function(f,k=1,c=0){force(f);function(x){o<-f(x);list(value=o$value*k+c,gradient=o$gradient*k,hessian=o$hessian*k)}}
ny<-function(f,e){force(f);function(x){o<-f(x);o$value<-o$value+e*runif(1,-1,1);o}}
go<-function(f,x0,r,rm,gt,it=1000){P<-list();o<-trust_fast(function(x){P[[length(P)+1]]<<-x;f(x)},function(x,out)out$hessian,x0,r,rm,gterm=gt,iterlim=it);list(o=o,P=P)}
v0<-function(f,p) trust_fast(f,function(x,out)out$hessian,rep(0,p),1,100,gterm=1e-4)$value
F<-list(
 ord_logit=function(s) list(lg(c(5,20,40)[s%%3+1],s,c(100,2000)[s%%2+1]),rep(0,c(5,20,40)[s%%3+1]),1,100,1e-6),
 ord_logit10=function(s) list(lg(c(5,20)[s%%2+1],s,1000),rep(0,c(5,20)[s%%2+1]),1,1e6,1e-10),
 ord_eb10=function(s) list(eb(c(300,2000)[s%%2+1],c(10,39)[s%%2+1],s,c(0,.01)[s%%3%/%2+1]),rep(0,c(10,39)[s%%2+1]),1,1e6,1e-10),
 ord_indef=function(s) list(ind(10,s),rep(0,10),1,100,1e-6),
 ros_const=function(s){set.seed(s);list(ch(ros,c=c(1e8,1e10,-1e10,1e12)[s%%4+1]),runif(2,-3,3),1,5,1e-6)},
 ros_small=function(s){set.seed(s);k<-10^-(8+s%%8);list(ch(ros,k),runif(2,-3,3),1,5,1e-6*k)},
 logit_const=function(s) list(ch(lg(10,s,300),c=c(1e8,1e10,1e12)[s%%3+1]),rep(0,10),1,100,1e-8),
 logit_cancel200=function(s){f<-lg(5,s,200);list(ch(f,c=-v0(f,5)),rep(0,5),1,100,1e-9)},
 logit_cancel5000=function(s){f<-lg(5,s,5000);list(ch(f,c=-v0(f,5)),rep(0,5),1,100,1e-9)},
 quad_const=function(s) list(ch(qd(10,s,s%%8+1),c=1e10),rep(0,10),1,1e6,1e-9),
 quad_tiny=function(s) list(ch(qd(10,s,3,-8),c=1e10),rep(0,10),1,1e6,1e-10*1e-2),
 eb_const=function(s) list(ch(eb(300,10,s),c=1e10),rep(0,10),1,1e6,1e-10),
 indef_const=function(s) list(ch(ind(10,s),c=c(1e10,1e12,1e14)[s%%3+1]),rep(0,10),1,100,1e-6),
 indef_small=function(s){k<-10^-(8+s%%8);list(ch(ind(10,s),k),rep(0,10),1,100,1e-6*k)},
 noisy=function(s) list(ny(lg(5,s,200),10^-(6+s%%6)),rep(0,5),1,100,1e-9),
 rev_quad=function(s){set.seed(s);p<-2+s%%5;A<-matrix(rnorm(p*p),p);B<-crossprod(A)*1e-11;b<--drop(B%*%(rnorm(p)*3e3));list(function(x){z<-drop(B%*%x);list(value=1e10+sum(x*z)/2+sum(b*x),gradient=z+b,hessian=B)},rep(0,p),1,1e6,1e-6*max(abs(b)))},
 rev_eb=function(s) list(ch(eb(300,10,s),1e-8,1e10),rep(0,10),.01,1e6,1e-14),
 rev_logit=function(s) list(ch(lg(10,s,60,.01),1e-9,1e8),rep(0,10),.01,1e6,1e-15),
 rev_cosh=function(s){set.seed(s);A<-matrix(rnorm(25),5);m<-rnorm(5)*20;k<-1e-8;list(function(x){u<-drop(A%*%(x-m));list(value=1e10+k*sum(sqrt(1+u^2)),gradient=k*drop(crossprod(A,u/sqrt(1+u^2))),hessian=k*crossprod(A*(1+u^2)^-.75))},rep(0,5),1,1e4,1e-6*k)},
 rev_indef=function(s) list(ch(ind(10,s),1e-8,1e10),rep(0,10),.05,100,1e-14),
 rev_ros=function(s){set.seed(s);list(ch(ros,1e-9,1e10),runif(2,-3,3),.1,5,1e-15)},
 fl_quad=function(s) list(qd(10,s,2*(s%%8)),rep(0,10),1,1e6,0),
 fl_indef=function(s) list(ind(10,s),rep(0,10),1,100,0),
 fl_ros=function(s){set.seed(s);list(ros,runif(2,-3,3),1,5,0)},
 fl_dup=function(s){f<-lg(5,s,200,0);P<-rbind(diag(5),c(0,1,0,0,0));list(function(b){o<-f(drop(crossprod(P,b)));list(value=o$value,gradient=drop(P%*%o$gradient),hessian=P%*%o$hessian%*%t(P))},rep(0,6),1,1e6,0)},
 fl_gnoise=function(s){f<-lg(5,s,200);list(function(b){o<-f(b);o$gradient<-o$gradient+1e-9*rnorm(5);o},rep(0,5),1,1e6,1e-11)},
 fl_gnoise_c=function(s){f<-lg(5,s,200);list(function(b){o<-f(b);o$value<-o$value+1e10;o$gradient<-o$gradient+1e-7*rnorm(5);o},rep(0,5),1,1e6,1e-11)},
 mix_scale=function(s){set.seed(s);f<-lg(5,s,200);D<-10^runif(5,-6,6);list(function(b){o<-f(b*D);list(value=o$value+1e8,gradient=o$gradient*D,hessian=o$hessian*outer(D,D))},rep(0,5),1,1e8,1e-10)},
 tails=function(s){set.seed(s);p<-5;m<-rnorm(p)*10^runif(p,-2,2);d<-10^runif(p,-6,0);A<-1e-8;list(function(x){u<-(x-m)/d;q<-sqrt(1+u^2);list(value=1e8+A*sum(d*q),gradient=A*u/q,hessian=diag(A/d/q^3))},rep(0,p),1,1e6,1e-12)},
 gterm0=function(s) list(lg(10,s,500),rep(0,10),1,100,0),
 gterm0_eb=function(s) list(eb(2000,39,s),rep(0,39),1,1e6,0))
F$lcosh0<-function(s){set.seed(s);p<-sample(1:5,1);m<-rnorm(p)*10^runif(p,-4,1);d<-pmax(abs(m),1e-6)*10^runif(p,-3,1);A<-10^runif(p,-9,-1);q<-if(p>1)qr.Q(qr(matrix(rnorm(p^2),p))) else matrix(1);C<-c(0,1,1e10)[s%%3+1]
 list(function(x){u<-drop(crossprod(q,x-m))/d;H<-q%*%(A/d/cosh(pmin(abs(u),300))^2*t(q));list(value=C+sum(A*d*logcosh(u)),gradient=drop(q%*%(A*tanh(u))),hessian=(H+t(H))/2)},rep(0,p),1,1e6,0)}
F$indef0c<-function(s) list(ch(ind(6,s),10^-(s%%10),c(0,1e6,1e10)[s%%3+1]),rep(0,6),1,100,0)

count <- function(kinds, seeds) for (k in kinds) {
  r <- lapply(seeds, function(s) { a <- F[[k]](s); set.seed(1000 + s); do.call(go, a)$o })
  st <- sapply(r, `[[`, "status")
  cat(sprintf("%-17s converged %3d  at the limit %3d  calls of fn %6.1f  of hess %6.1f  largest gradient %.1e\n",
              k, sum(st == "converged"), sum(st == "iteration limit"), mean(sapply(r, `[[`, "n_fn")),
              mean(sapply(r, `[[`, "n_hess")), max(sapply(r, function(o) max(abs(o$gradient))))))
}
extra <- c("lcosh0", "indef0c")

## Ordinary convex problems: narrow smooth kinks, and a weak penalty on the rest
nonlinear <- function(s) {
  set.seed(s)
  p <- sample(2:8, 1); q <- sample(1:p, 1)
  d <- 10^runif(q, -3.5, 0); A <- 10^runif(q, -1.5, 0.5)
  M <- matrix(rnorm(q * p), q)
  if (s %% 2) M <- diag(p)[1:q, , drop = FALSE]
  m <- rnorm(p) * 10^runif(p, -1, 1); k <- 10^runif(p, -3, 0)
  c <- rnorm(p) * 10^runif(p, -1, 2) * (runif(p) < 0.5)
  fn <- function(x) {
    u <- drop(M %*% (x - m)) / d
    list(value = sum(A * d * logcosh(u)) + sum(k * (x - c)^2) / 2,
         gradient = drop(crossprod(M, A * tanh(u))) + k * (x - c),
         hessian = crossprod(M * sqrt(A / d) / cosh(pmin(abs(u), 300))) + diag(k, p))
  }
  go(fn, rep(0, p), 1, 1e6, 1e-10)
}
switch(arg[1],
  random = if (length(arg) != 2) {
    seeds <- if (length(arg) == 3) as.integer(arg[2]):as.integer(arg[3]) else 1:1500
    o <- lapply(seeds, function(s) solve_random(random(s)))
    st <- sapply(o, `[[`, "status")
    print(table(st)); cat("not converged:", seeds[st != "converged"], fill = 90)
  } else {
    P <- random(as.integer(arg[2])); str(P[-1], digits.d = 15)
    str(solve_random(P, trace = TRUE))
  },
  kinds = count(setdiff(names(F), extra), 1:60),
  noise = count(c("fl_quad", "fl_indef", "fl_dup", "gterm0", extra, "rev_ros", "tails"), 1:200),
  ordinary = {
    r <- list()
    for (k in c("ord_logit", "ord_logit10", "ord_eb10", "ord_indef"))
      for (s in 1:150) r[[paste(k, s)]] <- do.call(go, F[[k]](s))
    saveRDS(r, arg[2])
  },
  nonlinear = {
    r <- lapply(1:6000, nonlinear)
    print(table(sapply(r, function(a) a$o$status)))
    saveRDS(r, arg[2])
  },
  stop("give one of: random, kinds, noise, ordinary, nonlinear"))
