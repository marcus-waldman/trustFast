library(trust)
dll<-dyn.load("cb.so"); cb<-getNativeSymbolInfo("cb",dll)
med3 <- function(f) { x <- c(f(),f(),f()); sprintf("%.1f (runs: %s)", median(x), paste(sprintf("%.1f",x),collapse=", ")) }
for (p in c(5,20,39,100)) {
 set.seed(100+p); n <- 10*p; X <- cbind(1, matrix(rnorm(n*(p-1)),n)); bt <- rnorm(p)/sqrt(p); y <- rbinom(n,1,plogis(X%*%bt))
 obj <- function(b){ eta<-drop(X%*%b); pr<-plogis(eta); list(value=-sum(y*eta-log1p(exp(eta))), gradient=-drop(crossprod(X,y-pr)), hessian=crossprod(X*sqrt(pr*(1-pr))))}
 # cached objective: returns precomputed lists, so the time left is trust's own
 o <- trust(obj, rep(0,p), 1, 100, blather=TRUE); pts <- rbind(o$argpath[1,], o$argtry, o$argument)
 cache <- lapply(seq_len(nrow(pts)), function(i) obj(pts[i,])); ic <- 0L
 cobj <- function(b){ ic <<- ic + 1L; cache[[ic]] }
 K <- 200
 own <- function(){ t<-numeric(K); for(k in 1:K){ ic<<-0L; t0<-Sys.time(); trust(cobj, rep(0,p), 1, 100); t[k]<-as.numeric(Sys.time()-t0,units="secs")}; median(t)*1e6 }
 whole <- function(){ t<-numeric(K); for(k in 1:K){ t0<-Sys.time(); trust(obj, rep(0,p), 1, 100); t[k]<-as.numeric(Sys.time()-t0,units="secs")}; median(t)*1e6 }
 B <- o$hessian
 eg <- function(){ t<-numeric(2000); for(k in 1:2000){ t0<-Sys.time(); eigen(B,symmetric=TRUE); t[k]<-as.numeric(Sys.time()-t0,units="secs")}; median(t)*1e6 }
 cat(sprintf("p=%3d  iterations %d  step types: %s\n   trust own time per solve (cached objective), us: %s\n   whole solve, us: %s\n   eigen() in R, us: %s\n", p, o$iterations, paste(names(table(o$steptype)),table(o$steptype),collapse=" "), med3(own), med3(whole), med3(eg)))
 cbt <- function(){ t<-numeric(200); for(k in 1:200){ ic<<-0L; t0<-Sys.time(); .Call(cb, function(b) cache[[1]], rep(0,p), 1000L, environment()); t[k]<-as.numeric(Sys.time()-t0,units="secs")}; median(t)*1e6/1000 }
 cat(sprintf("   C callback overhead per call (new vector, eval of a trivial closure, read value), us: %s\n", med3(cbt)))
}
# uniroot cost in trust's boundary step at p = 39
p<-39; set.seed(1); A<-crossprod(matrix(rnorm(3*p*p),3*p))/(3*p); g<-rnorm(p); r<-sqrt(sum(solve(A,g)^2))/3; e<-eigen(A,symmetric=TRUE); gq<-drop(crossprod(e$vectors,g)); beta<-e$values-min(e$values)
fred<-function(beep) sqrt(1/sum((gq/(beta+beep))^2))-1/r
ur <- function(){ t<-numeric(2000); for(k in 1:2000){ t0<-Sys.time(); uniroot(fred,c(0,sqrt(sum(gq^2))/r)); t[k]<-as.numeric(Sys.time()-t0,units="secs")}; median(t)*1e6 }
cat("uniroot in trust's boundary step, p=39, us:", med3(ur), "\n")
