dll<-dyn.load("tr.so"); ms_<-getNativeSymbolInfo("ms",dll); ei<-getNativeSymbolInfo("eig",dll)
us <- function(f,k=2000){ f(); x<-numeric(k); for(i in 1:k){t<-Sys.time(); f(); x[i]<-as.numeric(Sys.time()-t,units="secs")}; round(median(x)*1e6,1)}
set.seed(1); for(p in c(5,20,39,100)){ A<-crossprod(matrix(rnorm(3*p*p),3*p))/(3*p); g<-rnorm(p); nw<-solve(A,g); r<-sqrt(sum(nw^2))/3; s<-.Call(ms_,A,g,r)
 e<-eigen(A,symmetric=TRUE); q<-drop(crossprod(e$vectors,g)); h<-uniroot(function(l) sqrt(sum((q/(e$values+l))^2))-r,c(0,1e6),tol=1e-12)$root; stopifnot(max(abs(s[1:p]+e$vectors%*%(q/(e$values+h))))<1e-4)
 cat(p,"| eigen in C",us(function().Call(ei,A)),"| Newton step, one Cholesky in C",us(function().Call(ms_,A,g,1e9)),"| boundary step in C",us(function().Call(ms_,A,g,r)),"with",s[p+1],"factorizations\n") }
