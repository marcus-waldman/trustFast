#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include <math.h>
#include <string.h>
#ifndef FCONE
#define FCONE
#endif
/* step for B, g, radius by Cholesky (More-Sorensen); returns step and number of factorizations; negative: not positive definite, needs eigen */
SEXP ms(SEXP B_,SEXP g_,SEXP r_){ int p=nrows(B_),one=1,info,k; double *B=REAL(B_),*g=REAL(g_),r=asReal(r_),lam=0; size_t P=p;
 double *L=(double*)R_alloc(P*p,8),*q=(double*)R_alloc(p,8); SEXP s_=PROTECT(allocVector(REALSXP,p+1)); double *s=REAL(s_);
 for(k=1;k<=50;k++){ memcpy(L,B,P*p*8); for(int i=0;i<p;i++) L[i*(P+1)]+=lam;
  F77_CALL(dpotrf)("L",&p,L,&p,&info FCONE); if(info){k=-k;break;} for(int i=0;i<p;i++) s[i]=-g[i];
  F77_CALL(dpotrs)("L",&p,&one,L,&p,s,&p,&info FCONE); double n=F77_CALL(dnrm2)(&p,s,&one);
  if(k==1&&n<=r) break; if(fabs(n-r)<=1e-6*r) break; memcpy(q,s,p*8); F77_CALL(dtrsv)("L","N","N",&p,L,&p,q,&one FCONE FCONE FCONE); double m=F77_CALL(dnrm2)(&p,q,&one);
  lam+=(n/m)*(n/m)*(n-r)/r; if(lam<0) lam=0; }
 s[p]=k; UNPROTECT(1); return s_; }
SEXP eig(SEXP B_){ int p=nrows(B_),info,m,lw=-1,li=-1,iq,*is=(int*)R_alloc(2*p,4),z=0; double ab=0,wq,*A=(double*)R_alloc((size_t)p*p,8),*V=(double*)R_alloc((size_t)p*p,8),*w=(double*)R_alloc(p,8); memcpy(A,REAL(B_),8L*p*p);
 F77_CALL(dsyevr)("V","A","L",&p,A,&p,0,0,&z,&z,&ab,&m,w,V,&p,is,&wq,&lw,&iq,&li,&info FCONE FCONE FCONE); lw=(int)wq; li=iq; double *wk=(double*)R_alloc(lw,8); int *iw=(int*)R_alloc(li,4);
 F77_CALL(dsyevr)("V","A","L",&p,A,&p,0,0,&z,&z,&ab,&m,w,V,&p,is,wk,&lw,iw,&li,&info FCONE FCONE FCONE); return ScalarReal(w[0]); }
