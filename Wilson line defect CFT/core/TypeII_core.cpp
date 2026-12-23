// Date: 2026-12-23
// TypeII_core.cpp
// Numerical Quantum Spectral Curve solver for the Type II states of the supersymmetric
// Wilson line defect CFT in planar N = 4 super-Yang-Mills theory.
//
// Paper: A. Hegedus, J. Julius, N. S. Sokolova,
//   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
//   arXiv:2612.37661.
// See README.md for installation and use.
//
// Compile (<CLN> = the install prefix of the modified CLN 1.3.7 of core/cln; jemalloc optional):
//   g++ -std=c++11 -fopenmp -O2 <switches> -I<CLN>/include -L<CLN>/lib -Wl,-rpath,<CLN>/lib
//       -o TypeII_exec.out TypeII_core.cpp -lcln -lgmp [-ljemalloc]
//
// Compile switches used for the published data:
//   -DPINSING    at the singular level m = n0 of the large-u recursion, for the columns imin
//                and imax only, the 4x4 system is solved with the row of its left-null
//                direction replaced by the condition x_pin = 0 (the pin).
//   -DAMPRULE    the amplitudes alphaA and alphaB solved exactly from the x^0 equations of
//                rows a = 3 and a = 2 in place of the least-squares fit; the four x^0 rows
//                leave the residual.
//   -DAMPRULE0   alphaB = 0 and alphaA = EG0[3]/EG1[3], from the x^0 equation of row a = 3
//                alone; only with PINSING, and never together with AMPRULE.
//   -DTRACE      diagnostic lines on stderr; prints only.
//   -DCFULLCOPY  the whole of c copied into each thread's copy before VtoCLRwl in the parallel
//                loop: a guard for odd N0; no number changes at even N0.
//   -DOPT_F4 -DOPT_F5
//                the serial rewrites F4 (two caches in F2miLR) and F5 (the a-independent sum
//                over b0 of the pull-down loops formed once); they change no number.
// The build -DPINSING -DAMPRULE -DTRACE -DCFULLCOPY -DOPT_F4 -DOPT_F5 was used for 38 of the
// 42 Type II states.  Two states (Delta0 = 4, S = 0, R1 = R2 = 0, twist 3, solutions 7 and 8)
// ran a build with -DAMPRULE and without -DPINSING.  The two states Delta0 = 4, S = 0, R1 = 0,
// R2 = 1, twist 4 (solutions 16 and 17) ran the first build with -DAMPRULE0 in place of -DAMPRULE.
// Diagnostic switches, not used for the data: NEG_CONTROL (requires OPT_F4), PROTO_TIMERS.
// The blocks of DIVTRACE, ROWSCALE, RELSTEP, BACKTRACK and DUMP_PERP are inert; with -fopenmp,
// DIVTRACE, RELSTEP or DUMP_PERP stops the compilation.
// Parts of the published data were computed with earlier serial versions of this program.
#if defined(_OPENMP) && (defined(DIVTRACE) || defined(RELSTEP) || defined(DUMP_PERP))
#error "DIVTRACE, RELSTEP and DUMP_PERP are not ported to the parallel file"
#endif

#include <stdio.h>  
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <cln/cln.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <cln/number.h>
#include <cln/integer.h>
#include <cln/real.h>
#include <cln/float.h>
#include <cln/io.h>
#include <cln/float_io.h>
#include <cln/malloc.h>
#include <omp.h>

using namespace std;
using namespace cln;
#if defined(NEG_CONTROL) && !defined(OPT_F4) // [F4] 2026-12-01
#error "NEG_CONTROL requires OPT_F4"
#endif
#ifdef PROTO_TIMERS
#include <chrono> // [PROTO_TIMERS] 2026-12-01: section timers, STDERR only, master thread only (the sections of main sum into locals of main; the residual sub-sections into pt_res_t below)
enum { PT_TOTAL=0, PT_SETUP, PT_RESQ, PT_RESG, PT_COL01, PT_COLPAR, PT_DIFF, PT_NORMEQ, PT_SOLVE, PT_UPDATE, PT_NSEC }; // [PROTO_TIMERS] 2026-12-01
static inline double proto_now(){ return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); } // [PROTO_TIMERS] 2026-12-01
#define PT_START(v) double v=proto_now()
#define PT_STOP(sec,v) do{ pt_t[sec]+=proto_now()-(v); pt_n[sec]+=1; }while(0)
enum { PT_R_F2=0, PT_R_F1, PT_R_PUJ, PT_R_PULL, PT_R_TOTAL, PT_RNSEC }; // [PROTO_TIMERS] 2026-12-01: the sub-sections of the residual function
static double pt_res_t[PT_RNSEC]; static long pt_res_n[PT_RNSEC]; // [PROTO_TIMERS] 2026-12-01: the one file-scope state added: written ONLY from QdoubleLRujicmcl (master thread, outside the parallel region), read only by main's print; zero-initialised
#define PT_RSTOP(sec,v) do{ pt_res_t[sec]+=proto_now()-(v); pt_res_n[sec]+=1; }while(0)
#endif

void processString(std::string &str, int targetDigits) {
    size_t pos = 0;

    
    while ((pos = str.find("0.0L0", pos)) != std::string::npos) {
        str.replace(pos, 5, "0");
        pos += 1; 
    }

    
    size_t start_pos = 0;
    while ((start_pos = str.find(".", start_pos)) != std::string::npos) {
        size_t end_pos = str.find("L", start_pos);
        
        if (end_pos != std::string::npos) {
            
            std::string numberPart = str.substr(start_pos + 1, end_pos - start_pos - 1);
            
            if (numberPart.length() < targetDigits) {
                
                std::string zeros(targetDigits - numberPart.length(), '0');
                str.insert(end_pos, zeros); 
            }
        }
        
        start_pos = end_pos + 1;
    }
}

void inversetransposeE(cl_N * a,cl_N * e, long int n){
  
long int i,j,d;
d=1;
  cl_N * acp;
  acp=new cl_N[n*n];

for(i=0;i<=n-1;i++){
  for(j=0;j<=n-1;j++){
    acp[i*n+j]=a[j*n+i];
    if(i==j){e[i*n+j]=1;} else{e[i*n+j]=0;}
  }
}
 
  long int k,i0,i1,xm;
  
  cl_N am,c;

   d = 1;
   for ( k = 0; k < n-1; k++ )
   {

  am=acp[k*n+k]; xm=k;
  for ( i0 = k; i0 <= n-1; i0++ )
  {
    if (abs(am) < abs(acp[i0*n+k]))
    {
      am=acp[i0*n+k]; xm=i0;

  for ( i1 = 0; i1 <= n-1; i1++ )
  {
    c=acp[xm*n+i1]; acp[xm*n+i1]=acp[k*n+i1]; acp[k*n+i1]=c;
    c=e[xm*n+i1]; e[xm*n+i1]=e[k*n+i1]; e[k*n+i1]=c;
  }     
    
      d=d*(-1);
    }
  }
     
      for ( i = k+1; i <= n-1; i++ )
      {
	 acp[i*n+k]=acp[i*n+k]/acp[k*n+k];
	 for ( j = k+1; j <= n-1; j++ )
	 {
	   acp[i*n+j]=acp[i*n+j]-acp[i*n+k]*acp[k*n+j];
	 }
      }
 }

 cl_N x[n];
 cl_N y[n];
 cl_N b[n];
  for ( j = 0; j <= n-1; j++ )
  {  
    for ( i = 0; i <= n-1; i++ )
    {
      b[i]=e[i*n+j];
    }

y[0]=b[0];
  for ( k = 1; k < n; k++)
  {
    y[k]=b[k];
    for ( i = 0; i <= k-1; i++)
    {
      y[k]=y[k]-acp[k*n+i]*y[i];
    }
 }
 
    x[n-1]=y[n-1]/acp[(n-1)*n+n-1];
    for ( k = n-2; k >= 0; k--)
    {
      x[k]=complex(0,0);
      for ( i = k+1; i < n; i++ )
      {
	x[k]=x[k]-acp[k*n+i]*x[i];
      }
      x[k]=(y[k]+x[k])/acp[k*n+k];
    }
  
    for ( i = 0; i <= n-1; i++ )
    {
      e[i*n+j]=x[i];
    }
  }
  
  delete [] acp;
}

void linsolvepE(cl_N * a,cl_N * b,cl_N x[],long int n)
{
  	for(long int k=0;k<n-1;k++)
  	{
   		cl_N am = a[k*n+k];
	 	long int xm=k;
	 	for(long int i=k;i<n;i++)
	 	{
	   		if(abs(am)<abs(a[i*n+k]))
	  		{
	     		am=a[i*n+k];
	     		xm=i;
	   			cl_N c;
				for (long int i=0;i<n;i++)
				{
					c=a[xm*n+i];
					a[xm*n+i]=a[k*n+i];
					a[k*n+i]=c;
	 			}
	 			c=b[xm];
	 			b[xm]=b[k];
	 			b[k]=c;
	   			//d=-d;
	   		}
	 	}
     	for(long int i=k+1;i<n;i++)
     	{
	 		a[i*n+k]/=a[k*n+k];
	 		for(long int j=k+1;j<n;j++)
	 		{
	  			a[i*n+j]-=a[i*n+k]*a[k*n+j];
	 		}
     	}
  	}

	cl_N y[n]; 
  	y[0]=b[0];
 	for(long int k=1;k<n;k++)
 	{
   		y[k]=b[k];
   		for(long int j=0;j<=k-1;j++)
   		{
     		y[k]-=a[k*n+j]*y[j];
   		}
   	}
   	x[n-1]=y[n-1]/a[(n-1)*n+n-1];
   	for(long int k=n-2;k>=0;k--)
 	{
     	x[k]=complex(0,0);
     	for(long int j=k+1;j<n;j++)
     	{
			x[k]-=a[k*n+j]*x[j];
     	}
     	x[k]=(y[k]+x[k])/a[k*n+k];
   }
}

cl_R binomial(cl_R z,long int n,float_format_t prec){
cl_R z1;
cl_R zm=-z;
long int i;
long int n2=abs(n);
cl_R n1=cl_float((cl_I) n2,prec);
cl_R elojel;
if(n%2==0) {elojel=cl_float(1,prec);} else {elojel=cl_float(-1,prec);}
if(n==0){z1=cl_float(1,prec);}else{
if(z>0){z1=z/n1;
for(i=1;i<=n2-1;i++ ){
      z1=z1*((z-i)/( n1-i));
    }}else{ z1=(zm+n1-1)/n1;
for(i=1;i<=n2-1;i++ ){
      z1=z1*(zm+n1-1-i)/(n1- i);
    } z1=elojel*z1;
    }}
    return z1;
}

cl_N cbinomial(cl_N z,long int n,float_format_t prec){
cl_N z1;
cl_N zm;
cl_N egy=complex(cl_float(1,prec),cl_float(0,prec));
cl_N megy=complex(cl_float(-1,prec),cl_float(0,prec));
zm=(-1)*z;
long int i;
long int n2=abs(n);
cl_N n1= abs(n);
cl_N elojel;
if(n%2==0) {elojel=egy;} else {elojel=megy;}
if(n==0){z1=egy;}else{
if(realpart(z)>0){z1=z/n1;
for(i=1;i<=n2-1;i++ ){
      z1=z1*((z-i)/(n1-i));
    }}else{ z1=(zm+n1-1)/n1;
for(i=1;i<=n2-1;i++ ){
      z1=z1*(zm+n1-1-i)/(n1-i);
    } z1=elojel*z1;
    }}
    return z1;
}

cl_N XS(cl_N u){
cl_N r1;
cl_N u2=u*u;
r1=u*(1+sqrt(1-4/u2))/2;
return r1;  }

cl_N X(cl_N u){
cl_N r1;
cl_N u2=u*u;
cl_N Ifel=complex(0,1)/2;
r1=u/2-Ifel*sqrt(4-u2);
return r1;  }

cl_N m1m(long int m){
cl_N r;
if(m % 2 == 0){ r=complex(1,0);}
else{ r=complex(-1,0);}
return r;
}

cl_N Cffunc(int k, int i,int lc,float_format_t prec){
  cl_N k1,i1,pi1,lcs1,r;
  k1=complex(k,0);
  i1=complex(i,0);
  pi1=pi(prec);
  lcs1=complex(lc,0);
  r=cos(pi1*(2*k1+1)*i1/(2*lcs1));
  return r;
};

cl_N kappa(long int n, long int s,float_format_t prec)
{cl_N r,n1,s1;
n1=complex(n,0);
s1=complex(s,0);;
if(s==0){r=complex(1,0); }
else{
     if(n==0){ r=complex(0,0); }
  else{ r=n1/s1*cbinomial(n1+2*s1-1,s-1,prec); } 
  
}
return r;
}

cl_N kappabar(long int n, long int s,float_format_t prec)
{cl_N r,n1,s1,two;
two=cl_float(2,prec);
n1=complex(n,0);
s1=complex(s,0);
if(s==0){r=complex(1,0);}
else{
     if(n==0){r=complex(0,0);}
  else{ 
        r=n1/s1/two*cbinomial(n1/two+2*s1-1,s-1,prec);   
  }
}
return r;
}

cl_N fsigma(long int twiceMta,long int n,long int r,cl_N g,float_format_t prec){
  long int s;
  cl_N R=complex(0,0);
  long int k,q0;
  ldiv_t kq=ldiv(n,2L);
  k=kq.quot;
  q0=kq.rem;

  for(s=0;s<=k-r;s++){ R+=kappabar(twiceMta,s,prec)*kappa(2*r+q0,k-r-s,prec); }
  
  R*=expt(sqrt(g),twiceMta+2*n);
  
  return R;
  
}

void sigmasubfunc(cl_N * sigma,long int twiceMta,long int N00,long int NQ0,cl_N g,float_format_t prec){
  long int intN0p2=ldiv(N00,2L).quot;
  long int NQp1=NQ0+1;
  long int n,r;
  
  for(n=0;n<=NQ0;n++){  
    for(r=0;r<=intN0p2;r++){  sigma[r*NQp1+n]=complex(0,0);
      sigma[r*NQp1+n]+=fsigma(twiceMta,n,r,g,prec);
      
    }
  }
  
}

void kanfunc(cl_N * ksub[4],cl_N * c[4],cl_N * sigmasub[4],long int NQ0,long int N00){
  long int n,k,q0,r,a,intN0p2,intN0p2m1;
  intN0p2=ldiv(N00,2L).quot;
  intN0p2m1=ldiv(N00-1,2L).quot;
  ldiv_t kq;
  long int NQp1=NQ0+1;
  for(a=0;a<=3;a++){
  for(n=0;n<=NQ0;n++){  kq=ldiv(n,2L); 
     q0=kq.rem; 
     if(q0==0){ k=min(kq.quot,intN0p2); }else{ k=min(kq.quot,intN0p2m1); } 
    ksub[a][n]=complex(0,0);
for(r=0;r<=k;r++){  ksub[a][n]+=c[a][2*r+q0]*sigmasub[a][r*NQp1+n];  }    
  }
  }
  }

void kanfuncpart(cl_N * ksub[4],cl_N * c[4],cl_N * sigmasub[4],long int NQ0,long int N00,long int nmin,long int nmax){
  long int n,k,q0,r,a,intN0p2,intN0p2m1;
  intN0p2=ldiv(N00,2L).quot;
  intN0p2m1=ldiv(N00-1L,2L).quot;
  ldiv_t kq;
  long int NQp1=NQ0+1;
  for(a=0;a<=3;a++){
  for(n=nmin;n<=nmax;n++){  kq=ldiv(n,2L); 
     q0=kq.rem; 
     if(q0==0){ k=min(kq.quot,intN0p2); }else{ k=min(kq.quot,intN0p2m1); } 
    ksub[a][n]=complex(0,0);
for(r=0;r<=k;r++){  ksub[a][n]+=c[a][2*r+q0]*sigmasub[a][r*NQp1+n];  }    
  }
  }
  }

void dkanfunc(cl_N * dksub,cl_N * c[4],cl_N * sigmasub[4],long int NQ0,long int N00,long int n){
  long int k,q0,r,a,intN0p2,intN0p2m1;
  intN0p2=ldiv(N00,2L).quot;
  intN0p2m1=ldiv(N00-1L,2L).quot;
  ldiv_t kq;
  long int NQp1=NQ0+1L;
  for(a=0;a<=3;a++){ 
    kq=ldiv(n,2L); 
     q0=kq.rem; 
     if(q0==0){ k=min(kq.quot,intN0p2); }else{ k=min(kq.quot,intN0p2m1); } 
    dksub[a]=complex(0,0);
for(r=0;r<=k-1;r++){  dksub[a]+=c[a][2*r+q0]*sigmasub[a][r*NQp1+n];  }    

  }
  }  

void T41func(cl_N * T41,cl_N * m4k,long int lmax,float_format_t prec)
{ long int k,m,ref;
  for(m=0;m<=2*lmax-3;m++){ ref=ldiv(m,2L).quot;
    for(k=0;k<=lmax-1;k++){
     if(k<=ref){  T41[m*lmax+k]=binomial(cl_float((cl_I) -2*(k+1) ,prec),m-2*k,prec)*m4k[k+1]; }else{ T41[m*lmax+k]=complex(0,0); }
    }
  }
}

void T2func(cl_N * T2,cl_N * m1p4k,long int lmax,float_format_t prec){
  long int l,k,lmm1;
  lmm1=lmax-1;
    for(l=2;l<=lmax;l++){
  for(k=0;k<=lmax-2;k++){ 
    if(k<=l-2){ T2[l*lmm1+k]=cbinomial(cl_float((cl_I) -2*(k+1),prec),2*(l-k-1),prec)*m1p4k[l-k-1];  }else{ T2[l*lmm1+k]=complex(0,0); }
  }  
  }
  
  for(l=0;l<=1;l++){
  for(k=0;k<=lmax-2;k++){ T2[l*lmm1+k]=complex(0,0); }
    }
}

void T1func(cl_N * T1,cl_N * m1p4k,long int lmax,float_format_t prec){
  long int l,k,lmm1;
  lmm1=lmax-1;
    for(l=2;l<=lmax;l++){
  for(k=0;k<=lmax-2;k++){ 
    if(k<=l-2){ T1[l*lmm1+k]=cbinomial(cl_float((cl_I) -2*(k+1),prec),2*(l-k)-1,prec)*m1p4k[l-k-1];  }else{ T1[l*lmm1+k]=complex(0,0); }
  }  
  }
  
  for(l=0;l<=1;l++){
  for(k=0;k<=lmax-2;k++){ T1[l*lmm1+k]=complex(0,0); }}
}

void Y1func(cl_N * Y1,cl_N * m1p4k,long int Lmax,float_format_t prec){
  long int l,k,Lmp1;
  Lmp1=Lmax+1;
    for(l=1;l<=Lmax;l++){
  for(k=0;k<=Lmax;k++){ 
    if(k<=l-1){ Y1[l*Lmp1+k]=cbinomial(cl_float((cl_I) -2*k-1,prec),2*(l-k)+1,prec)*m1p4k[l-k];  }else{ Y1[l*Lmp1+k]=complex(0,0); }
  }  
  }
  
  for(k=0;k<=Lmax;k++){ Y1[0*Lmp1+k]=complex(0,0); }
}

void Y2func(cl_N * Y2,cl_N * m1p4k,long int Lmax,float_format_t prec){
  long int l,k,Lmp1;
  Lmp1=Lmax+1;
    for(l=1;l<=Lmax;l++){
  for(k=0;k<=Lmax;k++){ 
    if(k<=l-1){ Y2[l*Lmp1+k]=cbinomial(cl_float((cl_I) -2*k-1,prec),2*(l-k),prec)*m1p4k[l-k];  }else{ Y2[l*Lmp1+k]=complex(0,0); }
  }  
  }
  
  for(k=0;k<=Lmax;k++){ Y2[0*Lmp1+k]=complex(0,0); }
}

void Y31func(cl_N * Y31,cl_N * m4k,long int Lmax,float_format_t prec){
  long int m,k,Lmp1,kLm,ref;
  Lmp1=Lmax+1;
  kLm=2*Lmax;
    for(m=0;m<=kLm;m++){ if(m==0){ ref=-1L;}else{ ref=ldiv(m-1L,2L).quot; }
  for(k=0;k<=Lmax;k++){ 
    if(k<=ref){ Y31[m*Lmp1+k]=cbinomial(cl_float((cl_I) -2*k-1,prec),m-2*k-1,prec)*m4k[k];  }else{ Y31[m*Lmp1+k]=complex(0,0); }
  }  
  }
  
  for(k=0;k<=Lmax;k++){ Y31[0*Lmp1+k]=complex(0,0); }
}

void S1func(cl_N * S1,cl_N * ip2n,long int NQ0,float_format_t prec){
  long int n,j,NQm1;
  NQm1=NQ0-1;
  for(n=0;n<=NQ0;n++){
   for(j=0;j<=NQ0-2;j++) {
     if(j<=n-2){ S1[n*NQm1+j]=cbinomial(cl_float((cl_I) -j-1,prec),n-j-1,prec)*ip2n[n-j-1]; }else{ S1[n*NQm1+j]=complex(0,0); }
  }
  }
}

void S31func(cl_N * S31,cl_N * m2ij,long int NQ0,float_format_t prec){
  long int k,j,NQm1;
  NQm1=NQ0-1;
  for(k=0;k<=NQ0-2;k++){
    for(j=0;j<=NQ0-2;j++){
      if(j<=k){ S31[k*NQm1+j]=cbinomial(cl_float((cl_I) -j-1,prec),k-j,prec)*m2ij[j+1];  }else{ S31[k*NQm1+j]=complex(0,0); }
    }
  }
  
}

void JfRaconstructorwl(long int i,long int ni,cl_N * Jf,cl_N R[4],cl_N A[4],cl_N Af[4],cl_N BB[4][4],cl_N dqhat[4][4],cl_N dk[4],cl_N dkf[4],cl_N dF12[4],cl_N trnull[4],cl_N * gvminmax){
  
  int a,b0;
  
  cl_N ZA,ABB;
  
  ZA=complex(0,0);
  ABB=complex(0,0);
  
  for(a=0;a<=3;a++){ ZA+=trnull[a]*A[a]; ABB+=Af[a]*BB[a][i]; }
  
  
  
 for(a=0;a<=3;a++){ R[a]=gvminmax[a]*(trnull[a]*ABB+m1m(a+ni)*BB[3-a][i]*ZA); }
  
  
  
cl_N ZdF=complex(0,0); 
cl_N Zdk=complex(0,0); 
cl_N BBdk=complex(0,0);  
cl_N Zdqhat=complex(0,0);

for(a=0;a<=3;a++){ ZdF+=trnull[a]*dF12[a]; 
                   Zdk+=trnull[a]*dk[a];
		   BBdk+=BB[a][i]*dkf[a];
}

for(a=0;a<=3;a++){ 
for(b0=0;b0<=3;b0++){  

    Zdqhat+=trnull[a]*A[a]*Af[b0]*BB[b0][i]*dqhat[a][b0];
 
}
}

Jf[0]=ZdF-Zdk*ABB-ZA*BBdk-Zdqhat;

}

void nullTRvectorfunc(long int i,cl_N A[4],cl_N alfa[4][4],cl_N beta[4][4],cl_N v0[4]){

switch(i){  
  

  case 0:  {
  

   
   
   v0[0]=alfa[0][0]*alfa[0][2]*alfa[0][3]*beta[1][3]*beta[2][1]*beta[2][3]/A[0];
   v0[1]=alfa[1][0]*alfa[1][2]*alfa[1][3]*beta[0][2]*beta[0][3]*beta[2][3]/A[1];
   v0[2]=alfa[2][0]*alfa[2][2]*alfa[2][3]*beta[0][3]*beta[1][0]*beta[1][3]/A[2];
   v0[3]=alfa[3][0]*alfa[3][2]*alfa[3][3]*beta[0][1]*beta[0][2]*beta[1][2]/A[3];   

v0[0]=v0[0]/v0[3];
v0[1]=v0[1]/v0[3];
v0[2]=v0[2]/v0[3];
v0[3]=v0[3]/v0[3];
 break; }

  case 1:{

   
   v0[0]=alfa[0][1]*alfa[0][2]*alfa[0][3]*beta[1][3]*beta[2][1]*beta[2][3]/A[0];
   v0[1]=alfa[1][1]*alfa[1][2]*alfa[1][3]*beta[0][2]*beta[0][3]*beta[2][3]/A[1];
   v0[2]=alfa[2][1]*alfa[2][2]*alfa[2][3]*beta[0][3]*beta[1][0]*beta[1][3]/A[2];
   v0[3]=alfa[3][1]*alfa[3][2]*alfa[3][3]*beta[0][1]*beta[0][2]*beta[1][2]/A[3];   

v0[0]=v0[0]/v0[3];
v0[1]=v0[1]/v0[3];
v0[2]=v0[2]/v0[3];
v0[3]=v0[3]/v0[3];
 break; }

  case 2:{

   
   
   v0[0]=alfa[0][0]*alfa[0][1]*alfa[0][2]*beta[1][2]*beta[1][3]*beta[2][3]/A[0];
   v0[1]=alfa[1][0]*alfa[1][1]*alfa[1][2]*beta[0][3]*beta[2][0]*beta[2][3]/A[1];
   v0[2]=alfa[2][0]*alfa[2][1]*alfa[2][2]*beta[0][1]*beta[0][3]*beta[1][3]/A[2];
   v0[3]=alfa[3][0]*alfa[3][1]*alfa[3][2]*beta[0][2]*beta[1][0]*beta[1][2]/A[3];   

v0[0]=v0[0]/v0[3];
v0[1]=v0[1]/v0[3];
v0[2]=v0[2]/v0[3];
v0[3]=v0[3]/v0[3];
 
break;    
  }
  
  case 3:{

   
   
   v0[0]=alfa[0][0]*alfa[0][1]*alfa[0][3]*beta[1][3]*beta[2][1]*beta[2][3]/A[0];
   v0[1]=alfa[1][0]*alfa[1][1]*alfa[1][3]*beta[0][2]*beta[0][3]*beta[2][3]/A[1];
   v0[2]=alfa[2][0]*alfa[2][1]*alfa[2][3]*beta[0][3]*beta[1][0]*beta[1][3]/A[2];
   v0[3]=alfa[3][0]*alfa[3][1]*alfa[3][3]*beta[0][1]*beta[0][2]*beta[1][2]/A[3];   
   

v0[0]=v0[0]/v0[3];
v0[1]=v0[1]/v0[3];
v0[2]=v0[2]/v0[3];
v0[3]=v0[3]/v0[3];

break;
    
  }

}

}

cl_N norma2(cl_N * E,long int N00){
  long int n;
  cl_N r;
  
  r=complex(0,0);
  
  for(n=0;n<=N00-1;n++){ r+=E[n]*conjugate(E[n]); }
  
  return r;
}

void T5funci(cl_N * T5,cl_N * alfaais,cl_N * m1p4k,long int lmax){
  long int a,l,m,ref,lmp1;
  lmp1=lmax+1;
  
  for(a=0;a<=3;a++){
  
  for(l=2;l<=lmax;l++){ ref=2*l-3;
  for(m=0;m<=2*lmax-3;m++){ 
        if(m<=ref) {T5[((m*lmp1+l)*4+a)]=alfaais[((2*l-m-1)*4+a)]*m1p4k[l];} else{ T5[((m*lmp1+l)*4+a)]=complex(0,0); } 
    }  
  }
  
for(l=0;l<=1;l++){ 
  for(m=0;m<=2*lmax-3;m++){ 
         T5[((m*lmp1+l)*4+a)]=complex(0,0); 
    }  
  }  
  
}

}

void T3funci(cl_N * T3,cl_N * alfaais,cl_N * m1p4k,long int lmax){
  long int a,l;
  for(a=0;a<=3;a++){
   
  for(l=0;l<=lmax;l++){ T3[(l*4+a)]=alfaais[((2*l+1)*4+a)]*m1p4k[l]; }
   
  }
} 

void F1psiLR(long int i,long int l,cl_N * F12l,cl_N BB[4][4],cl_N  alfa[4][4],cl_N * b,cl_N * T1,cl_N * T2,cl_N * T3,cl_N * T41,cl_N * T5,long int NQ0,long int NQmax){
  long int a,k,m,ref;
  cl_N mI=complex(0,-1);
  cl_N T1s,T2s,T3s,T4s,T4spart;
  long int lmax=ldiv(NQmax,2L).quot;
  
  long int lmp1=ldiv(NQ0,2L).quot+1L;
  long int lmm1=lmax-1;
  
    for(a=0;a<=3;a++){ 
      
      T1s=complex(0,0);
      for(k=0;k<=l-2;k++){ T1s+=b[(2*(k+1)*4+a)]*T1[l*lmm1+k]; }
	
T2s=complex(0,0);	
for(k=0;k<=l-2;k++){ T2s+=b[(2*(k+1)*4+a)]*T2[l*lmm1+k]; }
T2s*=alfa[a][i];	

T3s=b[(0*4+a)]*T3[(l*4+a)];

T4s=complex(0,0);

for(m=0;m<=2*l-3;m++){ ref=ldiv(m,2L).quot;      T4spart=complex(0,0);
  for(k=0;k<=ref;k++){ T4spart+=b[(2*(k+1)*4+a)]*T41[m*lmax+k]; }
T4s+=T5[((m*lmp1+l)*4+a)]*T4spart;
}

F12l[a]=mI*BB[a][i]*(T1s+T2s+T3s+T4s);	

    }
  
} 

void Y32funci(cl_N * Y32,cl_N * alfaais,cl_N * m1p4k,long int Lmax){
  long int a,l,m,kLm,Lmp;
  Lmp=Lmax+1;
  kLm=2*Lmax;
  
  
 for(a=0;a<=3;a++){
   for(l=0;l<=Lmax;l++){
     for(m=0;m<=kLm;m++){
       if(m<=2*l){ Y32[((m*Lmp+l)*4+a)]=alfaais[((2*l+2-m)*4+a)]*m1p4k[l];   }else{ Y32[((m*Lmp+l)*4+a)]=complex(0,0); }
    }
   } 
  }
}               

void F1ptliLR(long int i,long int l,cl_N * F12lp1,cl_N BB[4][4],cl_N  alfa[4][4],cl_N * b,cl_N * Y1,cl_N * Y2,cl_N * Y31,cl_N * Y32,long int NQ0,long int NQmax){
  long int a,k,m,ref;
  cl_N mI=complex(0,-1);
  cl_N T1s,T2s,T3s,T3spart;
  
  long int Lmax=ldiv((NQmax-1L),2L).quot;
  long int Lmp1=Lmax+1;
  
  long int Lmp1i=ldiv((NQ0-1L),2L).quot+1L;
   
    for(a=0;a<=3;a++){ 
      
      T1s=complex(0,0);
      for(k=0;k<=l-1;k++){ T1s+=b[((2*k+1)*4+a)]*Y1[l*Lmp1+k]; }
	
T2s=complex(0,0);	
for(k=0;k<=l-1;k++){ T2s+=b[((2*k+1)*4+a)]*Y2[l*Lmp1+k]; }
T2s*=alfa[a][i];	

T3s=complex(0,0);

for(m=0;m<=2*l;m++){ if(m==0){ ref=-1L; }else{ ref=ldiv(m-1L,2L).quot; } 
T3spart=complex(0,0);
  for(k=0;k<=ref;k++){ T3spart+=b[((2*k+1)*4+a)]*Y31[m*Lmp1+k]; }
T3s+=Y32[((m*Lmp1i+l)*4+a)]*T3spart;
}

F12lp1[a]=mI*BB[a][i]*(T1s+T2s+T3s);	

    }
}     

void S1nfunci(cl_N * S1n,cl_N * alfaais,cl_N * ip2n,long int NQ0){
  long int a,n;
  for(a=0;a<=3;a++){
    
  for(n=0;n<=NQ0;n++){
S1n[(n*4+a)]=alfaais[(n*4+a)]*ip2n[n];    
  }
 
  }
}  

void S32funci(cl_N * S32,cl_N * alfaais,cl_N * ip2n,long int NQ0){
  long int a,n,k,NQm1;
  NQm1=NQ0-1;
  for(a=0;a<=3;a++){

      for(n=0;n<=NQ0;n++){
	for(k=0;k<=NQ0-2;k++){
	  if(k<=n-2){ S32[((n*NQm1+k)*4+a)]=alfaais[((n-k-1)*4+a)]*ip2n[n]; }else{ S32[((n*NQm1+k)*4+a)]=complex(0,0); }
	}
      }

  }
}           

void F2miLR(long int i,long int m,cl_N * F2m,cl_N AA[4][4],cl_N BB[4][4],cl_N * b,cl_N * q,cl_N * S1n,cl_N * S1,cl_N * S31,cl_N * S32,long int NQ0,long int NQmax){
  long int a,b0,n,k,j,NQm1,NQm1i;
  NQm1=NQmax-1;
  NQm1i=NQ0-1;
  cl_N S0s,S1s,S2s,S3s,S3spart,Sq;
  
  for(a=0;a<=3;a++){  F2m[a]=complex(0,0);
    for(b0=0;b0<=3;b0++){
      
      S0s=complex(0,0);
    if(m>=2){ for(n=1;n<=m-1;n++){S0s+=b[(n*4+b0)]*q[((m-n)*4+a)*4+b0];    }}else{}  
    
    Sq=complex(0,0);
    
    for(n=0;n<=m;n++){
      
      S1s=S1n[(n*4+b0)];
      
      S2s=complex(0,0);
      
      for(j=0;j<=n-2;j++){
	S2s+=b[((j+1)*4+b0)]*S1[n*NQm1+j];
      }
      
     
     S3s=complex(0,0);
      
      for(k=0;k<=n-2;k++){ S3spart=complex(0,0);
	for(j=0;j<=k;j++){
	  S3spart+=b[((j+1)*4+b0)]*S31[k*NQm1+j];
	}
S3s+=S32[((n*NQm1i+k)*4+b0)]*S3spart;
}
      
Sq+=q[((m-n)*4+a)*4+b0]*(S1s+S2s+S3s);	
      
}

F2m[a]+=AA[a][b0]*BB[b0][i]*(S0s+Sq);      
      
      
    }
       
      }
   
}  
#ifdef OPT_F4
/* [F4] 2026-12-01. F2miLR with two caches per i, local to one call of a
   Q function (the caller allocates them for the four i and frees them at the end of its b-recursion).
   Wc[n*4+b0]  = the bracket (S1s+S2s)+S3s of F2miLR for (b0,n): it reads S1n, S1, S32 (tables fixed during the call) and
                 b[1..n-1]; formed at the call m == n (n = 0 and n = 1 at m == 1), when b[1..n-1] are final, and reused for
                 every later m and every a.
   S3c[k*4+b0] = the S3spart of F2miLR for (b0,k): it reads S31 and b[1..k+1]; formed once, at the call m == k+2 (the k that
                 W(n = m) needs first; b[1..m-1] are final then).
   The calls for one i come with m = 1, 2, ..., in order (the sweeps m < n0, m = n0, m > n0 of the caller), interleaved over i.
   Every kept operation has the operands of F2miLR in its order: each sum from complex(0,0) in the original index order, the
   bracket S1s+S2s+S3s evaluated left to right, Sq += q*W with the same two factors. S0s and the a-loop are F2miLR's lines. */
void F2miLR_F4(long int i,long int m,cl_N * F2m,cl_N AA[4][4],cl_N BB[4][4],cl_N * b,cl_N * q,cl_N * S1n,cl_N * S1,cl_N * S31,cl_N * S32,long int NQ0,long int NQmax,
               cl_N * Wc,cl_N * S3c){
  long int a,b0,n,k,j,NQm1,NQm1i,nlo;
  NQm1=NQmax-1;
  NQm1i=NQ0-1;
  cl_N S0s,S1s,S2s,S3s,S3spart,Sq;

  /* the new cache entries of this call: W(n) for n = nlo..m, and with it S3spart(k = n-2) */
  if(m==1){ nlo=0; }else{ nlo=m; }
  for(n=nlo;n<=m;n++){
    for(b0=0;b0<=3;b0++){
      if(n>=2){ k=n-2; S3spart=complex(0,0);
        for(j=0;j<=k;j++){
          S3spart+=b[((j+1)*4+b0)]*S31[k*NQm1+j];
        }
        S3c[k*4+b0]=S3spart;
      }

      S1s=S1n[(n*4+b0)];

      S2s=complex(0,0);
      for(j=0;j<=n-2;j++){
        S2s+=b[((j+1)*4+b0)]*S1[n*NQm1+j];
      }

      S3s=complex(0,0);
      for(k=0;k<=n-2;k++){
        S3s+=S32[((n*NQm1i+k)*4+b0)]*S3c[k*4+b0];
      }

      Wc[n*4+b0]=S1s+S2s+S3s;
    }
  }

  for(a=0;a<=3;a++){  F2m[a]=complex(0,0);
    for(b0=0;b0<=3;b0++){

      S0s=complex(0,0);
    if(m>=2){ for(n=1;n<=m-1;n++){S0s+=b[(n*4+b0)]*q[((m-n)*4+a)*4+b0];    }}else{}

    Sq=complex(0,0);

    for(n=0;n<=m;n++){
#ifdef NEG_CONTROL
      /* [F4] NEGATIVE CONTROL (deliberate): for n == m >= 2 the cache entry n-1 is read in place of n */
      if(n==m && m>=2){ Sq+=q[((m-n)*4+a)*4+b0]*Wc[(n-1)*4+b0]; }else{ Sq+=q[((m-n)*4+a)*4+b0]*Wc[n*4+b0]; }
#else
      Sq+=q[((m-n)*4+a)*4+b0]*Wc[n*4+b0];
#endif
    }

F2m[a]+=AA[a][b0]*BB[b0][i]*(S0s+Sq);

    }
  }
}
#endif /* OPT_F4 */

void dF2mi(long int m,long int i,cl_N * dF2m,cl_N AA[4][4],cl_N BB[4][4],cl_N * b,cl_N * q,cl_N * S1n,cl_N * S1,cl_N * S31,cl_N * S32,long int NQ0,long int NQmax){
  long int a,b0,n,k,j,NQm1,NQm1i;
  NQm1i=NQ0-1;
  NQm1=NQmax-1;
  cl_N S0s,S1s,S2s,S3s,S3spart,Sq;
  
  
  for(a=0;a<=3;a++){  dF2m[a]=complex(0,0);
    for(b0=0;b0<=3;b0++){
      
      S0s=complex(0,0);
    if(m>=2){ for(n=1;n<=m-1;n++){S0s+=b[(n*4+b0)]*q[((m-n)*4+a)*4+b0];    }}else{}  
    
    Sq=complex(0,0);
    
    for(n=1;n<=m;n++){
      
      S1s=S1n[(n*4+b0)];
      
      S2s=complex(0,0);
      
      for(j=0;j<=n-2;j++){
	S2s+=b[((j+1)*4+b0)]*S1[n*NQm1+j];
      }
      
     
     S3s=complex(0,0);
      
      for(k=0;k<=n-2;k++){ S3spart=complex(0,0);
	for(j=0;j<=k;j++){
	  S3spart+=b[((j+1)*4+b0)]*S31[k*NQm1+j];
	}
S3s+=S32[((n*NQm1i+k)*4+b0)]*S3spart;
}
      
Sq+=q[((m-n)*4+a)*4+b0]*(S1s+S2s+S3s);	
      
}

dF2m[a]+=AA[a][b0]*BB[b0][i]*(S0s+Sq);            
      
    }
    
    
      }
   
  
}  

void totalscTmakerLRi(long int i,cl_N AA[4][4],cl_N B[4][4],cl_N alfa[4][4],long int NQ0,cl_N * scT){
long int m;
long int a,b0;
cl_N II=complex(0,1);
for(m=0;m<=NQ0;m++){
for(a=0;a<=3;a++){
for(b0=0;b0<=3;b0++){  if(m==0){scT[((m)*4+a)*4+b0]=complex(0,0);}
else{  if(a==b0){scT[((m)*4+a)*4+b0]=AA[a][b0]*B[b0][i]-II*B[a][i]*(m-alfa[a][i]);  }
       else{ scT[((m)*4+a)*4+b0]=AA[a][b0]*B[b0][i]; }     }
}
}

}  
}    

void AlfatoTLRi(long int i,cl_N alfa[4][4],cl_N * alfaais,cl_N * T3,cl_N * T5,cl_N * Y32,cl_N * S1n,cl_N * S32,cl_N * ip2n,cl_N * m1p4k,long int lmax,long int Lmax,long int NQ0,float_format_t prec){

  long int a,m;

for(a=0;a<=3;a++){
  
    for(m=0;m<=NQ0+1;m++){ alfaais[(m*4+a)]=cbinomial(alfa[a][i],m,prec); 
      
    }

}

T5funci(T5,alfaais,m1p4k,lmax);

T3funci(T3,alfaais,m1p4k,lmax);

Y32funci(Y32,alfaais,m1p4k,Lmax);

S1nfunci(S1n,alfaais,ip2n,NQ0);

S32funci(S32,alfaais,ip2n,NQ0);

}

void cfixPP(long int a0,long int m,cl_N * c[4],cl_N two){
    
cl_N r1;
cl_N r2;
long int a,n;

r1=complex(0,0);

for(n=1;n<=m-1;n++){

for(a=0;a<=3;a++){ 
    
    r1+=c[a][n]*m1m(1+a+m-n)*c[3-a][m-n];  
    
    
}

}

    
r2=complex(0,0);
for(a=0;a<=a0-1;a++){ r2+=c[a][m]*m1m(a+1)*c[3-a][0];  }
for(a=a0+1;a<=3;a++){ r2+=c[a][m]*m1m(a+1)*c[3-a][0];  }

r2*=two;

c[a0][m]=m1m(a0)/two/c[3-a0][0]*(r1+r2);

} 

void cfixPP_RR(cl_N * Rest,cl_N * Rcan,long int m,cl_N * c[4],cl_N two){
    
cl_N r1;
cl_N r2;
long int a,n;

r1=complex(0,0);

for(n=1;n<=m-1;n++){

for(a=0;a<=3;a++){ 
    
    r1-=c[a][n]*m1m(1+a+m-n)*c[3-a][m-n];
    
    
}

}

Rest[0]=r1;

for(a=0;a<=3;a++){  Rcan[a]=two*m1m(a+1)*c[3-a][0];  }
    

} 

void QdoubleLRujicmcl(cl_N * Qlower,cl_N * Qtlower,cl_N A[4],cl_N Af[4],cl_N AA[4][4],cl_N BB[4][4],cl_N alfa[4][4],cl_N * c[4],cl_N * cf[4],cl_N * sigmasub[4],cl_N * sigmasup[4],cl_N * PaT,cl_N * PtaT,cl_N * PujT,cl_N * PfaT,cl_N * PftaT,cl_N * PfujT,cl_N * T1,cl_N * T2,cl_N * T41,cl_N * T3[4],cl_N * T5[4],cl_N * Y1,cl_N * Y2,cl_N * Y31,cl_N * Y32[4],cl_N * S1n[4],cl_N * S1,cl_N * S31,cl_N * S32[4],cl_N * TuANIn[4],cl_N * TuMiMaNI,cl_N g,long int N00,long int NQ0[2],long int NQmax,unsigned long int * NI,unsigned long int NImax,long int lc,cl_N lambda0[4],long int * niminmax,cl_N * gvmin,cl_N * gvmax,cl_N trnullmin[4],cl_N trnullmax[4],cl_N * scTm[4],float_format_t prec,cl_N * TuANInshift[4],cl_N * TuMiMaNIshift,cl_N * Qalfadev,long int * ifromPP,cl_N * shT,int s4,cl_N * Qup[4][4]){
  
  long int i,a,m,n,k,j,b0; 
#ifdef PROTO_TIMERS
PT_START(pt_rtot); // [PROTO_TIMERS] 2026-12-01
#endif
  
  long int imin,imax,n0;
  
  n0=niminmax[0];
  imin=niminmax[1];
  imax=niminmax[2];

  cl_N two=cl_float(2,prec);

  long int jn0=ldiv(min(n0-1,N00),2L).quot;
  long int jN0=ldiv(N00,2L).quot;
  
 for(j=0;j<=jn0;j++){ cfixPP(ifromPP[j],1+2*j,c,two); 
                cf[3-ifromPP[j]][1+2*j]=m1m(ifromPP[j]+1)*c[ifromPP[j]][1+2*j]; 
}
  
  

  
  
  
  
  
  
  
cl_N * ksub[4];
cl_N * ksup[4];

for(a=0;a<=3;a++){ ksub[a]=new cl_N[NQmax+1]; }
for(a=0;a<=3;a++){ ksup[a]=new cl_N[NQmax+1]; }
		   
kanfuncpart(ksub,c,sigmasub,NQmax,N00,0,min(n0-1,NQmax));
kanfuncpart(ksup,cf,sigmasup,NQmax,N00,0,min(n0-1,NQmax));

cl_N * q=new cl_N[4*4*(1+NQmax)];

for(a=0;a<=3;a++){
  for(b0=0;b0<=3;b0++){ 
    for(n=0;n<=min(n0-1,NQmax);n++){  q[(n*4+a)*4+b0]=complex(0,0);
    
    for(m=0;m<=n;m++){  q[(n*4+a)*4+b0]+=ksub[a][m]*ksup[b0][n-m];  } 
      
      q[(n*4+a)*4+b0]/=AA[a][b0];
      
    }
  }
}   

cl_N * b[4];

for(i=0;i<=3;i++) { b[i]=new cl_N[4*(NQ0[i]+1)]; }
#ifdef OPT_F4
cl_N * f4W[4]; cl_N * f4S3[4]; // [F4] 2026-12-01: the caches of F2miLR_F4 for the four i, allocated and freed in this call (private to its thread)
for(i=0;i<=3;i++){ long int f4M=(NQ0[i]>n0 ? NQ0[i] : n0); f4W[i]=new cl_N[4*(f4M+1)]; f4S3[i]=new cl_N[4*(f4M+1)]; } // [F4] 2026-12-01: m <= max(NQ0[i],n0) in the three sweeps; Wc reads n <= m, S3c k <= m-2
#endif

for(i=0;i<=3;i++){
for(m=0;m<=NQ0[i];m++){
for(a=0;a<=3;a++){
 if(m==0){b[i][(m*4+a)]=complex(1,0); } else{b[i][(m*4+a)]=complex(0,0); } 
}
}
}		   
		   
cl_N x4[4];
cl_N v4[4];
cl_N M4[4][4];

cl_N x3[3];
cl_N v3[3];
cl_N M3[3][3];

cl_N * f1=new cl_N[4];
cl_N * f2=new cl_N[4];

 long int l0;
 

for(i=0;i<=3;i++){
  
  for(m=1;m<=n0-1;m++){

  
#ifdef PROTO_TIMERS
PT_START(pt_rf2a); // [PROTO_TIMERS] 2026-12-01
#endif
#ifdef OPT_F4
F2miLR_F4(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax,f4W[i],f4S3[i]); // [F4] 2026-12-01
#else
F2miLR(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax);  
#endif
#ifdef PROTO_TIMERS
PT_RSTOP(PT_R_F2,pt_rf2a); // [PROTO_TIMERS] 2026-12-01
#endif
  
#ifdef PROTO_TIMERS
PT_START(pt_rf1a); // [PROTO_TIMERS] 2026-12-01
#endif
if(m%2==0){ l0=ldiv(m,2L).quot;  F1psiLR(i,l0,f1,BB,alfa,b[i],T1,T2,T3[i],T41,T5[i],NQ0[i],NQmax); }
else{ l0=ldiv(m-1,2L).quot; F1ptliLR(i,l0,f1,BB,alfa,b[i],Y1,Y2,Y31,Y32[i],NQ0[i],NQmax);  }  
#ifdef PROTO_TIMERS
PT_RSTOP(PT_R_F1,pt_rf1a); // [PROTO_TIMERS] 2026-12-01
#endif
 
  for(a=0;a<=3;a++){ v4[a]=f1[a]-f2[a];} 
    
  for(a=0;a<=3;a++){for(b0=0;b0<=3;b0++){  M4[a][b0]=scTm[i][((m)*4+a)*4+b0];   } }   
    

linsolvepE(&M4[0][0],&v4[0],x4,4); 

for(a=0;a<=3;a++){ b[i][(m*4+a)]=x4[a];}
      
}
  
  
}

cl_N R[4];

cl_N * Jf=new cl_N[1];

cl_N * f1aux=new cl_N[4];

cl_N dk[4];
cl_N dqhat[4][4];
cl_N dF12[4];

cl_N dkf[4];

for(a=0;a<=3;a++){ dk[a]=complex(0,0); dF12[a]=complex(0,0); R[a]=complex(0,0); 
  for(b0=0;b0<=3;b0++){ dqhat[a][b0]=complex(0,0); }
}

dkanfunc(&dk[0],c,sigmasub,NQmax,N00,n0);
dkanfunc(&dkf[0],cf,sigmasup,NQmax,N00,n0);

dF2mi(n0,imin,&dF12[0],AA,BB,b[imin],q,S1n[imin],S1,S31,S32[imin],NQ0[imin],NQmax);  

#ifdef PROTO_TIMERS
PT_START(pt_rf1b); // [PROTO_TIMERS] 2026-12-01
#endif
if(m%2==0){ l0=ldiv(n0,2L).quot;  F1psiLR(imin,l0,f1aux,BB,alfa,b[imin],T1,T2,T3[imin],T41,T5[imin],NQ0[imin],NQmax); }
else{ l0=ldiv(n0-1,2L).quot; F1ptliLR(imin,l0,f1aux,BB,alfa,b[imin],Y1,Y2,Y31,Y32[imin],NQ0[imin],NQmax);  }  
#ifdef PROTO_TIMERS
PT_RSTOP(PT_R_F1,pt_rf1b); // [PROTO_TIMERS] 2026-12-01
#endif

for(a=0;a<=3;a++){ dF12[a]=f1aux[a]-dF12[a]; }

for(a=0;a<=3;a++){
  for(b0=0;b0<=3;b0++){   dqhat[a][b0]=complex(0,0);
    
    for(j=1;j<=n0-1;j++)
      { dqhat[a][b0]+=ksub[a][j]*ksup[b0][n0-j];  }
    
    dqhat[a][b0]/=AA[a][b0];
                         
  }
}

JfRaconstructorwl(imin,n0,Jf,R,A,Af,BB,dqhat,dk,dkf,dF12,trnullmin,gvmin);

if(n0 % 2 ==0){

Jf[0]-=c[0][n0]*R[0];

for(a=2;a<=3;a++){   Jf[0]-=c[a][n0]*R[a];  }

c[1][n0]=Jf[0]/R[1];

cf[3-1][n0]=m1m(1+n0)*c[1][n0];

}
else{
    
 cl_N * Rest=new cl_N[1];

cl_N Rcan[4];

cl_N * Modd=new cl_N[2*2];

cl_N * Jodd=new cl_N[2];

cl_N * Sodd=new cl_N[2];   
    
cfixPP_RR(Rest,Rcan,n0,c,two);    
    
    
    
    
    
 Modd[0*2+0]=Rcan[1];   
 Modd[0*2+1]=Rcan[ifromPP[jn0]];
 
 Modd[1*2+0]=R[1];   
Modd[1*2+1]=R[ifromPP[jn0]];  

    

for(a=0;a<=3;a++){  if(a==ifromPP[jn0] || a==1 ){ ; }else{Rest[0]-=Rcan[a]*c[a][n0]; } }

Jodd[0]=Rest[0];

for(a=0;a<=3;a++){  if(a==ifromPP[jn0] || a==1 ){ ; }else{Jf[0]-=R[a]*c[a][n0]; } }

Jodd[1]=Jf[0];

linsolvepE(Modd,Jodd,Sodd,2);

c[1][n0]=Sodd[0];
c[ifromPP[jn0]][n0]=Sodd[1];  

cf[3-1][n0]=m1m(1+n0)*c[1][n0];
cf[3-ifromPP[jn0]][n0]=m1m(ifromPP[jn0]+n0)*c[ifromPP[jn0]][n0];

delete [] Rest;

delete []  Modd;

delete [] Jodd;

delete [] Sodd;

}

for(j=jn0+1;j<=jN0-1;j++){ cfixPP(ifromPP[j],1+2*j,c,two); 
                cf[3-ifromPP[j]][1+2*j]=m1m(ifromPP[j]+1)*c[ifromPP[j]][1+2*j]; 
}

kanfuncpart(ksub,c,sigmasub,NQmax,N00,n0,NQmax);
kanfuncpart(ksup,cf,sigmasup,NQmax,N00,n0,NQmax);
 

for(a=0;a<=3;a++){
  for(b0=0;b0<=3;b0++){ 
    for(n=n0;n<=NQmax;n++){  q[(n*4+a)*4+b0]=complex(0,0);
    
    for(m=0;m<=n;m++){  q[(n*4+a)*4+b0]+=ksub[a][m]*ksup[b0][n-m];  } 
      
      q[(n*4+a)*4+b0]/=AA[a][b0];
      
    }
  }
}   

for(i=0;i<=3;i++){ 
for(m=n0;m<=n0;m++){

#ifdef PROTO_TIMERS
PT_START(pt_rf2b); // [PROTO_TIMERS] 2026-12-01
#endif
#ifdef OPT_F4
F2miLR_F4(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax,f4W[i],f4S3[i]); // [F4] 2026-12-01
#else
F2miLR(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax);
#endif
#ifdef PROTO_TIMERS
PT_RSTOP(PT_R_F2,pt_rf2b); // [PROTO_TIMERS] 2026-12-01
#endif
  

#ifdef PROTO_TIMERS
PT_START(pt_rf1c); // [PROTO_TIMERS] 2026-12-01
#endif
if(m==n0 && i==imin){ for(a=0;a<=3;a++){ f1[a]=f1aux[a]; } }else{  
  if(m%2==0){ l0=ldiv(m,2L).quot;   
                                   F1psiLR(i,l0,f1,BB,alfa,b[i],T1,T2,T3[i],T41,T5[i],NQ0[i],NQmax);   
  }
else{ l0=ldiv(m-1L,2L).quot; 
                             F1ptliLR(i,l0,f1,BB,alfa,b[i],Y1,Y2,Y31,Y32[i],NQ0[i],NQmax);  
}  }
#ifdef PROTO_TIMERS
PT_RSTOP(PT_R_F1,pt_rf1c); // [PROTO_TIMERS] 2026-12-01
#endif

  
  for(a=0;a<=3;a++){ v4[a]=f1[a]-f2[a];} 
        

for(a=0;a<=3;a++){for(b0=0;b0<=3;b0++){  M4[a][b0]=scTm[i][((m)*4+a)*4+b0];   } } 
    
#ifdef PINSING
/* [PINSING] Date: 2026-11-23. As in the Mathematica package ("the package" below; its DoQailarge): at the singular level m = n0, for the columns imin and imax only, the 4x4 is solved with the row of the left-null direction replaced by the equation x_pin = 0. adj = the adjugate of M4 (sixteen 3x3 minors, exact formulas); M4 of rank 3 gives adj = r l^T: r = the column of adj with the largest norm (M4 r = 0), l = the row of adj with the largest norm (l^T M4 = 0) (norm: the sum of |.|^2). pin = argmax_k |r[k]*BB[k][i]| (the package's pin in its normalisation B = BB*b), drop = argmax_k |l[k]| (ties: the lowest index). M4[drop][*] = e_pin, v4[drop] = 0. If adj == 0 (rank < 3): one stderr line and the original solve below (fail visible). M4 and v4 are refilled at every (i, m). */
bool pns_pinned=false; long pns_pin=-1; long pns_drop=-1; cl_N pns_l[4]; cl_N pns_M4o[4][4]; cl_N pns_v4o[4]; // [PINSING] 2026-11-23
if(m==n0 && (i==imin || i==imax)){ // [PINSING] 2026-11-23
  cl_N pns_adj[4][4]; // [PINSING] 2026-11-23: pns_adj[c][r] = the cofactor (r, c) of M4
  for(long pns_r=0;pns_r<=3;pns_r++){ for(long pns_c=0;pns_c<=3;pns_c++){ // [PINSING] 2026-11-23
    long pns_ri[3]; long pns_ci[3]; long pns_t=0; long pns_u=0; // [PINSING] 2026-11-23
    for(long pns_q=0;pns_q<=3;pns_q++){ if(pns_q!=pns_r){ pns_ri[pns_t]=pns_q; pns_t++; } if(pns_q!=pns_c){ pns_ci[pns_u]=pns_q; pns_u++; } } // [PINSING] 2026-11-23
    cl_N pns_d=M4[pns_ri[0]][pns_ci[0]]*(M4[pns_ri[1]][pns_ci[1]]*M4[pns_ri[2]][pns_ci[2]]-M4[pns_ri[1]][pns_ci[2]]*M4[pns_ri[2]][pns_ci[1]]) // [PINSING] 2026-11-23
              -M4[pns_ri[0]][pns_ci[1]]*(M4[pns_ri[1]][pns_ci[0]]*M4[pns_ri[2]][pns_ci[2]]-M4[pns_ri[1]][pns_ci[2]]*M4[pns_ri[2]][pns_ci[0]]) // [PINSING] 2026-11-23
              +M4[pns_ri[0]][pns_ci[2]]*(M4[pns_ri[1]][pns_ci[0]]*M4[pns_ri[2]][pns_ci[1]]-M4[pns_ri[1]][pns_ci[1]]*M4[pns_ri[2]][pns_ci[0]]); // [PINSING] 2026-11-23
    if((pns_r+pns_c)%2!=0){ pns_d=-pns_d; } // [PINSING] 2026-11-23
    pns_adj[pns_c][pns_r]=pns_d; // [PINSING] 2026-11-23: adj = the transpose of the cofactor matrix
  }} // [PINSING] 2026-11-23
  long pns_jc=0; long pns_kr=0; cl_R pns_cn=0; cl_R pns_rn=0; // [PINSING] 2026-11-23: the column and the row of adj with the largest norm
  for(long pns_q=0;pns_q<=3;pns_q++){ cl_R pns_sc=0; cl_R pns_sr=0; // [PINSING] 2026-11-23
    for(long pns_p=0;pns_p<=3;pns_p++){ pns_sc+=realpart(pns_adj[pns_p][pns_q]*conjugate(pns_adj[pns_p][pns_q])); pns_sr+=realpart(pns_adj[pns_q][pns_p]*conjugate(pns_adj[pns_q][pns_p])); } // [PINSING] 2026-11-23
    if(pns_sc>pns_cn){ pns_cn=pns_sc; pns_jc=pns_q; } if(pns_sr>pns_rn){ pns_rn=pns_sr; pns_kr=pns_q; } // [PINSING] 2026-11-23
  } // [PINSING] 2026-11-23
  if(zerop(pns_cn)){ cerr<<"PINSING rank<3 i="<<i<<" m="<<m<<" fn=QdoubleLRujicmcl"<<endl; } // [PINSING] 2026-11-23: adj == 0, the original solve below
  else{ // [PINSING] 2026-11-23
    cl_R pns_pm=0; cl_R pns_dm=0; // [PINSING] 2026-11-23
    for(long pns_q=0;pns_q<=3;pns_q++){ pns_l[pns_q]=pns_adj[pns_kr][pns_q]; } // [PINSING] 2026-11-23: l, the left-null vector
    for(long pns_q=0;pns_q<=3;pns_q++){ cl_R pns_w=abs(pns_adj[pns_q][pns_jc]*BB[pns_q][i]); if(pns_pin<0 || pns_w>pns_pm){ pns_pm=pns_w; pns_pin=pns_q; } } // [PINSING] 2026-11-23: pin = argmax_k |r[k]*BB[k][i]|, r = column pns_jc of adj
    for(long pns_q=0;pns_q<=3;pns_q++){ cl_R pns_w=abs(pns_l[pns_q]); if(pns_drop<0 || pns_w>pns_dm){ pns_dm=pns_w; pns_drop=pns_q; } } // [PINSING] 2026-11-23: drop = argmax_k |l[k]|
    for(long pns_q=0;pns_q<=3;pns_q++){ pns_v4o[pns_q]=v4[pns_q]; for(long pns_p=0;pns_p<=3;pns_p++){ pns_M4o[pns_q][pns_p]=M4[pns_q][pns_p]; } } // [PINSING] 2026-11-23: the original system, kept for the record
    for(long pns_p=0;pns_p<=3;pns_p++){ if(pns_p==pns_pin){ M4[pns_drop][pns_p]=complex(1,0); }else{ M4[pns_drop][pns_p]=complex(0,0); } } // [PINSING] 2026-11-23: M4[drop][*] = e_pin
    v4[pns_drop]=complex(0,0); // [PINSING] 2026-11-23: v4[drop] = 0
    pns_pinned=true; // [PINSING] 2026-11-23
  } // [PINSING] 2026-11-23
} // [PINSING] 2026-11-23
if(pns_pinned){ // [PINSING] 2026-11-23
linsolvepE(&M4[0][0],&v4[0],x4,4); // [PINSING] 2026-11-23: the pinned system
#ifdef TRACE
/* [PINSING] Date: 2026-11-23. With TRACE, an optional record: the dropped equation's residual |l.(M4_orig x - v4_orig)| / max(|v4_orig|,1) (the package's QaiSolvability), with pin, drop and |l| beside it (l is the unnormalised adj row). */
{ cl_N pns_res=0; cl_R pns_vn=0; cl_R pns_ln=0; // [PINSING] 2026-11-23
  for(long pns_q=0;pns_q<=3;pns_q++){ cl_N pns_e=-pns_v4o[pns_q]; for(long pns_p=0;pns_p<=3;pns_p++){ pns_e+=pns_M4o[pns_q][pns_p]*x4[pns_p]; } pns_res+=pns_l[pns_q]*pns_e; pns_vn+=realpart(pns_v4o[pns_q]*conjugate(pns_v4o[pns_q])); pns_ln+=realpart(pns_l[pns_q]*conjugate(pns_l[pns_q])); } // [PINSING] 2026-11-23
  cl_R pns_den=sqrt(pns_vn); if(pns_den<1){ pns_den=1; } // [PINSING] 2026-11-23: max(|v4_orig|,1)
  cerr<<"PINSING QdoubleLRujicmcl i="<<i<<" m="<<m<<" pin="<<pns_pin<<" drop="<<pns_drop<<" res="<<abs(pns_res)/pns_den<<" lnorm="<<sqrt(pns_ln)<<endl; } // [PINSING] 2026-11-23
#endif
} else // [PINSING] 2026-11-23: not the singular level of imin or imax, or adj == 0: the original line below
#endif
linsolvepE(&M4[0][0],&v4[0],x4,4); 

for(a=0;a<=3;a++){ b[i][(m*4+a)]=x4[a];}

      
}
  
  
}

for(i=0;i<=3;i++){ 
for(m=n0+1;m<=NQ0[i];m++){

#ifdef PROTO_TIMERS
PT_START(pt_rf2c); // [PROTO_TIMERS] 2026-12-01
#endif
#ifdef OPT_F4
F2miLR_F4(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax,f4W[i],f4S3[i]); // [F4] 2026-12-01
#else
F2miLR(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax);
#endif
#ifdef PROTO_TIMERS
PT_RSTOP(PT_R_F2,pt_rf2c); // [PROTO_TIMERS] 2026-12-01
#endif

#ifdef PROTO_TIMERS
PT_START(pt_rf1d); // [PROTO_TIMERS] 2026-12-01
#endif
if(m==n0 && i==imax){ for(a=0;a<=3;a++){ f1[a]=f1aux[a]; } }else{  
  if(m%2==0){ l0=ldiv(m,2L).quot;  
                                   F1psiLR(i,l0,f1,BB,alfa,b[i],T1,T2,T3[i],T41,T5[i],NQ0[i],NQmax);   
  }
else{ l0=ldiv(m-1L,2L).quot; 
                             F1ptliLR(i,l0,f1,BB,alfa,b[i],Y1,Y2,Y31,Y32[i],NQ0[i],NQmax);  
}  }
#ifdef PROTO_TIMERS
PT_RSTOP(PT_R_F1,pt_rf1d); // [PROTO_TIMERS] 2026-12-01
#endif

  
  for(a=0;a<=3;a++){ v4[a]=f1[a]-f2[a];} 
    
      

for(a=0;a<=3;a++){for(b0=0;b0<=3;b0++){  M4[a][b0]=scTm[i][((m)*4+a)*4+b0];   } } 
    
linsolvepE(&M4[0][0],&v4[0],x4,4); 

for(a=0;a<=3;a++){ b[i][(m*4+a)]=x4[a];}

      
}
 
}

delete [] q; 		

delete [] f1;
delete [] f2;
#ifdef OPT_F4
for(i=0;i<=3;i++){ delete [] f4W[i]; delete [] f4S3[i]; } // [F4] 2026-12-01
#endif

delete [] f1aux;
delete [] Jf;

		   

for(a=0;a<=3;a++){ delete [] ksub[a]; delete [] ksup[a];  }
                               
cl_N * Q[4][4];

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){  Q[a][i]=new cl_N[lc];
 }
}

cl_N * Q1[4][4];

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){  Q1[a][i]=new cl_N[lc]; 
 }
}

cl_N * Q2[4][4];

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){  Q2[a][i]=new cl_N[lc];
 }
}

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){  Q[a][i][k]=complex(0,0);
  for(n=0;n<=NQ0[i];n++){  Q[a][i][k]+=b[i][(n*4+a)]*TuANIn[i][n*lc+k]; }
                       Q[a][i][k]*=(BB[a][i]*TuMiMaNI[(k*4+a)*4+i]);   
}
}
}

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){  Q1[a][i][k]=complex(0,0);
  for(n=0;n<=NQ0[i];n++){  Q1[a][i][k]+=b[i][(n*4+a)]*TuANInshift[i][n*lc+k]; }
                       Q1[a][i][k]*=(BB[a][i]*TuMiMaNIshift[(k*4+a)*4+i]);   
}
}
}

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){  if(i==a){ Q2[a][i][k]=complex(1,0); }else{ Q2[a][i][k]=complex(0,0); }
  
}
}
}

for(i=0;i<=3;i++) { delete [] b[i]; }                   
                         

cl_N * Puj[4];
cl_N * Pfuj[4];

for(a=0;a<=3;a++){ Puj[a]=new cl_N[NImax*lc];
                   Pfuj[a]=new cl_N[NImax*lc];    }

#ifdef PROTO_TIMERS
PT_START(pt_rpuj); // [PROTO_TIMERS] 2026-12-01
#endif
for(a=0;a<=3;a++){
  for(k=0;k<=lc-1;k++){
    for(n=0;n<=NImax-1;n++){ Puj[a][n*lc+k]=complex(0,0);
                          Pfuj[a][n*lc+k]=complex(0,0);
        for(m=0;m<=N00;m++){  Puj[a][n*lc+k]+=c[a][m]*PujT[((m*NImax+n)*lc+k)*4+a];
	                     Pfuj[a][n*lc+k]+=cf[a][m]*PfujT[((m*NImax+n)*lc+k)*4+a];
	  	}			  
    }
  }
}	
#ifdef PROTO_TIMERS
PT_RSTOP(PT_R_PUJ,pt_rpuj); // [PROTO_TIMERS] 2026-12-01
#endif

cl_N vector2[4];
#ifdef OPT_F5
cl_N f5s; // [F5] 2026-12-01: the a-independent sum over b0 of the pull-down
#endif

#ifdef PROTO_TIMERS
PT_START(pt_rpq); // [PROTO_TIMERS] 2026-12-01
#endif
for(k=0;k<lc;k++){
  for(i=0;i<=3;i++){ 
    for(n=(NI[i]-1);n>=(NI[i]-1);n--){
    for(j=0;j<=3;j++){ vector2[j]=Q[j][i][k]; } 
#ifdef OPT_F5
  f5s=complex(0,0); // [F5] 2026-12-01: the sum over b0 once per (k,i,n), from complex(0,0), in the original order
  for(b0=0;b0<=3;b0++){ f5s+=Pfuj[b0][n*lc+k]*vector2[b0];  } // [F5] 2026-12-01
  for(a=0;a<=3;a++){
      Q[a][i][k]=f5s; // [F5] 2026-12-01
	Q[a][i][k]*=Puj[a][n*lc+k];
    Q[a][i][k]+=vector2[a];  
      }
#else
  for(a=0;a<=3;a++){
      Q[a][i][k]=complex(0,0);
      for(b0=0;b0<=3;b0++){ Q[a][i][k]+=Pfuj[b0][n*lc+k]*vector2[b0];  }  
	Q[a][i][k]*=Puj[a][n*lc+k];
    Q[a][i][k]+=vector2[a];  
      }
#endif
    }
  }
    }
#ifdef PROTO_TIMERS
PT_RSTOP(PT_R_PULL,pt_rpq); // [PROTO_TIMERS] 2026-12-01
#endif

int s;

for(k=0;k<lc;k++){ 

  
#ifdef PROTO_TIMERS
PT_START(pt_rpq2); // [PROTO_TIMERS] 2026-12-01
#endif
  for(i=0;i<=3;i++){ 
    for(n=(NI[i]-2);n>=0;n--){
    for(j=0;j<=3;j++){ vector2[j]=Q2[j][i][k]; } 
#ifdef OPT_F5
  f5s=complex(0,0); // [F5] 2026-12-01: the sum over b0 once per (k,i,n), from complex(0,0), in the original order
  for(b0=0;b0<=3;b0++){ f5s+=Pfuj[b0][n*lc+k]*vector2[b0];  } // [F5] 2026-12-01
  for(a=0;a<=3;a++){
      Q2[a][i][k]=f5s; // [F5] 2026-12-01
	Q2[a][i][k]*=Puj[a][n*lc+k];
    Q2[a][i][k]+=vector2[a];  
      }
#else
  for(a=0;a<=3;a++){
      Q2[a][i][k]=complex(0,0);
      for(b0=0;b0<=3;b0++){ Q2[a][i][k]+=Pfuj[b0][n*lc+k]*vector2[b0];  }  
	Q2[a][i][k]*=Puj[a][n*lc+k];
    Q2[a][i][k]+=vector2[a];  
      }
#endif
    }
  }
#ifdef PROTO_TIMERS
PT_RSTOP(PT_R_PULL,pt_rpq2); // [PROTO_TIMERS] 2026-12-01
#endif
  
  
  
 for(i=0;i<=3;i++){  for(j=0;j<=3;j++){ vector2[j]=Q[j][i][k]; }
  for(a=0;a<=3;a++){ 
    
    Q[a][i][k]=complex(0,0);
  
  for(s=0;s<=3;s++){  Q[a][i][k]+=Q2[a][s][k]*vector2[s];  }
  }
}

 

for(i=0;i<=3;i++){  for(j=0;j<=3;j++){ vector2[j]=Q1[j][i][k]; }
  for(a=0;a<=3;a++){ 
    
    Q1[a][i][k]=complex(0,0);
  
  for(s=0;s<=3;s++){  Q1[a][i][k]+=Q2[a][s][k]*vector2[s];  }
  }
}

  
    }
 
 
 for(a=0;a<=3;a++){
 for(i=0;i<=3;i++){ delete [] Q2[a][i]; }
}	

    
for(a=0;a<=3;a++){ delete [] Puj[a]; delete [] Pfuj[a]; }

cl_N * P[4];
cl_N * Pt[4];
cl_N * Pf[4];
cl_N * Pft[4];

for(a=0;a<=3;a++){ P[a]=new cl_N[lc];
                   Pt[a]=new cl_N[lc];
		   Pf[a]=new cl_N[lc];
		   Pft[a]=new cl_N[lc];   }
		   
for(a=0;a<=3;a++){ 
  for(k=0;k<=lc-1;k++){  P[a][k]=complex(0,0);  
                       Pt[a][k]=complex(0,0);
		       Pf[a][k]=complex(0,0);
		       Pft[a][k]=complex(0,0);
	for(n=0;n<=N00;n++){  P[a][k]+=c[a][n]*PaT[(n*lc+k)*4+a];
	                     Pt[a][k]+=c[a][n]*PtaT[(n*lc+k)*4+a];
			     Pf[a][k]+=cf[a][n]*PfaT[(n*lc+k)*4+a];
			     Pft[a][k]+=cf[a][n]*PftaT[(n*lc+k)*4+a];
                        }	       
  }
}		   
	

    

cl_N * Qlowerm1=new cl_N[4*lc];     

for(k=0;k<lc;k++){
  for(i=0;i<=3;i++){  Qlower[k*4+i]=complex(0,0); Qlowerm1[k*4+i]=complex(0,0);
for(a=0;a<=3;a++){ Qlower[k*4+i]-=Pf[a][k]*Q[a][i][k]; Qlowerm1[k*4+i]-=Pf[a][k]*Q1[a][i][k]; }
}}

 
 cl_N * Qe=new cl_N[4*4];
cl_N * Qa=new cl_N[4*4];
  

for(k=0;k<lc;k++){
  for(a=0;a<=3;a++){ 
    for(i=0;i<=3;i++){ Qa[a*4+i]=Q[a][i][k];    }
  }
  

inversetransposeE(Qa,Qe,4);

for(i=0;i<=3;i++){  
  
for(a=0;a<=3;a++){  Qup[a][i][k]=complex(-1,0)*Qe[a*4+i]; }
}
}
 
 
 
 
 
 

Qalfadev[0]=complex(0,0);

for(i=0;i<=3;i++){
  for(k=0;k<=lc-1;k++){ Qalfadev[0]+=(Qlower[k*4+i]-Qlowerm1[k*4+i])*conjugate(Qlower[k*4+i]-Qlowerm1[k*4+i]);   }
}

Qalfadev[0]=sqrt(Qalfadev[0]);

for(k=0;k<lc;k++){
  for(i=0;i<=3;i++){  Qtlower[k*4+i]=complex(0,0);
for(a=0;a<=3;a++){ Qtlower[k*4+i]-=Pft[a][k]*Q[a][i][k];  }
}}

delete [] Qlowerm1;

for(a=0;a<=3;a++){
 for(i=0;i<=3;i++){ delete [] Q[a][i]; delete [] Q1[a][i]; }
}	

	   

for(a=0;a<=3;a++){ delete [] P[a];
                   delete [] Pt[a];
                   delete [] Pf[a];
                   delete [] Pft[a];
} 
                   
delete [] Qe;
delete [] Qa;

#ifdef PROTO_TIMERS
PT_RSTOP(PT_R_TOTAL,pt_rtot); // [PROTO_TIMERS] 2026-12-01
#endif
}

void QdoubleLRujicl(cl_N * Qlower,cl_N * Qtlower,cl_N A[4],cl_N Af[4],cl_N AA[4][4],cl_N BB[4][4],cl_N alfa[4][4],cl_N * c[4],cl_N * cf[4],cl_N * sigmasub[4],cl_N * sigmasup[4],cl_N * PaT,cl_N * PtaT,cl_N * PujT,cl_N * PfaT,cl_N * PftaT,cl_N * PfujT,cl_N * T1,cl_N * T2,cl_N * T41,cl_N * T3[4],cl_N * T5[4],cl_N * Y1,cl_N * Y2,cl_N * Y31,cl_N * Y32[4],cl_N * S1n[4],cl_N * S1,cl_N * S31,cl_N * S32[4],cl_N * TuANIn[4],cl_N * TuMiMaNI,cl_N g,long int N00,long int NQ0[2],long int NQmax,unsigned long int * NI,unsigned long int NImax,long int lc,cl_N lambda0[4],long int * niminmax,cl_N * gvmin,cl_N * gvmax,cl_N trnullmin[4],cl_N trnullmax[4],cl_N * scTm[4],float_format_t prec,long int * ifromPP,cl_N * shT,int s4,cl_N * Qup[4][4]){
  
  long int i,a,m,n,k,j,b0; 
  
  long int imin,imax,n0;
  
  n0=niminmax[0];
  imin=niminmax[1];
  imax=niminmax[2];

  cl_N two=cl_float(2,prec);

  long int jn0=ldiv(min(n0-1,N00),2L).quot;
  long int jN0=ldiv(N00,2L).quot;
  
 for(j=0;j<=jn0;j++){ cfixPP(ifromPP[j],1+2*j,c,two); 
                cf[3-ifromPP[j]][1+2*j]=m1m(ifromPP[j]+1)*c[ifromPP[j]][1+2*j]; 
}
  
  

  
  
  
  
  
  
  
cl_N * ksub[4];
cl_N * ksup[4];

for(a=0;a<=3;a++){ ksub[a]=new cl_N[NQmax+1]; }
for(a=0;a<=3;a++){ ksup[a]=new cl_N[NQmax+1]; }
		   
kanfuncpart(ksub,c,sigmasub,NQmax,N00,0,min(n0-1,NQmax));
kanfuncpart(ksup,cf,sigmasup,NQmax,N00,0,min(n0-1,NQmax));

cl_N * q=new cl_N[4*4*(1+NQmax)];

for(a=0;a<=3;a++){
  for(b0=0;b0<=3;b0++){ 
    for(n=0;n<=min(n0-1,NQmax);n++){  q[(n*4+a)*4+b0]=complex(0,0);
    
    for(m=0;m<=n;m++){  q[(n*4+a)*4+b0]+=ksub[a][m]*ksup[b0][n-m];  } 
      
      q[(n*4+a)*4+b0]/=AA[a][b0];
      
    }
  }
}   

cl_N * b[4];

for(i=0;i<=3;i++) { b[i]=new cl_N[4*(NQ0[i]+1)]; }
#ifdef OPT_F4
cl_N * f4W[4]; cl_N * f4S3[4]; // [F4] 2026-12-01: the caches of F2miLR_F4 for the four i, allocated and freed in this call (private to its thread)
for(i=0;i<=3;i++){ long int f4M=(NQ0[i]>n0 ? NQ0[i] : n0); f4W[i]=new cl_N[4*(f4M+1)]; f4S3[i]=new cl_N[4*(f4M+1)]; } // [F4] 2026-12-01: m <= max(NQ0[i],n0) in the three sweeps; Wc reads n <= m, S3c k <= m-2
#endif

for(i=0;i<=3;i++){
for(m=0;m<=NQ0[i];m++){
for(a=0;a<=3;a++){
 if(m==0){b[i][(m*4+a)]=complex(1,0); } else{b[i][(m*4+a)]=complex(0,0); } 
}
}
}		   
		   
cl_N x4[4];
cl_N v4[4];
cl_N M4[4][4];

cl_N x3[3];
cl_N v3[3];
cl_N M3[3][3];

cl_N * f1=new cl_N[4];
cl_N * f2=new cl_N[4];

 long int l0;
 

for(i=0;i<=3;i++){
  
  for(m=1;m<=n0-1;m++){

  
#ifdef OPT_F4
F2miLR_F4(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax,f4W[i],f4S3[i]); // [F4] 2026-12-01
#else
F2miLR(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax);  
#endif
  
if(m%2==0){ l0=ldiv(m,2L).quot;  F1psiLR(i,l0,f1,BB,alfa,b[i],T1,T2,T3[i],T41,T5[i],NQ0[i],NQmax); }
else{ l0=ldiv(m-1,2L).quot; F1ptliLR(i,l0,f1,BB,alfa,b[i],Y1,Y2,Y31,Y32[i],NQ0[i],NQmax);  }  
 
  for(a=0;a<=3;a++){ v4[a]=f1[a]-f2[a];} 
    
  for(a=0;a<=3;a++){for(b0=0;b0<=3;b0++){  M4[a][b0]=scTm[i][((m)*4+a)*4+b0];   } }   
    

linsolvepE(&M4[0][0],&v4[0],x4,4); 

for(a=0;a<=3;a++){ b[i][(m*4+a)]=x4[a];}
      
}
  
  
}

cl_N R[4];

cl_N * Jf=new cl_N[1];

cl_N * f1aux=new cl_N[4];

cl_N dk[4];
cl_N dqhat[4][4];
cl_N dF12[4];

cl_N dkf[4];

for(a=0;a<=3;a++){ dk[a]=complex(0,0); dF12[a]=complex(0,0); R[a]=complex(0,0); 
  for(b0=0;b0<=3;b0++){ dqhat[a][b0]=complex(0,0); }
}

dkanfunc(&dk[0],c,sigmasub,NQmax,N00,n0);
dkanfunc(&dkf[0],cf,sigmasup,NQmax,N00,n0);

dF2mi(n0,imin,&dF12[0],AA,BB,b[imin],q,S1n[imin],S1,S31,S32[imin],NQ0[imin],NQmax);  

if(m%2==0){ l0=ldiv(n0,2L).quot;  F1psiLR(imin,l0,f1aux,BB,alfa,b[imin],T1,T2,T3[imin],T41,T5[imin],NQ0[imin],NQmax); }
else{ l0=ldiv(n0-1,2L).quot; F1ptliLR(imin,l0,f1aux,BB,alfa,b[imin],Y1,Y2,Y31,Y32[imin],NQ0[imin],NQmax);  }  

for(a=0;a<=3;a++){ dF12[a]=f1aux[a]-dF12[a]; }

for(a=0;a<=3;a++){
  for(b0=0;b0<=3;b0++){   dqhat[a][b0]=complex(0,0);
    
    for(j=1;j<=n0-1;j++)
      { dqhat[a][b0]+=ksub[a][j]*ksup[b0][n0-j];  }
    
    dqhat[a][b0]/=AA[a][b0];
                         
  }
}

JfRaconstructorwl(imin,n0,Jf,R,A,Af,BB,dqhat,dk,dkf,dF12,trnullmin,gvmin);

if(n0 % 2 ==0){

Jf[0]-=c[0][n0]*R[0];

for(a=2;a<=3;a++){   Jf[0]-=c[a][n0]*R[a];  }

c[1][n0]=Jf[0]/R[1];

cf[3-1][n0]=m1m(1+n0)*c[1][n0];

}
else{
    
 cl_N * Rest=new cl_N[1];

cl_N Rcan[4];

cl_N * Modd=new cl_N[2*2];

cl_N * Jodd=new cl_N[2];

cl_N * Sodd=new cl_N[2];   
    
cfixPP_RR(Rest,Rcan,n0,c,two);    
    
    
    
    
    
 Modd[0*2+0]=Rcan[1];   
 Modd[0*2+1]=Rcan[ifromPP[jn0]];
 
 Modd[1*2+0]=R[1];   
Modd[1*2+1]=R[ifromPP[jn0]];  

    

for(a=0;a<=3;a++){  if(a==ifromPP[jn0] || a==1 ){ ; }else{Rest[0]-=Rcan[a]*c[a][n0]; } }

Jodd[0]=Rest[0];

for(a=0;a<=3;a++){  if(a==ifromPP[jn0] || a==1 ){ ; }else{Jf[0]-=R[a]*c[a][n0]; } }

Jodd[1]=Jf[0];

linsolvepE(Modd,Jodd,Sodd,2);

c[1][n0]=Sodd[0];
c[ifromPP[jn0]][n0]=Sodd[1];  

cf[3-1][n0]=m1m(1+n0)*c[1][n0];
cf[3-ifromPP[jn0]][n0]=m1m(ifromPP[jn0]+n0)*c[ifromPP[jn0]][n0];

delete [] Rest;

delete []  Modd;

delete [] Jodd;

delete [] Sodd;

}

for(j=jn0+1;j<=jN0-1;j++){ cfixPP(ifromPP[j],1+2*j,c,two); 
                cf[3-ifromPP[j]][1+2*j]=m1m(ifromPP[j]+1)*c[ifromPP[j]][1+2*j]; 
}

kanfuncpart(ksub,c,sigmasub,NQmax,N00,n0,NQmax);
kanfuncpart(ksup,cf,sigmasup,NQmax,N00,n0,NQmax);
 

for(a=0;a<=3;a++){
  for(b0=0;b0<=3;b0++){ 
    for(n=n0;n<=NQmax;n++){  q[(n*4+a)*4+b0]=complex(0,0);
    
    for(m=0;m<=n;m++){  q[(n*4+a)*4+b0]+=ksub[a][m]*ksup[b0][n-m];  } 
      
      q[(n*4+a)*4+b0]/=AA[a][b0];
      
    }
  }
}   

for(i=0;i<=3;i++){ 
for(m=n0;m<=n0;m++){

#ifdef OPT_F4
F2miLR_F4(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax,f4W[i],f4S3[i]); // [F4] 2026-12-01
#else
F2miLR(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax);
#endif
  

if(m==n0 && i==imin){ for(a=0;a<=3;a++){ f1[a]=f1aux[a]; } }else{  
  if(m%2==0){ l0=ldiv(m,2L).quot;   
                                   F1psiLR(i,l0,f1,BB,alfa,b[i],T1,T2,T3[i],T41,T5[i],NQ0[i],NQmax);   
  }
else{ l0=ldiv(m-1L,2L).quot; 
                             F1ptliLR(i,l0,f1,BB,alfa,b[i],Y1,Y2,Y31,Y32[i],NQ0[i],NQmax);  
}  }

  
  for(a=0;a<=3;a++){ v4[a]=f1[a]-f2[a];} 
    
    
      

for(a=0;a<=3;a++){for(b0=0;b0<=3;b0++){  M4[a][b0]=scTm[i][((m)*4+a)*4+b0];   } } 
    
#ifdef PINSING
/* [PINSING] Date: 2026-11-23. As in the Mathematica package ("the package" below; its DoQailarge): at the singular level m = n0, for the columns imin and imax only, the 4x4 is solved with the row of the left-null direction replaced by the equation x_pin = 0. adj = the adjugate of M4 (sixteen 3x3 minors, exact formulas); M4 of rank 3 gives adj = r l^T: r = the column of adj with the largest norm (M4 r = 0), l = the row of adj with the largest norm (l^T M4 = 0) (norm: the sum of |.|^2). pin = argmax_k |r[k]*BB[k][i]| (the package's pin in its normalisation B = BB*b), drop = argmax_k |l[k]| (ties: the lowest index). M4[drop][*] = e_pin, v4[drop] = 0. If adj == 0 (rank < 3): one stderr line and the original solve below (fail visible). M4 and v4 are refilled at every (i, m). */
bool pns_pinned=false; long pns_pin=-1; long pns_drop=-1; cl_N pns_l[4]; cl_N pns_M4o[4][4]; cl_N pns_v4o[4]; // [PINSING] 2026-11-23
if(m==n0 && (i==imin || i==imax)){ // [PINSING] 2026-11-23
  cl_N pns_adj[4][4]; // [PINSING] 2026-11-23: pns_adj[c][r] = the cofactor (r, c) of M4
  for(long pns_r=0;pns_r<=3;pns_r++){ for(long pns_c=0;pns_c<=3;pns_c++){ // [PINSING] 2026-11-23
    long pns_ri[3]; long pns_ci[3]; long pns_t=0; long pns_u=0; // [PINSING] 2026-11-23
    for(long pns_q=0;pns_q<=3;pns_q++){ if(pns_q!=pns_r){ pns_ri[pns_t]=pns_q; pns_t++; } if(pns_q!=pns_c){ pns_ci[pns_u]=pns_q; pns_u++; } } // [PINSING] 2026-11-23
    cl_N pns_d=M4[pns_ri[0]][pns_ci[0]]*(M4[pns_ri[1]][pns_ci[1]]*M4[pns_ri[2]][pns_ci[2]]-M4[pns_ri[1]][pns_ci[2]]*M4[pns_ri[2]][pns_ci[1]]) // [PINSING] 2026-11-23
              -M4[pns_ri[0]][pns_ci[1]]*(M4[pns_ri[1]][pns_ci[0]]*M4[pns_ri[2]][pns_ci[2]]-M4[pns_ri[1]][pns_ci[2]]*M4[pns_ri[2]][pns_ci[0]]) // [PINSING] 2026-11-23
              +M4[pns_ri[0]][pns_ci[2]]*(M4[pns_ri[1]][pns_ci[0]]*M4[pns_ri[2]][pns_ci[1]]-M4[pns_ri[1]][pns_ci[1]]*M4[pns_ri[2]][pns_ci[0]]); // [PINSING] 2026-11-23
    if((pns_r+pns_c)%2!=0){ pns_d=-pns_d; } // [PINSING] 2026-11-23
    pns_adj[pns_c][pns_r]=pns_d; // [PINSING] 2026-11-23: adj = the transpose of the cofactor matrix
  }} // [PINSING] 2026-11-23
  long pns_jc=0; long pns_kr=0; cl_R pns_cn=0; cl_R pns_rn=0; // [PINSING] 2026-11-23: the column and the row of adj with the largest norm
  for(long pns_q=0;pns_q<=3;pns_q++){ cl_R pns_sc=0; cl_R pns_sr=0; // [PINSING] 2026-11-23
    for(long pns_p=0;pns_p<=3;pns_p++){ pns_sc+=realpart(pns_adj[pns_p][pns_q]*conjugate(pns_adj[pns_p][pns_q])); pns_sr+=realpart(pns_adj[pns_q][pns_p]*conjugate(pns_adj[pns_q][pns_p])); } // [PINSING] 2026-11-23
    if(pns_sc>pns_cn){ pns_cn=pns_sc; pns_jc=pns_q; } if(pns_sr>pns_rn){ pns_rn=pns_sr; pns_kr=pns_q; } // [PINSING] 2026-11-23
  } // [PINSING] 2026-11-23
  if(zerop(pns_cn)){ // the print under omp critical (one thread at a time)
#pragma omp critical
  cerr<<"PINSING rank<3 i="<<i<<" m="<<m<<" fn=QdoubleLRujicl"<<endl; } // [PINSING] 2026-11-23: adj == 0, the original solve below
  else{ // [PINSING] 2026-11-23
    cl_R pns_pm=0; cl_R pns_dm=0; // [PINSING] 2026-11-23
    for(long pns_q=0;pns_q<=3;pns_q++){ pns_l[pns_q]=pns_adj[pns_kr][pns_q]; } // [PINSING] 2026-11-23: l, the left-null vector
    for(long pns_q=0;pns_q<=3;pns_q++){ cl_R pns_w=abs(pns_adj[pns_q][pns_jc]*BB[pns_q][i]); if(pns_pin<0 || pns_w>pns_pm){ pns_pm=pns_w; pns_pin=pns_q; } } // [PINSING] 2026-11-23: pin = argmax_k |r[k]*BB[k][i]|, r = column pns_jc of adj
    for(long pns_q=0;pns_q<=3;pns_q++){ cl_R pns_w=abs(pns_l[pns_q]); if(pns_drop<0 || pns_w>pns_dm){ pns_dm=pns_w; pns_drop=pns_q; } } // [PINSING] 2026-11-23: drop = argmax_k |l[k]|
    for(long pns_q=0;pns_q<=3;pns_q++){ pns_v4o[pns_q]=v4[pns_q]; for(long pns_p=0;pns_p<=3;pns_p++){ pns_M4o[pns_q][pns_p]=M4[pns_q][pns_p]; } } // [PINSING] 2026-11-23: the original system, kept for the record
    for(long pns_p=0;pns_p<=3;pns_p++){ if(pns_p==pns_pin){ M4[pns_drop][pns_p]=complex(1,0); }else{ M4[pns_drop][pns_p]=complex(0,0); } } // [PINSING] 2026-11-23: M4[drop][*] = e_pin
    v4[pns_drop]=complex(0,0); // [PINSING] 2026-11-23: v4[drop] = 0
    pns_pinned=true; // [PINSING] 2026-11-23
  } // [PINSING] 2026-11-23
} // [PINSING] 2026-11-23
if(pns_pinned){ // [PINSING] 2026-11-23
linsolvepE(&M4[0][0],&v4[0],x4,4); // [PINSING] 2026-11-23: the pinned system
#if defined(TRACE) && !defined(_OPENMP) // not compiled in a parallel build (four threads would print at once)
/* [PINSING] Date: 2026-11-23. With TRACE, an optional record: the dropped equation's residual |l.(M4_orig x - v4_orig)| / max(|v4_orig|,1) (the package's QaiSolvability), with pin, drop and |l| beside it (l is the unnormalised adj row). */
{ cl_N pns_res=0; cl_R pns_vn=0; cl_R pns_ln=0; // [PINSING] 2026-11-23
  for(long pns_q=0;pns_q<=3;pns_q++){ cl_N pns_e=-pns_v4o[pns_q]; for(long pns_p=0;pns_p<=3;pns_p++){ pns_e+=pns_M4o[pns_q][pns_p]*x4[pns_p]; } pns_res+=pns_l[pns_q]*pns_e; pns_vn+=realpart(pns_v4o[pns_q]*conjugate(pns_v4o[pns_q])); pns_ln+=realpart(pns_l[pns_q]*conjugate(pns_l[pns_q])); } // [PINSING] 2026-11-23
  cl_R pns_den=sqrt(pns_vn); if(pns_den<1){ pns_den=1; } // [PINSING] 2026-11-23: max(|v4_orig|,1)
  cerr<<"PINSING QdoubleLRujicl i="<<i<<" m="<<m<<" pin="<<pns_pin<<" drop="<<pns_drop<<" res="<<abs(pns_res)/pns_den<<" lnorm="<<sqrt(pns_ln)<<endl; } // [PINSING] 2026-11-23
#endif
} else // [PINSING] 2026-11-23: not the singular level of imin or imax, or adj == 0: the original line below
#endif
linsolvepE(&M4[0][0],&v4[0],x4,4); 

for(a=0;a<=3;a++){ b[i][(m*4+a)]=x4[a];}

      
}
  
  
}

for(i=0;i<=3;i++){ 
for(m=n0+1;m<=NQ0[i];m++){

#ifdef OPT_F4
F2miLR_F4(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax,f4W[i],f4S3[i]); // [F4] 2026-12-01
#else
F2miLR(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax);
#endif

if(m==n0 && i==imax){ for(a=0;a<=3;a++){ f1[a]=f1aux[a]; } }else{  
  if(m%2==0){ l0=ldiv(m,2L).quot;  
                                   F1psiLR(i,l0,f1,BB,alfa,b[i],T1,T2,T3[i],T41,T5[i],NQ0[i],NQmax);   
  }
else{ l0=ldiv(m-1L,2L).quot; 
                             F1ptliLR(i,l0,f1,BB,alfa,b[i],Y1,Y2,Y31,Y32[i],NQ0[i],NQmax);  
}  }

  
  for(a=0;a<=3;a++){ v4[a]=f1[a]-f2[a];} 
    
    

for(a=0;a<=3;a++){for(b0=0;b0<=3;b0++){  M4[a][b0]=scTm[i][((m)*4+a)*4+b0];   } } 
    
linsolvepE(&M4[0][0],&v4[0],x4,4); 

for(a=0;a<=3;a++){ b[i][(m*4+a)]=x4[a];}

      
}
 
}

delete [] q; 		

delete [] f1;
delete [] f2;
#ifdef OPT_F4
for(i=0;i<=3;i++){ delete [] f4W[i]; delete [] f4S3[i]; } // [F4] 2026-12-01
#endif

delete [] f1aux;
delete [] Jf;

		   

for(a=0;a<=3;a++){ delete [] ksub[a]; delete [] ksup[a];  }

		   

        
                               
cl_N * Q[4][4];

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){  Q[a][i]=new cl_N[lc]; 
 }
}

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){  Q[a][i][k]=complex(0,0);
  for(n=0;n<=NQ0[i];n++){  Q[a][i][k]+=b[i][(n*4+a)]*TuANIn[i][n*lc+k]; }
                       Q[a][i][k]*=(BB[a][i]*TuMiMaNI[(k*4+a)*4+i]);   
}
}
}

for(i=0;i<=3;i++) { delete [] b[i]; }                   
                         

cl_N * Puj[4];
cl_N * Pfuj[4];

for(a=0;a<=3;a++){ Puj[a]=new cl_N[NImax*lc];
                   Pfuj[a]=new cl_N[NImax*lc];    }

for(a=0;a<=3;a++){
  for(k=0;k<=lc-1;k++){
    for(n=0;n<=NImax-1;n++){ Puj[a][n*lc+k]=complex(0,0);
                          Pfuj[a][n*lc+k]=complex(0,0);
        for(m=0;m<=N00;m++){  Puj[a][n*lc+k]+=c[a][m]*PujT[((m*NImax+n)*lc+k)*4+a];
	                     Pfuj[a][n*lc+k]+=cf[a][m]*PfujT[((m*NImax+n)*lc+k)*4+a];
	  	}			  
    }
  }
}	

cl_N vector2[4];
#ifdef OPT_F5
cl_N f5s; // [F5] 2026-12-01: the a-independent sum over b0 of the pull-down
#endif

for(k=0;k<lc;k++){
  for(i=0;i<=3;i++){ 
    for(n=(NI[i]-1);n>=0;n--){
    for(j=0;j<=3;j++){ vector2[j]=Q[j][i][k]; } 
#ifdef OPT_F5
  f5s=complex(0,0); // [F5] 2026-12-01: the sum over b0 once per (k,i,n), from complex(0,0), in the original order
  for(b0=0;b0<=3;b0++){ f5s+=Pfuj[b0][n*lc+k]*vector2[b0];  } // [F5] 2026-12-01
  for(a=0;a<=3;a++){
      Q[a][i][k]=f5s; // [F5] 2026-12-01
	Q[a][i][k]*=Puj[a][n*lc+k];
    Q[a][i][k]+=vector2[a];  
      }
#else
  for(a=0;a<=3;a++){
      Q[a][i][k]=complex(0,0);
      for(b0=0;b0<=3;b0++){ Q[a][i][k]+=Pfuj[b0][n*lc+k]*vector2[b0];  }  
	Q[a][i][k]*=Puj[a][n*lc+k];
    Q[a][i][k]+=vector2[a];  
      }
#endif
    }
  }
    }

int s;

 
    
    
    
for(a=0;a<=3;a++){ delete [] Puj[a]; delete [] Pfuj[a]; }

cl_N * P[4];
cl_N * Pt[4];
cl_N * Pf[4];
cl_N * Pft[4];

for(a=0;a<=3;a++){ P[a]=new cl_N[lc];
                   Pt[a]=new cl_N[lc];
		   Pf[a]=new cl_N[lc];
		   Pft[a]=new cl_N[lc];   }
		   
for(a=0;a<=3;a++){ 
  for(k=0;k<=lc-1;k++){  P[a][k]=complex(0,0);  
                       Pt[a][k]=complex(0,0);
		       Pf[a][k]=complex(0,0);
		       Pft[a][k]=complex(0,0);
	for(n=0;n<=N00;n++){  P[a][k]+=c[a][n]*PaT[(n*lc+k)*4+a];
	                     Pt[a][k]+=c[a][n]*PtaT[(n*lc+k)*4+a];
			     Pf[a][k]+=cf[a][n]*PfaT[(n*lc+k)*4+a];
			     Pft[a][k]+=cf[a][n]*PftaT[(n*lc+k)*4+a];
                        }	       
  }
}		   
	

    

for(k=0;k<lc;k++){
  for(i=0;i<=3;i++){  Qlower[k*4+i]=complex(0,0); 
for(a=0;a<=3;a++){ Qlower[k*4+i]-=Pf[a][k]*Q[a][i][k];  }
}}

 
 cl_N * Qe=new cl_N[4*4];
cl_N * Qa=new cl_N[4*4];
  

for(k=0;k<lc;k++){
  for(a=0;a<=3;a++){ 
    for(i=0;i<=3;i++){ Qa[a*4+i]=Q[a][i][k];    }
  }
  

inversetransposeE(Qa,Qe,4);

for(i=0;i<=3;i++){  
  
for(a=0;a<=3;a++){  Qup[a][i][k]=complex(-1,0)*Qe[a*4+i]; }
}
}
 
 
 

 
 

for(k=0;k<lc;k++){
  for(i=0;i<=3;i++){  Qtlower[k*4+i]=complex(0,0);
for(a=0;a<=3;a++){ Qtlower[k*4+i]-=Pft[a][k]*Q[a][i][k];  }
}}

for(a=0;a<=3;a++){
 for(i=0;i<=3;i++){ delete [] Q[a][i];   }
}	

	   

for(a=0;a<=3;a++){ delete [] P[a];
                   delete [] Pt[a];
                   delete [] Pf[a];
                   delete [] Pft[a];
} 
                   
delete [] Qe;
delete [] Qa;

}

 

  

 

void EGwl(cl_N * E,cl_N * deltaP,cl_N * deltaPt,cl_N * CT,cl_N * CU,int Nas[4][2],cl_N * suA,long int lc,long int N00,cl_N g){
  
  long int k,a,n;
  
  
  
  
  cl_N * fS=new cl_N[4*lc];
  cl_N * fA=new cl_N[4*lc];
  
  cl_N * cS[4];
  
  cl_N * cA[4];
  
  for(a=0;a<=3;a++){ cS[a]=new cl_N[lc]; cA[a]=new cl_N[lc]; }
  
  
  
  for(a=0;a<=3;a++){
    for(k=0;k<=lc-1;k++){ fS[k*4+a]=(deltaP[k*4+a]+deltaPt[k*4+a])/2; 
                          fA[k*4+a]=(deltaP[k*4+a]-deltaPt[k*4+a])/2/suA[k];			  			
    }
  }
  

for(a=0;a<=3;a++){ 
  for(n=0;n<=lc-1;n++){  cS[a][n]=complex(0,0); 
    
  for(k=0;k<=lc-1;k++){   cS[a][n]+=fS[k*4+a]*CT[(lc-1-k)*lc+n]; 
    
  }
  
  cS[a][n]/=lc;    
  }
}

for(a=0;a<=3;a++){ 
  
  cA[a][0]=complex(0,0); 
  
  
   
  for(n=1;n<=lc-1;n++){  cA[a][n]=complex(0,0); 
    
  for(k=0;k<=lc-1;k++){   cA[a][n]+=fA[k*4+a]*CU[(lc-1-k)*lc+n-1]; 
    
  }
  
  cA[a][n]/=lc;
  
  cA[a][n]*=2*complex(0,1)*g;
    
  }
}

for(a=0;a<=3;a++){
for(n=0;n<=0;n++){ 
    
    if(n>=Nas[a][0]){ E[a]=cS[a][(-Nas[a][0]+n)]+cA[a][(-Nas[a][0]+n)]; }else{ E[a]=cS[a][(Nas[a][0]-n)]-cA[a][(Nas[a][0]-n)]; } 

}
}

delete [] fS;
delete [] fA;

for(a=0;a<=3;a++){ delete [] cS[a]; 
                   delete [] cA[a]; }

}

void EGfullwl(cl_N * E,cl_N * EG,cl_N * deltaP,cl_N * deltaPt,cl_N * CT,cl_N * CU,int Nas[4][2],cl_N * suA,long int lc,long int N00,cl_N g){
  
  long int k,a,n;
  
  
  
  
  cl_N * fS=new cl_N[4*lc];
  cl_N * fA=new cl_N[4*lc];
  
  cl_N * cS[4];
  
  cl_N * cA[4];
  
  for(a=0;a<=3;a++){ cS[a]=new cl_N[lc]; cA[a]=new cl_N[lc]; }
  
  
  
  for(a=0;a<=3;a++){
    for(k=0;k<=lc-1;k++){ fS[k*4+a]=(deltaP[k*4+a]+deltaPt[k*4+a])/2; 
                          fA[k*4+a]=(deltaP[k*4+a]-deltaPt[k*4+a])/2/suA[k];			  			
    }
  }
  

for(a=0;a<=3;a++){ 
  for(n=0;n<=lc-1;n++){  cS[a][n]=complex(0,0); 
    
  for(k=0;k<=lc-1;k++){   cS[a][n]+=fS[k*4+a]*CT[(lc-1-k)*lc+n]; 
    
  }
  
  cS[a][n]/=lc;    
  }
}

for(a=0;a<=3;a++){ 
  
  cA[a][0]=complex(0,0); 
  
  
   
  for(n=1;n<=lc-1;n++){  cA[a][n]=complex(0,0); 
    
  for(k=0;k<=lc-1;k++){   cA[a][n]+=fA[k*4+a]*CU[(lc-1-k)*lc+n-1]; 
    
  }
  
  cA[a][n]/=lc;
  
  cA[a][n]*=2*complex(0,1)*g;
    
  }
}

for(a=0;a<=3;a++){
for(n=0;n<=N00;n++){ 
    
    if(n>=Nas[a][0]){ E[n*4+a]=cS[a][(-Nas[a][0]+n)]+cA[a][(-Nas[a][0]+n)]; }else{ E[n*4+a]=cS[a][(Nas[a][0]-n)]-cA[a][(Nas[a][0]-n)]; } 

}
}

for(a=0;a<=3;a++){ EG[a]=E[a]; }

delete [] fS;
delete [] fA;

for(a=0;a<=3;a++){ delete [] cS[a]; 
                   delete [] cA[a]; }

}

void Glueconstfullwlcm(cl_N * E,cl_N * cf[4],cl_N * Qlower,cl_N * Qtlower,cl_N * Qup[4][4],cl_N * shT,cl_N * CT,cl_N * CU,int Nas[4][2],cl_N * suA,long int lc,long int N00,cl_N g,int s4,cl_N * Qalfadev,cl_N * deltaPv,cl_N *  deltaPtv){

cl_N II=complex(0,1);  
  
long int a,j,k,n;  
  

cl_N * PG[4];
cl_N * PtG[4];

for(a=0;a<=2;a++){  PG[a]=new cl_N[4*lc]; PtG[a]=new cl_N[4*lc];}

for(a=0;a<=3;a++){
for(n=0;n<=lc-1;n++){ 
  
  
    
    
   PG[0][n*4+a]=Qup[a][0][n]*(Qlower[(lc-1-n)*4+0])
  +Qup[a][1][n]*(Qlower[(lc-1-n)*4+1])
  +Qup[a][2][n]*(Qlower[(lc-1-n)*4+2])
  +Qup[a][3][n]*(Qlower[(lc-1-n)*4+3]);
  
  PtG[0][n*4+a]=Qup[a][0][n]*(Qtlower[(lc-1-n)*4+0])
  +Qup[a][1][n]*(Qtlower[(lc-1-n)*4+1])
  +Qup[a][2][n]*(Qtlower[(lc-1-n)*4+2])
  +Qup[a][3][n]*(Qtlower[(lc-1-n)*4+3]);
  
  
  
  PG[1][n*4+a]=Qup[a][2][n]*(shT[n]*Qlower[(lc-1-n)*4+0])
  +Qup[a][3][n]*(s4*shT[n]*Qlower[(lc-1-n)*4+1]);
  
   PtG[1][n*4+a]=Qup[a][2][n]*(shT[n]*Qtlower[(lc-1-n)*4+0])
  +Qup[a][3][n]*(s4*shT[n]*Qtlower[(lc-1-n)*4+1]);
  
  
  
  PG[2][n*4+a]=Qup[a][2][n]*(shT[n]*Qlower[(lc-1-n)*4+1]);
  
  PtG[2][n*4+a]=Qup[a][2][n]*(shT[n]*Qtlower[(lc-1-n)*4+1]);
  
		      
}
}

cl_N * EG0=new cl_N[4];
cl_N * EG1=new cl_N[4];
cl_N * EG2=new cl_N[4];

cl_N * E0=new cl_N[4*(N00+1)];
cl_N * E1=new cl_N[4*(N00+1)];
cl_N * E2=new cl_N[4*(N00+1)];

 

EGfullwl(E0,EG0,PG[0],PtG[0],CT,CU,Nas,suA,lc,N00,g); 
EGfullwl(E1,EG1,PG[1],PtG[1],CT,CU,Nas,suA,lc,N00,g); 
EGfullwl(E2,EG2,PG[2],PtG[2],CT,CU,Nas,suA,lc,N00,g); 

for(a=0;a<=3;a++){ EG0[a]*=(-1); EG0[a]+=cf[a][0]; }

cl_N * scME=new cl_N[4*4];

for(a=0;a<=3;a++){  scME[a*4+0]=EG1[a]; 
                    scME[a*4+1]=EG2[a];
		    scME[a*4+2]=II*EG1[a];
		    scME[a*4+3]=II*EG2[a];
}

cl_N * vG=new cl_N[4];
cl_N * mG=new cl_N[4*4];

for(a=0;a<=3;a++){ vG[a]=0;
  for(j=0;j<=3;j++){ vG[a]+=realpart(scME[j*4+a]*conjugate(EG0[j]));   }
}

for(a=0;a<=3;a++){ 
  for(k=0;k<=3;k++){
  
  mG[a*4+k]=0;
  
  for(j=0;j<=3;j++){ mG[a*4+k]+=realpart(scME[j*4+a]*conjugate(scME[j*4+k]));   }
  
  }
}

cl_N * solG=new cl_N[4];

linsolvepE(mG,vG,solG,4);

cl_N alphaA;
cl_N alphaB;

alphaA=solG[0]+II*solG[2];
alphaB=solG[1]+II*solG[3];
#ifdef AMPRULE
/* [AMPRULE] Date: 2026-11-23. The "fit" form of the package: alphaA and alphaB solve the two x^0 equations EG0[a] - alphaA EG1[a] - alphaB EG2[a] = 0 of a = 3 (package row aaRow = 4) and a = 2 (package row gammaFitRow = 3) exactly. The least squares above still runs; its values are kept for the stderr line after the E assembly. */
cl_N amprule_lsA=alphaA; cl_N amprule_lsB=alphaB; // [AMPRULE] 2026-11-23: the least squares' amplitudes
{ cl_N amp_dt=EG1[3]*EG2[2]-EG2[3]*EG1[2]; // [AMPRULE] 2026-11-23: x^0 rows a = 3 (package row 4) and a = 2 (package row 3)
  alphaA=(EG0[3]*EG2[2]-EG2[3]*EG0[2])/amp_dt; // [AMPRULE] 2026-11-23
  alphaB=(EG1[3]*EG0[2]-EG0[3]*EG1[2])/amp_dt; } // [AMPRULE] 2026-11-23
#endif
#if defined(AMPRULE0) && defined(AMPRULE)
#error "AMPRULE0 and AMPRULE are exclusive"
#endif
#if defined(AMPRULE0) && !defined(PINSING)
#error "AMPRULE0 is meaningful only with PINSING"
#endif
#ifdef AMPRULE0
/* [AMPRULE0] Date: 2026-11-23. After the least squares above has set the amplitudes, alphaB = 0 and alphaA = EG0[3]/EG1[3], the x^0 equation EG0[a] - alphaA EG1[a] - alphaB EG2[a] = 0 of C++ row a = 3 (the package's row 4) alone. The least squares' values are kept for the stderr line after the E assembly; amprule0_maxB collects max_k |alphaB(u_k)/alphaA| in the Qalfadev[1] block below. */
cl_N amprule0_lsA=alphaA; cl_N amprule0_lsB=alphaB; cl_R amprule0_maxB=0; // [AMPRULE0] 2026-11-23: the least squares' amplitudes; the largest |auxB|
#ifdef DIVTRACE
  dt_site="Glueconstfullwlcm: AMPRULE0 (x^0 row a = 3)"; if(zerop(EG1[3])){ dt_print("zero divisor"); cerr<<" fn=Glueconstfullwlcm EG1[3]=0"<<endl; } // [AMPRULE0] 2026-11-23
#endif
alphaA=EG0[3]/EG1[3]; alphaB=0; // [AMPRULE0] 2026-11-23
#endif

Qalfadev[1]=complex(0,0);

cl_N * auxA=new cl_N[1];
cl_N * auxB=new cl_N[1];

if(ldiv(lc,2L).rem==0){ 

for(k=0;k<=lc-1;k++){ 
  
  auxA[0]=(1-(Qlower[k*4+3]-Qlower[(lc-1-k)*4+3])/Qlower[(lc-1-k)*4+1]/shT[k]/(s4*alphaA));
  
#ifndef AMPRULE0
  auxB[0]=(1-((Qlower[k*4+2]-Qlower[(lc-1-k)*4+2])/Qlower[(lc-1-k)*4+1]/shT[k]-alphaA*Qlower[(lc-1-k)*4+0]/Qlower[(lc-1-k)*4+1])/alphaB);
#else
  auxB[0]=((Qlower[k*4+2]-Qlower[(lc-1-k)*4+2])/Qlower[(lc-1-k)*4+1]/shT[k]-alphaA*Qlower[(lc-1-k)*4+0]/Qlower[(lc-1-k)*4+1])/alphaA; // [AMPRULE0] 2026-11-23: the same bracket divided by alphaA, the pointwise alphaB(u_k)/alphaA
  { cl_R amprule0_t=abs(auxB[0]); if(amprule0_t>amprule0_maxB){ amprule0_maxB=amprule0_t; } } // [AMPRULE0] 2026-11-23: max_k |alphaB(u_k)/alphaA|
#endif
  
  Qalfadev[1]+=auxA[0]*conjugate(auxA[0])+auxB[0]*conjugate(auxB[0]);
  
  
  
  auxA[0]=(1-(Qtlower[k*4+3]-Qtlower[(lc-1-k)*4+3])/Qtlower[(lc-1-k)*4+1]/shT[k]/(s4*alphaA));
  
#ifndef AMPRULE0
  auxB[0]=(1-((Qtlower[k*4+2]-Qtlower[(lc-1-k)*4+2])/Qtlower[(lc-1-k)*4+1]/shT[k]-alphaA*Qtlower[(lc-1-k)*4+0]/Qtlower[(lc-1-k)*4+1])/alphaB);
#else
  auxB[0]=((Qtlower[k*4+2]-Qtlower[(lc-1-k)*4+2])/Qtlower[(lc-1-k)*4+1]/shT[k]-alphaA*Qtlower[(lc-1-k)*4+0]/Qtlower[(lc-1-k)*4+1])/alphaA; // [AMPRULE0] 2026-11-23: the same bracket divided by alphaA, the pointwise alphaB(u_k)/alphaA
  { cl_R amprule0_t=abs(auxB[0]); if(amprule0_t>amprule0_maxB){ amprule0_maxB=amprule0_t; } } // [AMPRULE0] 2026-11-23: max_k |alphaB(u_k)/alphaA|
#endif
  
  Qalfadev[1]+=auxA[0]*conjugate(auxA[0])+auxB[0]*conjugate(auxB[0]);
  
}

Qalfadev[1]=sqrt(Qalfadev[1]);
Qalfadev[1]/=(4*lc);   
  
}else{
  
for(k=0;k<=lc-1;k++){ 
  
  if(k==(lc-1L)/2L){;}
  else{
  
  auxA[0]=(1-(Qlower[k*4+3]-Qlower[(lc-1-k)*4+3])/Qlower[(lc-1-k)*4+1]/shT[k]/(s4*alphaA));
  
#ifndef AMPRULE0
  auxB[0]=(1-((Qlower[k*4+2]-Qlower[(lc-1-k)*4+2])/Qlower[(lc-1-k)*4+1]/shT[k]-alphaA*Qlower[(lc-1-k)*4+0]/Qlower[(lc-1-k)*4+1])/alphaB);
#else
  auxB[0]=((Qlower[k*4+2]-Qlower[(lc-1-k)*4+2])/Qlower[(lc-1-k)*4+1]/shT[k]-alphaA*Qlower[(lc-1-k)*4+0]/Qlower[(lc-1-k)*4+1])/alphaA; // [AMPRULE0] 2026-11-23: the same bracket divided by alphaA, the pointwise alphaB(u_k)/alphaA
  { cl_R amprule0_t=abs(auxB[0]); if(amprule0_t>amprule0_maxB){ amprule0_maxB=amprule0_t; } } // [AMPRULE0] 2026-11-23: max_k |alphaB(u_k)/alphaA|
#endif
  
  Qalfadev[1]+=auxA[0]*conjugate(auxA[0])+auxB[0]*conjugate(auxB[0]);
  
  
  
  auxA[0]=(1-(Qtlower[k*4+3]-Qtlower[(lc-1-k)*4+3])/Qtlower[(lc-1-k)*4+1]/shT[k]/(s4*alphaA));
  
#ifndef AMPRULE0
  auxB[0]=(1-((Qtlower[k*4+2]-Qtlower[(lc-1-k)*4+2])/Qtlower[(lc-1-k)*4+1]/shT[k]-alphaA*Qtlower[(lc-1-k)*4+0]/Qtlower[(lc-1-k)*4+1])/alphaB);
#else
  auxB[0]=((Qtlower[k*4+2]-Qtlower[(lc-1-k)*4+2])/Qtlower[(lc-1-k)*4+1]/shT[k]-alphaA*Qtlower[(lc-1-k)*4+0]/Qtlower[(lc-1-k)*4+1])/alphaA; // [AMPRULE0] 2026-11-23: the same bracket divided by alphaA, the pointwise alphaB(u_k)/alphaA
  { cl_R amprule0_t=abs(auxB[0]); if(amprule0_t>amprule0_maxB){ amprule0_maxB=amprule0_t; } } // [AMPRULE0] 2026-11-23: max_k |alphaB(u_k)/alphaA|
#endif
  
  Qalfadev[1]+=auxA[0]*conjugate(auxA[0])+auxB[0]*conjugate(auxB[0]);  }
  
}
  
  
  
Qalfadev[1]=sqrt(Qalfadev[1]);
Qalfadev[1]/=(4L*(lc-1L));   
  
}

delete [] auxA;
delete [] auxB;

cl_N extras;

extras=0;

for(a=0;a<=3;a++){ extras+=(EG0[a]-alphaA*EG1[a]-alphaB*EG2[a])*conjugate((EG0[a]-alphaA*EG1[a]-alphaB*EG2[a])); }

for(a=0;a<=3;a++){
  for(n=0;n<=N00;n++){ E[n*4+a]=cf[a][n]-E0[n*4+a]-alphaA*E1[n*4+a]-alphaB*E2[n*4+a];   }
}

extras=0;

for(a=0;a<=3;a++){ extras+=(E[a])*conjugate(E[a]); }
#ifdef AMPRULE
/* [AMPRULE] Date: 2026-11-23. After the E assembly (base points only): Sx0 = |E[0]|^2 + |E[1]|^2, the monitors, the x^0 rows of package rows 1, 2 (a = 0, 1; a = 2, 3 vanish by construction), printed to stderr with the rule's amplitudes and the least squares' beside them; then the four x^0 rows leave the minimised residual (as in the package). */
{ cl_R amprule_Sx0=realpart(E[0]*conjugate(E[0]))+realpart(E[1]*conjugate(E[1])); // [AMPRULE] 2026-11-23
  cerr<<"AMPRULE Sx0="<<amprule_Sx0<<" alphaA="<<alphaA<<" alphaB="<<alphaB<<" alphaA_LS="<<amprule_lsA<<" alphaB_LS="<<amprule_lsB<<endl; // [AMPRULE] 2026-11-23: stderr only
  for(a=0;a<=3;a++){ E[a]=0; } } // [AMPRULE] 2026-11-23: E[0*4+a] = 0, a = 0..3
#endif
#ifdef AMPRULE0
/* [AMPRULE0] Date: 2026-11-23. After the E assembly (base points only): one stderr line with the rule's alphaA, the least squares' alphaA and alphaB, |alphaB_LS|/|alphaA_LS|, max_k |alphaB(u_k)/alphaA|, and the four x^0 rows (a = 3 is the imposed one, which vanishes by construction), each unscaled and relative to its own coefficient |cf[a][0]|, separately; NA where a divisor is exactly zero. Then the four x^0 rows leave the minimised residual, as AMPRULE takes them out. */
{ cerr<<"AMPRULE0 alphaA="<<alphaA<<" alphaA_LS="<<amprule0_lsA<<" alphaB_LS="<<amprule0_lsB<<" ratio_LS="; if(zerop(amprule0_lsA)){ cerr<<"NA"; }else{ cerr<<abs(amprule0_lsB)/abs(amprule0_lsA); } // [AMPRULE0] 2026-11-23
  cerr<<" maxB_over_A="<<amprule0_maxB; // [AMPRULE0] 2026-11-23
  for(a=0;a<=3;a++){ cerr<<" x0row"<<a<<"_abs="<<abs(E[a])<<" x0row"<<a<<"_rel="; if(zerop(cf[a][0])){ cerr<<"NA"; }else{ cerr<<abs(E[a])/abs(cf[a][0]); } } // [AMPRULE0] 2026-11-23
  cerr<<endl; // [AMPRULE0] 2026-11-23
  for(a=0;a<=3;a++){ E[a]=0; } } // [AMPRULE0] 2026-11-23: E[0*4+a] = 0, a = 0..3
#endif

delete [] solG;
delete [] vG;
delete [] mG;
delete [] scME;
delete [] EG0;
delete [] EG1;
delete [] EG2;

delete [] E0;
delete [] E1;
delete [] E2;

for(a=0;a<=2;a++){  delete [] PG[a]; delete [] PtG[a]; }

for(a=0;a<=3;a++){
for(n=0;n<=lc-1;n++){ 
  
  
  
    
    
   deltaPv[n*4+a]=Qup[a][0][n]*(Qlower[(lc-1-n)*4+0])
  +Qup[a][1][n]*(Qlower[(lc-1-n)*4+1])
  +Qup[a][2][n]*(Qlower[(lc-1-n)*4+2]+alphaA*shT[n]*Qlower[(lc-1-n)*4+0]+alphaB*shT[n]*Qlower[(lc-1-n)*4+1])
  +Qup[a][3][n]*(Qlower[(lc-1-n)*4+3]+s4*alphaA*shT[n]*Qlower[(lc-1-n)*4+1]);
  
  deltaPv[n*4+a]*=(-1);
  
  
  deltaPtv[n*4+a]=Qup[a][0][n]*(Qtlower[(lc-1-n)*4+0])
  +Qup[a][1][n]*(Qtlower[(lc-1-n)*4+1])
  +Qup[a][2][n]*(Qtlower[(lc-1-n)*4+2]+alphaA*shT[n]*Qtlower[(lc-1-n)*4+0]+alphaB*shT[n]*Qtlower[(lc-1-n)*4+1])
  +Qup[a][3][n]*(Qtlower[(lc-1-n)*4+3]+s4*alphaA*shT[n]*Qtlower[(lc-1-n)*4+1]);
   
 deltaPtv[n*4+a]*=(-1);   

		      
}
}

}

void DEGlueconstfullwl(cl_N * DE,cl_N * cf[4],cl_N * Qlower,cl_N * Qtlower,cl_N * Qup[4][4],cl_N * shT,cl_N * CT,cl_N * CU,int Nas[4][2],cl_N * suA,long int lc,long int N00,cl_N g,int s4,long int dimV,long int j0){

cl_N II=complex(0,1);  
  
long int a,j,k,n;  
  

cl_N * PG[4];
cl_N * PtG[4];

for(a=0;a<=2;a++){  PG[a]=new cl_N[4*lc]; PtG[a]=new cl_N[4*lc];}

for(a=0;a<=3;a++){
for(n=0;n<=lc-1;n++){ 
  
  
    
    
   PG[0][n*4+a]=Qup[a][0][n]*(Qlower[(lc-1-n)*4+0])
  +Qup[a][1][n]*(Qlower[(lc-1-n)*4+1])
  +Qup[a][2][n]*(Qlower[(lc-1-n)*4+2])
  +Qup[a][3][n]*(Qlower[(lc-1-n)*4+3]);
  
  PtG[0][n*4+a]=Qup[a][0][n]*(Qtlower[(lc-1-n)*4+0])
  +Qup[a][1][n]*(Qtlower[(lc-1-n)*4+1])
  +Qup[a][2][n]*(Qtlower[(lc-1-n)*4+2])
  +Qup[a][3][n]*(Qtlower[(lc-1-n)*4+3]);
  
  
  
  PG[1][n*4+a]=Qup[a][2][n]*(shT[n]*Qlower[(lc-1-n)*4+0])
  +Qup[a][3][n]*(s4*shT[n]*Qlower[(lc-1-n)*4+1]);
  
   PtG[1][n*4+a]=Qup[a][2][n]*(shT[n]*Qtlower[(lc-1-n)*4+0])
  +Qup[a][3][n]*(s4*shT[n]*Qtlower[(lc-1-n)*4+1]);
  
  
  
  PG[2][n*4+a]=Qup[a][2][n]*(shT[n]*Qlower[(lc-1-n)*4+1]);
  
  PtG[2][n*4+a]=Qup[a][2][n]*(shT[n]*Qtlower[(lc-1-n)*4+1]);
  
		      
}
}

cl_N * EG0=new cl_N[4];
cl_N * EG1=new cl_N[4];
cl_N * EG2=new cl_N[4];

cl_N * E0=new cl_N[4*(N00+1)];
cl_N * E1=new cl_N[4*(N00+1)];
cl_N * E2=new cl_N[4*(N00+1)];

 

EGfullwl(E0,EG0,PG[0],PtG[0],CT,CU,Nas,suA,lc,N00,g); 
EGfullwl(E1,EG1,PG[1],PtG[1],CT,CU,Nas,suA,lc,N00,g); 
EGfullwl(E2,EG2,PG[2],PtG[2],CT,CU,Nas,suA,lc,N00,g); 

for(a=0;a<=3;a++){ EG0[a]*=(-1); EG0[a]+=cf[a][0]; }

cl_N * scME=new cl_N[4*4];

for(a=0;a<=3;a++){  scME[a*4+0]=EG1[a]; 
                    scME[a*4+1]=EG2[a];
		    scME[a*4+2]=II*EG1[a];
		    scME[a*4+3]=II*EG2[a];
}

cl_N * vG=new cl_N[4];
cl_N * mG=new cl_N[4*4];

for(a=0;a<=3;a++){ vG[a]=0;
  for(j=0;j<=3;j++){ vG[a]+=realpart(scME[j*4+a]*conjugate(EG0[j]));   }
}

for(a=0;a<=3;a++){ 
  for(k=0;k<=3;k++){
  
  mG[a*4+k]=0;
  
  for(j=0;j<=3;j++){ mG[a*4+k]+=realpart(scME[j*4+a]*conjugate(scME[j*4+k]));   }
  
  }
}

cl_N * solG=new cl_N[4];

linsolvepE(mG,vG,solG,4);

cl_N alphaA;
cl_N alphaB;

alphaA=solG[0]+II*solG[2];
alphaB=solG[1]+II*solG[3];
#ifdef AMPRULE
/* [AMPRULE] Date: 2026-11-23. The same exact 2x2 rule at the displaced points; no print here. */
{ cl_N amp_dt=EG1[3]*EG2[2]-EG2[3]*EG1[2]; // [AMPRULE] 2026-11-23: x^0 rows a = 3 (package row 4) and a = 2 (package row 3)
  alphaA=(EG0[3]*EG2[2]-EG2[3]*EG0[2])/amp_dt; // [AMPRULE] 2026-11-23
  alphaB=(EG1[3]*EG0[2]-EG0[3]*EG1[2])/amp_dt; } // [AMPRULE] 2026-11-23
#endif
#ifdef AMPRULE0
/* [AMPRULE0] Date: 2026-11-23. The same rule at the displaced points: alphaB = 0, alphaA = EG0[3]/EG1[3]; no print here. */
#ifdef DIVTRACE
  dt_site="DEGlueconstfullwl: AMPRULE0 (x^0 row a = 3)"; if(zerop(EG1[3])){ dt_print("zero divisor"); cerr<<" fn=DEGlueconstfullwl EG1[3]=0"<<endl; } // [AMPRULE0] 2026-11-23
#endif
alphaA=EG0[3]/EG1[3]; alphaB=0; // [AMPRULE0] 2026-11-23
#endif

cl_N extras;

extras=0;

for(a=0;a<=3;a++){ extras+=(EG0[a]-alphaA*EG1[a]-alphaB*EG2[a])*conjugate((EG0[a]-alphaA*EG1[a]-alphaB*EG2[a])); }

for(a=0;a<=3;a++){
  for(n=0;n<=N00;n++){ DE[(n*4+a)*dimV+j0]=cf[a][n]-E0[n*4+a]-alphaA*E1[n*4+a]-alphaB*E2[n*4+a];   }
}
#ifdef AMPRULE
/* [AMPRULE] Date: 2026-11-23. The same four x^0 rows out of the Jacobian column j0. */
for(a=0;a<=3;a++){ DE[(0*4+a)*dimV+j0]=0; } // [AMPRULE] 2026-11-23
#endif
#ifdef AMPRULE0
/* [AMPRULE0] Date: 2026-11-23. The four x^0 rows out of the Jacobian column j0, as AMPRULE takes them out. */
for(a=0;a<=3;a++){ DE[(0*4+a)*dimV+j0]=0; } // [AMPRULE0] 2026-11-23
#endif

delete [] solG;
delete [] vG;
delete [] mG;
delete [] scME;
delete [] EG0;
delete [] EG1;
delete [] EG2;

delete [] E0;
delete [] E1;
delete [] E2;

for(a=0;a<=2;a++){  delete [] PG[a]; delete [] PtG[a]; }

}

 

  

void QtoEtypeIIcmgen(long int n0,cl_N * Ev,cl_N * deltaPv,cl_N * deltaPtv,cl_N * CT,cl_N * CU,int Nas[4][2],cl_N * suA,long int lc,cl_N g){
  
  long int k,a,n;
  
  
  
  long int na[4];
  
  for(a=0;a<=3;a++){ na[a]=labs(n0-Nas[a][0]);  }
  
  
  
  cl_N * fS=new cl_N[4*lc];
  cl_N * fA=new cl_N[4*lc];
  
  
  cl_N * cS=new cl_N[4];
  
  cl_N * cA=new cl_N[4];
  
  for(a=0;a<=3;a++){
    for(k=0;k<=lc-1;k++){ fS[k*4+a]=(deltaPv[k*4+a]+deltaPtv[k*4+a])/2; 
                          fA[k*4+a]=(deltaPv[k*4+a]-deltaPtv[k*4+a])/2/suA[k];			  
    }
  }
  

for(a=0;a<=3;a++){ 
   
  cS[a]=complex(0,0); 
    
  for(k=0;k<=lc-1;k++){   cS[a]+=fS[k*4+a]*CT[(lc-1-k)*lc+na[a]];
    
  }
  
  cS[a]/=lc;
 
}

for(a=0;a<=3;a++){ 
    
    cA[a]=complex(0,0); 
    
    if(na[a]==0){}else{
    
  for(k=0;k<=lc-1;k++){   cA[a]+=fA[k*4+a]*CU[(lc-1-k)*lc+na[a]-1]; 
    
  }
  
  cA[a]/=lc;
  
  
  cA[a]*=2*complex(0,1)*g;
    }
}

  
for(a=0;a<=3;a++){ 
    
    if(n0>=Nas[a][0]){ Ev[a]=cS[a]+cA[a]; }else{ Ev[a]=cS[a]-cA[a]; } 
   
}

delete [] fS;
delete [] fA;
delete [] cS;
delete [] cA;

  
}

cl_N A3func(cl_N Delta,long int s0,long int r1,long int r2,float_format_t prec){
  
  cl_N r;
  
  int R1=(int) r1;
  int R2=(int) r2;
  int S0=(int) s0;
  
  r=((4 + 2*Delta + 2*R2 - S0)*(-2*(1 + Delta) + 2*R2 - S0)*(-2*Delta + 2*R2 + S0)*
     (6 + 2*Delta + 2*R2 + S0))/((1 + R1)*(1 + R2)*(3 + R1 + 2*R2));
     
  r*=complex(0,-1);
  
  r/=cl_float(32, prec);
  
  return r;
  
}

cl_N A4func(cl_N Delta,long int s0,long int r1,long int r2,float_format_t prec){
  
  cl_N r;
  
  int R1=(int) r1;
  int R2=(int) r2;
  int S0=(int) s0;
  
  r=((-2*Delta + 2*R1 + 2*R2 - S0)*(6 + 2*Delta + 2*R1 + 2*R2 - S0)*
     (2 - 2*Delta + 2*R1 + 2*R2 + S0)*(8 + 2*Delta + 2*R1 + 2*R2 + S0))/
   ((1 + R1)*(2 + R1 + R2)*(3 + R1 + 2*R2));
     
  r*=complex(0,-1);
  
  r/=cl_float(32, prec);
  
  return r;
  
}

cl_N B1func(cl_N Delta,long int s0,long int r1,long int r2,float_format_t prec){
  
  cl_N r;
  
  int R1=(int) r1;
  int R2=(int) r2;
  int S0=(int) s0;
  
  r=((2 + 2*Delta - 2*R2 + S0)*(2*Delta - 2*R1 - 2*R2 + S0)*(6 + 2*Delta + 2*R2 + S0)*
     (8 + 2*Delta + 2*R1 + 2*R2 + S0))/((3 + 2*Delta)*(1 + S0)*(4 + 2*Delta + S0));
     
  r*=complex(0,1);
  
  r/=cl_float(16, prec);
  
  return r;
  
}

cl_N B2func(cl_N Delta,long int s0,long int r1,long int r2,float_format_t prec){
  
  cl_N r;
  
  int R1=(int) r1;
  int R2=(int) r2;
  int S0=(int) s0;
  
  r=((4 + 2*Delta + 2*R2 - S0)*(6 + 2*Delta + 2*R1 + 2*R2 - S0)*(-2*Delta + 2*R2 + S0)*
     (2 - 2*Delta + 2*R1 + 2*R2 + S0))/((3 + 2*Delta)*(1 + S0)*(-2*(1 + Delta) + S0));
     
  r*=complex(0,-1);
  
  r/=cl_float(16, prec);
  
  return r;
  
}

void osszefesul(int* A1, int LA1, int* A2, int LA2, int* A12)
{
    int i = 0;
    int j = 0;
    int k = 0;

    while (i < LA1 && j < LA2)
    {
        if (A1[i] < A2[j])
        {
            A12[k] = A1[i];
            i++;
        }
        else
        {
            A12[k] = A2[j];
            j++;
        }
        k++;
    }

    while (i < LA1)
    {
        A12[k] = A1[i];
        i++;
        k++;
    }

    while (j < LA2)
    {
        A12[k] = A2[j];
        j++;
        k++;
    }
}

void komplementer(int* A0, int LA0, int* A1, int LA1,
                  int* C, int& LC)
{
    int i = 0;
    int j = 0;
    LC = 0;

    while (i < LA0)
    {
        if (j < LA1 && A0[i] == A1[j])
        {

            i++;
            j++;
        }
        else
        {

            C[LC] = A0[i];
            LC++;
            i++;
        }
    }
}

void CtoVLRwl(cl_N Delta,cl_N * c[4],long int bare0[4],cl_N * V,long int Nch[4],long int N00,int * i3index,int * i4index){
  long int n,j,k;
  cl_N * ctilde;
  
  int S0=bare0[0];
  int R1=bare0[1];
  int R2=bare0[2];
  
  V[0]=Delta;
  
  for(j=1;j<=N00;j++){ V[j]=c[0][j];  }
   
  ctilde=new cl_N[N00];
 
    
 k=0;
  for(n=0;n<=N00-1;n++){ 
    if(n==(1+S0-1) ){ k++; }else{ ctilde[n-k]=c[1][n+1]; }
  }
  
  for(j=N00+1;j<=2*N00-1;j++){ V[j]=ctilde[j-N00-1];  }   
    
  
  
  

  

  
    
    
  for(j=2*N00;j<=2*N00+Nch[2]-1;j++){ V[j]=c[2][i3index[j-2*N00]];  }
    
    
 
 

  

    
  

for(j=2*N00+Nch[2];j<=2*N00+Nch[2]+Nch[3]-1;j++){ V[j]=c[3][i4index[j-2*N00-Nch[2]]];  }  
  
  delete [] ctilde;     
}

void VtoCLRwl(cl_N * V,cl_N * ptrDelta,cl_N * c[4],long int bare0[4],long int Nch[4],long int N00,int * i3index,int * i4index){
  long int n,j,k;
  cl_N * ctilde;

  int S0=bare0[0];
  int R1=bare0[1];
  int R2=bare0[2];
  
  *ptrDelta=V[0];
  
   for(j=1;j<=N00;j++){ c[0][j]=V[j];  }
    

  
   
  ctilde=new cl_N[N00];
  
  for(j=N00+1;j<=2*N00-1;j++){ ctilde[j-N00-1]=V[j];  }
  
  k=0;
  for(n=0;n<=N00-1;n++){ 
    if(n==(1+S0-1) ){  k++; }else{ c[1][n+1]=ctilde[n-k]; }
  }
  
  
  
  
 for(j=2*N00;j<=2*N00+Nch[2]-1;j++){ c[2][i3index[j-2*N00]]=V[j];  }
 
   
   

  

  
  
  
  for(j=2*N00+Nch[2];j<=2*N00+Nch[2]+Nch[3]-1;j++){ c[3][i4index[j-2*N00-Nch[2]]]=V[j];  }
    
    
    
    
  

  

  
    
 delete [] ctilde;   
    
} 

void Ca0funcLRwl(cl_N Delta,cl_N * c[4],cl_N * cf[4], cl_N Mt[4],cl_N Mhat0[4],cl_N Mhat[4],cl_N A[4],cl_N Af[4],cl_N AA[4][4],
	   cl_N B[4],cl_N BB[4][4],cl_N alfa[4][4],cl_N g,float_format_t prec, cl_N mt[4],long int bare0[4]){
  
long int a,i;  

 
Mhat[0]=Mhat0[0]+Delta;
Mhat[1]=Mhat0[1]+Delta;
Mhat[2]=Mhat0[2]-Delta;
Mhat[3]=Mhat0[3]-Delta;  

cl_N * fullDelta=new cl_N[1];

fullDelta[0]=cl_float((cl_I) bare0[3],prec)/cl_float(2,prec)+Delta;

for(a=0;a<=1;a++) { A[a]=cl_float(1,prec); }

A[2]=A3func(fullDelta[0],bare0[0],bare0[1],bare0[2],prec);
A[3]=A4func(fullDelta[0],bare0[0],bare0[1],bare0[2],prec);

for(a=0;a<=3;a++){  Af[a]=m1m(a+1)*A[3-a]; }

 B[0]=B1func(fullDelta[0],bare0[0],bare0[1],bare0[2],prec); 
 B[1]=B2func(fullDelta[0],bare0[0],bare0[1],bare0[2],prec); 
 
 B[2]=cl_float(1,prec);
 B[3]=cl_float(1,prec);

for(a=0;a<=3;a++){ 
  for(i=0;i<=3;i++){  alfa[a][i]=Mhat[i]-Mt[a];
                      
  BB[a][i]=complex(0,1)*A[a]*B[i]/(Mt[a]-Mhat[i]);
  AA[a][i]=A[a]*m1m(3-i)*A[3-i];
 }
}
 
 
 
for(a=0;a<=3;a++){ c[a][0]=A[a]/expt(g,mt[a]);
                  
}  

 
 
for(a=0;a<=3;a++){ cf[a][0]=m1m(a+1)*c[3-a][0];
                  
}

delete [] fullDelta;
  
} 

 

 

 
 
 
int main(int argc, char * argv[]) {
  

long int i,j,k,n,a,m,b0,s;  
#ifdef PROTO_TIMERS
double pt_t[PT_NSEC]; long pt_n[PT_NSEC]; for(int pt_s=0;pt_s<PT_NSEC;pt_s++){ pt_t[pt_s]=0; pt_n[pt_s]=0; } // [PROTO_TIMERS] 2026-12-01
double pt_stepv[1024]; long pt_nsteps=0; // [PROTO_TIMERS] 2026-12-01
PT_START(pt_main0); // [PROTO_TIMERS] 2026-12-01
#endif

  
 long int pontossag=atol(argv[1]); 
 
 int targetDigits=(int) pontossag; 
 

float_format_t precision=float_format(pontossag);

long int N0=atol(argv[2]); 

long int NCb=atol(argv[3]);

long int NIcutoff=atol(argv[4]);

long int lc=atol(argv[5]); 

long int DH=atol(argv[6]); 

long int precssf=atol(argv[7]); 

long int precDelta=atol(argv[8]); 

long int * maxiter=new long int[1];
maxiter[0]=atol(argv[9]);

long int multiplicity;

long int multiplicitynew;

long int S0;

long int R1;

long int R2;

long int twobareDelta;

S0=atol(argv[10]);
R1=atol(argv[11]);
R2=atol(argv[12]);
twobareDelta=atol(argv[13]);

multiplicity=atol(argv[14]);
multiplicitynew=atol(argv[15]);

long int bare0[4];

bare0[0]=S0;
bare0[1]=R1;
bare0[2]=R2;
bare0[3]=twobareDelta;

cl_N g;

stringstream stext;

stext<<argv[16];

string text=stext.str();

g=cl_float((cl_R) text.c_str(),precision);

stext.str(std::string());

stext<<argv[17];
cl_R Delta0=cl_float((cl_R) stext.str().c_str(),precision);

stext.str(std::string());

long int N0be=(argc-22-1)/4;

 
 
 cl_R * c0[4];

for(a=0;a<=3;a++){ c0[a]=new cl_R[N0be+1]; }

for(j=0;j<=N0be;j++){    stext<<argv[18+j]; c0[0][j]=cl_float((cl_R) stext.str().c_str(),precision); 
                         stext.str(std::string());
			 
			 stext<<argv[19+N0be+j]; c0[1][j]=cl_float((cl_R) stext.str().c_str(),precision);
                         stext.str(std::string());
			 
			 
			 stext<<argv[20+2*N0be+j]; c0[2][j]=cl_float((cl_R) stext.str().c_str(),precision); 
                         stext.str(std::string());
			 
			 
			 stext<<argv[21+3*N0be+j]; c0[3][j]=cl_float((cl_R) stext.str().c_str(),precision);
                         stext.str(std::string());
 
                      
}

int s4=atoi(argv[argc-1]);

  

cl_N Pi=pi(precision);
cl_R two=cl_float(2,precision);
cl_R egy=cl_float(1,precision);
cl_R half=egy/two;
cl_N II=complex(0,1);

  

 
 const cl_N h=expt(cl_float(10,precision),(-1)*DH);
 

 

long int mtint[4];

mtint[0]=3L+R1+R2;
mtint[1]=2L+R2;
mtint[2]=(-1L)*R2;
mtint[3]=(-1L)*(1L+R1+R2);

cl_N mt[4];

for(j=0;j<=3;j++){ mt[j]=cl_float((cl_I) mtint[j],precision); }

cl_N Mt[4];

for(a=0;a<=3;a++){ Mt[a]=mt[a]-egy/cl_float(2,precision);  }

long int twiceMt[4];

for(a=0;a<=3;a++){ twiceMt[a]=2L*mtint[a]-1L; }

long int twicemt[4];

for(a=0;a<=3;a++){ twicemt[a]=2L*mtint[a]; }
  
  
  
  
 
  
  

cl_N Delta=cl_float(Delta0,precision);

cl_N Mhat0[4];

Mhat0[0]=cl_float((cl_I) (5L+twobareDelta+S0),precision)/two;
Mhat0[1]=cl_float((cl_I) (3L+twobareDelta-S0),precision)/two;
Mhat0[2]=cl_float((cl_I) (S0-twobareDelta-1L),precision)/two;
Mhat0[3]=(-1)*cl_float((cl_I) (3L+twobareDelta+S0),precision)/two;

cl_N Mhat[4];

Mhat[0]=Mhat0[0]+Delta;
Mhat[1]=Mhat0[1]+Delta;
Mhat[2]=Mhat0[2]-Delta;
Mhat[3]=Mhat0[3]-Delta;

long int N0c=N0;

cl_N * c[4];

for(a=0;a<=3;a++){ c[a]=new cl_N[N0c+1];
                     
}

for(a=0;a<=3;a++){
  for(n=0;n<=N0;n++){  
    
    if(n<=N0be){
    
    if(a==2 || a==3){  c[a][n]=II*cl_float(c0[a][n],precision);
                        }else{
                                                   c[a][n]=cl_float(c0[a][n],precision);
                                                         }
}else{ c[a][n]=complex(0,0);
       }
  }
for(n=N0+1;n<=N0c;n++){
    c[a][n]=complex(0,0);
    
  }
}

for(a=0;a<=3;a++){ delete [] c0[a]; }

    
    
    
 

cl_R Sa[4];
cl_R Fa[4];
cl_R auxSa;

for(a=0;a<=3;a++){  Sa[a]=0;
  
  for(j=0;j<=N0;j++){ auxSa=abs(expt(two,(int) j)*c[a][j]); 
    if( Sa[a] < auxSa ){ Sa[a]=auxSa; }else{} 
    }
  
}

for(a=0;a<=3;a++){  Fa[a]=Sa[a]/abs(cl_float(1000,precision)); }
 
 
 
 

cl_N * scale[4]; 
 
for(a=0;a<=3;a++){ scale[a]=new cl_N[N0+1];
                     
}
 
 
 
for(a=0;a<=3;a++){  
  
  for(j=0;j<=N0;j++){ 
    
    
    auxSa=abs(expt(two,(int) j)*c[a][j]); 
    if(  auxSa < Fa[a] ){ auxSa=Fa[a]; }else{} 
    
    scale[a][j]=auxSa;
    
    }
  
}

cl_N * scalef[4]; 
 
for(a=0;a<=3;a++){ scalef[a]=new cl_N[N0+1];
                     
}
 
 
 
for(a=0;a<=3;a++){  
  
  for(j=0;j<=N0;j++){ scalef[a][j]=scale[3-a][j];  }
  
}

for(a=0;a<=3;a++){ delete [] scale[a];
                  }

    
    
    
    

m=3L;
long int a0=1L;

    
    
    
 
long int semishort=twobareDelta-2L*R1-2L*R2-S0-2L;

    
long int N0p2=ldiv(N0,2L).quot;

long int lmax0=(N0-2L+ldiv(N0,2L).rem)/2L;
 
long int K3;

if(R1 % 2 ==1 ){ 
  if(semishort==0){ K3=1L; }else{ K3=0L;}
}else{ 
  if(semishort==0){ if(R1==0L){ K3=2L;}else{K3=3;}
   }else{ K3=2L; }
 }

 
int * i4index=new int[K3+N0p2-3];

int * i3index=new int[lmax0+N0p2-K3];
 
 
if (R1 % 2 ==0  ) {
 
int * i3ps=new int[N0p2-1];

k=0;

for(s=1;s<=N0p2;s++){
    
    if(s==1+R2){ k++; }else{ i3ps[s-k-1]=2*s; }
    
}

int * i4ps=new int[N0p2-1];

k=0;

for(s=1;s<=N0p2;s++){
    
    if( s==2+R1+R2 ){ k++; }else{ i4ps[s-k-1]=2*s; }
    
}

int * ptl=new int[lmax0+1];

for(j=0;j<=lmax0;j++){ ptl[j]=1+2*j;   }

int j1=R1/2;
int j2=1+R1/2+R2;

int * i3ptl1=new int[lmax0-1];

k=0;

for(j=0;j<=lmax0;j++){
    
    if( j==j1 || j==j2 ){ k++; }else{ i3ptl1[j-k]=1+2*j; }
    
}

int * i3ptl=new int[lmax0-K3+1];

for(j=0;j<=lmax0-K3;j++){
    
    i3ptl[j]=i3ptl1[K3-2+j]; 
    
}

int * i4ptl=new int[K3-2];
int Li4ptl = 0;

komplementer(i3ptl1, lmax0-1, i3ptl, lmax0-K3+1, i4ptl, Li4ptl);

delete [] i3ptl1;

 osszefesul(i3ps, (int) N0p2-1, i3ptl, (int) lmax0-K3+1, i3index);
 
delete [] i3ps;
delete [] i3ptl;

 osszefesul(i4ps, (int) N0p2-1, i4ptl, (int) K3-2, i4index);
 
delete [] i4ps;
delete [] i4ptl;

delete [] ptl;

    
}
else{

int * i3ps=new int[N0p2-1];
int * i3ptl=new int[lmax0-K3+1];

k=0;

for(s=1;s<=N0p2;s++){
    
    if(s==1+R2){ k++; }else{ i3ps[s-k-1]=2*s; }
    
}

for(j=0;j<=lmax0-K3;j++){
    
     i3ptl[j]=1L+2L*(K3+j);
    
}

 osszefesul(i3ps, (int) N0p2-1, i3ptl, (int) lmax0-K3+1, i3index);
 
delete [] i3ps;
delete [] i3ptl;

int * i4ps=new int[N0p2-3];
int * i4ptl=new int[K3];

k=0;

for(s=1;s<=N0p2;s++){
    
    if(s==ldiv(1+R1,2L).quot ||  s==ldiv(3+R1,2L).quot+R2 || s==2+R1+R2 ){ k++; }else{ i4ps[s-k-1]=2*s; }
    
}

for(j=0;j<=K3-1;j++){
    
     i4ptl[j]=1L+2L*j;
    
}

 osszefesul(i4ps, (int) N0p2-3, i4ptl, (int) K3, i4index);
 
delete [] i4ps;
delete [] i4ptl;

    
}
 
 

long int * ifromPP=new long int[lmax0+1L];

if(R1 % 2 ==1 ){ 
  if(semishort==0){  ifromPP[0]=2L; for(j=1;j<=lmax0;j++){ ifromPP[j]=3L; }
    }else{  
      for(j=0;j<=lmax0;j++){ ifromPP[j]=3L; }
      }
}else{  
  int j1=R1/2;
int j2=1+R1/2+R2;
  if(semishort==0){ if(R1==0L){   
    for(j=0;j<=lmax0;j++){ if(j==j1 || j==j2){ ifromPP[j]=2L;}else{ ifromPP[j]=3L; } }
    }else{ for(j=0;j<=lmax0;j++){ if(j==0 || j==j1 || j==j2){ ifromPP[j]=2L;}else{ ifromPP[j]=3L; } }
      }
   }else{  for(j=0;j<=lmax0;j++){ if(j==j1 || j==j2){ ifromPP[j]=2L;}else{ ifromPP[j]=3L; } }
    }
 }

    
    

    

 
 

  
cl_N fullDelta=cl_float((cl_I) twobareDelta,precision)/two+Delta;

cl_N A[4]; 

A[0]=cl_float(1,precision);
A[1]=cl_float(1,precision);
A[2]=A3func(fullDelta,S0,R1,R2,precision);
A[3]=A4func(fullDelta,S0,R1,R2,precision);

cl_N Af[4]; 

for(a=0;a<=3;a++){ Af[a]=m1m(a+1)*A[3-a];     }

for(a=0;a<=3;a++){
c[a][0]=A[a]/expt(g,mt[a]);
}
 
 

cl_N * cf[4];

for(a=0;a<=3;a++){ cf[a]=new cl_N[N0c+1];
                     
}

for(a=0;a<=3;a++){
  for(n=0;n<=N0c;n++){
cf[a][n]=m1m(a+1+n)*c[3-a][n];
  }
  }

cl_N AA[4][4];
for(a=0;a<=3;a++){ 
  for(b0=0;b0<=3;b0++){  AA[a][b0]=A[a]*Af[b0]; 
  }
  }

  

  
  
cl_N B[4]; 

B[0]=B1func(fullDelta,S0,R1,R2,precision);
B[1]=B2func(fullDelta,S0,R1,R2,precision);

B[2]=cl_float(1,precision);
B[3]=cl_float(1,precision);

 

long int Nch[4];

Nch[0]=N0;

Nch[1]=N0-1;

Nch[2]=lmax0-K3+N0p2;

Nch[3]=N0p2-3+K3;

if(2+2*R2<=N0) { c[2][2+2*R2]=0;  }

if(1+R1<=N0) { c[3][1+R1]=0;  }

if(3+R1+2*R2<=N0) { c[3][3+R1+2*R2]=0;  }

if(4+2*R1+2*R2<=N0) { c[3][4+2*R1+2*R2]=0;  }

cl_N BB[4][4];

cl_N alfa[4][4];
cl_N beta[4][4];

for(a=0;a<=3;a++){ 
  for(i=0;i<=3;i++){  alfa[a][i]=Mhat[i]-Mt[a];
                      beta[a][i]=Mt[a]-Mt[i];
  BB[a][i]=II*A[a]*B[i]/(Mt[a]-Mhat[i]);
 }
}

int Nas[4][2]; 

for(a=0;a<=3;a++){ 
                     Nas[a][0]=mtint[a]-2;    
                     Nas[a][1]=(-1)*mtint[a];       }

    

int lcv[8];
 
lcv[0]=3+Nas[0][0];
lcv[1]=3+Nas[1][0];
lcv[2]=3+Nas[2][0];
lcv[3]=3+Nas[3][0];

lcv[4]=N0+1-Nas[0][0];
lcv[5]=N0+1-Nas[1][0];
lcv[6]=N0+1-Nas[2][0];
lcv[7]=N0+1-Nas[3][0];

for(j=0;j<=7;j++){ if(lc<lcv[j]){ lc=lcv[j]; }   }

  

long int ni[4]; 

ni[0]=1+S0;
ni[1]=-1-S0;
ni[2]=1+S0;
ni[3]=-1-S0; 

long int nmin;
long int nmax;

long int imin;
long int imax;

imin=0;
imax=2;

nmin=1+S0;
nmax=1+S0;

 
  

long int * niminmax=new long int[3]; 

niminmax[0]=nmin;
niminmax[1]=imin;
niminmax[2]=imax;

cl_N lambda0[4];

for(i=0;i<=3;i++){ lambda0[i]=complex(0,0);}

long int Mtint[4];

Mtint[0]=mtint[0];
Mtint[1]=mtint[1];
Mtint[2]=mtint[2];
Mtint[3]=mtint[3];

long int kettoLAMBDA=(2L-twiceMt[0]-twiceMt[3])/2L;

cl_N * gvmin;
gvmin=new cl_N[4];

for(b0=0;b0<=3;b0++){
  
gvmin[b0]=expt(g,mt[b0]+nmin); }

cl_N * gvmax;
gvmax=new cl_N[4];

for(b0=0;b0<=3;b0++){
  
gvmax[b0]=expt(g,mt[b0]+nmax); }

  
  

 

int ncmax[4];

for(a=0;a<=3;a++){ ncmax[a]=abs(N0-Nas[a][0]); if(ncmax[a]<abs(1+Nas[a][0])){ ncmax[a]=abs(1+Nas[a][0]); }  }

cl_R * uA=new cl_R[lc];

for(k=0;k<lc;k++){ uA[k]=(-2)*realpart(g)*cos(realpart(Pi)*(2*k + 1)/(2*lc));
}

cl_N * CT=new cl_N[lc*lc];

for(n=0;n<=lc-1;n++){ 
  for(k=0;k<=lc-1;k++){ CT[n*lc+k]=Cffunc(n,k,lc,precision);  }
}

cl_N * CU=new cl_N[lc*lc];

for(n=0;n<=lc-1;n++){ 
  for(k=0;k<=lc-1;k++){ if(k<=lc-3){ CU[n*lc+k]=(CT[n*lc+k]-CT[n*lc+k+2])/2; }else{ CU[n*lc+k]=CT[n*lc+k]/2; }  }
}

  
cl_N * suA=new cl_N[lc];

for(k=0;k<=lc-1;k++){ suA[k]=sqrt(4*g*g-uA[k]*uA[k]); }

 
  

long int NQT[4];

for(i=0;i<=3;i++){ NQT[i]=NCb; }

long int NQ;

NQ=NQT[0];
  
for(j=1;j<=3;j++){ if(NQT[j]>NQ){ NQ=NQT[j]; } }

cl_N * m2ij=new cl_N[NQ];

for(j=0;j<=NQ-1;j++){ m2ij[j]=expt(complex(0,cl_float(-2,precision)),j);
}

cl_R fel=cl_float(1,precision)/cl_float(2,precision);
cl_R mnegyed=cl_float(-1,precision)/cl_float(4,precision);

cl_N * ip2n=new cl_N[NQ+1];

for(j=0;j<=NQ;j++){ ip2n[j]=expt(complex(0,fel),j);
}

long int lmax=ldiv(NQ,2L).quot;

cl_N * m4k=new cl_N[lmax+2];

for(j=0;j<=lmax+1;j++){ m4k[j]=expt(cl_float(-4,precision),j);
}

cl_N * m1p4k=new cl_N[lmax+2];

for(j=0;j<=lmax+1;j++){ m1p4k[j]=expt(mnegyed,j);
}

cl_N * t41=new cl_N[lmax*(2*lmax-2)];

T41func(t41,m4k,lmax,precision);

cl_N * t2=new cl_N[(lmax+1)*(lmax-1)];

T2func(t2,m1p4k,lmax,precision);

cl_N * t1=new cl_N[(lmax+1)*(lmax-1)];

T1func(t1,m1p4k,lmax,precision);

long int Lmax=ldiv(NQ-1L,2L).quot;

cl_N * y1=new cl_N[(Lmax+1)*(Lmax+1)];

Y1func(y1,m1p4k,Lmax,precision);

cl_N * y2=new cl_N[(Lmax+1)*(Lmax+1)];

Y2func(y2,m1p4k,Lmax,precision);

cl_N * y31=new cl_N[(2*Lmax+1)*(Lmax+1)];

Y31func(y31,m4k,Lmax,precision);

cl_N * s1=new cl_N[(NQ-1)*(NQ+1)];

S1func(s1,ip2n,NQ,precision);

cl_N * s31=new cl_N[(NQ-1)*(NQ-1)];

S31func(s31,m2ij,NQ,precision);

long int LN0=ldiv(N0c,2L).quot;

cl_N * SigmaSub[4];
for(a=0;a<=3;a++) { SigmaSub[a]=new cl_N[(1+NQ)*(1+LN0)]; }

for(a=0;a<=3;a++){
sigmasubfunc(SigmaSub[a],twicemt[a],N0c,NQ,g,precision);
}

cl_N * SigmaSup[4];
for(a=0;a<=3;a++) { SigmaSup[a]=new cl_N[(1+NQ)*(1+LN0)]; }

for(a=0;a<=3;a++){
sigmasubfunc(SigmaSup[a],twicemt[3-a],N0c,NQ,g,precision);
}

unsigned long int * NIT=new unsigned long int[4];

for(i=0;i<=3;i++){ NIT[i]=NIcutoff; }

cl_N trnullmin[4];
cl_N trnullmax[4];

nullTRvectorfunc(imin,A,alfa,beta,trnullmin);
nullTRvectorfunc(imax,A,alfa,beta,trnullmax);

NQ=NQT[0];
  
for(j=1;j<=3;j++){ if(NQT[j]>NQ){ NQ=NQT[j]; } }

 

 
 

 

 
  

 

  
  

  

unsigned long int NI=NIT[0];
  
for(j=1;j<=3;j++){ if(NIT[j]>NI){ NI=NIT[j]; } }  
  

long int lmaxT[4];
long int LmaxT[4];

for(i=0;i<=3;i++) { lmaxT[i]=ldiv(NQT[i],2L).quot;
  if(NQT[i]==0){ LmaxT[i]=-1; }else{ LmaxT[i]=ldiv(NQT[i]-1,2L).quot; } }
 

cl_N * TXm=new cl_N[(N0+1)*lc];
cl_N * TXmi=new cl_N[(N0+1)*lc];

cl_N * Xrealaux=new cl_N[lc]; 
cl_N * Xrealauxhalf=new cl_N[lc]; 

for(k=0;k<=lc-1;k++){  Xrealaux[k]=X(uA[k]/g);  Xrealauxhalf[k]=sqrt(Xrealaux[k]); }

for(n=0;n<=N0;n++){
  for(k=0;k<=lc-1;k++){ TXm[n*lc+k]=expt(Xrealaux[k],n); 
                      TXmi[n*lc+k]=egy/TXm[n*lc+k];  
  }
}

cl_N * Txmsub=new cl_N[4*lc];
cl_N * Txmsubi=new cl_N[4*lc];
cl_N * Txmsup=new cl_N[4*lc];
cl_N * Txmsupi=new cl_N[4*lc];

for(a=0;a<=3;a++){
  for(k=0;k<=lc-1;k++){  Txmsub[k*4+a]=expt(Xrealaux[k],mt[a]); 
                         Txmsubi[k*4+a]=egy/Txmsub[k*4+a];
			 Txmsupi[k*4+a]=expt(Xrealaux[k],mt[a]-2);
			 Txmsup[k*4+a]=egy/Txmsupi[k*4+a];
  }
}

delete [] Xrealaux;

cl_N * PaT=new cl_N[4*lc*(N0+1)];

cl_N * PtaT=new cl_N[4*lc*(N0+1)];

cl_N * PfaT=new cl_N[4*lc*(N0+1)];

cl_N * PftaT=new cl_N[4*lc*(N0+1)];

for(a=0;a<=3;a++){
 for(k=0;k<=lc-1;k++){
   for(n=0;n<=N0;n++){  PaT[(n*lc+k)*4+a]=Txmsub[k*4+a]*TXm[n*lc+k];
                        PtaT[(n*lc+k)*4+a]=Txmsubi[k*4+a]*TXmi[n*lc+k];
			PfaT[(n*lc+k)*4+a]=Txmsup[k*4+a]*TXm[n*lc+k];
			PftaT[(n*lc+k)*4+a]=Txmsupi[k*4+a]*TXmi[n*lc+k];     
  }
} 
}

delete [] Txmsub;
delete [] Txmsubi;
delete [] Txmsup;
delete [] Txmsupi;

cl_N * TxAnm=new cl_N[lc*NI*(N0+1)];

cl_N * XAn=new cl_N[lc*NI];

for(k=0;k<=lc-1;k++){ 
  for(n=0;n<=NI-1;n++){  XAn[n*lc+k]=XS((uA[k]+II*(n+1))/g);  }
}

for(m=0;m<=N0;m++){
  for(k=0;k<=lc-1;k++){ 
    for(n=0;n<=NI-1;n++){  TxAnm[(m*NI+n)*lc+k]=egy/expt(XAn[n*lc+k],m);  }
  }
}

cl_N * TxMt=new cl_N[4*NI*lc];
cl_N * TxMft=new cl_N[4*NI*lc];

for(a=0;a<=3;a++){
  for(n=0;n<=NI-1;n++){
    for(k=0;k<=lc-1;k++){ TxMt[(n*lc+k)*4+a]=egy/expt(XAn[n*lc+k],mt[a]); 
                          TxMft[(n*lc+k)*4+a]=expt(XAn[n*lc+k],mt[a]-2);  
    }
  }
}

delete [] XAn;

cl_N * PujT=new cl_N[4*lc*NI*(N0+1)];
cl_N * PfujT=new cl_N[4*lc*NI*(N0+1)];

for(a=0;a<=3;a++){
  for(k=0;k<=lc-1;k++){
    for(n=0;n<=NI-1;n++){
      for(m=0;m<=N0;m++){  
	                   
	                   PujT[((m*NI+n)*lc+k)*4+a]=sqrt(uA[k]+II*(n+1))*TxMt[(n*lc+k)*4+a]*TxAnm[(m*NI+n)*lc+k];
			   PfujT[((m*NI+n)*lc+k)*4+a]=sqrt(uA[k]+II*(n+1))*TxMft[(n*lc+k)*4+a]*TxAnm[(m*NI+n)*lc+k]; 
	                    
      }
    }
  }
}

delete [] TxMt;
delete [] TxMft;
delete [] TxAnm;

cl_N * TuANIn[4];

for(i=0;i<=3;i++){ TuANIn[i]=new cl_N[lc*(NQT[i]+1)];  }

for(i=0;i<=3;i++){
for(k=0;k<=lc-1;k++){ 
  for(n=0;n<=NQT[i];n++){  TuANIn[i][(n*lc+k)]=egy/expt(uA[k]+II*(NIT[i]+half),n);
      } 
  }
}

cl_N * TuMiMaNI=new cl_N[4*4*lc];

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){ 
    TuMiMaNI[(k*4+a)*4+i]=expt(uA[k]+II*(NIT[i]+half),Mhat[i]-Mt[a]);   
}
  }  
}

cl_N * TuANInshift[4];
for(i=0;i<=3;i++){ TuANInshift[i]=new cl_N[lc*(NQT[i]+1)]; }

for(i=0;i<=3;i++){
for(k=0;k<=lc-1;k++){ 
  for(n=0;n<=NQT[i];n++){  TuANInshift[i][n*lc+k]=egy/expt(uA[k]+II*(((int) NIT[i])-1+half),n);
      } 
  }
}

cl_N * TuMiMaNIshift=new cl_N[4*4*lc];

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){ 
    TuMiMaNIshift[(k*4+a)*4+i]=expt(uA[k]+II*(((int) NIT[i])-1+half),Mhat[i]-Mt[a]);   
}
  }  
}

cl_N * shT=new cl_N[lc];

for(n=0;n<=lc-1;n++){ shT[n]=sinh(2*Pi*uA[n]);  }

cl_N * alfaais[4];  
cl_N * T5[4]; 
cl_N * T3[4]; 
cl_N * Y32[4]; 
cl_N * S1n[4];  
cl_N * S32[4]; 

for(i=0;i<=3;i++){
 alfaais[i]=new cl_N[4*(NQT[i]+2)];
 T5[i]=new cl_N[4*(lmaxT[i]+1)*(2*lmaxT[i]-2)];
 T3[i]=new cl_N[4*(lmaxT[i]+1)];
 Y32[i]=new cl_N[4*(2*LmaxT[i]+1)*(LmaxT[i]+1)];
 S1n[i]=new cl_N[4*(NQT[i]+1)];
 S32[i]=new cl_N[4*(NQT[i]+1)*(NQT[i]-1)];  }
  
  
  
  
  

cl_N * Qlower=new cl_N[4*lc]; 
cl_N * Qtlower=new cl_N[4*lc];  

cl_N * Qup[4][4];

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){  Qup[a][i]=new cl_N[lc];
 }
}

cl_N * deltaPv;
cl_N * deltaPtv;

cl_N * Ev=new cl_N[4];

cl_N * scT[4];

for(i=0;i<=3;i++){

scT[i]=new cl_N[4*4*(NQT[i]+1)];

totalscTmakerLRi(i,AA,BB,alfa,NQT[i],scT[i]);

AlfatoTLRi(i,alfa,alfaais[i],T3[i],T5[i],Y32[i],S1n[i],S32[i],ip2n,m1p4k,lmaxT[i],LmaxT[i],NQT[i],precision);

}

long int l;

cl_N * Qalfadev=new cl_N[2] ;

cl_R * Qalfadevout=new cl_R[(maxiter[0]+1)*2];

for(i=0;i<=(maxiter[0]+1)*2-1;i++){ Qalfadevout[i]=0; }

   
   

nullTRvectorfunc(imin,A,alfa,beta,trnullmin);
nullTRvectorfunc(imax,A,alfa,beta,trnullmax);

deltaPv=new cl_N[4*lc];
deltaPtv=new cl_N[4*lc];

  

 

#ifdef PROTO_TIMERS
PT_STOP(PT_SETUP,pt_main0); PT_START(pt_rq0); // [PROTO_TIMERS] 2026-12-01
#endif
QdoubleLRujicmcl(Qlower,Qtlower,A,Af,AA,BB,alfa,c,cf,SigmaSub,SigmaSup,PaT,PtaT,PujT,PfaT,PftaT,PfujT,t1,t2,t41,T3,T5,y1,y2,y31,Y32,S1n,s1,s31,S32,TuANIn,TuMiMaNI,g,N0,NQT,NQ,NIT,NI,lc,lambda0,niminmax,gvmin,gvmax,trnullmin,trnullmax,scT,precision,TuANInshift,TuMiMaNIshift,Qalfadev,ifromPP,shT,s4,Qup);   
#ifdef PROTO_TIMERS
PT_STOP(PT_RESQ,pt_rq0); // [PROTO_TIMERS] 2026-12-01
#endif

  
Qalfadevout[0*2+0]=realpart(Qalfadev[0]);

  

 

long int dimE=4*(N0+1);

cl_N * E=new cl_N[dimE];

#ifdef PROTO_TIMERS
PT_START(pt_rg0); // [PROTO_TIMERS] 2026-12-01
#endif
Glueconstfullwlcm(E,cf,Qlower,Qtlower,Qup,shT,CT,CU,Nas,suA,lc,N0,g,s4,Qalfadev,deltaPv,deltaPtv);
#ifdef PROTO_TIMERS
PT_STOP(PT_RESG,pt_rg0); PT_START(pt_setup2); // [PROTO_TIMERS] 2026-12-01
#endif

Qalfadevout[0*2+1]=realpart(Qalfadev[1]);

delete [] deltaPv;
delete [] deltaPtv;

  

long int n0=7;
long int i0=1;

long int dimV;

dimV=1L+Nch[0]+Nch[1]+Nch[2]+Nch[3];

cl_N * dc=new cl_N[dimV];

int * errorcode=new int[1];

errorcode[0]=0;

cl_N * V=new cl_N[dimV];

 CtoVLRwl(Delta,c,bare0,V,Nch,N0,i3index,i4index);
  
  

cl_N * V0=new cl_N[dimV];

for(j=0;j<=dimV-1;j++){ V0[j]=V[j]; }
  

  

 

  

  

    
  

cl_N * E0=new cl_N[dimE];

for(j=0;j<=dimE-1;j++){ E0[j]=E[j]; }

  

cl_N * PhiV=new cl_N[dimV]; 

 PhiV[0]=complex(1,0); 
 
for(k=1;k<=2*N0-1;k++){ PhiV[k]=complex(1,0); }

for(k=2*N0;k<=dimV-1;k++){ PhiV[k]=complex(0,1); }

cl_R Enormainf=realpart(norma2(E0,dimE));

cl_R Enormainfold;

cl_R Evnorma=888;

cl_R Deltainf=realpart(V0[0]);

             

long int * it=new long int[1];

  
cl_N * DEplus=new cl_N[dimE*dimV];

cl_N * scM1=new cl_N[2*dimV*dimE];

cl_N * scM2=new cl_N[2*2*dimV*dimV];

cl_N * scV2=new cl_N[2*dimV];

cl_N * dc2=new cl_N[2*dimV];

cl_R DDelta=cl_float(9,precision);

cl_R ssfmax=expt(cl_float(10,precision),(-1)*precssf);
 

#ifdef TRACE
{ cl_R trs; long int trj; // TRACE 2026-11-22: fresh locals only; stderr only (stdout carries the record)
#ifdef ROWSCALE
  trs=0; for(trj=0;trj<=dimE-1;trj++){ trs+=realpart(E0[trj]*rsc[trj]*conjugate(E0[trj]*rsc[trj])); } // TRACE 2026-11-22: unscaled sum |E|^2 rebuilt from the scaled E0 and the frozen rsc
#else
  trs=Enormainf; // TRACE 2026-11-22: E0 is unscaled here
#endif
  cerr<<"TRACE it="<<0<<" sumE2_unscaled="<<trs<<" Delta="<<(cl_float((cl_I) twobareDelta,precision)/two+realpart(Delta))<<" gamma="<<realpart(Delta)<<" lambda="; // TRACE 2026-11-22: Delta = full Re Delta, gamma = Re of the engine variable Delta (Delta - Delta0)
  cerr<<"0"; // TRACE 2026-11-22: the start, no step taken
  cerr<<endl; } // TRACE 2026-11-22
#endif
#ifdef PROTO_TIMERS
PT_STOP(PT_SETUP,pt_setup2); // [PROTO_TIMERS] 2026-12-01
#endif
it[0]=0L;
while( !( Enormainf<ssfmax && DDelta<expt(cl_float(10,precision),(-1)*precDelta) ) && it[0]<maxiter[0]){
#ifdef PROTO_TIMERS
PT_START(pt_step0); // [PROTO_TIMERS] 2026-12-01
#endif

  
 
Enormainfold=Enormainf; 

/* OMP: n=0 és n=1 soros futtatás ─────────────────────────────────────────────
   Ca0funcLRwl módosítja: A, Af, AA, BB, alfa, TuMiMaNI, scT, alfaais,
   trnullmin, trnullmax  →  ezek az n>=2 párhuzamos szálak számára read-only.  */
#ifdef PROTO_TIMERS
PT_START(pt_c01); // [PROTO_TIMERS] 2026-12-01
#endif
for(n=0;n<=1 && n<=dimV-1;n++){

V[n]+=PhiV[n]*h;

VtoCLRwl(V,&Delta,c,bare0,Nch,N0,i3index,i4index);

for(a=0;a<=3;a++){
  for(m=0;m<=N0;m++){
cf[a][m]=m1m(a+1+m)*c[3-a][m];
  }
  }

                     Ca0funcLRwl(Delta,c,cf,Mt,Mhat0,Mhat,A,Af,AA,B,BB,alfa,g,precision,mt,bare0);

for(i=0;i<=3;i++){

for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){
    TuMiMaNI[(k*4+a)*4+i]=expt(uA[k]+II*(NIT[i]+half),Mhat[i]-Mt[a]);
}
  }

totalscTmakerLRi(i,AA,BB,alfa,NQT[i],scT[i]);

AlfatoTLRi(i,alfa,alfaais[i],T3[i],T5[i],Y32[i],S1n[i],S32[i],ip2n,m1p4k,lmaxT[i],LmaxT[i],NQT[i],precision);

}

nullTRvectorfunc(imin,A,alfa,beta,trnullmin);
nullTRvectorfunc(imax,A,alfa,beta,trnullmax);

QdoubleLRujicl(Qlower,Qtlower,A,Af,AA,BB,alfa,c,cf,SigmaSub,SigmaSup,PaT,PtaT,PujT,PfaT,PftaT,PfujT,t1,t2,t41,T3,T5,y1,y2,y31,Y32,S1n,s1,s31,S32,TuANIn,TuMiMaNI,g,N0,NQT,NQ,NIT,NI,lc,lambda0,niminmax,gvmin,gvmax,trnullmin,trnullmax,scT,precision,ifromPP,shT,s4,Qup);

   DEGlueconstfullwl(DEplus,cf,Qlower,Qtlower,Qup,shT,CT,CU,Nas,suA,lc,N0,g,s4,dimV,n);

V[n]-=PhiV[n]*h;

}
#ifdef PROTO_TIMERS
PT_STOP(PT_COL01,pt_c01); // [PROTO_TIMERS] 2026-12-01
#endif

/* OMP: n=2..dimV-1 párhuzamos Jacobi-oszlopszámítás (v4) ─────────────────────
   Pre-allokált szál-munkaterületek: a dimV-, N0- és lc-méretű CLN tömbök
   a parallel régión kívül, sorosan foglalódnak le (_nthreads példányban).
   Így a parallel ciklusban nincs malloc/free versenyhelyzet.
   DEplus[…*dimV+n] írása: n szál-privát → nincs write-race.

   FORDÍTÁS (thread-safe CLN kötelező!):
     g++ -std=c++11 -fopenmp -O2 \
         -I$HOME/local/cln-1.3.7-threadsafe/include \
         -L$HOME/local/cln-1.3.7-threadsafe/lib \
         -Wl,-rpath,$HOME/local/cln-1.3.7-threadsafe/lib \
         -o solver allclean_omp.cpp -lcln -lgmp
   ELLENŐRZÉS: ldd ./solver | grep cln
     → ~/local/cln-1.3.7-threadsafe/lib/libcln.so.6                          */
#ifdef PROTO_TIMERS
PT_START(pt_cpar); // [PROTO_TIMERS] 2026-12-01
#endif
{
  int _nthreads = omp_get_max_threads();

  /* ── pointer-rack: _nthreads darab szál-munkaterület címe ───────────────── */
  cl_N** _V_th        = new cl_N*[_nthreads];
  cl_N** _c_th[4],  **_cf_th[4];
  for(int _a=0;_a<=3;_a++){
    _c_th[_a]  = new cl_N*[_nthreads];
    _cf_th[_a] = new cl_N*[_nthreads];
  }
  cl_N** _Qlower_th  = new cl_N*[_nthreads];
  cl_N** _Qtlower_th = new cl_N*[_nthreads];
  cl_N** _Qup_th[4][4];
  for(int _ii=0;_ii<=3;_ii++)
    for(int _a=0;_a<=3;_a++)
      _Qup_th[_a][_ii] = new cl_N*[_nthreads];

  /* ── tényleges CLN tömbök soros lefoglalása (nincs malloc-verseny) ──────── */
  for(int _tid=0;_tid<_nthreads;_tid++){
    _V_th[_tid]       = new cl_N[dimV];
    for(int _a=0;_a<=3;_a++){
      _c_th[_a][_tid]  = new cl_N[N0+1];
      _cf_th[_a][_tid] = new cl_N[N0+1];
    }
    _Qlower_th[_tid]  = new cl_N[4*lc];
    _Qtlower_th[_tid] = new cl_N[4*lc];
    for(int _ii=0;_ii<=3;_ii++)
      for(int _a=0;_a<=3;_a++)
        _Qup_th[_a][_ii][_tid] = new cl_N[lc];
  }

#pragma omp parallel for schedule(static) if(dimV>2)
  for(n=2;n<=dimV-1;n++){
    int _tid = omp_get_thread_num();

    /* ── helyi mutatók a pre-allokált tömbökre (stack, olcsó) ─────────────── */
    cl_N* V_th        = _V_th[_tid];
    cl_N* c_th[4], *cf_th[4];
    for(int _a=0;_a<=3;_a++){
      c_th[_a]  = _c_th[_a][_tid];
      cf_th[_a] = _cf_th[_a][_tid];
    }
    cl_N* Qlower_th  = _Qlower_th[_tid];
    cl_N* Qtlower_th = _Qtlower_th[_tid];
    cl_N* Qup_th[4][4];
    for(int _ii=0;_ii<=3;_ii++)
      for(int _a=0;_a<=3;_a++)
        Qup_th[_a][_ii] = _Qup_th[_a][_ii][_tid];

    /* ── V_th feltöltése és perturbálása ─────────────────────────────────── */
    for(long int jj=0;jj<=dimV-1;jj++) V_th[jj]=V[jj];
    V_th[n]+=PhiV[n]*h;

    cl_N Delta_th;
#ifdef CFULLCOPY
    for(int _a=0;_a<=3;_a++) for(long int _mt=0;_mt<=N0;_mt++) c_th[_a][_mt]=c[_a][_mt]; // [CFULLCOPY] 2026-12-01: the whole of c into the thread's copy; a guard for odd N0
#endif
    VtoCLRwl(V_th,&Delta_th,c_th,bare0,Nch,N0,i3index,i4index);

    /* c_th[a][0] és c_th[1][bare0+1] – VtoCLRwl nem írja, pótolni kell.
       Az n=1 soros iteráció Ca0funcLRwl-je állítja be c[a][0]-t;
       n>=2-nél ez változatlan, és minden szál ugyanazt az értéket olvassa. */
    for(int _a=0;_a<=3;_a++) c_th[_a][0]=c[_a][0];
    c_th[1][(long int)bare0[0]+1]=c[1][(long int)bare0[0]+1];

    for(int _a=0;_a<=3;_a++)
      for(long int _mt=0;_mt<=N0;_mt++)
        cf_th[_a][_mt]=m1m(_a+1+_mt)*c_th[3-_a][_mt];

    /* ── párhuzamos Q-számítás és Jacobi-oszlop kitöltése ────────────────── */
    QdoubleLRujicl(Qlower_th,Qtlower_th,A,Af,AA,BB,alfa,c_th,cf_th,SigmaSub,SigmaSup,PaT,PtaT,PujT,PfaT,PftaT,PfujT,t1,t2,t41,T3,T5,y1,y2,y31,Y32,S1n,s1,s31,S32,TuANIn,TuMiMaNI,g,N0,NQT,NQ,NIT,NI,lc,lambda0,niminmax,gvmin,gvmax,trnullmin,trnullmax,scT,precision,ifromPP,shT,s4,Qup_th);

    DEGlueconstfullwl(DEplus,cf_th,Qlower_th,Qtlower_th,Qup_th,shT,CT,CU,Nas,suA,lc,N0,g,s4,dimV,n);
  }

  /* ── pre-allokált tömbök felszabadítása ─────────────────────────────────── */
  for(int _tid=0;_tid<_nthreads;_tid++){
    delete[] _V_th[_tid];
    for(int _a=0;_a<=3;_a++){
      delete[] _c_th[_a][_tid];
      delete[] _cf_th[_a][_tid];
    }
    delete[] _Qlower_th[_tid];
    delete[] _Qtlower_th[_tid];
    for(int _ii=0;_ii<=3;_ii++)
      for(int _a=0;_a<=3;_a++)
        delete[] _Qup_th[_a][_ii][_tid];
  }
  delete[] _V_th;
  for(int _a=0;_a<=3;_a++){
    delete[] _c_th[_a];
    delete[] _cf_th[_a];
  }
  delete[] _Qlower_th;
  delete[] _Qtlower_th;
  for(int _ii=0;_ii<=3;_ii++)
    for(int _a=0;_a<=3;_a++)
      delete[] _Qup_th[_a][_ii];
}
#ifdef PROTO_TIMERS
PT_STOP(PT_COLPAR,pt_cpar); // [PROTO_TIMERS] 2026-12-01
#endif

#ifdef PROTO_TIMERS
PT_START(pt_diff); // [PROTO_TIMERS] 2026-12-01
#endif
for(j=0;j<=dimE-1;j++){
  for(k=0;k<=dimV-1;k++){  DEplus[j*dimV+k]-=E0[j];  DEplus[j*dimV+k]/=(h*PhiV[k]);
     }
}

for(j=0;j<=dimE-1;j++){ 
for(k=0;k<=dimV-1;k++){ scM1[j*(2*dimV)+k]=DEplus[j*(dimV)+k];
                      scM1[j*(2*dimV)+k+dimV]=II*DEplus[j*(dimV)+k];

}
}
#ifdef PROTO_TIMERS
PT_STOP(PT_DIFF,pt_diff); // [PROTO_TIMERS] 2026-12-01
#endif

#ifdef PROTO_TIMERS
PT_START(pt_neq); // [PROTO_TIMERS] 2026-12-01
#endif
for(j=0;j<=2*dimV-1;j++){ 
for(k=0;k<=2*dimV-1;k++){ scM2[j*(2*dimV)+k]=0;

    for(m=0;m<=dimE-1;m++) { scM2[j*(2*dimV)+k]+=realpart(scM1[m*(2*dimV)+j]*conjugate(scM1[m*(2*dimV)+k]));   }
    
}
}

for(j=0;j<=2*dimV-1;j++){ scV2[j]=0;
    
    for(k=0;k<=dimE-1;k++) { scV2[j]+=realpart(scM1[k*(2*dimV)+j]*conjugate(E0[k]));   }
    
    
}
#ifdef PROTO_TIMERS
PT_STOP(PT_NORMEQ,pt_neq); // [PROTO_TIMERS] 2026-12-01
#endif

#ifdef PROTO_TIMERS
PT_START(pt_sol); // [PROTO_TIMERS] 2026-12-01
#endif
linsolvepE(scM2,scV2,dc2,2*dimV);
#ifdef PROTO_TIMERS
PT_STOP(PT_SOLVE,pt_sol); // [PROTO_TIMERS] 2026-12-01
#endif

#ifdef PROTO_TIMERS
PT_START(pt_upd); // [PROTO_TIMERS] 2026-12-01
#endif
for(j=0;j<=dimV-1;j++){ dc[j]=dc2[j]+II*dc2[dimV+j];  }

for(j=0;j<=dimV-1;j++){      V[j]=V0[j]-dc[j]; }

  
 

VtoCLRwl(V,&Delta,c,bare0,Nch,N0,i3index,i4index); 

 

 

for(a=0;a<=3;a++){
  for(m=0;m<=N0;m++){
cf[a][m]=m1m(a+1+m)*c[3-a][m];
  }
  } 
  

Ca0funcLRwl(Delta,c,cf,Mt,Mhat0,Mhat,A,Af,AA,B,BB,alfa,g,precision,mt,bare0);

for(i=0;i<=3;i++){  
  
for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){ 
    TuMiMaNI[(k*4+a)*4+i]=expt(uA[k]+II*(NIT[i]+half),Mhat[i]-Mt[a]); 
    TuMiMaNIshift[(k*4+a)*4+i]=expt(uA[k]+II*(((int) NIT[i])-1+half),Mhat[i]-Mt[a]);
}
  }   

totalscTmakerLRi(i,AA,BB,alfa,NQT[i],scT[i]);

AlfatoTLRi(i,alfa,alfaais[i],T3[i],T5[i],Y32[i],S1n[i],S32[i],ip2n,m1p4k,lmaxT[i],LmaxT[i],NQT[i],precision);

}

nullTRvectorfunc(imin,A,alfa,beta,trnullmin);
nullTRvectorfunc(imax,A,alfa,beta,trnullmax);
#ifdef PROTO_TIMERS
PT_STOP(PT_UPDATE,pt_upd); // [PROTO_TIMERS] 2026-12-01
#endif

deltaPv=new cl_N[4*lc];
deltaPtv=new cl_N[4*lc];

#ifdef PROTO_TIMERS
PT_START(pt_rq); // [PROTO_TIMERS] 2026-12-01
#endif
QdoubleLRujicmcl(Qlower,Qtlower,A,Af,AA,BB,alfa,c,cf,SigmaSub,SigmaSup,PaT,PtaT,PujT,PfaT,PftaT,PfujT,t1,t2,t41,T3,T5,y1,y2,y31,Y32,S1n,s1,s31,S32,TuANIn,TuMiMaNI,g,N0,NQT,NQ,NIT,NI,lc,lambda0,niminmax,gvmin,gvmax,trnullmin,trnullmax,scT,precision,TuANInshift,TuMiMaNIshift,Qalfadev,ifromPP,shT,s4,Qup);   
#ifdef PROTO_TIMERS
PT_STOP(PT_RESQ,pt_rq); // [PROTO_TIMERS] 2026-12-01
#endif
  
  
Qalfadevout[(it[0]+1)*2+0]=realpart(Qalfadev[0]);

  

  

  

#ifdef PROTO_TIMERS
PT_START(pt_rg); // [PROTO_TIMERS] 2026-12-01
#endif
Glueconstfullwlcm(E,cf,Qlower,Qtlower,Qup,shT,CT,CU,Nas,suA,lc,N0,g,s4,Qalfadev,deltaPv,deltaPtv);  
#ifdef PROTO_TIMERS
PT_STOP(PT_RESG,pt_rg); // [PROTO_TIMERS] 2026-12-01
#endif

Qalfadevout[(it[0]+1)*2+1]=realpart(Qalfadev[1]);
  

  

QtoEtypeIIcmgen(-1L,Ev,deltaPv,deltaPtv,CT,CU,Nas,suA,lc,g);

delete [] deltaPv;
delete [] deltaPtv;

DDelta=abs(realpart(Delta)-Deltainf);

for(j=0;j<=dimE-1;j++){ E0[j]=E[j]; }
  

  for(j=0;j<=dimV-1;j++){ V0[j]=V[j]; } 
    

    Enormainf=realpart(norma2(E0,dimE));
    

    Deltainf=realpart(Delta);
    
    
    Evnorma=realpart(norma2(Ev,4));
    
    
   
 //cout<<"it[0]="<<it[0]<<endl<<endl;   
 
//cout<<endl<<"Delta ="<<Delta<<endl<<endl; 

//cout<<endl<<"DDelta ="<<DDelta<<endl<<endl; 

//cout<<endl<<"norma="<<Enormainf<<endl<<endl;       
    
//cout<<endl<<"Evnorma="<<Evnorma<<endl<<endl;   
 

    

    

#ifdef TRACE
{ cl_R trs; long int trj; // TRACE 2026-11-22: fresh locals only; stderr only (stdout carries the record)
#ifdef ROWSCALE
  trs=0; for(trj=0;trj<=dimE-1;trj++){ trs+=realpart(E0[trj]*rsc[trj]*conjugate(E0[trj]*rsc[trj])); } // TRACE 2026-11-22: unscaled sum |E|^2 rebuilt from the scaled E0 and the frozen rsc
#else
  trs=Enormainf; // TRACE 2026-11-22: E0 is unscaled here
#endif
  cerr<<"TRACE it="<<(it[0]+1)<<" sumE2_unscaled="<<trs<<" Delta="<<(cl_float((cl_I) twobareDelta,precision)/two+realpart(Delta))<<" gamma="<<realpart(Delta)<<" lambda="; // TRACE 2026-11-22: Delta = full Re Delta, gamma = Re of the engine variable Delta (Delta - Delta0)
#ifdef BACKTRACK
  if(btib==0){ cerr<<"1"; }else{ cerr<<"1/"<<(1L<<(btib<=3 ? btib : 3)); } // TRACE 2026-11-22: the lambda of the kept trial (btib = 4 after no break = the lambda = 1/8 trial)
#else
  cerr<<"1"; // TRACE 2026-11-22
#endif
  cerr<<endl; } // TRACE 2026-11-22
#endif
#ifdef PROTO_TIMERS
{ double pt_d=proto_now()-pt_step0; if(pt_nsteps<1024){ pt_stepv[pt_nsteps]=pt_d; } pt_nsteps++; } // [PROTO_TIMERS] 2026-12-01
#endif
it[0]+=1L;}

if(it[0]==maxiter[0]){ errorcode[0]=1; }

if(it[0]==maxiter[0] && (!( Enormainf<ssfmax && DDelta<expt(cl_float(10,precision),(-1)*precDelta) )) ){ errorcode[0]=1; }

stringstream strm; 

strm<<"{"<<errorcode[0]<<","<<realpart(g)<<"+I*"<<imagpart(g)<<",";

strm<<"{{"<<twobareDelta<<","<<S0<<","<<R1<<","<<R2<<","<<s4<<","<<"},{"<<multiplicity<<","<<multiplicitynew<<"}},";

strm<<realpart(Delta)<<"+I*"<<imagpart(Delta)<<",{";

strm<<realpart(c[0][0])<<"+I*"<<imagpart(c[0][0]);

for(n=1;n<=N0;n++){ strm<<","<<realpart(c[0][n])<<"+I*"<<imagpart(c[0][n]);     }

  
  strm<<"},{";
  

strm<<realpart(c[1][0])<<"+I*"<<imagpart(c[1][0]);

for(n=1;n<=N0;n++){ strm<<","<<realpart(c[1][n])<<"+I*"<<imagpart(c[1][n]);     }

  
  strm<<"},{"; 
  

strm<<realpart(c[2][0])<<"+I*"<<imagpart(c[2][0]);

for(n=1;n<=N0;n++){ strm<<","<<realpart(c[2][n])<<"+I*"<<imagpart(c[2][n]);     }
  
  strm<<"},{";  
  

strm<<realpart(c[3][0])<<"+I*"<<imagpart(c[3][0]);

for(n=1;n<=N0;n++){ strm<<","<<realpart(c[3][n])<<"+I*"<<imagpart(c[3][n]);     }

  strm<<"},{";  
    
  
   

strm<<it[0]<<","<<realpart(Enormainf)<<","<<realpart(DDelta)<<","<<N0<<","<<NCb<<","<<NIcutoff<<","<<lc<<","<<DH<<","<<pontossag<<","
<<precDelta<<","<<precssf<<","<<maxiter[0]<<","<<Evnorma<<"},{";

strm<<Qalfadevout[0*2+0];

for(i=1;i<=(it[0]+1)-1;i++){ 
  strm<<","<<Qalfadevout[i*2+0]; }

strm<<"},{";

strm<<Qalfadevout[0*2+1];

for(i=1;i<=(it[0]+1)-1;i++){ strm<<","<<Qalfadevout[i*2+1]; }

strm<<"}}";   

string textout;

textout=strm.str(); 

long int strlen=textout.length();

for(i=0;i<=strlen;i++){
 if(textout[i]=='L'){    if(i>=3 && textout[i-1]=='0' && textout[i-2]=='.' && textout[i-3]=='0' ){ textout.replace(i,1,"0"); strlen=textout.length(); }  else{ textout.replace(i,1,"*10^"); strlen=textout.length();} } 
}

cout<<textout;

delete [] errorcode; 
 
delete [] Ev;

delete [] Qalfadev;
delete [] Qalfadevout; 

for(a=0;a<=3;a++){ delete [] c[a];                  
		   delete [] SigmaSub[a];
}

delete [] m2ij;
delete [] ip2n;
delete [] m4k;
delete [] m1p4k;

delete [] t41;
delete [] t2;
delete [] t1;
delete [] y1;
delete [] y2;
delete [] y31;
delete [] s1;
delete [] s31;

for(i=0;i<=3;i++){
delete [] alfaais[i];
delete [] T5[i];
delete [] T3[i];
delete [] Y32[i];
delete [] S1n[i];
delete [] S32[i];  }

delete [] TXm;
delete [] TXmi;

delete [] PaT;
delete [] PtaT;

delete [] PujT;
delete [] PfujT;

delete [] PfaT;
delete [] PftaT;

delete [] TuMiMaNI;
delete [] TuMiMaNIshift;

delete [] Qlower;

delete [] Qtlower;

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){  delete [] Qup[a][i];
 }
}

delete [] V;
delete [] V0;

delete [] E;
delete [] E0;

delete [] PhiV;

delete [] DEplus;

delete [] gvmin;
delete [] gvmax;

for(i=0;i<=3;i++){ delete [] TuANIn[i]; delete [] TuANInshift[i]; }

delete [] niminmax;

delete [] NIT;

delete [] CU;
delete [] CT;
delete [] suA;

delete [] Xrealauxhalf;

delete [] i3index;
delete [] i4index;
delete [] ifromPP;

for(a=0;a<=3;a++){ delete [] cf[a];                  
		   delete [] SigmaSup[a];
                   delete [] scalef[a];		   
}

delete [] shT; 

  
  delete [] maxiter;
  for(int _fi=0;_fi<=3;_fi++){ delete [] scT[_fi]; }
  delete [] dc;
  delete [] it;
  delete [] scM1;
  delete [] scM2;
  delete [] scV2;
  delete [] dc2;
#ifdef PROTO_TIMERS
PT_STOP(PT_TOTAL,pt_main0); // [PROTO_TIMERS] 2026-12-01
{ const char * pt_name[PT_NSEC]={"total_main","setup_excl_residual_2_segments","residual_QdoubleLRujicmcl","residual_Glueconstfullwlcm",
    "columns_0_1_serial","columns_ge2_parallel_block","DEplus_differencing_scM1","normal_equations_scM2_scV2","solve_linsolvepE_2dimV",
    "update_V_c_Delta_tables"}; // [PROTO_TIMERS] 2026-12-01
  int pt_f4=0, pt_f5=0, pt_nc=0; // [PROTO_TIMERS] 2026-12-01
#ifdef OPT_F4
  pt_f4=1;
#endif
#ifdef OPT_F5
  pt_f5=1;
#endif
#ifdef NEG_CONTROL
  pt_nc=1;
#endif
  fprintf(stderr,"PROTO_TIMERS begin (wall seconds, calls; master thread) OPT_F4=%d OPT_F5=%d NEG_CONTROL=%d omp_max_threads=%d\n",pt_f4,pt_f5,pt_nc,omp_get_max_threads());
  for(int pt_s=0;pt_s<PT_NSEC;pt_s++){ fprintf(stderr,"PT %-38s %14.6f %8ld\n",pt_name[pt_s],pt_t[pt_s],pt_n[pt_s]); }
  { const char * pt_rname[PT_RNSEC]={"residual_sub_F2miLR_calls","residual_sub_F1psiLR_F1ptliLR","residual_sub_Puj_Pfuj_build",
      "residual_sub_pull_down_Q_Q2","residual_sub_function_total"}; // [PROTO_TIMERS] 2026-12-01
    double pt_rrest=pt_res_t[PT_R_TOTAL]-pt_res_t[PT_R_F2]-pt_res_t[PT_R_F1]-pt_res_t[PT_R_PUJ]-pt_res_t[PT_R_PULL]; // [PROTO_TIMERS] 2026-12-01
    for(int pt_s=0;pt_s<PT_RNSEC;pt_s++){ fprintf(stderr,"PT %-38s %14.6f %8ld\n",pt_rname[pt_s],pt_res_t[pt_s],pt_res_n[pt_s]); }
    fprintf(stderr,"PT %-38s %14.6f %8ld\n","residual_sub_rest_total_minus_four",pt_rrest,pt_res_n[PT_R_TOTAL]); } // [PROTO_TIMERS] 2026-12-01
  for(long pt_s=0;pt_s<pt_nsteps && pt_s<1024;pt_s++){ fprintf(stderr,"PT_STEP %ld %14.6f\n",pt_s+1,pt_stepv[pt_s]); }
  fprintf(stderr,"PROTO_TIMERS end\n"); } // [PROTO_TIMERS] 2026-12-01
#endif
return 0;
}

