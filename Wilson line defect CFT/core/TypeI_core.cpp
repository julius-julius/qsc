// Date: 2026-12-23
// TypeI_core.cpp
// Numerical Quantum Spectral Curve solver for the Type I states of the supersymmetric
// Wilson line defect CFT in planar N = 4 super-Yang-Mills theory.
//
// Paper: A. Hegedus, J. Julius, N. S. Sokolova,
//   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
//   arXiv:2612.37661.
// See README.md for installation and use.
//
// Compile (<CLN> = the install prefix of the modified CLN 1.3.7 of core/cln; jemalloc optional):
//   g++ -std=c++11 -fopenmp -O3 <switches> -I<CLN>/include -L<CLN>/lib -Wl,-rpath,<CLN>/lib
//       -o TypeI_exec.out TypeI_core.cpp -lcln -lgmp [-ljemalloc]
//
// Compile switches used for the published data:
//   -DOPT_F4 -DOPT_F5 -DOPT_F6
//              the serial rewrites F4, F5, F6: F4 caches the bracket (S1s+S2s+S3s) and S3spart
//              in F2m2LRi; F5 forms the a-independent sum over b0 of the pull-down loop of
//              QconstructorUJ2LRi once per (k,i,n); F6 builds the base arrays ksub, Puj, P, Pt
//              once per Newton step and re-sums only the perturbed component in a column
//              n >= 2.  Each keeps the parent's operands in the parent's order, so that every
//              number is meant to be bit-identical to the parent's.  Used in every build of
//              this file that made published data.
//   -DAMPX0    the gluing amplitude solved from the x^0 equation of row 2 in place of the
//              mean of the four pointwise estimates, in both Q-constructors; if Ev1[1] = 0 the
//              call ends with errorcode 1.  Used for 9 of the 146 Type I states; the other
//              states use the mean.
// Diagnostic switches, not used for the data: NEG_CONTROL (requires OPT_F4), PROTO_TIMERS,
//   STRACE and LUTRACE (a trace file named by the environment variable ESTART_TRACE_FILE),
//   PKGSET.
// Parts of the published data were computed with earlier serial versions of this program.
// In the comments below, "the parent" is the code compiled without OPT_F4, OPT_F5, OPT_F6.
/* libraries to be included */ 
#include <stdio.h>  
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <algorithm>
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
#include <omp.h>   /* OpenMP - parallelised derivative-matrix column loop */
#ifdef STRACE
/* Date: 2026-11-28.  STRACE and LUTRACE are print-only: they copy values of the central evaluations (the two
   QconstructorUJ2LRicm calls of main) to the side file named by the environment variable ESTART_TRACE_FILE and change
   nothing the engine computes.  ESTART_ANY is defined here when either flag is set; it is never passed with -D. */
#ifndef ESTART_ANY
#define ESTART_ANY 1
#endif
#endif
#ifdef LUTRACE
/* Date: 2026-11-28.  LUTRACE: see the STRACE comment above. */
#ifndef ESTART_ANY
#define ESTART_ANY 1
#endif
#endif
#ifdef ESTART_ANY
#include <time.h>    /* ESTART_ANY (2026-11-28): time, localtime_r, strftime for the side file's header line */
#include <unistd.h>  /* ESTART_ANY (2026-11-28): getpid for the side file's header line */
#include <vector>
#endif
#ifdef AMPX0
/* AMPX0 (Date: 2026-11-28): the gluing amplitude solved from row 2's x^0 equation in place of the mean
   of the four pointwise estimates, in both Q-constructors. */
#include <atomic>
#endif
#ifdef PROTO_TIMERS
#include <chrono>   /* PROTO_TIMERS (2026-11-22): section timers, STDERR only */
#endif
#if defined(NEG_CONTROL) && !defined(OPT_F4)
#error "NEG_CONTROL requires OPT_F4"
#endif

using namespace std;
using namespace cln;
#ifdef ESTART_ANY
/* ESTART_ANY (Date: 2026-11-28): the side file and what STRACE and LUTRACE share.
   The side file is the path in the environment variable ESTART_TRACE_FILE, read once in main before the start's
   central evaluation; each write opens it in append mode, writes one line (a JSON object) and closes it.  If the
   variable is unset or empty nothing is collected and nothing is written; if the file cannot be opened the line is
   dropped.  Nothing goes to stdout or stderr.  Values are collected only while estart_central is 1 -- set by main
   around the two QconstructorUJ2LRicm calls, the central evaluations of the start and of each Newton step -- and never
   inside an OpenMP parallel region.  Every traced value is read from the engine's variables or recomputed from them into
   block-local variables; no variable of the engine is written. */
static int estart_on = 0;              /* 1 iff ESTART_TRACE_FILE is set and non-empty */
static std::string estart_path;        /* the side file */
static int estart_central = 0;         /* 1 only around the central QconstructorUJ2LRicm calls of main */
static long int estart_cm_calls = 0;   /* central QconstructorUJ2LRicm calls completed while estart_on */
static long int estart_pid = 0;
static inline int estart_ok(){ return (estart_on && estart_central && !omp_in_parallel()) ? 1 : 0; }
static std::string estart_s(const cl_R & x){ std::ostringstream o; o<<x; return o.str(); }
static std::string estart_c(const cl_N & z){ return "[\"" + estart_s(realpart(z)) + "\", \"" + estart_s(imagpart(z)) + "\"]"; }
static std::string estart_q(const char * t){
  std::string r="\"";
  for(const char * p=t; p && *p; p++){ if(*p=='"' || *p=='\\'){ r+='\\'; r+=*p; }else if((unsigned char)(*p)<32){ r+=' '; }else{ r+=*p; } }
  r+="\""; return r;
}
static void estart_write(const std::string & line){
  if(!estart_on || omp_in_parallel()){ return; }
  std::ofstream eo(estart_path.c_str(), std::ios::out | std::ios::app);
  if(eo){ eo<<line<<"\n"; eo.close(); }
}
#endif
#ifdef STRACE
/* STRACE storage (2026-11-28): alfaQ of the central evaluation and the four means it averages, filled at the end of
   alfaQ's computation in QconstructorUJ2LRicm, written and emptied by estart_iter */
static std::vector<cl_N> estart_alfa;              /* [0] alfaQ as computed, [1] (sum of the four means)/4 */
static std::vector<cl_N> estart_mean;              /* the four means, each with the sign with which it enters alfaQ */
static std::vector<cl_R> estart_minmod, estart_maxmod;   /* smallest / largest modulus of the pointwise estimates */
static std::vector<long int> estart_mink, estart_maxk;   /* the sampling index k where each is reached */
static long int estart_count = 0;                  /* the number of k in alfaQ's average */
#endif
#ifdef LUTRACE
/* LUTRACE storage (2026-11-28): per 4x4 level solve of the large-u recursion of the central evaluation, the column i,
   the level m and the smallest and largest pivot; written and emptied by estart_iter */
static std::vector<long int> estart_lu_i, estart_lu_m;
static std::vector<cl_R> estart_lu_min, estart_lu_max;
#endif
#ifdef ESTART_ANY
/* ESTART_ANY (2026-11-28): the lines of one iteration, called by main once the iteration's E0, Enormainf and Delta are
   final: "iter" (either flag); under STRACE "slots" and "alfa"; under LUTRACE "lu".  The stores are emptied after.
   Iteration 0 is the start; iteration k the state after the k-th Newton update (the record's E_norm2 is that of
   iteration = the record's "iterations"). */
static void estart_iter(long int eit, cl_N * eE, long int edimE, long int eN0, long int * eNch, long int * ebare0,
                        const cl_R & eEnorm, const cl_N & eDelta, const cl_R * edD, const cl_R & eEv, cl_N * eQdev){
  if(!estart_on || omp_in_parallel()){ return; }
  std::ostringstream ei;
  ei<<"{\"kind\": \"iter\", \"pid\": "<<estart_pid<<", \"it\": "<<eit<<", \"cm_calls\": "<<estart_cm_calls;
  ei<<", \"E_norm2\": \""<<estart_s(eEnorm)<<"\", \"Delta\": "<<estart_c(eDelta)<<", \"dDelta\": ";
  if(edD){ ei<<"\""<<estart_s(*edD)<<"\""; }else{ ei<<"null"; }
  ei<<", \"Ev_norm2\": \""<<estart_s(eEv)<<"\", \"dev_shift\": \""<<estart_s(realpart(eQdev[0]))<<"\", \"dev_glue\": \""<<estart_s(realpart(eQdev[1]))<<"\", \"dimE\": "<<edimE;
#ifdef STRACE
  /* the slots of E in QtoEtypeIInewton's order: row 1, n = 0..N0 -> E[n]; row 2, n = 1..N0 -> E[N0+n]; row 3, n = 1..N0
     without n = 1+R2 -> E[2N0+n-k]; row 4, n = 1..N0 without n = 2+R1+R2 -> E[2N0+Nch[2]+n-k] (k = slots skipped so far) */
  std::vector<long int> esi, esa, esn;
#ifdef PKGSET
  int epk=(2+ebare0[1]+ebare0[2]<=eN0) ? 1 : 0;   /* PKGSET (2026-11-28): the package's map, as QtoEtypeIInewton's PKGSET block writes E */
#else
  int epk=0;
#endif
  for(long int ea=0;ea<=3;ea++){
    long int ek=0;
    for(long int en=(ea==0?0:1);en<=eN0;en++){
      long int eidx;
      if(epk){ if(ea==0){ if(en==0 || en==2){ continue; } eidx=(en==1) ? 0 : (en-2); }else{ eidx=ea*eN0-2+en; } }
      else if(ea==0){ eidx=en; }
      else if(ea==1){ eidx=eN0+en; }
      else if(ea==2){ if(en==(1+ebare0[2])){ ek++; continue; } eidx=2*eN0+en-ek; }
      else{ if(en==(2+ebare0[1]+ebare0[2])){ ek++; continue; } eidx=2*eN0+eNch[2]+en-ek; }
      esi.push_back(eidx); esa.push_back(ea+1); esn.push_back(en);
    }
  }
  long int ens=(long int) esi.size();
  std::vector<cl_R> em2;   /* |E_slot|^2 as norma2 forms it: realpart(E*conjugate(E)) */
  for(long int ep=0;ep<ens;ep++){
    if(esi[ep]>=0 && esi[ep]<edimE){ em2.push_back(realpart(eE[esi[ep]]*conjugate(eE[esi[ep]]))); }else{ em2.push_back(cl_R(0)); }
  }
  long int etop[3]; etop[0]=-1; etop[1]=-1; etop[2]=-1;
  for(int et=0;et<3;et++){
    long int ebest=-1;
    for(long int ep=0;ep<ens;ep++){
      if(ep==etop[0] || ep==etop[1] || ep==etop[2]){ continue; }
      if(ebest<0 || em2[ep]>em2[ebest]){ ebest=ep; }
    }
    etop[et]=ebest;
  }
  int enz=zerop(eEnorm) ? 0 : 1;   /* a share is printed only when Sum|E|^2 is not zero */
  ei<<", \"nslots\": "<<ens<<", \"top\": [";
  bool efirst=true;
  for(int et=0;et<3;et++){
    long int ep=etop[et];
    if(ep<0){ continue; }
    ei<<(efirst?"":", ")<<"{\"i\": "<<esi[ep]<<", \"a\": "<<esa[ep]<<", \"n\": "<<esn[ep]<<", \"abs2\": \""<<estart_s(em2[ep])<<"\", \"share\": ";
    if(enz){ ei<<"\""<<estart_s(em2[ep]/eEnorm)<<"\""; }else{ ei<<"null"; }
    ei<<"}"; efirst=false;
  }
  ei<<"], \"row1n0\": ";
  if(ens>0 && esa[0]==1 && esn[0]==0){
    ei<<"{\"i\": "<<esi[0]<<", \"a\": 1, \"n\": 0, \"abs2\": \""<<estart_s(em2[0])<<"\", \"share\": ";
    if(enz){ ei<<"\""<<estart_s(em2[0]/eEnorm)<<"\""; }else{ ei<<"null"; }
    ei<<"}";
  }else{ ei<<"null"; }
#endif
  ei<<"}";
  estart_write(ei.str());
#ifdef STRACE
  {
    std::ostringstream es;
    es<<"{\"kind\": \"slots\", \"pid\": "<<estart_pid<<", \"it\": "<<eit<<", \"slots\": [";
    for(long int ep=0;ep<ens;ep++){
      es<<(ep==0?"":", ")<<"["<<esi[ep]<<", "<<esa[ep]<<", "<<esn[ep]<<", ";
      if(esi[ep]>=0 && esi[ep]<edimE){ es<<estart_c(eE[esi[ep]]); }else{ es<<"null"; }
      es<<"]";
    }
    es<<"]}";
    estart_write(es.str());
  }
  {
    std::ostringstream eq;
    eq<<"{\"kind\": \"alfa\", \"pid\": "<<estart_pid<<", \"it\": "<<eit;
    if(estart_alfa.size()==2 && estart_mean.size()==4 && estart_minmod.size()==4){
      const char * enm[4]={"Q3Q1_on_Q","Q3Q1_on_Qt","Q4Q2_on_Q","Q4Q2_on_Qt"};
      eq<<", \"alfaQ\": "<<estart_c(estart_alfa[0])<<", \"alfaQ_from_means\": "<<estart_c(estart_alfa[1])<<", \"count\": "<<estart_count<<", \"means\": [";
      for(int ej=0;ej<4;ej++){
        eq<<(ej==0?"":", ")<<"{\"name\": \""<<enm[ej]<<"\", \"mean\": "<<estart_c(estart_mean[ej])<<", \"min_mod\": \""<<estart_s(estart_minmod[ej])<<"\", \"min_k\": "<<estart_mink[ej]<<", \"max_mod\": \""<<estart_s(estart_maxmod[ej])<<"\", \"max_k\": "<<estart_maxk[ej]<<"}";
      }
      eq<<"]";
    }else if(estart_alfa.size()>=1){
      eq<<", \"alfaQ\": "<<estart_c(estart_alfa[0])<<", \"count\": "<<estart_count<<", \"means\": null";
    }else{
      eq<<", \"alfaQ\": null, \"means\": null";
    }
    eq<<"}";
    estart_write(eq.str());
    estart_alfa.clear(); estart_mean.clear(); estart_minmod.clear(); estart_maxmod.clear(); estart_mink.clear(); estart_maxk.clear(); estart_count=0;
  }
#endif
#ifdef LUTRACE
  {
    std::ostringstream el;
    el<<"{\"kind\": \"lu\", \"pid\": "<<estart_pid<<", \"it\": "<<eit<<", \"levels\": [";
    for(size_t eq=0;eq<estart_lu_i.size();eq++){
      el<<(eq==0?"":", ")<<"["<<estart_lu_i[eq]<<", "<<estart_lu_m[eq]<<", \""<<estart_s(estart_lu_min[eq])<<"\", \""<<estart_s(estart_lu_max[eq])<<"\"]";
    }
    el<<"]}";
    estart_write(el.str());
    estart_lu_i.clear(); estart_lu_m.clear(); estart_lu_min.clear(); estart_lu_max.clear();
  }
#endif
}
#endif
#ifdef AMPX0
/* AMPX0 (2026-11-28): the transform's tables for the two constructors -- set once in main after suA is filled, only
   read afterwards, also inside the OpenMP Jacobian -- and the fail-closed flag, set when Ev1[1] = 0 in any evaluation. */
static cl_N * ampx0_CT = NULL;
static cl_N * ampx0_CU = NULL;
static int (*ampx0_Nas)[2] = NULL;
static cl_N * ampx0_suA = NULL;
static std::atomic<int> ampx0_failed(0);
#ifdef STRACE
/* AMPX0 under STRACE: the two amplitudes of the central evaluation (filled in QconstructorUJ2LRicm, written by main) */
static std::vector<cl_N> ampx0_tr;   /* [0] alfaQ by the engine's rule (the mean), [1] AMPX0's alpha, [2] Ev0[1], [3] Ev1[1], [4] c[1][0] */
static int ampx0_tr_fail = 0;
static void estart_ampx0_line(long int eit){
  if(!estart_on || omp_in_parallel()){ return; }
  std::ostringstream ex;
  ex<<"{\"kind\": \"ampx0\", \"pid\": "<<estart_pid<<", \"it\": "<<eit;
  if(ampx0_tr.size()==5){
    cl_R exm=abs(ampx0_tr[0]);
    ex<<", \"alfa_engine\": "<<estart_c(ampx0_tr[0])<<", \"alfa_ampx0\": "<<estart_c(ampx0_tr[1])<<", \"rel_diff\": ";
    if(!zerop(exm)){ ex<<"\""<<estart_s(abs(ampx0_tr[1]-ampx0_tr[0])/exm)<<"\""; }else{ ex<<"null"; }
    ex<<", \"Ev0_1\": "<<estart_c(ampx0_tr[2])<<", \"Ev1_1\": "<<estart_c(ampx0_tr[3])<<", \"c10\": "<<estart_c(ampx0_tr[4])<<", \"failed\": "<<ampx0_tr_fail;
  }else{ ex<<", \"alfa_engine\": null"; }
  ex<<", \"failed_any\": "<<ampx0_failed.load()<<"}";
  estart_write(ex.str());
  ampx0_tr.clear(); ampx0_tr_fail=0;
}
#endif
#endif
#ifdef PKGSET
/* PKGSET (Date: 2026-11-28): the equation set of the Mathematica package ("the package" below):
   row 1's n = 0 and n = 2 out, the gauge-slot equations of row 3 (n = 1+R2) and row 4 (n = 2+R1+R2) in; 4N0-1 equations,
   square iff 2+R1+R2 <= N0; otherwise the call is refused (the engine's map kept, no Newton step, errorcode 1). */
static inline cl_N pkgset_val(cl_N * pcS, cl_N * pcA, int pNas[4][2], long int pa, long int pn){
  /* the value QtoEtypeIInewton / QtoDEtypeIInewton writes for row pa, coefficient pn: the engine's own expression */
  if(2*pn>=pNas[pa][0]){ return pcS[(-pNas[pa][0]+2*pn)*4+pa]+pcA[(-pNas[pa][0]+2*pn)*4+pa]; }
  return pcS[(pNas[pa][0]-2*pn)*4+pa]-pcA[(pNas[pa][0]-2*pn)*4+pa];
}
#ifdef STRACE
/* PKGSET under STRACE: the residuals of the equations PKGSET takes out (row 1 n = 0, n = 2), of row 3's n = 0 (a
   monitor) and of the two gauge equations it adds, from the central evaluation's QtoEtypeIInewton (filled there,
   written by main) */
static std::vector<cl_N> pkgset_tr;   /* [0] row 1 n=0, [1] row 1 n=2, [2] row 3 n=0, [3] row 3 n=1+R2, [4] row 4 n=2+R1+R2 */
static void estart_pkg_line(long int eit, long int eN0, long int * ebare0){
  if(!estart_on || omp_in_parallel()){ return; }
  std::ostringstream ep;
  ep<<"{\"kind\": \"pkgset\", \"pid\": "<<estart_pid<<", \"it\": "<<eit<<", \"refused\": "<<((2+ebare0[1]+ebare0[2]>eN0)?1:0);
  if(pkgset_tr.size()==5){
    ep<<", \"out\": [{\"a\": 1, \"n\": 0, \"E\": "<<estart_c(pkgset_tr[0])<<"}, {\"a\": 1, \"n\": 2, \"E\": "<<estart_c(pkgset_tr[1])<<"}]";
    ep<<", \"monitor\": [{\"a\": 3, \"n\": 0, \"E\": "<<estart_c(pkgset_tr[2])<<"}]";
    ep<<", \"in\": [{\"a\": 3, \"n\": "<<(1+ebare0[2])<<", \"E\": "<<estart_c(pkgset_tr[3])<<"}, {\"a\": 4, \"n\": "<<(2+ebare0[1]+ebare0[2])<<", \"E\": "<<estart_c(pkgset_tr[4])<<"}]";
  }else{ ep<<", \"out\": null, \"monitor\": null, \"in\": null"; }
  ep<<"}";
  estart_write(ep.str());
  pkgset_tr.clear();
}
#endif
#endif

/* PROTO_TIMERS (2026-11-22): section timers.  Accumulated (omp atomic) over every call, printed once to STDERR. */
#ifdef PROTO_TIMERS
enum proto_sec { PT_TOTAL, PT_SETUP, PT_STEP, PT_COL01, PT_F6BASE, PT_COLGE2, PT_DIFF, PT_LINSOLVE, PT_RESID, PT_OUTPUT,
                 PT_QCON, PT_KSUBQ, PT_BREC, PT_F2M, PT_F1PS, PT_QLARGE, PT_PUJ, PT_PULL, PT_PPT, PT_QLOW, PT_QTODE, PT_NSEC };
static const char * proto_sec_name[PT_NSEC] = {
  "total_main", "setup_before_newton_loop", "newton_steps_all", "columns_0_1_serial", "F6_base_build",
  "columns_ge2_loop", "DEplus_differencing", "linsolvepE_DEplus", "residual_after_update", "output_and_free",
  "QconstructorUJ2LRi_total", "ksub_kanfunc2_and_q", "b_recursion_total", "F2m2LRi", "F1ps2LRi",
  "large_u_Qai", "Puj_build", "pull_down_loop", "P_Pt", "Qi_Qti_alfaQ_deltaP", "QtoDEtypeIInewton" };
static double proto_t[PT_NSEC];
static long proto_n[PT_NSEC];
static double proto_step_t[1024];
static long proto_nsteps = 0;
static inline double proto_now(){ return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
#define PT_START(v) double v = proto_now()
#define PT_STOP(sec,v) do{ double _pt_d = proto_now()-(v); _Pragma("omp atomic") proto_t[sec]+=_pt_d; _Pragma("omp atomic") proto_n[sec]+=1; }while(0)
#define PT_STEPREC(v) do{ double _pt_d = proto_now()-(v); if(proto_nsteps<1024){ proto_step_t[proto_nsteps]=_pt_d; } proto_nsteps++; }while(0)
static void proto_print_timers(){
  fprintf(stderr,"PROTO_TIMERS begin (seconds, calls)\n");
  for(int s=0;s<PT_NSEC;s++){ fprintf(stderr,"PT %-28s %14.6f %10ld\n",proto_sec_name[s],proto_t[s],proto_n[s]); }
  for(long s=0;s<proto_nsteps && s<1024;s++){ fprintf(stderr,"PT_STEP %ld %14.6f\n",s+1,proto_step_t[s]); }
  fprintf(stderr,"PROTO_TIMERS end\n");
}
#else
#define PT_START(v) do{}while(0)
#define PT_STOP(sec,v) do{}while(0)
#define PT_STEPREC(v) do{}while(0)
#endif





/* Definition of necessary functions */

/* funtion to solve the complex linear problem  a.x=b of dimension n */

void linsolvepE(cl_N * a,cl_N * b,cl_N x[],long int n)//decomposition with pivoting, then solving the equation
{
	long int d=1;
  	for(long int k=0;k<n-1;k++)
  	{
   		cl_N am = a[k*n+k]; //pivoting
	 	long int xm=k;
	 	for(long int i=k;i<n;i++)
	 	{
	   		if(abs(am)<abs(a[i*n+k]))
	  		{
	     		am=a[i*n+k];
	     		xm=i;
	   			cl_N c;
				for (long int i=0;i<n;i++)//switching lines
				{
					c=a[xm*n+i];
					a[xm*n+i]=a[k*n+i];
					a[k*n+i]=c;
	 			}
	 			c=b[xm];
	 			b[xm]=b[k];
	 			b[k]=c;
	   			d=-d;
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
	//inverting matrix
	cl_N y[n]; 
  	y[0]=b[0];
 	for(long int k=1;k<n;k++) //solving Ly=b
 	{
   		y[k]=b[k];
   		for(long int j=0;j<=k-1;j++)
   		{
     		y[k]-=a[k*n+j]*y[j];
   		}
   	}
   	x[n-1]=y[n-1]/a[(n-1)*n+n-1]; //solving Ux=y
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


/* funtion to solve the real linear problem  a.x=b of dimension n */

void linsolvepER(cl_R * a,cl_R * b,cl_R x[],long int n)//decomposition with pivoting, then solving the equation
{
	long int d=1;
  	for(long int k=0;k<n-1;k++)
  	{
   		cl_R am = a[k*n+k]; //pivoting
	 	long int xm=k;
	 	for(long int i=k;i<n;i++)
	 	{
	   		if(abs(am)<abs(a[i*n+k]))
	  		{
	     		am=a[i*n+k];
	     		xm=i;
	   			cl_R c;
				for (long int i=0;i<n;i++)//switching lines
				{
					c=a[xm*n+i];
					a[xm*n+i]=a[k*n+i];
					a[k*n+i]=c;
	 			}
	 			c=b[xm];
	 			b[xm]=b[k];
	 			b[k]=c;
	   			d=-d;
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
	//inverting matrix
	cl_R y[n]; 
  	y[0]=b[0];
 	for(long int k=1;k<n;k++) //solving Ly=b
 	{
   		y[k]=b[k];
   		for(long int j=0;j<=k-1;j++)
   		{
     		y[k]-=a[k*n+j]*y[j];
   		}
   	}
   	x[n-1]=y[n-1]/a[(n-1)*n+n-1]; //solving Ux=y
   	for(long int k=n-2;k>=0;k--)
 	{
     	x[k]=0;
     	for(long int j=k+1;j<n;j++)
     	{
			x[k]-=a[k*n+j]*x[j];
     	}
     	x[k]=(y[k]+x[k])/a[k*n+k];
   }
}





/* Real Binomial[z,n], with WorkingPrecision=prec and n=integer */
cl_R binomial(cl_R z,long int n,float_format_t prec){
cl_R z1;
cl_R zm=-z;
long int i;
long int n2=labs(n);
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



/* Complex Binomial[z,n], with WorkingPrecision=prec and n=integer */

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





/* x[u] with short cut */
cl_N XS(cl_N u/*, float_fomat_t prec*/){
cl_N r1;
cl_N u2=u*u;
r1=u*(1+sqrt(1-4/u2))/2;
return r1;  }

/* 1/x[u] with short cut */
cl_N invXS(cl_N u/*, float_fomat_t prec*/){
cl_N r1;
cl_N u2=u*u;
r1=u*(1-sqrt(1-4/u2))/2;
return r1;  }


/* x[u] with long cut */
cl_N X(cl_N u/*, float_fomat_t prec*/){
cl_N r1;
cl_N u2=u*u;
cl_N Ifel=complex(0,1)/2;
r1=u/2-Ifel*sqrt(4-u2);
return r1;  }

/* 1/x[u] with long cut */
cl_N invX(cl_N u/*, float_fomat_t prec*/){
cl_N r1;
cl_N u2=u*u;
cl_N Ifel=complex(0,1/2);
r1=u/2+Ifel*sqrt(4-u2);
return r1;  }




/*  function: (-1)^m */
cl_N m1m(long int m){
cl_N r;
if(m % 2 == 0){ r=complex(1,0);}
else{ r=complex(-1,0);}
return r;
}

/*  function: (-1)^m with precison=prec*/
cl_N m1m_f(long int m,float_format_t prec){
cl_N r;
if(m % 2 == 0){ r=complex(cl_float(1,prec),cl_float(0,prec));}
else{ r=complex(cl_float(-1,prec),cl_float(0,prec));;}
return r;
}

/* An auxiliary function for Chebyshev-expansion */

cl_N Cffunc(int k, int i,int lc,float_format_t prec){
  cl_N k1,i1,pi1,lcs1,r;
  k1=complex(k,0);
  i1=complex(i,0);
  pi1=pi(prec);
  lcs1=complex(lc,0);
  r=cos(pi1*(2*k1+1)*i1/(2*lcs1));
  return r;
};


/* An auxiliary function for the 1/u expansion of integer powers of x[u], n,s are integers */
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

/* New auxiliary function for half integer cases: kappa(n,s)=kappabar(2*n,s). Useful in case of n=half-integer  */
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


/* Auxiliary function for the 1/u expansion of P_a[u] */

/*  twiceMta=2*Mt[a]=integer */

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

/* Auxiliary function for the 1/u expansion of P^a[u] */

/*  twiceMta=2*Mt[a]=integer */

cl_N fsigmaf(long int twiceMta,long int n,long int r,cl_N g,float_format_t prec){
  long int s;
  cl_N R=complex(0,0);
  long int k,q0;
  ldiv_t kq=ldiv(n,2L);
  k=kq.quot;
  q0=kq.rem;
  for(s=0;s<=k-r;s++){ R+=kappabar(2-twiceMta,s,prec)*kappa(2*r+q0,k-r-s,prec); }
  
  R*=expt(sqrt(g),2-twiceMta+2*n);
  
  return R;
  
}

/* Auxiliary function for the 1/u expansion of P^a[u] */

void sigmasubfunc(cl_N * sigma,long int twiceMta,long int N00,long int NQ0,cl_N g,float_format_t prec){
  long int intN0p2=ldiv(N00,2L).quot;
  long int NQp1=NQ0+1;
  long int n,r;
  
  for(n=0;n<=NQ0;n++){  
    for(r=0;r<=intN0p2;r++){  sigma[r*NQp1+n]=complex(0,0);
      sigma[r*NQp1+n]+=fsigma(twiceMta,n,r,g,prec);
      
    }/*r*/
  }/*n*/
  
}

/* Auxiliary function for the 1/u expansion of P^a[u] */

void sigmasupfunc(cl_N * sigma,long int twiceMta,long int N00,long int NQ0,cl_N g,float_format_t prec){
  long int intN0p2=ldiv(N00,2L).quot;
  long int NQp1=NQ0+1;
  long int n,r;
  
  for(n=0;n<=NQ0;n++){  
    for(r=0;r<=intN0p2;r++){  sigma[r*NQp1+n]=complex(0,0);
      sigma[r*NQp1+n]+=fsigmaf(twiceMta,n,r,g,prec);
      
    }/*r*/
  }/*n*/
  
}

 
/**************************************************************************/


/* Auxiliary function for sources of the linear problems arising  at the determination of b_{a|i,n} */

void T41func(cl_N * T41/*lmax*(2*lmax-2)*/,cl_N * m4k/*lmax+2*/,long int lmax,float_format_t prec)
{ long int k,m,ref;
  for(m=0;m<=2*lmax-3;m++){ ref=ldiv(m,2L).quot;
    for(k=0;k<=lmax-1;k++){
     if(k<=ref){  T41[m*lmax+k]=binomial(cl_float((cl_I) -2*(k+1) ,prec),m-2*k,prec)*m4k[k+1]; }else{ T41[m*lmax+k]=complex(0,0); }
    }
  }
}





/* Auxiliary function for sources of the linear problems arising  at the determination of b_{a|i,n} */

void T2func(cl_N * T2,cl_N * m1p4k,long int lmax,float_format_t prec){
  long int l,k,lmm1;
  lmm1=lmax-1;
    for(l=2;l<=lmax;l++){
  for(k=0;k<=lmax-2;k++){ 
    if(k<=l-2){ T2[l*lmm1+k]=cbinomial(cl_float((cl_I) -2*(k+1),prec),2*(l-k-1),prec)*m1p4k[l-k-1];  }else{ T2[l*lmm1+k]=complex(0,0); }
  }  
  }
  /* l=0 , 1  */
  for(l=0;l<=1;l++){
  for(k=0;k<=lmax-2;k++){ T2[l*lmm1+k]=complex(0,0); }
    }
}

/* Auxiliary function for sources of the linear problems arising  at the determination of b_{a|i,n} */

void T1func(cl_N * T1,cl_N * m1p4k,long int lmax,float_format_t prec){
  long int l,k,lmm1;
  lmm1=lmax-1;
    for(l=2;l<=lmax;l++){
  for(k=0;k<=lmax-2;k++){ 
    if(k<=l-2){ T1[l*lmm1+k]=cbinomial(cl_float((cl_I) -2*(k+1),prec),2*(l-k)-1,prec)*m1p4k[l-k-1];  }else{ T1[l*lmm1+k]=complex(0,0); }
  }  
  }
  /* l=0 , 1  */
  for(l=0;l<=1;l++){
  for(k=0;k<=lmax-2;k++){ T1[l*lmm1+k]=complex(0,0); }}
}



/* A function giving the value of the A_{a0}A^{a0}=... constraint as a 4-dimensional vector */

void AAfunc(cl_N mt[4],cl_N mh[4],cl_N AAf[4]){
  
  cl_N II=complex(0,1);
  long int a,j;
  cl_N r;
  
  for(a=0;a<=3;a++){  r=II;
  
  for(j=0;j<=3;j++){ r*=(mt[a]-mh[j]);  }
  
  for(j=0;j<=3;j++){ if(j==a){ ; }else{ r/=(mt[a]-mt[j]); }  }
  
  AAf[a]=r;
    
    }/*a*/
  
}

/* A function giving the value of the A_{a0}A^{a0}=... constraint at a0=a */

cl_N AAfunc0(long int a,cl_N mt[4],cl_N mh[4]){
  
  cl_N II=complex(0,1);
  long int j;
  cl_N r;
  
    r=II;
  
  for(j=0;j<=3;j++){ r*=(mt[a]-mh[j]);  }
  
  for(j=0;j<=3;j++){ if(j==a){ ; }else{ r/=(mt[a]-mt[j]); }  }
  
  return r;
  
}

/* A function giving the value of the B_{a0}B^{a0}=... constraint at a0=a */


cl_N BBfunc(long int a,cl_N mt[4],cl_N mh[4]){
  
  cl_N II=complex(0,1);
  long int j;
  cl_N r;
  
   r=II;
  
  for(j=0;j<=3;j++){ r*=(mh[a]-mt[j]);  }
  
  for(j=0;j<=3;j++){ if(j==a){ ; }else{ r/=(mh[a]-mh[j]); }  }
  
  return r;
  
}


/*A function to compute our choice for B_1, and B_2 */

cl_N Bnikafunc(long int a,cl_N mt[4],cl_N mh[4]){
  
  cl_N II=complex(0,1);
  long int j;
  cl_N r;
  
   r=complex(1,0);
  
  for(j=a+1;j<=3;j++){ r/=(II*(mh[j]-mh[a]));  }
  
  
  
  return r;
  
}


/*A function to compute A_a in the convention of Volin and Marboe: arxiv.org>hep.th: 1812.09238  */

cl_N VolinAfunc(long int a,cl_N mt[4],cl_N mh[4]){
  
  cl_N II=complex(0,1);
  long int j;
  cl_N r;
  
    r=(mh[0]-mt[a])*(mt[a]-mh[1]);
  
  for(j=a+1;j<=3;j++){ r/=(II*(mt[a]-mt[j]));  }
  
  
  return r;
    
    
  
}
/*************************************************************************************************************************/

/***** Functions for A_a and B_i for 1D defect CFT **********/

/* in these functions Dela=fullDelta not only the anomalous part */

cl_N A3func(cl_N Delta,long int s0,long int r1,long int r2,float_format_t prec){
  
  cl_N r;
  
  int R1=(int) r1;
  int R2=(int) r2;/* kell ez a konverzio? */
  int S0=(int) s0;
  
  r=((4 + 2*Delta + 2*R2 - S0)*(-2*(1 + Delta) + 2*R2 - S0)*(-2*Delta + 2*R2 + S0)*
     (6 + 2*Delta + 2*R2 + S0))/((1 + R1)*(1 + R2)*(3 + R1 + 2*R2));
     
  r*=complex(0,-1);
  
  r/=cl_float(32, prec);
  
  return r;
  
}//A3func ends

/******/


cl_N A4func(cl_N Delta,long int s0,long int r1,long int r2,float_format_t prec){
  
  cl_N r;
  
  int R1=(int) r1;
  int R2=(int) r2;/* kell ez a konverzio? */
  int S0=(int) s0;
  
  r=((-2*Delta + 2*R1 + 2*R2 - S0)*(6 + 2*Delta + 2*R1 + 2*R2 - S0)*
     (2 - 2*Delta + 2*R1 + 2*R2 + S0)*(8 + 2*Delta + 2*R1 + 2*R2 + S0))/
   ((1 + R1)*(2 + R1 + R2)*(3 + R1 + 2*R2));
     
  r*=complex(0,-1);
  
  r/=cl_float(32, prec);
  
  return r;
  
}//A4func ends


/*******/

cl_N B1func(cl_N Delta,long int s0,long int r1,long int r2,float_format_t prec){
  
  cl_N r;
  
  int R1=(int) r1;
  int R2=(int) r2;/* kell ez a konverzio? */
  int S0=(int) s0;
  
  r=((2 + 2*Delta - 2*R2 + S0)*(2*Delta - 2*R1 - 2*R2 + S0)*(6 + 2*Delta + 2*R2 + S0)*
     (8 + 2*Delta + 2*R1 + 2*R2 + S0))/((3 + 2*Delta)*(1 + S0)*(4 + 2*Delta + S0));
     
  r*=complex(0,1);
  
  r/=cl_float(16, prec);
  
  return r;
  
}//B1func ends

/*******/

cl_N B2func(cl_N Delta,long int s0,long int r1,long int r2,float_format_t prec){
  
  cl_N r;
  
  int R1=(int) r1;
  int R2=(int) r2;/* kell ez a konverzio? */
  int S0=(int) s0;
  
  r=((4 + 2*Delta + 2*R2 - S0)*(6 + 2*Delta + 2*R1 + 2*R2 - S0)*(-2*Delta + 2*R2 + S0)*
     (2 - 2*Delta + 2*R1 + 2*R2 + S0))/((3 + 2*Delta)*(1 + S0)*(-2*(1 + Delta) + S0));
     
  r*=complex(0,-1);
  
  r/=cl_float(16, prec);
  
  return r;
  
}//B2func ends


/***********************************************************************************************************************/

/*A function to compute some important Delta dependent quantities, needed to be updated at each iteration */
/* here Delta means the anomalous part of Delta */

void Ca0funcLR(cl_N Delta,cl_N * c[4], cl_N Mt[4],cl_N Mhat0[4],cl_N Mhat[4],cl_N A[4],cl_N AA[4][4],
	   cl_N B[4],cl_N BB[4][4],cl_N alfa[4][4],cl_N g,float_format_t prec, cl_N mt[4],long int bare0[4]){
  
long int a,i;  
/* New values of Mhat*/
 
Mhat[0]=Mhat0[0]+Delta;
Mhat[1]=Mhat0[1]+Delta;
Mhat[2]=Mhat0[2]-Delta;
Mhat[3]=Mhat0[3]-Delta;  

cl_N * fullDelta=new cl_N[1];

fullDelta[0]=cl_float((cl_I) bare0[3],prec)+Delta;

/*new values of A_a*/

for(a=0;a<=1;a++) { A[a]=cl_float(1,prec); }

A[2]=A3func(fullDelta[0],bare0[0],bare0[1],bare0[2],prec);
A[3]=A4func(fullDelta[0],bare0[0],bare0[1],bare0[2],prec);


/*Computing new values of B_1 and B_2 */

 B[0]=B1func(fullDelta[0],bare0[0],bare0[1],bare0[2],prec); 
 B[1]=B2func(fullDelta[0],bare0[0],bare0[1],bare0[2],prec); 
 
 B[2]=cl_float(1,prec);
 B[3]=cl_float(1,prec);

/*new values of some other important 4x4 matrixes*/

for(a=0;a<=3;a++){ 
  for(i=0;i<=3;i++){  alfa[a][i]=Mhat[i]-Mt[a];
                      
  BB[a][i]=complex(0,1)*A[a]*B[i]/(Mt[a]-Mhat[i]);
  AA[a][i]=A[a]*m1m(3-i)*A[3-i];
 }/*i*/
}/*a*/
 
/*New values of c_a,0  */ 
 
for(a=0;a<=3;a++){ c[a][0]=A[a]/expt(g,mt[a]);
                  
}/*a*/  

delete [] fullDelta;
  
} /* Ca0func ended */



/*Function to compute the norm squared of a vector of dimension N00*/

cl_N norma2(cl_N * E/*N00*/,long int N00){
  long int n;
  cl_N r;
  
  r=complex(0,0);
  
  for(n=0;n<=N00-1;n++){ r+=E[n]*conjugate(E[n]); }/*n*/
  
  return r;
}


/* An auxiliary function for the 1/u expansion of P_a[u]  */

void sigmasubfunc2(cl_N * sigma/*(1+NQ)*(1+N0)*/,long int twiceMta,long int N00/*N0*/,long int NQ0/*NQ*/,cl_N g,float_format_t prec){
  
  long int NQp1=NQ0+1;
  long int n,r;
  
  for(n=0;n<=NQ0;n++){  
    for(r=0;r<=N00;r++){  sigma[r*NQp1+n]=complex(0,0);
      sigma[r*NQp1+n]+=fsigma(twiceMta,2*n,r,g,prec);
      
    }/*r*/
  }/*n*/
  
}




/* An auxiliary function for the 1/u expansion of P_a[u]  */

void kanfunc2(cl_N * ksub[4]/*NQ+1*/,cl_N * c[4]/*N0+1*/,cl_N * sigmasub[4]/*(1+NQ)*(1+N0)*/,long int NQ0/*NQ*/,long int N00/*N0*/){
  long int n,k,q0,r,a;
  
  long int NQp1=NQ0+1;
  for(a=0;a<=3;a++){
  for(n=0;n<=NQ0;n++){   
    ksub[a][n]=complex(0,0);
for(r=0;r<=min(n,N00);r++){  ksub[a][n]+=c[a][r]*sigmasub[a][r*NQp1+n];  }/*r*/
  }/*n*/
  }/*a*/
  }

#ifdef OPT_F6
/* F6 (2026-11-22): kanfunc2's loop body for the one component a0 (the parent's loop, unchanged) */
void kanfunc2_one(long int a0,cl_N * ksub[4],cl_N * c[4],cl_N * sigmasub[4],long int NQ0,long int N00){
  long int n,r,a;
  long int NQp1=NQ0+1;
  a=a0;
  for(n=0;n<=NQ0;n++){
    ksub[a][n]=complex(0,0);
for(r=0;r<=min(n,N00);r++){  ksub[a][n]+=c[a][r]*sigmasub[a][r*NQp1+n];  }/*r*/
  }/*n*/
}
#endif
  
  /**********************/
  
 /* Auxiliary function for sources of the linear problems arising  at the determination of b_{a|i,n} */


void S1func2(cl_N * S1/*(NQ-1)*(NQ+1)*/,cl_N * m1p4k/*NQ+2*/,long int NQ0,float_format_t prec){
  long int n,j,NQm1;
  NQm1=NQ0-1;
  for(n=0;n<=NQ0;n++){
   for(j=0;j<=NQ0-2;j++) {
     if(j<=n-2){ S1[n*NQm1+j]=cbinomial(cl_float((cl_I) -2*(j+1),prec),2*(n-j-1),prec)*m1p4k[n-j-1]; }else{ S1[n*NQm1+j]=complex(0,0); }
  }/*j*/
  }/*n*/
}

/* Auxiliary function for sources of the linear problems arising  at the determination of b_{a|i,n} */

void S31func2(cl_N * S31/*(2*NQ-1)*(NQ-1)*/,cl_N * m4k/*NQ+2*/,long int NQ0,float_format_t prec){
  long int k,j,NQm1,ref;
  NQm1=NQ0-1;
  for(k=0;k<=2*NQ0-2;k++){ ref=(ldiv(k+1,2L).quot)-1;
    for(j=0;j<=NQ0-2;j++){
      if(j<=ref){ S31[k*NQm1+j]=cbinomial(cl_float((cl_I) -2*(j+1),prec),k-2*j-1,prec)*m4k[j+1];  }else{ S31[k*NQm1+j]=complex(0,0); }
    }/*j*/
  }/*k*/
  
}

/*************************************************/

/*Function computing the "unconstrained" variables of the problem out of  {Delta,c_{a,n}} */

void CtoV2LR(cl_N Delta,cl_N * c[4],long int bare0[4],cl_N * V/*dimV*/,long int Nch[4],long int N00){
  long int n,j,k;
  cl_N * ctilde;
  
  int R1=bare0[1];
  int R2=bare0[2];
  
  V[0]=Delta;
  
  for(j=1;j<=N00;j++){ V[j]=c[0][j];  }/*j*/
    
  for(j=1;j<=N00;j++){ V[N00+j]=c[1][j];  }/*j*/
  
   
  ctilde=new cl_N[N00];
  
  k=0;
  for(n=0;n<=N00-1;n++){ 
    if(n==(1+R2-1) ){ k++; }else{ ctilde[n-k]=c[2][n+1]; }
  }/*n*/
  
  for(j=2*N00+1;j<=2*N00+Nch[2];j++){ V[j]=ctilde[j-2*N00-1];  }/*j*/
  
 k=0;
  for(n=0;n<=N00-1;n++){ 
    if(n==(2+R1+R2-1) ){ k++; }else{ ctilde[n-k]=c[3][n+1]; }
  }/*n*/
  
  for(j=2*N00+Nch[2]+1;j<=2*N00+Nch[2]+Nch[3];j++){ V[j]=ctilde[j-2*N00-1-Nch[2]];  }/*j*/
  
  delete [] ctilde;     
}

/********************************************************************/

/* The inverse of the previous function, namely it  computes {Delta,c_{a,n}} out of the the "unconstrained" variables of the problem  */

void VtoC2LR(cl_N * V,cl_N * ptrDelta,cl_N * c[4],long int bare0[4],long int Nch[4],long int N00){
  long int n,j,k;
  cl_N * ctilde;

  
  int R1=bare0[1];
  int R2=bare0[2];
  
  *ptrDelta=V[0];
  
   for(j=1;j<=N00;j++){ c[0][j]=V[j];  }/*j*/
    
  for(j=1;j<=N00;j++){ c[1][j]=V[N00+j];  }/*j*/
  
   
  ctilde=new cl_N[N00];
  
  
  for(j=2*N00+1;j<=2*N00+Nch[2];j++){ ctilde[j-2*N00-1]=V[j];  }/*j*/
  
  k=0;
  for(n=0;n<=N00-1;n++){ 
    if(n==(1+R2-1) ){ c[2][n+1]=complex(0,0); k++; }else{ c[2][n+1]=ctilde[n-k]; }
  }/*n*/
  
  for(j=2*N00+Nch[2]+1;j<=2*N00+Nch[2]+Nch[3];j++){ ctilde[j-2*N00-1-Nch[2]]=V[j];  }/*j*/
  
 k=0;
  for(n=0;n<=N00-1;n++){ 
    if(n==(2+R1+R2-1) ){c[3][n+1]=complex(0,0);  k++; }else{ c[3][n+1]=ctilde[n-k]; }
  }/*n*/
 
    
 delete [] ctilde;   
    
} /*VtoC2LR ended*/



/*****************************************/

/*A function to determine the set of equations obtained after the Fourier-transformation */ 

void QtoEtypeIInewton(cl_N * E,cl_N * deltaP,cl_N * deltaPt,cl_N * CT,cl_N * CU,int Nas[4][2],cl_N * suA/*lc*/,long int lc,long int N00,cl_N g,long int Nch[4],long int bare0[4]){
  
  long int k,a,n;
  
  /*symmetric and antisymmetric combinations */
  
  cl_N * fS=new cl_N[4*lc];
  cl_N * fA=new cl_N[4*lc];
  
  
  
  cl_N * cS=new cl_N[4*lc];
  
  
  cl_N * cA=new cl_N[4*lc];
 
  
  for(a=0;a<=3;a++){
    for(k=0;k<=lc-1;k++){ fS[k*4+a]=(deltaP[k*4+a]+deltaPt[k*4+a])/2; 
                          fA[k*4+a]=(deltaP[k*4+a]-deltaPt[k*4+a])/2/suA[k];
			  
			  
    }/*k*/
  }/*a*/
  

for(a=0;a<=3;a++){ 
  for(n=0;n<=lc-1;n++){  cS[n*4+a]=complex(0,0); 
    
  for(k=0;k<=lc-1;k++){   cS[n*4+a]+=fS[k*4+a]*CT[(lc-1-k)*lc+n]; 
    
  }/*k*/
  
  cS[n*4+a]/=lc;
 
    
  }/*n*/
}/*a*/


for(a=0;a<=3;a++){ 
  
  cA[0*4+a]=complex(0,0); 
  
  
  
  for(n=1;n<=lc-1;n++){  cA[n*4+a]=complex(0,0); 
    
  for(k=0;k<=lc-1;k++){   cA[n*4+a]+=fA[k*4+a]*CU[(lc-1-k)*lc+n-1]; 
    
  }/*k*/
  
  cA[n*4+a]/=lc;
  
  
  cA[n*4+a]*=2*complex(0,1)*g;
  
    
  }/*n*/
}/*a*/


a=0;
for(n=0;n<=N00;n++){  
    
    if(2*n>=Nas[a][0]){ E[n]=cS[(-Nas[a][0]+2*n)*4+a]+cA[(-Nas[a][0]+2*n)*4+a]; }else{ E[n]=cS[(Nas[a][0]-2*n)*4+a]-cA[(Nas[a][0]-2*n)*4+a]; } 
   
}/*n*/


a=1;
for(n=1;n<=N00;n++){  
    
    if(2*n>=Nas[a][0]){ E[N00+n]=cS[(-Nas[a][0]+2*n)*4+a]+cA[(-Nas[a][0]+2*n)*4+a]; }else{ E[N00+n]=cS[(Nas[a][0]-2*n)*4+a]-cA[(Nas[a][0]-2*n)*4+a]; } 
   
}/*n*/


a=2;
k=0;
for(n=1;n<=N00;n++){ if( n==(1+bare0[2]) ){k++; }else{ 
    
    if(2*n>=Nas[a][0]){ E[2*N00+n-k]=cS[(-Nas[a][0]+2*n)*4+a]+cA[(-Nas[a][0]+2*n)*4+a]; }else{ E[2*N00+n-k]=cS[(Nas[a][0]-2*n)*4+a]-cA[(Nas[a][0]-2*n)*4+a]; }     }
 }/*n*/
  
  
a=3;
k=0;
for(n=1;n<=N00;n++){ if( n==(2+bare0[1]+bare0[2]) ){k++; }else{ 
    
    if(2*n>=Nas[a][0]){ E[2*N00+Nch[2]+n-k]=cS[(-Nas[a][0]+2*n)*4+a]+cA[(-Nas[a][0]+2*n)*4+a]; }else{ E[2*N00+Nch[2]+n-k]=cS[(Nas[a][0]-2*n)*4+a]-cA[(Nas[a][0]-2*n)*4+a]; } }
   
 }/*n*/  
#ifdef PKGSET
/* PKGSET (2026-11-28): every slot of E rewritten with the package's map from the same cS, cA (the engine's lines above stay;
   their values are overwritten): row 1 n = 1, 3..N0 -> E[0..N0-2]; row 2 n = 1..N0 -> E[N0-1..2N0-2]; row 3 n = 1..N0 (its gauge
   slot n = 1+R2 included) -> E[2N0-1..3N0-2]; row 4 n = 1..N0 (n = 2+R1+R2 included) -> E[3N0-1..4N0-2].  Only when
   2+R1+R2 <= N0 (then 4N0-1 = dimE); otherwise the engine's map stands and main refuses the call. */
if(2+bare0[1]+bare0[2]<=N00){
#ifdef STRACE
  if(estart_on && !omp_in_parallel()){
    pkgset_tr.clear();
    pkgset_tr.push_back(pkgset_val(cS,cA,Nas,0,0)); pkgset_tr.push_back(pkgset_val(cS,cA,Nas,0,2)); pkgset_tr.push_back(pkgset_val(cS,cA,Nas,2,0));
    pkgset_tr.push_back(pkgset_val(cS,cA,Nas,2,1+bare0[2])); pkgset_tr.push_back(pkgset_val(cS,cA,Nas,3,2+bare0[1]+bare0[2]));
  }
#endif
  long int pr=0;
  for(long int pn=1;pn<=N00;pn++){ if(pn==2){ continue; } E[pr]=pkgset_val(cS,cA,Nas,0,pn); pr++; }
  for(long int pa=1;pa<=3;pa++){ for(long int pn=1;pn<=N00;pn++){ E[pr]=pkgset_val(cS,cA,Nas,pa,pn); pr++; } }
}
#endif

delete [] fS;
delete [] fA;

delete [] cS;

delete [] cA;

  
}


/* Function computing c_{a,n0} from P and Ptilde */ 

void QtoEtypeIIcm(long int n0/*-1,..,N0 !*/,cl_N * Ev,cl_N * deltaPv,cl_N * deltaPtv,cl_N * CT,cl_N * CU,int Nas[4][2],cl_N * suA/*lc*/,long int lc,cl_N g){
  
  long int k,a,n;
  
  long int na[4];
  
  for(a=0;a<=3;a++){ na[a]=labs(2*n0-Nas[a][0]);  }//a
  
  
  
  cl_N * fS=new cl_N[4*lc];
  cl_N * fA=new cl_N[4*lc];
  
  
  
  cl_N * cS=new cl_N[4];
  
  
  cl_N * cA=new cl_N[4];
 
 
  
  for(a=0;a<=3;a++){
    for(k=0;k<=lc-1;k++){ fS[k*4+a]=(deltaPv[k*4+a]+deltaPtv[k*4+a])/2; 
                          fA[k*4+a]=(deltaPv[k*4+a]-deltaPtv[k*4+a])/2/suA[k];
			  
			  
    }/*k*/
  }/*a*/
  


for(a=0;a<=3;a++){ 
  
  cS[a]=complex(0,0); 
    
  for(k=0;k<=lc-1;k++){   cS[a]+=fS[k*4+a]*CT[(lc-1-k)*lc+na[a]]; 
    
  }/*k*/
  
  cS[a]/=lc;
  
    
  
}/*a*/




for(a=0;a<=3;a++){ 
  
  
    
    cA[a]=complex(0,0); 
    
    if(na[a]==0){}else{
    
  for(k=0;k<=lc-1;k++){   cA[a]+=fA[k*4+a]*CU[(lc-1-k)*lc+na[a]-1]; 
    
  }/*k*/
  
  cA[a]/=lc;
  
  
  cA[a]*=2*complex(0,1)*g;
  
    }//else-ended
 
}/*a*/



  
for(a=0;a<=3;a++){ 
 
    
    if(2*n0>=Nas[a][0]){ Ev[a]=cS[a]+cA[a]; }else{ Ev[a]=cS[a]-cA[a]; } 
   
   
    
 
}/*a*/


 

  

delete [] fS;
delete [] fA;

delete [] cS;

delete [] cA;

  
}
#ifdef STRACE
/* STRACE (Date: 2026-11-28): a check of AMPX0.  For the arrays of one central evaluation, the one-slot transform
   QtoEtypeIIcm(n0 = 0, ...) of
     (S) the sampled P and Ptilde: sum_n c[a][n] PaT / PtaT, formed here as QconstructorUJ2LRicm forms its P, Pt;
     (G) the glued P: deltaPv, deltaPtv (as computed, with the engine's alfaQ);
     (D) the residual's difference PG - Pq: deltaP, deltaPt (Pq = the P the residual compares the glued P with,
         Q_{a|i} chi^{ij} q_j(u); its transform is G - D);
   and c[a][0].  One line "r10" per iteration of the side file.  Print-only: every array is the engine's own or a block-local
   copy; QtoEtypeIIcm reads its inputs and writes only the local Ev arrays here; no engine variable is written; called
   from main, outside any parallel region. */
static void estart_r10(long int eit, cl_N * ec[4], cl_N * ePaT, cl_N * ePtaT, long int eN0, long int elc,
                       cl_N * ePG, cl_N * ePGt, cl_N * edP, cl_N * edPt, cl_N * eCT, cl_N * eCU, int eNas[4][2], cl_N * esuA, cl_N eg){
  if(!estart_on || omp_in_parallel()){ return; }
  cl_N * eP=new cl_N[4*elc]; cl_N * ePt=new cl_N[4*elc];
  for(long int ea=0;ea<=3;ea++){
    for(long int ek=0;ek<=elc-1;ek++){
      cl_N es=complex(0,0); cl_N est=complex(0,0);
      for(long int en=0;en<=eN0;en++){ es+=ec[ea][en]*ePaT[(en*elc+ek)*4+ea]; est+=ec[ea][en]*ePtaT[(en*elc+ek)*4+ea]; }
      eP[ek*4+ea]=es; ePt[ek*4+ea]=est;
    }
  }
  cl_N eRS[4], eRG[4], eRD[4];
  QtoEtypeIIcm(0L,eRS,eP,ePt,eCT,eCU,eNas,esuA,elc,eg);
  QtoEtypeIIcm(0L,eRG,ePG,ePGt,eCT,eCU,eNas,esuA,elc,eg);
  QtoEtypeIIcm(0L,eRD,edP,edPt,eCT,eCU,eNas,esuA,elc,eg);
  delete [] eP; delete [] ePt;
  cl_N ec10=ec[1][0];
  cl_N eRQ=eRG[1]-eRD[1];
  cl_R emod=abs(ec10);
  std::ostringstream er;
  er<<"{\"kind\": \"r10\", \"pid\": "<<estart_pid<<", \"it\": "<<eit<<", \"c10\": "<<estart_c(ec10);
  er<<", \"R_resid\": "<<estart_c(eRQ)<<", \"R_sampled\": "<<estart_c(eRS[1])<<", \"R_glued\": "<<estart_c(eRG[1])<<", \"R_x0\": "<<estart_c(eRD[1]);
  if(!zerop(emod)){
    er<<", \"rel_resid\": \""<<estart_s(abs(eRQ-ec10)/emod)<<"\", \"rel_sampled\": \""<<estart_s(abs(eRS[1]-ec10)/emod)<<"\", \"rel_glued\": \""<<estart_s(abs(eRG[1]-ec10)/emod)<<"\"";
  }else{
    er<<", \"rel_resid\": null, \"rel_sampled\": null, \"rel_glued\": null";
  }
  er<<", \"rows\": [";
  for(int ea=0;ea<=3;ea++){
    er<<(ea==0?"":", ")<<"{\"a\": "<<(ea+1)<<", \"c_a0\": "<<estart_c(ec[ea][0])<<", \"R_sampled\": "<<estart_c(eRS[ea])<<", \"R_glued\": "<<estart_c(eRG[ea])<<", \"R_x0\": "<<estart_c(eRD[ea])<<"}";
  }
  er<<"]}";
  estart_write(er.str());
}
#endif
#ifdef AMPX0
/* AMPX0 (2026-11-28): the amplitude from row 2's x^0 equation, called by both constructors (QconstructorUJ2LRicm,
   QconstructorUJ2LRi) right after the engine's mean of alfaQ:  G0 = Q_{a|1} q4(-u) - Q_{a|2} q3(-u) + Q_{a|3} q2(-u) - Q_{a|4} q1(-u),
   G1 = -sinh(2 pi u) (Q_{a|1} q2(-u) + Q_{a|2} q1(-u)), the same on the second sheet with Qtilde; Ev(alpha) = Ev0 + alpha Ev1 by
   QtoEtypeIIcm(n0 = 0, ...); alpha = (c[1][0] - Ev0[1]) / Ev1[1].  Fail closed: if Ev1[1] = 0 (or the tables are unset) the mean is
   returned unchanged and ampx0_failed is set; main then takes no further Newton step and ends the call with errorcode 1.
   Thread-safe: reads the shared read-only tables and the caller's arrays, writes its own locals, the caller's xEv0, xEv1 and xfail,
   and the atomic flag. */
static cl_N ampx0_alpha(cl_N * xQ[4][4], cl_N * xQl, cl_N * xQtl, cl_N * xshT, long int xlc, const cl_N & xc10, cl_N xg,
                        const cl_N & xmean, cl_N * xEv0, cl_N * xEv1, int * xfail){
  *xfail=0;
  if(ampx0_CT==NULL || ampx0_CU==NULL || ampx0_Nas==NULL || ampx0_suA==NULL){ *xfail=1; ampx0_failed.store(1); return xmean; }
  cl_N * xG0=new cl_N[4*xlc]; cl_N * xG0t=new cl_N[4*xlc]; cl_N * xG1=new cl_N[4*xlc]; cl_N * xG1t=new cl_N[4*xlc];
  for(long int xa=0;xa<=3;xa++){
    for(long int xn=0;xn<=xlc-1;xn++){
      long int xm=xlc-1-xn;
      xG0[xn*4+xa]=xQ[xa][0][xn]*xQl[xm*4+3]-xQ[xa][1][xn]*xQl[xm*4+2]+xQ[xa][2][xn]*xQl[xm*4+1]-xQ[xa][3][xn]*xQl[xm*4+0];
      xG1[xn*4+xa]=-xshT[xn]*(xQ[xa][0][xn]*xQl[xm*4+1]+xQ[xa][1][xn]*xQl[xm*4+0]);
      xG0t[xn*4+xa]=xQ[xa][0][xn]*xQtl[xm*4+3]-xQ[xa][1][xn]*xQtl[xm*4+2]+xQ[xa][2][xn]*xQtl[xm*4+1]-xQ[xa][3][xn]*xQtl[xm*4+0];
      xG1t[xn*4+xa]=-xshT[xn]*(xQ[xa][0][xn]*xQtl[xm*4+1]+xQ[xa][1][xn]*xQtl[xm*4+0]);
    }
  }
  QtoEtypeIIcm(0L,xEv0,xG0,xG0t,ampx0_CT,ampx0_CU,ampx0_Nas,ampx0_suA,xlc,xg);
  QtoEtypeIIcm(0L,xEv1,xG1,xG1t,ampx0_CT,ampx0_CU,ampx0_Nas,ampx0_suA,xlc,xg);
  delete [] xG0; delete [] xG0t; delete [] xG1; delete [] xG1t;
  if(zerop(xEv1[1])){ *xfail=1; ampx0_failed.store(1); return xmean; }
  return (xc10-xEv0[1])/xEv1[1];
}
#endif

/****************************/


/*A function to determine the derivative of the equations with respect to the jth variable   */ 

void QtoDEtypeIInewton(cl_N * DE,cl_N * deltaP,cl_N * deltaPt/*,cl_N * deltaPup,cl_N * deltaPtup*/,cl_N * CT,cl_N * CU,int Nas[4][2],cl_N * suA/*lc*/,long int lc,long int N00,cl_N g,long int Nch[4],long int bare0[4],long int dimV,long int j,
                       cl_N * ws_fS,cl_N * ws_fA,cl_N * ws_cS,cl_N * ws_cA){
  /* ws_fS, ws_fA, ws_cS, ws_cA: elore lefoglalt munkaterulet, mind 4*lc meretu.
     Korábban ezek belsőleg new[]-lel foglalódtak (4*lc elemenként), ami párhuzamos
     futásban malloc-versenyt okozott. Most a hívó fél foglalja le őket. */

  long int k,a,n;


  cl_N * fS=ws_fS;   /* nincs new, nincs malloc-verseny */
  cl_N * fA=ws_fA;


  cl_N * cS=ws_cS;


  cl_N * cA=ws_cA;
  
  
  for(a=0;a<=3;a++){
    for(k=0;k<=lc-1;k++){ fS[k*4+a]=(deltaP[k*4+a]+deltaPt[k*4+a])/2; 
                          fA[k*4+a]=(deltaP[k*4+a]-deltaPt[k*4+a])/2/suA[k];
			  
			  
    }/*k*/
  }/*a*/
  


for(a=0;a<=3;a++){ 
  for(n=0;n<=lc-1;n++){  cS[n*4+a]=complex(0,0); 
    
  for(k=0;k<=lc-1;k++){   cS[n*4+a]+=fS[k*4+a]*CT[(lc-1-k)*lc+n]; 
    
  }/*k*/
  
  cS[n*4+a]/=lc;
  
    
  }/*n*/
}/*a*/



for(a=0;a<=3;a++){ 
  
  cA[0*4+a]=complex(0,0); 
  
  
  
  for(n=1;n<=lc-1;n++){  cA[n*4+a]=complex(0,0); 
    
  for(k=0;k<=lc-1;k++){   cA[n*4+a]+=fA[k*4+a]*CU[(lc-1-k)*lc+n-1]; 
    
  }/*k*/
  
  cA[n*4+a]/=lc;
  
  
  cA[n*4+a]*=2*complex(0,1)*g;
  
    
  }/*n*/
}/*a*/


a=0;
for(n=0;n<=N00;n++){  
    
    if(2*n>=Nas[a][0]){ DE[n*dimV+j]=cS[(-Nas[a][0]+2*n)*4+a]+cA[(-Nas[a][0]+2*n)*4+a]; }else{ DE[n*dimV+j]=cS[(Nas[a][0]-2*n)*4+a]-cA[(Nas[a][0]-2*n)*4+a]; } 
   
   }/*n*/
   
a=1;
for(n=1;n<=N00;n++){  
    
    if(2*n>=Nas[a][0]){ DE[(N00+n)*dimV+j]=cS[(-Nas[a][0]+2*n)*4+a]+cA[(-Nas[a][0]+2*n)*4+a]; }else{ DE[(N00+n)*dimV+j]=cS[(Nas[a][0]-2*n)*4+a]-cA[(Nas[a][0]-2*n)*4+a]; } 
   
   }/*n*/   
   


a=2;
k=0;
for(n=1;n<=N00;n++){ if( n==(1+bare0[2]) ){k++; }else{ 
    
    if(2*n>=Nas[a][0]){ DE[(2*N00+n-k)*dimV+j]=cS[(-Nas[a][0]+2*n)*4+a]+cA[(-Nas[a][0]+2*n)*4+a]; }else{ DE[(2*N00+n-k)*dimV+j]=cS[(Nas[a][0]-2*n)*4+a]-cA[(Nas[a][0]-2*n)*4+a]; } }
   
}/*n*/
  
  
a=3;
k=0;
for(n=1;n<=N00;n++){ if( n==(2+bare0[1]+bare0[2]) ){k++; }else{ 
    
    if(2*n>=Nas[a][0]){ DE[(2*N00+Nch[2]+n-k)*dimV+j]=cS[(-Nas[a][0]+2*n)*4+a]+cA[(-Nas[a][0]+2*n)*4+a]; }else{ DE[(2*N00+Nch[2]+n-k)*dimV+j]=cS[(Nas[a][0]-2*n)*4+a]-cA[(Nas[a][0]-2*n)*4+a]; } }
   
}/*n*/
#ifdef PKGSET
/* PKGSET (2026-11-28): column j of DE rewritten with the package's map (the same rows as E above), from the same cS, cA; only
   column j is written (thread-private inside the OpenMP Jacobian, as the engine's lines above) */
if(2+bare0[1]+bare0[2]<=N00){
  long int pr=0;
  for(long int pn=1;pn<=N00;pn++){ if(pn==2){ continue; } DE[pr*dimV+j]=pkgset_val(cS,cA,Nas,0,pn); pr++; }
  for(long int pa=1;pa<=3;pa++){ for(long int pn=1;pn<=N00;pn++){ DE[pr*dimV+j]=pkgset_val(cS,cA,Nas,pa,pn); pr++; } }
}
#endif


  /* fS, fA, cS, cA a hívó fél workspace-ébe mutatnak -> itt NEM töröljük */


}






/* Auxiliary function for sources of the linear problems arising  at the determination of b_{a|i,n} */
/**********************************************************************************************************/
void T5funci(cl_N * T5,cl_N * alfaais,cl_N * m1p4k,long int lmax){
  long int a,l,m,ref,lmp1;
  lmp1=lmax+1;
  
  for(a=0;a<=3;a++){
    
  
  for(l=2;l<=lmax;l++){ ref=2*l-3;
  for(m=0;m<=2*lmax-3;m++){ 
        if(m<=ref) {T5[((m*lmp1+l)*4+a)]=alfaais[((2*l-m-1)*4+a)]*m1p4k[l];} else{ T5[((m*lmp1+l)*4+a)]=complex(0,0); } 
    }/*m*/  
  }/* l*/
/*l=0,1  */  
for(l=0;l<=1;l++){ 
  for(m=0;m<=2*lmax-3;m++){ 
         T5[((m*lmp1+l)*4+a)]=complex(0,0); 
    }/*m*/  
  }/* l*/  
  
  
}/* for-ended*/

}




/* Auxiliary function for sources of the linear problems arising  at the determination of b_{a|i,n} */

void T3funci(cl_N * T3,cl_N * alfaais,cl_N * m1p4k,long int lmax){
  long int a,l;
  for(a=0;a<=3;a++){
    
  for(l=0;l<=lmax;l++){ T3[(l*4+a)]=alfaais[((2*l+1)*4+a)]*m1p4k[l]; }
   
  }
} 


/* Auxiliary function for sources of the linear problems arising  at the determination of b_{a|i,n} */

void S1nfunc2i(cl_N * S1n,cl_N * alfaais,cl_N * m1p4k,long int NQ0){
  long int a,n;
  for(a=0;a<=3;a++){
    
  for(n=0;n<=NQ0;n++){
S1n[(n*4+a)]=alfaais[((2*n)*4+a)]*m1p4k[n];    
  }/*n*/

  }/*a*/
}                 
/**********/


/* Auxiliary function for sources of the linear problems arising  at the determination of b_{a|i,n} */

void S32func2i(cl_N * S32,cl_N * alfaais,cl_N * m1p4k,long int NQ0){
  long int a,i,n,k,kNQm1;
  kNQm1=2*NQ0-1;
  for(a=0;a<=3;a++){
  
      for(n=0;n<=NQ0;n++){
	for(k=0;k<=2*NQ0-2;k++){
	  if(k<=2*n-2){ S32[((n*kNQm1+k)*4+a)]=alfaais[((2*n-k-1)*4+a)]*m1p4k[n]; }else{ S32[((n*kNQm1+k)*4+a)]=complex(0,0); }
	}/*k*/
      }/*n*/

  }/*a*/
}                   





/* Auxiliary function for sources of the linear problems arising  at the determination of b_{a|i,n} */

void F2m2LRi(long int i,long int m,cl_N * F2m,cl_N AA[4][4],cl_N BB[4][4],cl_N * b,cl_N * q,cl_N * S1n,cl_N * S1,cl_N * S31,cl_N * S32,long int NQ0,long int NQmax){
  long int a,b0,n,k,j,NQm1,kNQm1;
  NQm1=NQmax-1;
  kNQm1=2*NQ0-1;
  cl_N S0s,S1s,S2s,S3s,S3spart,Sq;
  
  
  for(a=0;a<=3;a++){  F2m[a]=complex(0,0);
    for(b0=0;b0<=3;b0++){
      
      S0s=complex(0,0);
    if(m>=2){ for(n=1;n<=m-1;n++){S0s+=b[(n*4+b0)]*q[((m-n)*4+a)*4+b0];    }/*n*/}else{}  
    
    
    
    Sq=complex(0,0);
    
    for(n=0;n<=m;n++){
      
      S1s=S1n[(n*4+b0)];
      
      S2s=complex(0,0);
      
      for(j=0;j<=n-2;j++){
	S2s+=b[((j+1)*4+b0)]*S1[n*NQm1+j];
      }/*j*/
      
    
     
     S3s=complex(0,0);
      
      for(k=0;k<=2*n-2;k++){ S3spart=complex(0,0);
	for(j=0;j<=(lldiv(k+1,2L).quot)-1;j++){ 
	  S3spart+=b[((j+1)*4+b0)]*S31[k*NQm1+j];
	  
	}/*j */ 

S3s+=S32[((n*kNQm1+k)*4+b0)]*S3spart;

}/*k*/


      
Sq+=q[((m-n)*4+a)*4+b0]*(S1s+S2s+S3s);	
      
}/*n*/



F2m[a]+=AA[a][b0]*BB[b0][i]*(S0s+Sq);      
      
      
    }/*b0*/
    
    
      }/*a*/

  
  
  
}    

/* Auxiliary function for sources of the linear problems arising  at the determination of b_{a|i,n} */


#ifdef OPT_F4
/* F4 (2026-11-22): F2m2LRi with two caches, local to one QconstructorUJ2LRi call (thread-private).
   Wc[n*4+b0] = the parent's bracket (S1s+S2s+S3s) for (b0,n): it reads b[1..n-1] only, final once step n-1
   of the recursion over m is solved, so it is formed once, at the call m == n (n = 0 and n = 1 at m == 1),
   and reused for every later m and every a.  S3c[k*4+b0] = the parent's S3spart for (b0,k): it reads
   b[1..floor((k+1)/2)], final for k <= 2n-2 at the call m == n, so it is formed once per i, for the k that
   W[.][n] needs first (k = 0 at n = 1, k = 2n-3 and 2n-2 at n >= 2).  Every kept operation has the parent's
   operands in the parent's order: sums from complex(0,0) in the parent's index order, the same left and right
   factors, the bracket S1s+S2s+S3s evaluated in that order.  The caller sweeps m = 1..NQ0 in order for each i. */
void F2m2LRi_F4(long int i,long int m,cl_N * F2m,cl_N AA[4][4],cl_N BB[4][4],cl_N * b,cl_N * q,cl_N * S1n,cl_N * S1,cl_N * S31,cl_N * S32,long int NQ0,long int NQmax,
                cl_N * Wc,cl_N * S3c){
  long int a,b0,n,k,j,NQm1,kNQm1,nlo,klo;
  NQm1=NQmax-1;
  kNQm1=2*NQ0-1;
  cl_N S0s,S1s,S2s,S3s,S3spart,Sq;

  /* the new cache entries of this call: W[.][n] for n = nlo..m (inputs b[1..n-1], all final now) */
  if(m==1){ nlo=0; }else{ nlo=m; }
  for(n=nlo;n<=m;n++){
    for(b0=0;b0<=3;b0++){
      if(n>=2){ klo=2*n-3; }else{ klo=0; }
      for(k=klo;k<=2*n-2;k++){ S3spart=complex(0,0);
        for(j=0;j<=(lldiv(k+1,2L).quot)-1;j++){
          S3spart+=b[((j+1)*4+b0)]*S31[k*NQm1+j];
        }/*j*/
        S3c[k*4+b0]=S3spart;
      }/*k*/

      S1s=S1n[(n*4+b0)];

      S2s=complex(0,0);
      for(j=0;j<=n-2;j++){
        S2s+=b[((j+1)*4+b0)]*S1[n*NQm1+j];
      }/*j*/

      S3s=complex(0,0);
      for(k=0;k<=2*n-2;k++){
        S3s+=S32[((n*kNQm1+k)*4+b0)]*S3c[k*4+b0];
      }/*k*/

      Wc[n*4+b0]=S1s+S2s+S3s;
    }/*b0*/
  }/*n*/

  for(a=0;a<=3;a++){  F2m[a]=complex(0,0);
    for(b0=0;b0<=3;b0++){

      S0s=complex(0,0);
    if(m>=2){ for(n=1;n<=m-1;n++){S0s+=b[(n*4+b0)]*q[((m-n)*4+a)*4+b0];    }/*n*/}else{}

    Sq=complex(0,0);

    for(n=0;n<=m;n++){
#ifdef NEG_CONTROL
      /* NEGATIVE CONTROL (deliberate): for n == m >= 2 the cache entry n-1 is read instead of n */
      if(n==m && m>=2){ Sq+=q[((m-n)*4+a)*4+b0]*Wc[(n-1)*4+b0]; }else{ Sq+=q[((m-n)*4+a)*4+b0]*Wc[n*4+b0]; }
#else
      Sq+=q[((m-n)*4+a)*4+b0]*Wc[n*4+b0];
#endif
    }/*n*/

F2m[a]+=AA[a][b0]*BB[b0][i]*(S0s+Sq);

    }/*b0*/
  }/*a*/
}
#endif /* OPT_F4 */

#ifdef OPT_F6
/* F6 (2026-11-22): the per-component base arrays of one Newton step (built in main after the serial
   columns 0 and 1, read-only inside the column loop n >= 2). */
struct F6Base { cl_N * ksub[4]; cl_N * Puj[4]; cl_N * P[4]; cl_N * Pt[4]; };
#endif

void F1ps2LRi(long int i,long int l,cl_N * F12l,cl_N BB[4][4],cl_N  alfa[4][4],cl_N * b,
	    cl_N * T1,cl_N * T2,cl_N * T3,cl_N * T41,cl_N * T5,long int NQ0,long int NQmax){
  long int a,k,m,ref;
  cl_N mI=complex(0,-1);
  cl_N T1s,T2s,T3s,T4s,T4spart;
  long int lmax=NQmax;
  
  long int lmp1=NQ0+1;
  long int lmm1=lmax-1;
  

    for(a=0;a<=3;a++){ 
      
      T1s=complex(0,0);
      for(k=0;k<=l-2;k++){ T1s+=b[((k+1)*4+a)]*T1[l*lmm1+k]; }/*k*/
	
T2s=complex(0,0);	
for(k=0;k<=l-2;k++){ T2s+=b[((k+1)*4+a)]*T2[l*lmm1+k]; }/*k*/
T2s*=alfa[a][i];	

T3s=b[(0*4+a)]*T3[(l*4+a)];

T4s=complex(0,0);

for(m=0;m<=2*l-3;m++){ ref=ldiv(m,2L).quot;  T4spart=complex(0,0);
  for(k=0;k<=ref;k++){ T4spart+=b[((k+1)*4+a)]*T41[m*lmax+k]; }/*k*/
T4s+=T5[((m*lmp1+l)*4+a)]*T4spart;
}/*m*/



F12l[a]=mI*BB[a][i]*(T1s+T2s+T3s+T4s);	

    }/*a*/
 
  
  
}  






/* Function to compute important auxiliary arrays for solving the linear problems for b_{a|i,n} */

void AlfatoT2LRi(long int i,cl_N alfa[4][4],cl_N * alfaais,cl_N * T3,cl_N * T5,cl_N * S1n,cl_N * S32,cl_N * m1p4k,long int NQ0,float_format_t prec){

  long int a,m;


for(a=0;a<=3;a++){

    for(m=0;m<=2*NQ0+1;m++){ alfaais[(m*4+a)]=cbinomial(alfa[a][i],m,prec); 
      
    }/*m*/
 
}/*a*/


T5funci(T5,alfaais,m1p4k,NQ0);


T3funci(T3,alfaais,m1p4k,NQ0);


S1nfunc2i(S1n,alfaais,m1p4k,NQ0);


S32func2i(S32,alfaais,m1p4k,NQ0);



}/*end*/   



/* Function to compute the 4x4 matrices of the problems for b_{a|i,n} */
void totalscTmaker2LRi(long int i,cl_N AA[4][4],cl_N B[4][4],cl_N alfa[4][4],long int NQ0,cl_N * scT){
long int m;
long int a,b0;
cl_N II=complex(0,1);
for(m=0;m<=NQ0;m++){

for(a=0;a<=3;a++){
for(b0=0;b0<=3;b0++){  if(m==0){scT[((m)*4+a)*4+b0]=complex(0,0);}
else{  if(a==b0){scT[((m)*4+a)*4+b0]=AA[a][b0]*B[b0][i]-II*B[a][i]*(2*m-alfa[a][i]);  }
       else{ scT[((m)*4+a)*4+b0]=AA[a][b0]*B[b0][i]; }     }
}/*b0*/
}/*a*/

} /*m*/ 
}  



/* The function computing the Q_i[u] functions and the difference of P_a[u] and P_a[u] computed back from the gluing equations at the sampling points of the cut */

void QconstructorUJ2LRi(cl_N * Qlower,cl_N * Qtlower,cl_N * deltaP,cl_N * deltaPt,cl_N AA[4][4],cl_N BB[4][4],cl_N alfa[4][4],cl_N * c[4],cl_N * sigmasub[4],cl_N * PaT,cl_N * PtaT,cl_N * PujT,cl_N * T1,cl_N * T2,cl_N * T41,cl_N * T3[4],cl_N * T5[4],cl_N * S1n[4],cl_N * S1,cl_N * S31,cl_N * S32[4],cl_N * TuANIn[4],cl_N * TuMiMaNI,cl_N * m1p4k/*,cl_N * ip2n*//*NQ+1*/,cl_N g,long int N00,long int NQ0[2],long int NQmax,unsigned long int * NI,unsigned long int NImax,long int lc,cl_N * scTm[4],float_format_t prec,cl_N * shT
#ifdef OPT_F6
  ,const F6Base * f6b=NULL,long int f6a0=-1  /* F6: f6b == NULL -> the parent's full build */
#endif
  ){


  long int i,a,m,n,k,j,b0;
  PT_START(pt_qcon);
  PT_START(pt_ksubq);


/*computation of the 1/u coefficients of P_a[u] -> ksub*/
cl_N * ksub[4];

#ifdef OPT_F6
if(f6b!=NULL){ /* F6: the base for a != a0, the parent's loop for a0 only */
  for(a=0;a<=3;a++){ if(a==f6a0){ ksub[a]=new cl_N[NQmax+1]; }else{ ksub[a]=f6b->ksub[a]; } }
  kanfunc2_one(f6a0,ksub,c,sigmasub,NQmax,N00);
}else{
#endif
for(a=0;a<=3;a++){ ksub[a]=new cl_N[NQmax+1];  }

kanfunc2(ksub,c,sigmasub,NQmax,N00);
#ifdef OPT_F6
}
#endif


cl_N * q=new cl_N[4*4*(1+NQmax)];



 

for(a=0;a<=3;a++){
  for(b0=0;b0<=3;b0++){ 
    for(n=0;n<=NQmax;n++){  q[(n*4+a)*4+b0]=complex(0,0);
    
    for(m=0;m<=n;m++){  q[(n*4+a)*4+b0]+=ksub[a][m]*m1m(b0+1)*ksub[3-b0][n-m];  }/*m*/ 
      
      q[(n*4+a)*4+b0]/=AA[a][b0];
      
    }/*n*/
  }/*b0*/
}/*a*/ 



#ifdef OPT_F6
for(a=0;a<=3;a++){ if(f6b==NULL || a==f6a0){ delete [] ksub[a]; } } /* F6: the base is not ours */
#else
for(a=0;a<=3;a++){ delete [] ksub[a];               }
#endif
PT_STOP(PT_KSUBQ,pt_ksubq);
PT_START(pt_brec);

/* solving the subsequent linear problems for b_{a|i,n}=b[i][n*4+a] */

#ifdef OPT_F4
/* F4: the two caches of F2m2LRi_F4, sized for the largest NQ0[i], reused (refilled) for each i */
long int f4NQ=NQ0[0];
for(i=1;i<=3;i++){ if(NQ0[i]>f4NQ){ f4NQ=NQ0[i]; } }
cl_N * f4W=new cl_N[4*(f4NQ+1)];
cl_N * f4S3=new cl_N[4*(2*f4NQ+1)];
#endif

cl_N * b[4];

for(i=0;i<=3;i++) { b[i]=new cl_N[4*(NQ0[i]+1)]; }/*i*/ 

  

  for(i=0;i<=3;i++){
for(m=0;m<=NQ0[i];m++){
  for(a=0;a<=3;a++){
 if(m==0){ b[i][(m*4+a)]=complex(1,0); } else{ b[i][(m*4+a)]=complex(0,0); }  
}/*a*/
}/*m*/
}/*i*/		   
		   
cl_N x4[4];
cl_N v4[4];
cl_N M4[4][4];


cl_N * f1=new cl_N[4];
cl_N * f2=new cl_N[4];


 long int l0;
 

  
for(i=0;i<=3;i++){  
  
for(m=1;m<=NQ0[i];m++){

{ PT_START(pt_f2m);
#ifdef OPT_F4
F2m2LRi_F4(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax,f4W,f4S3);
#else
F2m2LRi(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax);
#endif
PT_STOP(PT_F2M,pt_f2m); }

{ PT_START(pt_f1ps);
F1ps2LRi(i,m,f1,BB,alfa,b[i],T1,T2,T3[i],T41,T5[i],NQ0[i],NQmax);
PT_STOP(PT_F1PS,pt_f1ps); }


/*the source vector */

  for(a=0;a<=3;a++){ v4[a]=f1[a]-f2[a];}/*a*/

    /*the matrix of the linear problem*/

    for(a=0;a<=3;a++){for(b0=0;b0<=3;b0++){  M4[a][b0]=scTm[i][((m)*4+a)*4+b0];    }/*b0*/ }/*a*/

/*solving the linear equations*/

linsolvepE(&M4[0][0],&v4[0],x4,4);


/* filling the up b[i] with the previously computed values */
for(a=0;a<=3;a++){ b[i][(m*4+a)]=x4[a];}


}/*m*/

}/*i*/


delete [] q;
delete [] f1;
delete [] f2;
#ifdef OPT_F4
delete [] f4W;
delete [] f4S3;
#endif
PT_STOP(PT_BREC,pt_brec);
PT_START(pt_qlarge);



/* Determination of Q_{a|i}[u] */



cl_N * Q[4][4];

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){  Q[a][i]=new cl_N[lc];
 }/*a*/
}/*i*/

/*Q_{a|i} at the large u samplig points */


for(i=0;i<=3;i++){
for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){  Q[a][i][k]=complex(0,0);
  for(n=0;n<=NQ0[i];n++){  Q[a][i][k]+=b[i][(n*4+a)]*TuANIn[i][n*lc+k]; }/*n*/
                       Q[a][i][k]*=(BB[a][i]*TuMiMaNI[(k*4+a)*4+i]);   
}/*k*/
}/*a*/
}/*i*/



for(i=0;i<=3;i++) { delete [] b[i]; }/*i*/
PT_STOP(PT_QLARGE,pt_qlarge);
PT_START(pt_puj);





/* Construction of the table of P_a(u_A+I*n)   */

cl_N * Puj[4];


#ifdef OPT_F6
if(f6b!=NULL){ /* F6: the base for a != a0; the parent's loop for a0 only */
for(a=0;a<=3;a++){ if(a==f6a0){ Puj[a]=new cl_N[NImax*lc]; }else{ Puj[a]=f6b->Puj[a]; } }
a=f6a0;
  for(k=0;k<=lc-1;k++){
    for(n=0;n<=NImax-1;n++){ Puj[a][n*lc+k]=complex(0,0);
        for(m=0;m<=N00;m++){  Puj[a][n*lc+k]+=c[a][m]*PujT[((m*NImax+n)*lc+k)*4+a];
	  	}/*m*/
    }/*n*/
  }/*k*/
}else{
#endif
for(a=0;a<=3;a++){ Puj[a]=new cl_N[NImax*lc];


}

for(a=0;a<=3;a++){
  for(k=0;k<=lc-1;k++){
    for(n=0;n<=NImax-1;n++){ Puj[a][n*lc+k]=complex(0,0);

        for(m=0;m<=N00;m++){  Puj[a][n*lc+k]+=c[a][m]*PujT[((m*NImax+n)*lc+k)*4+a];

	  	}/*m*/
    }/*n*/
  }/*k*/
}/*a*/
#ifdef OPT_F6
}
#endif
PT_STOP(PT_PUJ,pt_puj);
PT_START(pt_pull);





cl_N vector2[4];/*auxiliary vector*/
#ifdef OPT_F5
cl_N f5s; /* F5: the a-independent sum over b0 */
#endif



/*coming down to the real cut */

for(k=0;k<lc;k++){
  for(i=0;i<=3;i++){
    for(n=(NI[i]-1);n>=0;n--){
    for(j=0;j<=3;j++){ vector2[j]=Q[j][i][k]; }
#ifdef OPT_F5
      /* F5: the parent's accumulation, once per (k,i,n) */
      f5s=complex(0,0);
      for(b0=0;b0<=3;b0++){ f5s+=m1m(b0+1)*Puj[3-b0][n*lc+k]*vector2[b0];  }/*b0*/
  for(a=0;a<=3;a++){
      Q[a][i][k]=f5s;
	Q[a][i][k]*=Puj[a][n*lc+k];
    Q[a][i][k]+=vector2[a];
      }/*a*/
#else
  for(a=0;a<=3;a++){
      Q[a][i][k]=complex(0,0);
      for(b0=0;b0<=3;b0++){ Q[a][i][k]+=m1m(b0+1)*Puj[3-b0][n*lc+k]*vector2[b0];  }/*b0*/
	Q[a][i][k]*=Puj[a][n*lc+k];
    Q[a][i][k]+=vector2[a];
      }/*a*/
#endif
    }/*n*/
  }/*i*/
    }/*k*/

#ifdef OPT_F6
for(a=0;a<=3;a++){ if(f6b==NULL || a==f6a0){ delete [] Puj[a]; } } /* F6: the base is not ours */
#else
for(a=0;a<=3;a++){ delete [] Puj[a];


}/*a*/
#endif
PT_STOP(PT_PULL,pt_pull);
PT_START(pt_ppt);
/********************************************/

/*values of P_a[u] and Ptilde_a[u] at the sampling points of the cut */

cl_N * P[4];
cl_N * Pt[4];


#ifdef OPT_F6
if(f6b!=NULL){ /* F6: the base for a != a0; the parent's loop for a0 only */
for(a=0;a<=3;a++){ if(a==f6a0){ P[a]=new cl_N[lc]; Pt[a]=new cl_N[lc]; }else{ P[a]=f6b->P[a]; Pt[a]=f6b->Pt[a]; } }
a=f6a0;
  for(k=0;k<=lc-1;k++){  P[a][k]=complex(0,0);
                       Pt[a][k]=complex(0,0);
	for(n=0;n<=N00;n++){  P[a][k]+=c[a][n]*PaT[(n*lc+k)*4+a];
	                     Pt[a][k]+=c[a][n]*PtaT[(n*lc+k)*4+a];
                        }/*n*/
  }/*k*/
}else{
#endif
for(a=0;a<=3;a++){ P[a]=new cl_N[lc];
                   Pt[a]=new cl_N[lc];

}

for(a=0;a<=3;a++){
  for(k=0;k<=lc-1;k++){  P[a][k]=complex(0,0);
                       Pt[a][k]=complex(0,0);

	for(n=0;n<=N00;n++){  P[a][k]+=c[a][n]*PaT[(n*lc+k)*4+a];
	                     Pt[a][k]+=c[a][n]*PtaT[(n*lc+k)*4+a];

                        }/*n*/
  }/*k*/
}/*a*/
#ifdef OPT_F6
}
#endif
PT_STOP(PT_PPT,pt_ppt);
PT_START(pt_qlow);


/*computing Q_i[u] at the cut */

for(k=0;k<lc;k++){
  for(i=0;i<=3;i++){  Qlower[k*4+i]=complex(0,0);
for(a=0;a<=3;a++){ Qlower[k*4+i]-=m1m(a+1)*P[3-a][k]*Q[a][i][k];  }
}}

/*computing Qtilde_i[u] at the cut */   

for(k=0;k<lc;k++){
  for(i=0;i<=3;i++){  Qtlower[k*4+i]=complex(0,0);
for(a=0;a<=3;a++){ Qtlower[k*4+i]-=m1m(a+1)*Pt[3-a][k]*Q[a][i][k];  }
}}

/*computing the gluing constant*/

cl_N alfaQ=complex(0,0);

/* the procedure is a bit different for even and odd values of lc, since when lc=odd division by zero can happen at u=0 */

if(ldiv(lc,2L).rem==0L ){

for(k=0;k<=lc-1;k++){ /* lc=even case, no possible division by zero */
  
  alfaQ+=1/shT[k]*( 
  (Qlower[k*4+2]-Qlower[(lc-1-k)*4+2])/Qlower[(lc-1-k)*4+0]+(Qtlower[k*4+2]-Qtlower[(lc-1-k)*4+2])/Qtlower[(lc-1-k)*4+0]-
  (Qlower[k*4+3]-Qlower[(lc-1-k)*4+3])/Qlower[(lc-1-k)*4+1]-(Qtlower[k*4+3]-Qtlower[(lc-1-k)*4+3])/Qtlower[(lc-1-k)*4+1]);
  
}/*k*/
                             
alfaQ/=(4*lc);  }else{ /* lc=odd case */
  
for(k=0;k<=lc-1;k++){ 
  
  if(k==(lc-1L)/2L){;}
  else{
  alfaQ+=1/shT[k]*( 
  (Qlower[k*4+2]-Qlower[(lc-1-k)*4+2])/Qlower[(lc-1-k)*4+0]+(Qtlower[k*4+2]-Qtlower[(lc-1-k)*4+2])/Qtlower[(lc-1-k)*4+0]-
  (Qlower[k*4+3]-Qlower[(lc-1-k)*4+3])/Qlower[(lc-1-k)*4+1]-(Qtlower[k*4+3]-Qtlower[(lc-1-k)*4+3])/Qtlower[(lc-1-k)*4+1]);
  }/*k*/ }//internal if-else ended 
  
  
alfaQ/=(4*(lc-1L));  
  
}//if-else ends
#ifdef AMPX0
/* AMPX0 (2026-11-28): at the Jacobian's displaced points (columns 0 and 1 serially, n >= 2 inside the OpenMP loop): alfaQ
   (the engine's mean, just formed) replaced by the amplitude from row 2's x^0 equation; deltaP, deltaPt below use it.
   Nothing is printed here. */
{ cl_N xEv0[4], xEv1[4]; int xf=0; alfaQ=ampx0_alpha(Q,Qlower,Qtlower,shT,lc,c[1][0],g,alfaQ,xEv0,xEv1,&xf); }
#endif

//cout<<endl<<endl<<"szamitott_alfaQ="<<double_approx(realpart(alfaQ))<<"+I*"<<double_approx(imagpart(alfaQ))<<endl<<endl<<endl;


for(a=0;a<=3;a++){
for(n=0;n<=lc-1;n++){ /*computing PG_a[u]-P_a[u] */
  
  deltaP[n*4+a]=Q[a][0][n]*(Qlower[(lc-1-n)*4+3]-Qlower[n*4+3]-alfaQ*shT[n]*Qlower[(lc-1-n)*4+1])
  -Q[a][1][n]*(Qlower[(lc-1-n)*4+2]-Qlower[n*4+2]+alfaQ*shT[n]*Qlower[(lc-1-n)*4+0])+
  Q[a][2][n]*(Qlower[(lc-1-n)*4+1]-Qlower[n*4+1])-Q[a][3][n]*(Qlower[(lc-1-n)*4+0]-Qlower[n*4+0]);
  
  
  deltaPt[n*4+a]=Q[a][0][n]*(Qtlower[(lc-1-n)*4+3]-Qtlower[n*4+3]-alfaQ*shT[n]*Qtlower[(lc-1-n)*4+1])
  -Q[a][1][n]*(Qtlower[(lc-1-n)*4+2]-Qtlower[n*4+2]+alfaQ*shT[n]*Qtlower[(lc-1-n)*4+0])+
  Q[a][2][n]*(Qtlower[(lc-1-n)*4+1]-Qtlower[n*4+1])-Q[a][3][n]*(Qtlower[(lc-1-n)*4+0]-Qtlower[n*4+0]);

}/*n*/
}/*a*/



for(a=0;a<=3;a++){
 for(i=0;i<=3;i++){ delete [] Q[a][i]; }/*i*/
}/*a*/

#ifdef OPT_F6
for(a=0;a<=3;a++){ if(f6b==NULL || a==f6a0){ delete [] P[a]; delete [] Pt[a]; } } /* F6: the base is not ours */
#else
for(a=0;a<=3;a++){ delete [] P[a];
                   delete [] Pt[a];} /*a*/
#endif
PT_STOP(PT_QLOW,pt_qlow);
PT_STOP(PT_QCON,pt_qcon);


}/* QconstructorUJ2LRi ended */

/******************************************************/

/*The same as the previous function, but it does the computations two times with NI imaginary cutoff and with NI-1 imaginary cutoff */

void QconstructorUJ2LRicm(cl_N * Qlower,cl_N * Qtlower,cl_N * deltaP,cl_N * deltaPt,cl_N * deltaPv,cl_N * deltaPtv,cl_N AA[4][4],cl_N BB[4][4],cl_N alfa[4][4],cl_N * c[4],cl_N * sigmasub[4],cl_N * PaT,cl_N * PtaT,cl_N * PujT,cl_N * T1,cl_N * T2,cl_N * T41,cl_N * T3[4],cl_N * T5[4],cl_N * S1n[4],cl_N * S1,cl_N * S31,cl_N * S32[4],cl_N * TuANIn[4],cl_N * TuMiMaNI,cl_N * m1p4k,cl_N g,long int N00,long int NQ0[2],long int NQmax,unsigned long int * NI,unsigned long int NImax,long int lc,cl_N * scTm[4],float_format_t prec,cl_N * TuANInshift[4],cl_N * TuMiMaNIshift,cl_N * Qalfadev,cl_N * shT){
  
 
  long int i,a,m,n,k,j,b0;
  

cl_N * ksub[4];

for(a=0;a<=3;a++){ ksub[a]=new cl_N[NQmax+1];  }
                   
kanfunc2(ksub,c,sigmasub,NQmax,N00);


cl_N * q=new cl_N[4*4*(1+NQmax)];
 

for(a=0;a<=3;a++){
  for(b0=0;b0<=3;b0++){ 
    for(n=0;n<=NQmax;n++){  q[(n*4+a)*4+b0]=complex(0,0);
    
    for(m=0;m<=n;m++){  q[(n*4+a)*4+b0]+=ksub[a][m]*m1m(b0+1)*ksub[3-b0][n-m];  }/*m*/ 
      
      q[(n*4+a)*4+b0]/=AA[a][b0];
      
    }/*n*/
  }/*b0*/
}/*a*/ 



for(a=0;a<=3;a++){ delete [] ksub[a];  
                  
}


cl_N * b[4];

for(i=0;i<=3;i++) { b[i]=new cl_N[4*(NQ0[i]+1)]; }/*i*/ 

  
  for(i=0;i<=3;i++){
for(m=0;m<=NQ0[i];m++){
  for(a=0;a<=3;a++){
 if(m==0){ b[i][(m*4+a)]=complex(1,0); } else{ b[i][(m*4+a)]=complex(0,0); }  
}/*a*/
}/*m*/
}/*i*/		   
		   
cl_N x4[4];
cl_N v4[4];
cl_N M4[4][4];


cl_N * f1=new cl_N[4];
cl_N * f2=new cl_N[4];


 long int l0;
 

  
for(i=0;i<=3;i++){  
  
for(m=1;m<=NQ0[i];m++){

F2m2LRi(i,m,f2,AA,BB,b[i],q,S1n[i],S1,S31,S32[i],NQ0[i],NQmax);  

F1ps2LRi(i,m,f1,BB,alfa,b[i],T1,T2,T3[i],T41,T5[i],NQ0[i],NQmax);

  
  for(a=0;a<=3;a++){ v4[a]=f1[a]-f2[a];}/*a*/ 
    
    for(a=0;a<=3;a++){for(b0=0;b0<=3;b0++){  M4[a][b0]=scTm[i][((m)*4+a)*4+b0];    }/*b0*/ }/*a*/ 
    


linsolvepE(&M4[0][0],&v4[0],x4,4); 
#ifdef LUTRACE
/* LUTRACE (2026-11-28): the pivots of this level solve (column i, level m) of the central evaluation = the diagonal of
   M4 after linsolvepE, whose LU is formed in place (row swaps, then U on and above the diagonal); read only */
if(estart_ok()){
  cl_R elmin=abs(M4[0][0]); cl_R elmax=elmin;
  for(long int elq=1;elq<=3;elq++){ cl_R elv=abs(M4[elq][elq]); if(elv<elmin){ elmin=elv; } if(elv>elmax){ elmax=elv; } }
  estart_lu_i.push_back(i); estart_lu_m.push_back(m); estart_lu_min.push_back(elmin); estart_lu_max.push_back(elmax);
}
#endif



for(a=0;a<=3;a++){ b[i][(m*4+a)]=x4[a];}
      

  
}/*m */

}/*i*/



delete [] q; 
delete [] f1;
delete [] f2;

//cout<<" here_1"<<endl<<endl;
		   
/* Q is for Q_{a|i}[u] computed with NI imaginary cutoff*/

cl_N * Q[4][4];

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){  Q[a][i]=new cl_N[lc];
 }/*a*/
}/*i*/

/* Q1 is for Q_{a|i}[u] computed with NI-1 imaginary cutoff*/

cl_N * Q1[4][4];

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){  Q1[a][i]=new cl_N[lc];
 }/*a*/
}/*i*/

/* The values at large u sampling points */

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){  Q[a][i][k]=complex(0,0);
  for(n=0;n<=NQ0[i];n++){  Q[a][i][k]+=b[i][(n*4+a)]*TuANIn[i][n*lc+k]; }/*n*/
                       Q[a][i][k]*=(BB[a][i]*TuMiMaNI[(k*4+a)*4+i]);   
}/*k*/
}/*a*/
}/*i*/


for(i=0;i<=3;i++){
for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){  Q1[a][i][k]=complex(0,0);
  for(n=0;n<=NQ0[i];n++){  Q1[a][i][k]+=b[i][(n*4+a)]*TuANInshift[i][n*lc+k]; }/*n*/
                       Q1[a][i][k]*=(BB[a][i]*TuMiMaNIshift[(k*4+a)*4+i]);   
}/*k*/
}/*a*/
}/*i*/





for(i=0;i<=3;i++) { delete [] b[i]; }/*i*/

//cout<<" here_2"<<endl<<endl;  




cl_N * Puj[4];


for(a=0;a<=3;a++){ Puj[a]=new cl_N[NImax*lc];
                   
  
}

for(a=0;a<=3;a++){
  for(k=0;k<=lc-1;k++){
    for(n=0;n<=NImax-1;n++){ Puj[a][n*lc+k]=complex(0,0);
                          
        for(m=0;m<=N00;m++){  Puj[a][n*lc+k]+=c[a][m]*PujT[((m*NImax+n)*lc+k)*4+a];
	                     
	  	}/*m*/			  
    }/*n*/
  }/*k*/
}/*a*/	

	   
//cout<<" here_3"<<endl<<endl;


cl_N vector2[4];




for(k=0;k<lc;k++){
  for(i=0;i<=3;i++){ 
    for(n=(NI[i]-1);n>=0;n--){
    for(j=0;j<=3;j++){ vector2[j]=Q[j][i][k]; } 
  for(a=0;a<=3;a++){
      Q[a][i][k]=complex(0,0);
      for(b0=0;b0<=3;b0++){ Q[a][i][k]+=m1m(b0+1)*Puj[3-b0][n*lc+k]*vector2[b0];  }/*b0*/  
	Q[a][i][k]*=Puj[a][n*lc+k];
    Q[a][i][k]+=vector2[a];  
      }/*a*/
    }/*n*/
  }/*i*/
    }/*for-k vege*/
    
    
for(k=0;k<lc;k++){
  for(i=0;i<=3;i++){ 
    for(n=(NI[i]-2);n>=0;n--){
    for(j=0;j<=3;j++){ vector2[j]=Q1[j][i][k]; } 
  for(a=0;a<=3;a++){
      Q1[a][i][k]=complex(0,0);
      for(b0=0;b0<=3;b0++){ Q1[a][i][k]+=m1m(b0+1)*Puj[3-b0][n*lc+k]*vector2[b0];  }/*b0*/  
	Q1[a][i][k]*=Puj[a][n*lc+k];
    Q1[a][i][k]+=vector2[a];  
      }/*a*/
    }/*n*/
  }/*i*/
    }/*k*/    

    
for(a=0;a<=3;a++){ delete [] Puj[a];
                  
}/*a*/

//cout<<" here_4"<<endl<<endl;

cl_N * P[4];
cl_N * Pt[4];


for(a=0;a<=3;a++){ P[a]=new cl_N[lc];
                   Pt[a]=new cl_N[lc];
		   
}
		   
for(a=0;a<=3;a++){ 
  for(k=0;k<=lc-1;k++){  P[a][k]=complex(0,0);  
                       Pt[a][k]=complex(0,0);
		       
	for(n=0;n<=N00;n++){  P[a][k]+=c[a][n]*PaT[(n*lc+k)*4+a];
	                     Pt[a][k]+=c[a][n]*PtaT[(n*lc+k)*4+a];
			     
                        }/*n*/	       
  }/*k*/
}/*a*/		   
		   
//cout<<" here_5"<<endl<<endl;
		  
/* Q_i[u] from the decreased cutoff NI-1*/

cl_N * Qlowerm1=new cl_N[4*lc];     


for(k=0;k<lc;k++){
  for(i=0;i<=3;i++){  Qlower[k*4+i]=complex(0,0); Qlowerm1[k*4+i]=complex(0,0);
for(a=0;a<=3;a++){ Qlower[k*4+i]-=m1m(a+1)*P[3-a][k]*Q[a][i][k]; Qlowerm1[k*4+i]-=m1m(a+1)*P[3-a][k]*Q1[a][i][k]; }
}}

//cout<<" QC itt_1"<<endl<<endl;

/* computing the L2-norm of the Q_i[u] deviations:  */

Qalfadev[0]=complex(0,0);

for(i=0;i<=3;i++){
  for(k=0;k<=lc-1;k++){ Qalfadev[0]+=(Qlower[k*4+i]-Qlowerm1[k*4+i])*conjugate(Qlower[k*4+i]-Qlowerm1[k*4+i]);   }//k
}//i

Qalfadev[0]=sqrt(Qalfadev[0]);

/* Qtilde_i[u] from the decreased cutoff NI-1*/
   

for(k=0;k<lc;k++){
  for(i=0;i<=3;i++){  Qtlower[k*4+i]=complex(0,0);
for(a=0;a<=3;a++){ Qtlower[k*4+i]-=m1m(a+1)*Pt[3-a][k]*Q[a][i][k];  }
}}

//cout<<" QC itt_2"<<endl<<endl;
/*computing the gluing constant*/

cl_N alfaQ=complex(0,0);

cl_N alfaQout;

/* the procedure is a bit different for even and odd values of lc, since when lc=odd division by zero can happen at u=0 */

if(ldiv(lc,2L).rem==0L ){

for(k=0;k<=lc-1;k++){ /* lc=even case, no possible division by zero */
  
  alfaQ+=1/shT[k]*( 
  (Qlower[k*4+2]-Qlower[(lc-1-k)*4+2])/Qlower[(lc-1-k)*4+0]+(Qtlower[k*4+2]-Qtlower[(lc-1-k)*4+2])/Qtlower[(lc-1-k)*4+0]-
  (Qlower[k*4+3]-Qlower[(lc-1-k)*4+3])/Qlower[(lc-1-k)*4+1]-(Qtlower[k*4+3]-Qtlower[(lc-1-k)*4+3])/Qtlower[(lc-1-k)*4+1]); 
  
  alfaQout=1/shT[k]*(Qlower[k*4+3]-Qlower[(lc-1-k)*4+3])/Qlower[(lc-1-k)*4+1];
  
//cout<<"alfaQ="<<double_approx(realpart(alfaQout))<<"+I*"<<double_approx(imagpart(alfaQout))<<endl;  
  
}/*k*/
                             
alfaQ/=(4*lc);  }else{ /* lc=odd case */
  
for(k=0;k<=lc-1;k++){ 
  
  if(k==(lc-1L)/2L){;}
  else{
  alfaQ+=1/shT[k]*( 
  (Qlower[k*4+2]-Qlower[(lc-1-k)*4+2])/Qlower[(lc-1-k)*4+0]+(Qtlower[k*4+2]-Qtlower[(lc-1-k)*4+2])/Qtlower[(lc-1-k)*4+0]-
  (Qlower[k*4+3]-Qlower[(lc-1-k)*4+3])/Qlower[(lc-1-k)*4+1]-(Qtlower[k*4+3]-Qtlower[(lc-1-k)*4+3])/Qtlower[(lc-1-k)*4+1]);
  
  alfaQout=1/shT[k]*(Qlower[k*4+3]-Qlower[(lc-1-k)*4+3])/Qlower[(lc-1-k)*4+1];
  
//cout<<"alfaQ="<<double_approx(realpart(alfaQout))<<"+I*"<<double_approx(imagpart(alfaQout))<<endl;    
  
  }/*k*/ }//internal if-else ended 
  
  
alfaQ/=(4*(lc-1L));  
  
}//if-else ends
#ifdef STRACE
/* STRACE (2026-11-28): alfaQ of this central evaluation (copied) and the four means it averages, recomputed from the
   same operands (Qlower, Qtlower, shT) by the same operations as the lines above, into block-local variables:
   [0] (Q3,Q1) on Q, [1] (Q3,Q1) on Qtilde, [2] (Q4,Q2) on Q, [3] (Q4,Q2) on Qtilde, each with the sign with which it
   enters alfaQ; the same k as above (for odd lc the middle point is skipped); alfaQ = (sum of the four means)/4.
   Per mean, the smallest and largest modulus of its pointwise estimates and the k where each is reached. */
if(estart_ok()){
  estart_alfa.clear(); estart_mean.clear(); estart_minmod.clear(); estart_maxmod.clear(); estart_mink.clear(); estart_maxk.clear();
  cl_N esum[4]; for(long int ej=0;ej<=3;ej++){ esum[ej]=complex(0,0); }
  long int ecnt=0;
  for(long int ek=0;ek<=lc-1;ek++){
    if(ldiv(lc,2L).rem!=0L && ek==(lc-1L)/2L){ continue; }
    cl_N et[4];
    et[0]= 1/shT[ek]*((Qlower[ek*4+2]-Qlower[(lc-1-ek)*4+2])/Qlower[(lc-1-ek)*4+0]);
    et[1]= 1/shT[ek]*((Qtlower[ek*4+2]-Qtlower[(lc-1-ek)*4+2])/Qtlower[(lc-1-ek)*4+0]);
    et[2]=-1/shT[ek]*((Qlower[ek*4+3]-Qlower[(lc-1-ek)*4+3])/Qlower[(lc-1-ek)*4+1]);
    et[3]=-1/shT[ek]*((Qtlower[ek*4+3]-Qtlower[(lc-1-ek)*4+3])/Qtlower[(lc-1-ek)*4+1]);
    for(long int ej=0;ej<=3;ej++){
      esum[ej]+=et[ej];
      cl_R em=abs(et[ej]);
      if(ecnt==0){ estart_minmod.push_back(em); estart_maxmod.push_back(em); estart_mink.push_back(ek); estart_maxk.push_back(ek); }
      else{ if(em<estart_minmod[ej]){ estart_minmod[ej]=em; estart_mink[ej]=ek; } if(em>estart_maxmod[ej]){ estart_maxmod[ej]=em; estart_maxk[ej]=ek; } }
    }
    ecnt++;
  }
  estart_count=ecnt;
  estart_alfa.push_back(alfaQ);
  if(ecnt>0){
    for(long int ej=0;ej<=3;ej++){ estart_mean.push_back(esum[ej]/ecnt); }
    estart_alfa.push_back((estart_mean[0]+estart_mean[1]+estart_mean[2]+estart_mean[3])/4);
  }
}
#endif
#ifdef AMPX0
/* AMPX0 (2026-11-28): in the central evaluation, alfaQ (the engine's mean, just formed; STRACE's "alfa" line above copies it)
   is replaced by the amplitude from row 2's x^0 equation; deltaP, deltaPt, deltaPv, deltaPtv and Qalfadev[1] below use it. */
{
  cl_N xEv0[4], xEv1[4]; int xf=0;
  cl_N xalfa=ampx0_alpha(Q,Qlower,Qtlower,shT,lc,c[1][0],g,alfaQ,xEv0,xEv1,&xf);
#ifdef STRACE
  if(estart_ok()){
    ampx0_tr.clear(); ampx0_tr.push_back(alfaQ); ampx0_tr.push_back(xalfa); ampx0_tr.push_back(xEv0[1]); ampx0_tr.push_back(xEv1[1]);
    ampx0_tr.push_back(c[1][0]); ampx0_tr_fail=xf;
  }
#endif
  alfaQ=xalfa;
}
#endif

//cout<<endl<<endl<<"szamitott_alfaQ="<<double_approx(realpart(alfaQ))<<"+I*"<<double_approx(imagpart(alfaQ))<<endl<<endl<<endl;

//cout<<" QC itt_3"<<endl<<endl;


for(a=0;a<=3;a++){
for(n=0;n<=lc-1;n++){ /*computing PG_a[u]-P_a[u] */
  
  deltaP[n*4+a]=Q[a][0][n]*(Qlower[(lc-1-n)*4+3]-Qlower[n*4+3]-alfaQ*shT[n]*Qlower[(lc-1-n)*4+1])
  -Q[a][1][n]*(Qlower[(lc-1-n)*4+2]-Qlower[n*4+2]+alfaQ*shT[n]*Qlower[(lc-1-n)*4+0])+
  Q[a][2][n]*(Qlower[(lc-1-n)*4+1]-Qlower[n*4+1])
  -Q[a][3][n]*(Qlower[(lc-1-n)*4+0]-Qlower[n*4+0]);
  
  
  deltaPt[n*4+a]=Q[a][0][n]*(Qtlower[(lc-1-n)*4+3]-Qtlower[n*4+3]-alfaQ*shT[n]*Qtlower[(lc-1-n)*4+1])
  -Q[a][1][n]*(Qtlower[(lc-1-n)*4+2]-Qtlower[n*4+2]+alfaQ*shT[n]*Qtlower[(lc-1-n)*4+0])+
  Q[a][2][n]*(Qtlower[(lc-1-n)*4+1]-Qtlower[n*4+1])
  -Q[a][3][n]*(Qtlower[(lc-1-n)*4+0]-Qtlower[n*4+0]);
  
  
  
  /*computing only PG_a[u] */
  
  
  
  deltaPv[n*4+a]=Q[a][0][n]*(Qlower[(lc-1-n)*4+3]-alfaQ*shT[n]*Qlower[(lc-1-n)*4+1])
  -Q[a][1][n]*(Qlower[(lc-1-n)*4+2]+alfaQ*shT[n]*Qlower[(lc-1-n)*4+0])+
  Q[a][2][n]*(Qlower[(lc-1-n)*4+1])
  -Q[a][3][n]*(Qlower[(lc-1-n)*4+0]);
  
 
  
 deltaPtv[n*4+a]=Q[a][0][n]*(Qtlower[(lc-1-n)*4+3]-alfaQ*shT[n]*Qtlower[(lc-1-n)*4+1])
  -Q[a][1][n]*(Qtlower[(lc-1-n)*4+2]+alfaQ*shT[n]*Qtlower[(lc-1-n)*4+0])+
  Q[a][2][n]*(Qtlower[(lc-1-n)*4+1])
  -Q[a][3][n]*(Qtlower[(lc-1-n)*4+0]); 
  
    		      
}/*n*/
}/*a*/

//cout<<" QC itt_3"<<endl<<endl;
/* computing the L2-norm of the deviations of the ratios "Q/Qtilde" from the guing constant*/

Qalfadev[1]=complex(0,0);

cl_N * auxA=new cl_N[1];

/* itt is szamit lc paritasa */

if(ldiv(lc,2L).rem==0){ 

for(k=0;k<=lc-1;k++){ 
  
  auxA[0]=alfaQ-((Qlower[k*4+2]-Qlower[(lc-1-k)*4+2])/Qlower[(lc-1-k)*4+0])/shT[k];
  
  Qalfadev[1]+=auxA[0]*conjugate(auxA[0]);
  
  auxA[0]=alfaQ-((Qtlower[k*4+2]-Qtlower[(lc-1-k)*4+2])/Qtlower[(lc-1-k)*4+0])/shT[k];
  
  Qalfadev[1]+=auxA[0]*conjugate(auxA[0]);
  
  auxA[0]=alfaQ+((Qlower[k*4+3]-Qlower[(lc-1-k)*4+3])/Qlower[(lc-1-k)*4+1])/shT[k];
  
  Qalfadev[1]+=auxA[0]*conjugate(auxA[0]);
  
  auxA[0]=alfaQ+((Qtlower[k*4+3]-Qtlower[(lc-1-k)*4+3])/Qtlower[(lc-1-k)*4+1])/shT[k];
  
  Qalfadev[1]+=auxA[0]*conjugate(auxA[0]);
  
}//k



Qalfadev[1]=sqrt(Qalfadev[1]);
Qalfadev[1]/=(4*lc*alfaQ);   
  
}else{
  
for(k=0;k<=lc-1;k++){ 
  
  if(k==(lc-1L)/2L){;}
  else{
  
  auxA[0]=alfaQ-((Qlower[k*4+2]-Qlower[(lc-1-k)*4+2])/Qlower[(lc-1-k)*4+0])/shT[k];
  
  Qalfadev[1]+=auxA[0]*conjugate(auxA[0]);
  
  auxA[0]=alfaQ-((Qtlower[k*4+2]-Qtlower[(lc-1-k)*4+2])/Qtlower[(lc-1-k)*4+0])/shT[k];
  
  Qalfadev[1]+=auxA[0]*conjugate(auxA[0]);
  
  auxA[0]=alfaQ+((Qlower[k*4+3]-Qlower[(lc-1-k)*4+3])/Qlower[(lc-1-k)*4+1])/shT[k];
  
  Qalfadev[1]+=auxA[0]*conjugate(auxA[0]);
  
  auxA[0]=alfaQ+((Qtlower[k*4+3]-Qtlower[(lc-1-k)*4+3])/Qtlower[(lc-1-k)*4+1])/shT[k];
  
  Qalfadev[1]+=auxA[0]*conjugate(auxA[0]); }//internal if-else ends
  
}//k 
  
  
  
Qalfadev[1]=sqrt(Qalfadev[1]);
Qalfadev[1]/=(4L*(lc-1L)*alfaQ);   
  
}//if-else ends for lc's parity

delete [] auxA;

//cout<<"Qalfadev[1]="<<Qalfadev[1]<<endl<<endl;



delete [] Qlowerm1;

for(a=0;a<=3;a++){
 for(i=0;i<=3;i++){ delete [] Q[a][i]; delete [] Q1[a][i]; }/*i*/
}/*a*/		   

for(a=0;a<=3;a++){ delete [] P[a];
                   delete [] Pt[a];} /*a*/
		   
    
}/* QconstructorUJ2LRi ended */






/*************************************************************************/
/*************************************************************************/ 
/*************************************************************************/
/*************************************************************************/
/*************************************************************************/
/*************************************************************************/ 
/*************************************************************************/
/*************************************************************************/
/*************************************************************************/ 
/*************************************************************************/
/*************************************************************************/
/*************************************************************************/
/*************************************************************************/ 
/*************************************************************************/
/*************************************************************************/
/*************************************************************************/
/*************************************************************************/ 
 
 
int main(int argc, char * argv[]) {

PT_START(pt_total);

long int i,j,k,n,a,m,b0;

//cout<<"jo"<<endl;
  
 long int pontossag=atol(argv[1]); /*working precision*/
 
 //cout<<"jo"<<endl;

float_format_t precision=float_format(pontossag);

long int N0=atol(argv[2]); /* cutoff parameter c_ {a, n} n = 0, ..., N0 */

long int NCb=atol(argv[3]);
/*cutoff parameter, the last kept term in the series of Q_ {a | i} is u^(-Mhat[i])/u^(2*NCb) */

long int NIcutoff=atol(argv[4]);/* pull down cutoff */

long int lc=atol(argv[5]); /*number of Chebyshev sampling points on the cut */

long int DH=atol(argv[6]); /* integer derivative parameter \[Epsilon] = 10^(-DH) */

long int precssf=atol(argv[7]); /* integer quit condition parameter */

long int precDelta=atol(argv[8]); /* integer quit condition parameter */

//cout<<"jo"<<endl;

long int * maxiter=new long int[1];
maxiter[0]=atol(argv[9]);/* iteration quit condition parameter, if the number of iterations is 
larger than maxiter, than the programm finishes running, and returns
the value, it obtained upto maxiter iterations */

/* The quit condition is as follows: either "number of iterations" > maxiter, 
                                      
 or the simultaneous fullfillment of two conditions is required:
                                         
|Delta^{(n)}-Delta^{(n-1)}|<10^(-precDelta) and 
"the sum of |c_{a,n}-(c_{a,n} from gluing)|^2"<10^(-precssf), 

where Delta^{(n)} is the value of the anomalous part dimension after the n-th iteration.*/

//cout<<"eddig>"<<endl;

/* filling up the oscillator quantum numbers*/
//long int nb[2];
//long int na[2];
//long int nf[4];

//nb[0]=atol(argv[10]);//n_{b_1}
//nb[1]=atol(argv[11]);//n_{b_2}

//nf[0]=atol(argv[12]);//n_{f_1}
//nf[1]=atol(argv[13]);//n_{f_2}
//nf[2]=atol(argv[14]);//n_{f_3}
//nf[3]=atol(argv[15]);//n_{f_4}

//na[0]=atol(argv[16]);//n_{a_1}
//na[1]=atol(argv[17]);//n_{a_2}

long int multiplicity; //=atol(argv[18]); /*first multiplicity*/

long int multiplicitynew;   //=1L;           /*second multiplicity*/

/* quantum numbers characterizing the state. Later each should be given from argument list */

long int S0; //=2L;

long int R1;//=1L;

long int R2;//=0L;


/* bare anomalous dimension */

long int bareDelta;//=3L;

S0=atol(argv[10]);
R1=atol(argv[11]);
R2=atol(argv[12]);
bareDelta=atol(argv[13]);

multiplicity=atol(argv[14]);
multiplicitynew=atol(argv[15]);


//exit(12);

/* and introduce the bare vector of of them */

long int bare0[4];

bare0[0]=S0;
bare0[1]=R1;
bare0[2]=R2;
bare0[3]=bareDelta;

/*coupling constant*/

cl_N g;

stringstream stext;

stext<<argv[16];

string text=stext.str();


g=cl_float((cl_R) text.c_str(),precision);

stext.str(std::string());

/*initial value of Delta=amomalous dimension in this code*/

stext<<argv[17];
cl_R Delta0=cl_float((cl_R) stext.str().c_str(),precision);

stext.str(std::string());


/*The value of N0 for the input c-arrays */

long int N0be=(argc-22)/4;


 
/*initial "real" values of c_{a,n}*/ 
 cl_R * c0[4];

for(a=0;a<=3;a++){ c0[a]=new cl_R[N0be+1]; }/*a*/

for(j=0;j<=N0be;j++){    stext<<argv[18+j]; c0[0][j]=cl_float((cl_R) stext.str().c_str(),precision); 
                         stext.str(std::string());
			 
			 stext<<argv[19+N0be+j]; c0[1][j]=cl_float((cl_R) stext.str().c_str(),precision);
                         stext.str(std::string());
			 
			 
			 stext<<argv[20+2*N0be+j]; c0[2][j]=cl_float((cl_R) stext.str().c_str(),precision); 
                         stext.str(std::string());
			 
			 
			 stext<<argv[21+3*N0be+j]; c0[3][j]=cl_float((cl_R) stext.str().c_str(),precision);
                         stext.str(std::string());
 
                      
}/*j*/
  
/* some useful constants*/

cl_N Pi=pi(precision);
cl_R two=cl_float(2,precision);
cl_R egy=cl_float(1,precision);
cl_R half=egy/two;
cl_N II=complex(0,1);

//cout<<"A3func = "<<A3func(Pi,2L,1L,7L,precision)<<endl<<endl;

//cout<<"A4func = "<<A4func(Pi,2L,1L,7L,precision)<<endl<<endl;

//cout<<"B1func = "<<B1func(Pi,2L,1L,7L,precision)<<endl<<endl;

//cout<<"B2func = "<<B2func(Pi,2L,1L,7L,precision)<<endl<<endl;

//exit(90);

  
/* "lattice constant" for differentiation */
 
 const cl_N h=expt(cl_float(10,precision),(-1)*DH);
 

/* integer values of mtilde_a */

long int mtint[4];

mtint[0]=3L+R1+R2;
mtint[1]=2L+R2;
mtint[2]=(-1L)*R2;
mtint[3]=(-1L)*(1L+R1+R2);

/* its complex valued version */

cl_N mt[4];

for(j=0;j<=3;j++){ mt[j]=cl_float((cl_I) mtint[j],precision); }//j


/* Filling Mtilde vector with its integer values DEL*/

//long int Mtint[4];

//Mtint[0]=nf[0]+2;
//Mtint[1]=nf[1]+1;
//Mtint[2]=nf[2];
//Mtint[3]=nf[3]-1;

/* a LR -symmetric formulation the double of the scaling parameter DEL */

//long int kettoLAMBDA=(1-Mtint[0]-Mtint[3]);


/* Constructing the complex valued Mtilde  */

cl_N Mt[4];

for(a=0;a<=3;a++){ Mt[a]=mt[a]-egy/cl_float(2,precision);  }


/* The double Mtilde is always integer */

long int twiceMt[4];

for(a=0;a<=3;a++){ twiceMt[a]=2L*mtint[a]-1L; }/*a*/

/* The double of mtilde */

long int twicemt[4];

for(a=0;a<=3;a++){ twicemt[a]=2L*mtint[a]; }/*a*/
  
  
  
  
  
  
  
/*The value of L DEL*/

//cl_N L=cl_float((cl_I) nf[0]+nf[1]+nf[2]+nf[3]+na[0]+na[1]-nb[0]-nb[1],precision)/two;
//long int Lint=(nf[0]+nf[1]+nf[2]+nf[3]+na[0]+na[1]-nb[0]-nb[1])/2L;

/* starting initial value for the amomalous dimension*/

cl_N Delta=cl_float(Delta0,precision);




/* Mhat at g=0 */

cl_N Mhat0[4];

Mhat0[0]=cl_float((cl_I) (5L+2L*bareDelta+S0),precision)/two;
Mhat0[1]=cl_float((cl_I) (3L+2L*bareDelta-S0),precision)/two;
Mhat0[2]=cl_float((cl_I) (S0-2L*bareDelta-1L),precision)/two;
Mhat0[3]=(-1)*cl_float((cl_I) (3L+2L*bareDelta+S0),precision)/two;


/* Mhat at the begining. I.e initial value*/

cl_N Mhat[4];

Mhat[0]=Mhat0[0]+Delta;
Mhat[1]=Mhat0[1]+Delta;
Mhat[2]=Mhat0[2]-Delta;
Mhat[3]=Mhat0[3]-Delta;



/* Filling up c_{a,n}'s with their initial values taking into account the reality conditions */
long int N0c=N0;

cl_N * c[4];



for(a=0;a<=3;a++){ c[a]=new cl_N[N0c+1];
                     
}


for(a=0;a<=3;a++){
  for(n=0;n<=N0;n++){  
    
    if(n<=N0be){/*if*/
    
    if(a==2 || a==3){  c[a][n]=II*cl_float(c0[a][n],precision);
                        }else{
                                                   c[a][n]=cl_float(c0[a][n],precision);
                                                         }/*if-a ends*/
}else{ c[a][n]=complex(0,0);
       }/*if -n ends*/
  }/*n*/
for(n=N0+1;n<=N0c;n++){
    c[a][n]=complex(0,0);
    
  }/*n*/
}/*a*/


/* c0 can be deleted */

for(a=0;a<=3;a++){ delete [] c0[a]; }/*a*/

/* define the full Delta */
  
cl_N fullDelta=cl_float((cl_I) bareDelta,precision)+Delta;

//cout<<" itt_1"<<endl<<endl;

cl_N A[4]; /* A_a */

A[0]=cl_float(1,precision);
A[1]=cl_float(1,precision);
A[2]=A3func(fullDelta,S0,R1,R2,precision);
A[3]=A4func(fullDelta,S0,R1,R2,precision);

//cout<<" itt_2"<<endl<<endl;

cl_N Af[4]; /* A^a */

for(a=0;a<=3;a++){ Af[a]=m1m(a+1)*A[3-a];     }



/* Giving the initial values for A_a and c_{a,0} */

for(a=0;a<=3;a++){
c[a][0]=A[a]/expt(g,mt[a]);
}/*a*/
 


/*  4x4 matrix: A_a*A^b */

cl_N AA[4][4];
for(a=0;a<=3;a++){ 
  for(b0=0;b0<=3;b0++){  AA[a][b0]=A[a]*Af[b0]; 
  }/*b0*/
  }/*a*/

  

cl_N B[4]; /*The B_i vector and its initialization*/

/*B_1 and B_2*/

B[0]=B1func(fullDelta,S0,R1,R2,precision);
B[1]=B2func(fullDelta,S0,R1,R2,precision);

B[2]=cl_float(1,precision);
B[3]=cl_float(1,precision);

//cout<<" itt_3"<<endl<<endl;

/* A[a] es B[i]-nel fontos volt hogy a fullDelta-val ekll oket eloallitani ez egy uj valtozo*/

/* auxiliary array for computing the dimension of true unknown vector */

long int Nch[4];

/* a=1 case */
Nch[0]=N0;
/* a=2 case */
Nch[1]=N0;
/* a=3 case */
if(1+R2<=N0) { Nch[2]=N0-1L; }else{ Nch[2]=N0;  }
/* a=4 case */
if(2+R1+R2<=N0) { Nch[3]=N0-1L; }else{ Nch[3]=N0;  }




/* The dimension of unknown components*/

long int dimV=1L+Nch[0]+Nch[1]+Nch[2]+Nch[3];




/* Fixing gauge-fixed elements of c_{a,n}  */

if(1+R2<=N0) { c[2][1+R2]=0;  }

if(2+R1+R2<=N0) { c[3][2+R1+R2]=0;  }



/*  TheB_{a|i} matrix */

cl_N BB[4][4];

/* and two other auxiliary matrix with tricial definition. See below. */
cl_N alfa[4][4];
cl_N beta[4][4];

for(a=0;a<=3;a++){ 
  for(i=0;i<=3;i++){  alfa[a][i]=Mhat[i]-Mt[a];
                      beta[a][i]=Mt[a]-Mt[i];
  BB[a][i]=II*A[a]*B[i]/(Mt[a]-Mhat[i]);
 }/*i*/
}/*a*/


/* Important auxiliary array for Fourier transformation */
int Nas[4][2]; /*Na*/

for(a=0;a<=3;a++){ 
                     Nas[a][0]=(-1)*mtint[a];  
                     Nas[a][1]=mtint[a]-1;       }/*a*/

    


/* correcting lc, if it is too small for Fourier-transformation */

int lcv[8];
 
lcv[0]=3+Nas[0][0];
lcv[1]=3+Nas[1][0];
lcv[2]=3+Nas[2][0];
lcv[3]=3+Nas[3][0];

lcv[4]=2*N0+1-Nas[0][0];
lcv[5]=2*N0+1-Nas[1][0];
lcv[6]=2*N0+1-Nas[2][0];
lcv[7]=2*N0+1-Nas[3][0];

/* finding maximum */

for(j=0;j<=7;j++){ if(lc<lcv[j]){ lc=lcv[j]; }   }//j

/* determination of sampling points */
cl_R * uA=new cl_R[lc];

for(k=0;k<lc;k++){ uA[k]=(-2)*realpart(g)*cos(realpart(Pi)*(2*k + 1)/(2*lc));
}


/*Useful auxiliary matrix for Chebyshev-T expansion */

cl_N * CT=new cl_N[lc*lc];

for(n=0;n<=lc-1;n++){ 
  for(k=0;k<=lc-1;k++){ CT[n*lc+k]=Cffunc(n,k,lc,precision);  }/*k*/
}/*n*/

/*Useful auxiliary matrix for Chebyshev-U expansion in C++ index convention*/

cl_N * CU=new cl_N[lc*lc];

for(n=0;n<=lc-1;n++){ 
  for(k=0;k<=lc-1;k++){ if(k<=lc-3){ CU[n*lc+k]=(CT[n*lc+k]-CT[n*lc+k+2])/2; }else{ CU[n*lc+k]=CT[n*lc+k]/2; }  }/*k*/
}/*n*/

/*auxiliary array for Chebyshev expansion*/
  
cl_N * suA=new cl_N[lc];

for(k=0;k<=lc-1;k++){ suA[k]=sqrt(4*g*g-uA[k]*uA[k]); }/*k*/
#ifdef AMPX0
/* AMPX0 (2026-11-28): the transform's tables for both constructors (CT, CU, Nas, suA are filled above and never written again) */
ampx0_CT=CT; ampx0_CU=CU; ampx0_Nas=Nas; ampx0_suA=suA; ampx0_failed.store(0);
#endif
  

/*useful constants*/

cl_R fel=cl_float(1,precision)/cl_float(2,precision);
cl_R mnegyed=cl_float(-1,precision)/cl_float(4,precision);

//cout<<" itt_4"<<endl<<endl;

/*cutoff parameters of the large u-expansions of Q_{a|i}[u] */


long int NQT[4];

for(j=0;j<=3;j++){ NQT[j]=NCb; }


long int NQ;


NQ=NQT[0];
  
for(j=1;j<=3;j++){ if(NQT[j]>NQ){ NQ=NQT[j]; } }/*j*/



/* definition of lmax */

long int lmax=NQ;

/* (-4)^(k) vector k=0,...,lmax+1 */

cl_N * m4k=new cl_N[lmax+2];

for(j=0;j<=lmax+1;j++){ m4k[j]=expt(cl_float(-4,precision),j);
  
}

/* (-1/4)^(n) vector n=0,..,lmax+1 */

cl_N * m1p4k=new cl_N[lmax+2];

for(j=0;j<=lmax+1;j++){ m1p4k[j]=expt(mnegyed,j);
 
}


/*auxiliary array fo computing b_{a|i,n}*/

cl_N * t41=new cl_N[lmax*(2*lmax-2)];


T41func(t41,m4k,lmax,precision);



/*auxiliary array fo computing b_{a|i,n}*/

cl_N * t2=new cl_N[(lmax+1)*(lmax-1)];


T2func(t2,m1p4k,lmax,precision);



/*auxiliary array fo computing b_{a|i,n}*/

cl_N * t1=new cl_N[(lmax+1)*(lmax-1)];


T1func(t1,m1p4k,lmax,precision);

/*auxiliary array fo computing b_{a|i,n}*/


cl_N * s1=new cl_N[(NQ-1)*(NQ+1)];


S1func2(s1,m1p4k,NQ,precision);

/*auxiliary array fo computing b_{a|i,n}*/

cl_N * s31=new cl_N[(2*NQ-1)*(NQ-1)];


S31func2(s31,m4k,NQ,precision);



/* Auxiliary array for computing the large u-expansion of P_a[u] */

cl_N * SigmaSub[4];
for(a=0;a<=3;a++) { SigmaSub[a]=new cl_N[(1+NQ)*(1+N0c)]; }

/* here twiceMt->twicemt was written*/

for(a=0;a<=3;a++){
sigmasubfunc2(SigmaSub[a],twicemt[a],N0c,NQ,g,precision);

}/*a*/


/* Integer cutoffs for imaginary "pull down process" to determine Q_i[u] at the sampling points of the cut*/

unsigned long int * NIT=new unsigned long int[4];

for(j=0;j<=3;j++){ NIT[j]=NIcutoff; }

/* intger for certain array sizes*/
long int lmaxT[4];

for(i=0;i<=3;i++) { lmaxT[i]=NQT[i]; }/*i*/
 

/*cutoff parameter used for all i for the large u-expansions of Q_{a|i}[u] */
  
NQ=NQT[0];
  
for(j=1;j<=3;j++){ if(NQT[j]>NQ){ NQ=NQT[j]; } }

/*NI=Nimax meghatarozasa */

/* Integer cutoff used for all i values as the imaginary pull down cutoff parameter for the determination of Q_i[u] at the sampling points of the cut*/

unsigned long int NI=NIT[0];
  
for(j=1;j<=3;j++){ if(NIT[j]>NI){ NI=NIT[j]; } }

//cout<<" itt_5"<<endl<<endl;


/* Auxiliary arrays for P_a[u] and Ptilde_a[u] at the sampling points of the cut */
cl_N * TXm=new cl_N[(N0+1)*lc];
cl_N * TXmi=new cl_N[(N0+1)*lc];


cl_N * Xrealaux=new cl_N[lc]; 
//cl_N * Xrealauxhalf=new cl_N[lc]; /* DEL */


for(k=0;k<=lc-1;k++){  Xrealaux[k]=X(uA[k]/g);  /*Xrealauxhalf[k]=sqrt(Xrealaux[k]);*/ }



for(n=0;n<=N0;n++){
  for(k=0;k<=lc-1;k++){ TXm[n*lc+k]=expt(Xrealaux[k],2*n); 
                      TXmi[n*lc+k]=egy/TXm[n*lc+k];  
  }/*k*/
}/*n*/

cl_N * Txmsub=new cl_N[4*lc];
cl_N * Txmsubi=new cl_N[4*lc];
//cl_N * Txmsup=new cl_N[4*lc];
//cl_N * Txmsupi=new cl_N[4*lc];

for(a=0;a<=3;a++){
  for(k=0;k<=lc-1;k++){  Txmsub[k*4+a]=expt(Xrealaux[k],mt[a]); 
                         Txmsubi[k*4+a]=egy/Txmsub[k*4+a];
			// Txmsupi[k*4+a]=expt(Xrealaux[k],mt[a]-2); /* DEL */
			// Txmsup[k*4+a]=egy/Txmsupi[k*4+a];         /* DEL */
  }/*k*/
}/*a*/


//cout<<" itt_6"<<endl<<endl;

/*Unified auxiliary array for P_a */

cl_N * PaT=new cl_N[4*lc*(N0+1)];

/*Unified auxiliary array for Ptilde_a */

cl_N * PtaT=new cl_N[4*lc*(N0+1)];


/* filling them up */

for(a=0;a<=3;a++){
 for(k=0;k<=lc-1;k++){
   for(n=0;n<=N0;n++){  PaT[(n*lc+k)*4+a]=Txmsub[k*4+a]*TXm[n*lc+k];
                        PtaT[(n*lc+k)*4+a]=Txmsubi[k*4+a]*TXmi[n*lc+k];
			   
  }/*n*/
}/*k*/ 
}/*a*/

delete [] Txmsub;
delete [] Txmsubi;
//delete [] Txmsup;
//delete [] Txmsupi;


/* Auxiliary arrays for complex shifted values  of P_a and Ptilde_a */

cl_N * TxAnm=new cl_N[lc*NI*(N0+1L)];


cl_N * XAn=new cl_N[lc*NI];

for(k=0;k<=lc-1;k++){ 
  for(n=0;n<=NI-1;n++){  XAn[n*lc+k]=XS((uA[k]+II*(n+1))/g);  }/*n*/
}/*k*/

for(m=0;m<=N0;m++){
  for(k=0;k<=lc-1;k++){ 
    for(n=0;n<=NI-1;n++){  TxAnm[(m*NI+n)*lc+k]=egy/expt(XAn[n*lc+k],2*m);  }/*n*/
  }/*k*/
}/*m*/


cl_N * TxMt=new cl_N[4*NI*lc];
cl_N * TxMft=new cl_N[4*NI*lc];

for(a=0;a<=3;a++){
  for(n=0;n<=NI-1;n++){
    for(k=0;k<=lc-1;k++){ TxMt[(n*lc+k)*4+a]=egy/expt(XAn[n*lc+k],mt[a]); 
                          TxMft[(n*lc+k)*4+a]=expt(XAn[n*lc+k],mt[a]-2);  /* DEL */
    }/*k*/
  }/*n*/
}/*a*/

delete [] XAn;

/* Unified auxiliary array to compute P_a[u_A+I*k]*/

cl_N * PujT=new cl_N[4*lc*NI*(N0+1)];


for(a=0;a<=3;a++){
  for(k=0;k<=lc-1;k++){
    for(n=0;n<=NI-1;n++){
      for(m=0;m<=N0;m++){  PujT[((m*NI+n)*lc+k)*4+a]=sqrt(uA[k]+II*(n+1))*TxMt[(n*lc+k)*4+a]*TxAnm[(m*NI+n)*lc+k];
	                    
      }/*m*/
    }/*n*/
  }/*k*/
}/*a*/

delete [] TxMt;
delete [] TxMft;
delete [] TxAnm;


/* Auxiliary arrays for the computation of the large u vales of Q_{a|i,n}*/

cl_N * TuANIn[4];
for(i=0;i<=3;i++){ TuANIn[i]=new cl_N[lc*(NQT[i]+1)]; }/*i*/

for(i=0;i<=3;i++){
for(k=0;k<=lc-1;k++){ 
  for(n=0;n<=NQT[i];n++){  TuANIn[i][n*lc+k]=egy/expt(uA[k]+II*(((int) NIT[i])+half),2*n);
      }/*n*/ 
  }/*k*/
}/*i*/

  
cl_N * TuMiMaNI=new cl_N[4*4*lc];

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){ 
    TuMiMaNI[(k*4+a)*4+i]=expt(uA[k]+II*(((int) NIT[i])+half),Mhat[i]-Mt[a]);   
}/*a*/
  }/*k*/  
}/*i*/

/* For error estimation: for the Qconstructor...cm() function arrays with NI-1 cutoff*/

cl_N * TuANInshift[4];
for(i=0;i<=3;i++){ TuANInshift[i]=new cl_N[lc*(NQT[i]+1)]; }/*i*/

for(i=0;i<=3;i++){
for(k=0;k<=lc-1;k++){ 
  for(n=0;n<=NQT[i];n++){  TuANInshift[i][n*lc+k]=egy/expt(uA[k]+II*(((int) NIT[i])-1+half),2*n);
      }/*n*/ 
  }/*k*/
}/*i*/

 
cl_N * TuMiMaNIshift=new cl_N[4*4*lc];

for(i=0;i<=3;i++){
for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){ 
    TuMiMaNIshift[(k*4+a)*4+i]=expt(uA[k]+II*(((int) NIT[i])-1+half),Mhat[i]-Mt[a]);   
}/*a*/
  }/*k*/  
}/*i*/

//cout<<" itt_7"<<endl<<endl;
/* additional auxiliary array for sinh terms in the gluing matrix */

cl_N * shT=new cl_N[lc];

for(n=0;n<=lc-1;n++){ shT[n]=sinh(2*Pi*uA[n]);  }

//cout<<" itt_8"<<endl<<endl;

/* ezutan hivhato a Qconstructor fuggveny */

/*Arrays for Q_i[u] and Qtilde_i[u] at the sampling points: Qlower[n*4+i-1]=Q_i[u_n] etc.*/
cl_N * Qlower=new cl_N[4*lc]; 
cl_N * Qtlower=new cl_N[4*lc];  

/* P_a[u_n]-(P_a[u_n] from gluing)=deltaP[n*4+a-1] , and it tilded version as well*/
cl_N * deltaP=new cl_N[4*lc]; 
cl_N * deltaPt=new cl_N[4*lc];  

/*(P_a[u_n] from gluing)=deltaP[n*4+a-1]  and it tilded version as well*/
cl_N * deltaPv; 
cl_N * deltaPtv;  

/* c_{a,2} computed back from gluing condition */

cl_N * Ev=new cl_N[4];


/**********************************************************************************************/
/* Memory allocatioin and initialization of some important Delta-dependent auxiliary arrays */
/*******************************************************************************************/

cl_N * scT[4];
cl_N * alfaais[4];
cl_N * T5[4];
cl_N * T3[4];
cl_N * S1n[4];
cl_N * S32[4];

for(i=0;i<=3;i++){  
 scT[i]=new cl_N[4*4*(NQT[i]+1)];
 alfaais[i]=new cl_N[4*(2*NQT[i]+2)];
 T5[i]=new cl_N[4*(lmaxT[i]+1)*(2*lmaxT[i]-2)];
 T3[i]=new cl_N[4*(lmaxT[i]+1)];
 S1n[i]=new cl_N[4*(NQT[i]+1)];
 S32[i]=new cl_N[4*(NQT[i]+1)*(2*NQT[i]-1)];  }/*i*/
 
 

for(i=0;i<=3;i++){


totalscTmaker2LRi(i,AA,BB,alfa,NQT[i],scT[i]);


AlfatoT2LRi(i,alfa,alfaais[i],T3[i],T5[i],S1n[i],S32[i],m1p4k,NQT[i],precision);


}/*i*/

//cout<<" itt_9"<<endl<<endl;

/* Arrays for storing some numbers for running diagnostics */
cl_N * Qalfadev=new cl_N[2] ;

cl_R * Qalfadevout=new cl_R[(maxiter[0]+1)*2];


for(i=0;i<=(maxiter[0]+1)*2-1;i++){ Qalfadevout[i]=0; }//i

/*Arrays for values of P_a[u] computed back from gluing*/
deltaPv=new cl_N[4*lc];
deltaPtv=new cl_N[4*lc];

//cout<<" itt_10"<<endl<<endl;
#ifdef ESTART_ANY
/* ESTART_ANY (2026-11-28): the side file is named; the header line of this engine call is written; the next
   QconstructorUJ2LRicm call (the start's central evaluation) is traced */
{
  const char * efn=getenv("ESTART_TRACE_FILE");
  if(efn && efn[0]){ estart_on=1; estart_path=std::string(efn); }
  estart_pid=(long int) getpid();
  if(estart_on){
    std::ostringstream eh;
    time_t etv=time(NULL); struct tm etm; char ebuf[64]; ebuf[0]=0;
    if(localtime_r(&etv,&etm)){ strftime(ebuf,sizeof(ebuf),"%Y-%m-%dT%H:%M:%S%z",&etm); }
    std::string eflags="";
#ifdef STRACE
    eflags+="\"STRACE\"";
#endif
#ifdef LUTRACE
    if(!eflags.empty()){ eflags+=", "; }
    eflags+="\"LUTRACE\"";
#endif
    eh<<"{\"kind\": \"header\", \"fmt\": \"estart-trace-1\", \"src\": \"typeI_J_omp_v2_F456_start.cpp\", \"flags\": ["<<eflags<<"]";
    eh<<", \"pid\": "<<estart_pid<<", \"time\": \""<<ebuf<<"\", \"epoch\": "<<(long int) etv<<", \"omp_max_threads\": "<<omp_get_max_threads();
    eh<<", \"prec\": "<<pontossag<<", \"N0\": "<<N0<<", \"N0in\": "<<N0be<<", \"NCb\": "<<NCb<<", \"NI\": "<<NIcutoff<<", \"lc\": "<<lc;
    eh<<", \"DH\": "<<DH<<", \"precssf\": "<<precssf<<", \"precDelta\": "<<precDelta<<", \"maxiter\": "<<maxiter[0];
    eh<<", \"S0\": "<<S0<<", \"R1\": "<<R1<<", \"R2\": "<<R2<<", \"Delta0\": "<<bareDelta;
    eh<<", \"dimV\": "<<dimV<<", \"Nch\": ["<<Nch[0]<<", "<<Nch[1]<<", "<<Nch[2]<<", "<<Nch[3]<<"]";
    eh<<", \"g\": "<<estart_c(g)<<", \"gamma\": "<<estart_c(Delta)<<", \"argc\": "<<argc<<", \"argv\": [";
    for(int eav=0;eav<argc;eav++){ eh<<(eav==0?"":", ")<<estart_q(argv[eav]); }
    eh<<"]}";
    estart_write(eh.str());
  }
}
estart_central=1;
#endif

QconstructorUJ2LRicm(Qlower,Qtlower,deltaP,deltaPt,deltaPv,deltaPtv,AA,BB,alfa,c,SigmaSub,PaT,PtaT,PujT,t1,t2,t41,T3,T5,S1n,s1,s31,S32,TuANIn,TuMiMaNI,m1p4k,g,N0,NQT,NQ,NIT,NI,lc,scT,precision,TuANInshift,TuMiMaNIshift,Qalfadev,shT);
#ifdef ESTART_ANY
estart_central=0; if(estart_on){ estart_cm_calls++; }   /* ESTART_ANY (2026-11-28): the central evaluation is done */
#endif
#ifdef STRACE
/* STRACE (2026-11-28): the line "r10" of iteration 0, from the start's central evaluation (before deltaPv is deleted) */
if(estart_on){ estart_r10(0L,c,PaT,PtaT,N0,lc,deltaPv,deltaPtv,deltaP,deltaPt,CT,CU,Nas,suA,g); }
#endif
#ifdef AMPX0
#ifdef STRACE
if(estart_on){ estart_ampx0_line(0L); }   /* AMPX0 under STRACE (2026-11-28): the line "ampx0" of iteration 0 */
#endif
#endif

//cout<<" itt_11"<<endl<<endl;

Qalfadevout[0*2+0]=realpart(Qalfadev[0]);
Qalfadevout[0*2+1]=realpart(Qalfadev[1]);

delete [] deltaPv;
delete [] deltaPtv;

/*****************************************************************/
//QconstructorUJ2LRi(Qlower,Qtlower,deltaP,deltaPt,AA,BB,alfa,c,SigmaSub,PaT,PtaT,PujT,t1,t2,t41,T3,T5,S1n,s1,s31,S32,TuANIn,TuMiMaNI,m1p4k,g,N0,NQT,NQ,NIT,NI,lc,scT,precision,shT);


/************************************************************/

/************************************************************/

/*Auxiliary array for stire the correction coming from Newton"s method*/
cl_N * dc=new cl_N[dimV];

/*Setting inital value for the errocode */
int * errorcode=new int[1];

errorcode[0]=0;


/*Initialization of the independent varoables of the problem */
cl_N * V=new cl_N[dimV];


CtoV2LR(Delta,c,bare0,V/*dimV*/,Nch,N0);
                       

/* A new copy of the true variables*/

cl_N * V0=new cl_N[dimV];

for(j=0;j<=dimV-1;j++){ V0[j]=V[j]; }/*j*/




/* Putting the inital values of the equations into a vector denoted by E */

long int dimE=dimV;

cl_N * E=new cl_N[dimE];


//if(kettoLAMBDA%2==1 || kettoLAMBDA%2==-1){
//for(a=0;a<=3;a++){ for(k=0;k<=lc-1;k++){ deltaP[k*4+a]/=Xrealauxhalf[k]; deltaPt[k*4+a]*=Xrealauxhalf[k]; }/*k*/  }/*a*/ }


QtoEtypeIInewton(E,deltaP,deltaPt,CT,CU,Nas,suA,lc,N0,g,Nch,bare0);

/*Making a copy of the equations*/

cl_N * E0=new cl_N[dimE];

for(j=0;j<=dimE-1;j++){ E0[j]=E[j]; }/*j*/
  
//for(j=0;j<=dimE-1;j++){ cout<<j<<"-->"<<double_approx(abs(E0[j]))<<endl; }/*j*/  
  
  
//exit(0);


/* An auxiliary vector for bookkeeping the realness or imaginariness of the variables*/

cl_N * PhiV=new cl_N[dimV]; 

 PhiV[0]=complex(1,0); 

for(k=0;k<=2*N0;k++){ PhiV[k]=complex(1,0); } /*Nch[0]=Nch[1]=N0 + delta 1 piece */

for(k=2*N0+1;k<=dimV-1;k++){ PhiV[k]=complex(0,1); }




/* Variable to store the norm square of c_{a,-2} computed back from gluing*/

cl_R Evnorma=888;

/*Norm square of "equations" */

cl_R Enormainf=realpart(norma2(E0,dimE));
#ifdef ESTART_ANY
/* ESTART_ANY (2026-11-28): the lines of iteration 0 (the start: E0 and Enormainf of the start's central evaluation) */
if(estart_on){ estart_iter(0L,E0,dimE,N0,Nch,bare0,Enormainf,Delta,(const cl_R *) 0,Evnorma,Qalfadev); }
#endif
#ifdef PKGSET
#ifdef STRACE
if(estart_on){ estart_pkg_line(0L,N0,bare0); }   /* PKGSET under STRACE (2026-11-28): the line "pkgset" of iteration 0 */
#endif
#endif

//cout<<"||E0||="<<Enormainf<<endl<<endl;

cl_R Enormainfold;

/* Actual value of Delta*/

cl_R Deltainf=realpart(V0[0]);


/* Variable to store the value of Delta during the iteration method */
cl_R DeltaLM;
/* Variable to store the norm squared of the equations during the iteration method */
cl_R EnormaLM;

             

long int l;

/* iteration number  */
long int * it=new long int[1];


/*Derivative matrix*/  

cl_N * DEplus=new cl_N[dimE*dimV];

/* Variable to store |Delta^{(n)}-Delta^{(n-1)}| */

cl_R DDelta=cl_float(9,precision);



/* Upper bound for the norm squared of the equations in the quit condition*/
cl_R ssfmax=expt(cl_float(10,precision),(-1)*precssf);

//exit(11);

/**********************************************************************************************************/

/* Here starts the iteration with Newton-method */

/**********************************************************************************************************/

it[0]=0L;
/* v2: workspace pre-allokacio a while Newton-ciklus ELOTT
   (egyszer foglalunk, minden iteracioban ujrafelhasznalva -> nincs CLN konstruktor/destruktor
    overhead Newton-lepesenkent)                                                               */

/* QtoDEtypeIInewton workspace a soros n=0, n=1 hivásokhoz (nincs verseny, egy szal) */
cl_N* _ser_ws_fS = new cl_N[4*lc];
cl_N* _ser_ws_fA = new cl_N[4*lc];
cl_N* _ser_ws_cS = new cl_N[4*lc];
cl_N* _ser_ws_cA = new cl_N[4*lc];

/* parallel workspace: pointer-rack + tenyleges CLN tombök (soros lefoglalas, nincs malloc-verseny) */
int _nthreads = omp_get_max_threads();
cl_N** _V_th        = new cl_N*[_nthreads];
cl_N** _c_th[4];
for(int _a=0;_a<=3;_a++) _c_th[_a] = new cl_N*[_nthreads];
cl_N** _Qlower_th   = new cl_N*[_nthreads];
cl_N** _Qtlower_th  = new cl_N*[_nthreads];
cl_N** _deltaP_th   = new cl_N*[_nthreads];
cl_N** _deltaPt_th  = new cl_N*[_nthreads];
cl_N** _ws_fS_th    = new cl_N*[_nthreads];
cl_N** _ws_fA_th    = new cl_N*[_nthreads];
cl_N** _ws_cS_th    = new cl_N*[_nthreads];
cl_N** _ws_cA_th    = new cl_N*[_nthreads];
for(int _tid=0;_tid<_nthreads;_tid++){
  _V_th[_tid]        = new cl_N[dimV];
  for(int _a=0;_a<=3;_a++) _c_th[_a][_tid] = new cl_N[N0+1];
  _Qlower_th[_tid]   = new cl_N[4*lc];
  _Qtlower_th[_tid]  = new cl_N[4*lc];
  _deltaP_th[_tid]   = new cl_N[4*lc];
  _deltaPt_th[_tid]  = new cl_N[4*lc];
  _ws_fS_th[_tid]    = new cl_N[4*lc];
  _ws_fA_th[_tid]    = new cl_N[4*lc];
  _ws_cS_th[_tid]    = new cl_N[4*lc];
  _ws_cA_th[_tid]    = new cl_N[4*lc];
}

#ifdef OPT_F6
/* F6 (2026-11-22): storage of the per-step base (the c the column loop sees for an unperturbed
   component, and ksub, Puj, P, Pt built from it); allocated once, rebuilt in every Newton step after the
   serial columns 0 and 1; read-only inside the column loop. */
F6Base f6base;
cl_N * f6c[4];
cl_N f6Delta;
for(a=0;a<=3;a++){ f6c[a]=new cl_N[N0+1];
                   f6base.ksub[a]=new cl_N[NQ+1];
                   f6base.Puj[a]=new cl_N[NI*lc];
                   f6base.P[a]=new cl_N[lc];
                   f6base.Pt[a]=new cl_N[lc]; }
#endif

PT_STOP(PT_SETUP,pt_total);

while( !( Enormainf<ssfmax && DDelta<expt(cl_float(10,precision),(-1)*precDelta) ) && it[0]<maxiter[0]){// quit conditions
PT_START(pt_step);

/* Making a copy of the norm squared of the equations obtained after the previous ietration */

Enormainfold=Enormainf;
#ifdef AMPX0
if(ampx0_failed.load()!=0){ break; }   /* AMPX0 fail closed (2026-11-28): Ev1[1] = 0 in an evaluation -> no further Newton step */
#endif
#ifdef PKGSET
if(2+R1+R2>N0){ break; }   /* PKGSET (2026-11-28): refused, 2+R1+R2 > N0 (not square) -> no Newton step */
#endif

/*********************************************************/
/* Here starts the compuation of the derivative matrix */
/********************************************************/

/* OMP: derivalt-matrix oszlop-szamitas parallelizalasa (typeI_J)
   n=0 es n=1 soroban fut (Ca0funcLR globalis tombokat modosit: Mhat,A,AA,B,BB,alfa).
   n>=2 eseten Ca0funcLR-t NEM hivjuk; az AA,BB,alfa,TuMiMaNI,scT tombokre
   csak olvasas tortenik -> thread-safe.
   Minden szal sajat munkateruleten dolgozik (elore lefoglalva, malloc-verseny nelkul):
     V_th[dimV], Delta_th, c_th[4][N0+1],
     Qlower_th[4*lc], Qtlower_th[4*lc], deltaP_th[4*lc], deltaPt_th[4*lc],
     ws_fS_th[4*lc], ws_fA_th[4*lc], ws_cS_th[4*lc], ws_cA_th[4*lc]  (QtoDEtypeIInewton ws).
   DEplus[j*dimV+n] irasa: n szal-privat -> nincsen write-race.

   FORDITAS (thread-safe CLN kotelezo!):
     g++ -std=c++11 -fopenmp -O2 \
         -I$HOME/local/cln-1.3.7-threadsafe/include \
         -L$HOME/local/cln-1.3.7-threadsafe/lib \
         -Wl,-rpath,$HOME/local/cln-1.3.7-threadsafe/lib \
         -o typeI_exec typeI_J_omp.cpp -lcln -lgmp -ljemalloc
   ELLENORZES: ldd ./typeI_exec | grep cln
     -> ~/local/cln-1.3.7-threadsafe/lib/libcln.so.6                          */

PT_START(pt_c01);
/* ── n=0 soros iteracio ────────────────────────────────────────────────────── */
{
  long int _n=0;
  V[_n]+=PhiV[_n]*h;
  VtoC2LR(V,&Delta,c,bare0,Nch,N0);
  Ca0funcLR(Delta,c,Mt,Mhat0,Mhat,A,AA,B,BB,alfa,g,precision,mt,bare0);
  for(i=0;i<=3;i++){
    for(a=0;a<=3;a++){
      for(k=0;k<=lc-1;k++){
        TuMiMaNI[(k*4+a)*4+i]=expt(uA[k]+II*(NIT[i]+half),Mhat[i]-Mt[a]);
      }/*k*/
    }/*a*/
    totalscTmaker2LRi(i,AA,BB,alfa,NQT[i],scT[i]);
    AlfatoT2LRi(i,alfa,alfaais[i],T3[i],T5[i],S1n[i],S32[i],m1p4k,NQT[i],precision);
  }/*i*/
  QconstructorUJ2LRi(Qlower,Qtlower,deltaP,deltaPt,AA,BB,alfa,c,SigmaSub,PaT,PtaT,PujT,t1,t2,t41,T3,T5,S1n,s1,s31,S32,TuANIn,TuMiMaNI,m1p4k,g,N0,NQT,NQ,NIT,NI,lc,scT,precision,shT);
  //if(kettoLAMBDA%2==1 || kettoLAMBDA%2==-1){
  //for(a=0;a<=3;a++){ for(k=0;k<=lc-1;k++){ deltaP[k*4+a]/=Xrealauxhalf[k]; deltaPt[k*4+a]*=Xrealauxhalf[k]; }/*k*/  }/*a*/ }
  { PT_START(pt_qtode);
  QtoDEtypeIInewton(DEplus,deltaP,deltaPt,CT,CU,Nas,suA,lc,N0,g,Nch,bare0,dimV,_n,_ser_ws_fS,_ser_ws_fA,_ser_ws_cS,_ser_ws_cA);
  PT_STOP(PT_QTODE,pt_qtode); }
  V[_n]-=PhiV[_n]*h;
}

/* ── n=1 soros iteracio ────────────────────────────────────────────────────── */
if(dimV>=2){
  long int _n=1;
  V[_n]+=PhiV[_n]*h;
  VtoC2LR(V,&Delta,c,bare0,Nch,N0);
  Ca0funcLR(Delta,c,Mt,Mhat0,Mhat,A,AA,B,BB,alfa,g,precision,mt,bare0);
  for(i=0;i<=3;i++){
    for(a=0;a<=3;a++){
      for(k=0;k<=lc-1;k++){
        TuMiMaNI[(k*4+a)*4+i]=expt(uA[k]+II*(NIT[i]+half),Mhat[i]-Mt[a]);
      }/*k*/
    }/*a*/
    totalscTmaker2LRi(i,AA,BB,alfa,NQT[i],scT[i]);
    AlfatoT2LRi(i,alfa,alfaais[i],T3[i],T5[i],S1n[i],S32[i],m1p4k,NQT[i],precision);
  }/*i*/
  QconstructorUJ2LRi(Qlower,Qtlower,deltaP,deltaPt,AA,BB,alfa,c,SigmaSub,PaT,PtaT,PujT,t1,t2,t41,T3,T5,S1n,s1,s31,S32,TuANIn,TuMiMaNI,m1p4k,g,N0,NQT,NQ,NIT,NI,lc,scT,precision,shT);
  //if(kettoLAMBDA%2==1 || kettoLAMBDA%2==-1){
  //for(a=0;a<=3;a++){ for(k=0;k<=lc-1;k++){ deltaP[k*4+a]/=Xrealauxhalf[k]; deltaPt[k*4+a]*=Xrealauxhalf[k]; }/*k*/  }/*a*/ }
  { PT_START(pt_qtode);
  QtoDEtypeIInewton(DEplus,deltaP,deltaPt,CT,CU,Nas,suA,lc,N0,g,Nch,bare0,dimV,_n,_ser_ws_fS,_ser_ws_fA,_ser_ws_cS,_ser_ws_cA);
  PT_STOP(PT_QTODE,pt_qtode); }
  V[_n]-=PhiV[_n]*h;
}
PT_STOP(PT_COL01,pt_c01);

#ifdef OPT_F6
/* F6 (2026-11-22): the base of this Newton step, from exactly the c the column loop below sees for an
   unperturbed component: the VtoC2LR image of the shared V as it stands now, with c[a][0] from the shared c
   (set by Ca0funcLR in column 1).  ksub by the parent's kanfunc2; Puj, P, Pt by the parent's loops. */
if(dimV>2){
  PT_START(pt_f6b);
  VtoC2LR(V,&f6Delta,f6c,bare0,Nch,N0);
  for(a=0;a<=3;a++){ f6c[a][0]=c[a][0]; }
  kanfunc2(f6base.ksub,f6c,SigmaSub,NQ,N0);
  for(a=0;a<=3;a++){
    for(k=0;k<=lc-1;k++){
      for(n=0;n<=NI-1;n++){ f6base.Puj[a][n*lc+k]=complex(0,0);
          for(m=0;m<=N0;m++){  f6base.Puj[a][n*lc+k]+=f6c[a][m]*PujT[((m*NI+n)*lc+k)*4+a];
    	  	}/*m*/
      }/*n*/
    }/*k*/
  }/*a*/
  for(a=0;a<=3;a++){
    for(k=0;k<=lc-1;k++){  f6base.P[a][k]=complex(0,0);
                         f6base.Pt[a][k]=complex(0,0);
  	for(n=0;n<=N0;n++){  f6base.P[a][k]+=f6c[a][n]*PaT[(n*lc+k)*4+a];
  	                     f6base.Pt[a][k]+=f6c[a][n]*PtaT[(n*lc+k)*4+a];
                          }/*n*/
    }/*k*/
  }/*a*/
  PT_STOP(PT_F6BASE,pt_f6b);
}
#endif

/* ── n=2..dimV-1 parhuzamos blokk ─────────────────────────────────────────── */
PT_START(pt_cge2);
#pragma omp parallel for schedule(static) if(dimV>2)
  for(n=2;n<=dimV-1;n++){
    int _tid = omp_get_thread_num();

    /* helyi mutatók a pre-allokalt tombokre (stack, olcso) */
    cl_N* V_th        = _V_th[_tid];
    cl_N* c_th[4];
    for(int _a=0;_a<=3;_a++) c_th[_a] = _c_th[_a][_tid];
    cl_N* Qlower_th   = _Qlower_th[_tid];
    cl_N* Qtlower_th  = _Qtlower_th[_tid];
    cl_N* deltaP_th   = _deltaP_th[_tid];
    cl_N* deltaPt_th  = _deltaPt_th[_tid];
    cl_N* ws_fS_th    = _ws_fS_th[_tid];
    cl_N* ws_fA_th    = _ws_fA_th[_tid];
    cl_N* ws_cS_th    = _ws_cS_th[_tid];
    cl_N* ws_cA_th    = _ws_cA_th[_tid];

    /* V_th feltoltese es perturbалаsa */
    for(long int jj=0;jj<=dimV-1;jj++) V_th[jj]=V[jj];
    V_th[n]+=PhiV[n]*h;

    cl_N Delta_th;
    VtoC2LR(V_th,&Delta_th,c_th,bare0,Nch,N0);

    /* c[a][0] erteket Ca0funcLR allitja be (n=0,1 soros futasokban);
       VtoC2LR csak c[a][1..N0]-t irja -> c[a][0]-t a soros ertekrol masoljuk */
    for(int _a=0;_a<=3;_a++) c_th[_a][0]=c[_a][0];

#ifdef OPT_F6
    /* F6: the one component a0 whose coefficient V_th[n] perturbs (the map of VtoC2LR; n >= 2 here) */
    long int f6a0;
    if(n<=N0){ f6a0=0; }else if(n<=2*N0){ f6a0=1; }else if(n<=2*N0+Nch[2]){ f6a0=2; }else{ f6a0=3; }
    QconstructorUJ2LRi(Qlower_th,Qtlower_th,deltaP_th,deltaPt_th,AA,BB,alfa,c_th,SigmaSub,PaT,PtaT,PujT,t1,t2,t41,T3,T5,S1n,s1,s31,S32,TuANIn,TuMiMaNI,m1p4k,g,N0,NQT,NQ,NIT,NI,lc,scT,precision,shT,&f6base,f6a0);
#else
    QconstructorUJ2LRi(Qlower_th,Qtlower_th,deltaP_th,deltaPt_th,AA,BB,alfa,c_th,SigmaSub,PaT,PtaT,PujT,t1,t2,t41,T3,T5,S1n,s1,s31,S32,TuANIn,TuMiMaNI,m1p4k,g,N0,NQT,NQ,NIT,NI,lc,scT,precision,shT);
#endif

    //if(kettoLAMBDA%2==1 || kettoLAMBDA%2==-1){
    //for(a=0;a<=3;a++){ for(k=0;k<=lc-1;k++){ deltaP_th[k*4+a]/=Xrealauxhalf[k]; deltaPt_th[k*4+a]*=Xrealauxhalf[k]; }/*k*/  }/*a*/ }

    { PT_START(pt_qtode);
    QtoDEtypeIInewton(DEplus,deltaP_th,deltaPt_th,CT,CU,Nas,suA,lc,N0,g,Nch,bare0,dimV,n,ws_fS_th,ws_fA_th,ws_cS_th,ws_cA_th);
    PT_STOP(PT_QTODE,pt_qtode); }
  }
PT_STOP(PT_COLGE2,pt_cge2);
#ifdef AMPX0
/* AMPX0 fail closed (2026-11-28): Ev1[1] = 0 at a displaced point -> this Jacobian is not used.  The serial columns 0 and 1 left
   Delta and c perturbed; they are restored from V0 (the iterate) as the update restores them (VtoC2LR, Ca0funcLR), and the loop ends. */
if(ampx0_failed.load()!=0){ VtoC2LR(V0,&Delta,c,bare0,Nch,N0); Ca0funcLR(Delta,c,Mt,Mhat0,Mhat,A,AA,B,BB,alfa,g,precision,mt,bare0); break; }
#endif



/* computation of the derivative matrix out of the "shifted equations" */

PT_START(pt_diff);
for(j=0;j<=dimE-1;j++){
  for(k=0;k<=dimV-1;k++){  DEplus[j*dimV+k]-=E0[j];  DEplus[j*dimV+k]/=(h*PhiV[k]);
     }/**/
}/*j*/
PT_STOP(PT_DIFF,pt_diff);



/*********************************************************/
/* Here ends the compuation of the derivative matrix */
/********************************************************/




/* Solving the linear problem to get the change of variables in the Newton-method*/


{ PT_START(pt_lin);
linsolvepE(DEplus,E0,dc,dimV);
PT_STOP(PT_LINSOLVE,pt_lin); }


/* Updating the variables with their new values */

PT_START(pt_resid);
for(j=0;j<=dimV-1;j++){      V[j]=V0[j]-dc[j];   }/*j*/


/*The computation of the new values of Delta and the c's from the updated variables*/  
  
VtoC2LR(V,&Delta,c,bare0,Nch,N0); 

/************************************************************************/
/* Computing Q_i[u] and Qtilde_i[u] and the equations from the new data*/
/*************************************************************************/



/*Computing Delta-dependent auxiliary quantities*/
Ca0funcLR(Delta,c,Mt,Mhat0,Mhat,A,AA,B,BB,alfa,g,precision,mt,bare0);

for(i=0;i<=3;i++){
  
for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){ 
    TuMiMaNI[(k*4+a)*4+i]=expt(uA[k]+II*(NIT[i]+half),Mhat[i]-Mt[a]);   
}/*a*/
  }/*k*/  
  
for(a=0;a<=3;a++){
for(k=0;k<=lc-1;k++){ 
    TuMiMaNIshift[(k*4+a)*4+i]=expt(uA[k]+II*(NIT[i]-1+half),Mhat[i]-Mt[a]);   
}/*a*/
  }/*k*/   
  

totalscTmaker2LRi(i,AA,BB,alfa,NQT[i],scT[i]);

AlfatoT2LRi(i,alfa,alfaais[i],T3[i],T5[i],S1n[i],S32[i],m1p4k,NQT[i],precision);

}/*i*/


/*variable to store the values of P_a[u] computed back from gluing condition*/
deltaPv=new cl_N[4*lc];
deltaPtv=new cl_N[4*lc];
#ifdef ESTART_ANY
estart_central=1;   /* ESTART_ANY (2026-11-28): the next QconstructorUJ2LRicm call is this Newton step's central evaluation */
#endif



/* Computing the Q_i[u], Qtilde_i[u], and the values of P_a[u] computed back from gluing condition*/
QconstructorUJ2LRicm(Qlower,Qtlower,deltaP,deltaPt,deltaPv,deltaPtv,AA,BB,alfa,c,SigmaSub,PaT,PtaT,PujT,t1,t2,t41,T3,T5,S1n,s1,s31,S32,TuANIn,TuMiMaNI,m1p4k,g,N0,NQT,NQ,NIT,NI,lc,scT,precision,TuANInshift,TuMiMaNIshift,Qalfadev,shT);
#ifdef ESTART_ANY
estart_central=0; if(estart_on){ estart_cm_calls++; }   /* ESTART_ANY (2026-11-28): the central evaluation is done */
#endif
#ifdef STRACE
/* STRACE (2026-11-28): the line "r10" of iteration it[0]+1, from this step's central evaluation */
if(estart_on){ estart_r10(it[0]+1L,c,PaT,PtaT,N0,lc,deltaPv,deltaPtv,deltaP,deltaPt,CT,CU,Nas,suA,g); }
#endif
#ifdef AMPX0
#ifdef STRACE
if(estart_on){ estart_ampx0_line(it[0]+1L); }   /* AMPX0 under STRACE (2026-11-28): the line "ampx0" of iteration it[0]+1 */
#endif
#endif


Qalfadevout[(it[0]+1)*2+0]=realpart(Qalfadev[0]);
Qalfadevout[(it[0]+1)*2+1]=realpart(Qalfadev[1]);



/* Computing the equations out of the new data */


//if(kettoLAMBDA%2==1 || kettoLAMBDA%2==-1){
//for(a=0;a<=3;a++){ for(k=0;k<=lc-1;k++){ deltaP[k*4+a]/=Xrealauxhalf[k]; deltaPt[k*4+a]*=Xrealauxhalf[k]; 
//                                         deltaPv[k*4+a]/=Xrealauxhalf[k]; deltaPtv[k*4+a]*=Xrealauxhalf[k];  
//}/*k*/  }/*a*/ }

QtoEtypeIInewton(E,deltaP,deltaPt,CT,CU,Nas,suA,lc,N0,g,Nch,bare0);

/*Computing c_{a,-2} from gluing condition*/

QtoEtypeIIcm(-1L,Ev,deltaPv,deltaPtv,CT,CU,Nas,suA,lc,g);



delete [] deltaPv;
delete [] deltaPtv;

/*Computing |Deta^{(n)}-Delta_{(n-1)}|*/

DDelta=abs(realpart(Delta)-Deltainf);


//Updating the "initial" values of the equations
for(j=0;j<=dimE-1;j++){ E0[j]=E[j]; }/*j*/
//Updating the "initial" values of the variables (unknowns)  
  for(j=0;j<=dimV-1;j++){ V0[j]=V[j]; }/*j*/ 
 //Updating the norm square of the equations   
    Enormainf=realpart(norma2(E0,dimE));
 //Updating the initial value of the  Delta  
    Deltainf=realpart(Delta);
    
    /* Computing the norm squared of c_{a,2} obtained after the iteration */
    Evnorma=realpart(norma2(Ev,4));
#ifdef ESTART_ANY
/* ESTART_ANY (2026-11-28): the lines of iteration it[0]+1 (E0, Enormainf, Delta, DDelta, Evnorma of this step, set above) */
if(estart_on){ estart_iter(it[0]+1L,E0,dimE,N0,Nch,bare0,Enormainf,Delta,&DDelta,Evnorma,Qalfadev); }
#endif
#ifdef PKGSET
#ifdef STRACE
if(estart_on){ estart_pkg_line(it[0]+1L,N0,bare0); }   /* PKGSET under STRACE (2026-11-28): the line "pkgset" of iteration it[0]+1 */
#endif
#endif
    
    
//cout<<"it[0]="<<it[0]<<endl<<endl;   
 
//cout<<endl<<"Delta ="<<Delta<<endl<<endl; 

//cout<<endl<<"DDelta ="<<DDelta<<endl<<endl; 

//cout<<endl<<"norma="<<Enormainf<<endl<<endl;


PT_STOP(PT_RESID,pt_resid);
PT_STOP(PT_STEP,pt_step);
PT_STEPREC(pt_step);

it[0]+=1L;}/*The "big" iteration ends*/
PT_START(pt_output);

#ifdef OPT_F6
for(a=0;a<=3;a++){ delete [] f6c[a]; delete [] f6base.ksub[a]; delete [] f6base.Puj[a]; delete [] f6base.P[a]; delete [] f6base.Pt[a]; }
#endif

/* v2: workspace felszabaditasa a while Newton-ciklus UTAN */
delete[] _ser_ws_fS; delete[] _ser_ws_fA; delete[] _ser_ws_cS; delete[] _ser_ws_cA;
for(int _tid=0;_tid<_nthreads;_tid++){
  delete[] _V_th[_tid];
  for(int _a=0;_a<=3;_a++) delete[] _c_th[_a][_tid];
  delete[] _Qlower_th[_tid];
  delete[] _Qtlower_th[_tid];
  delete[] _deltaP_th[_tid];
  delete[] _deltaPt_th[_tid];
  delete[] _ws_fS_th[_tid];
  delete[] _ws_fA_th[_tid];
  delete[] _ws_cS_th[_tid];
  delete[] _ws_cA_th[_tid];
}
delete[] _V_th;
for(int _a=0;_a<=3;_a++) delete[] _c_th[_a];
delete[] _Qlower_th;
delete[] _Qtlower_th;
delete[] _deltaP_th;
delete[] _deltaPt_th;
delete[] _ws_fS_th;
delete[] _ws_fA_th;
delete[] _ws_cS_th;
delete[] _ws_cA_th;


/*If the required convergence and accuracy couldn"t be reach within maxiter number of iterations, the value of errorcode variable changes from 0 to 1  */

if(it[0]==maxiter[0]){ errorcode[0]=1; }
#ifdef AMPX0
if(ampx0_failed.load()!=0){ errorcode[0]=1; }   /* AMPX0 fail closed (2026-11-28): the engine's own failure report, errorcode 1 */
#endif
#ifdef PKGSET
if(2+R1+R2>N0){ errorcode[0]=1; }   /* PKGSET refused (2026-11-28): errorcode 1 */
#endif
#ifdef ESTART_ANY
/* ESTART_ANY (2026-11-28): the last line of this engine call */
if(estart_on){ std::ostringstream eend; eend<<"{\"kind\": \"end\", \"pid\": "<<estart_pid<<", \"iterations\": "<<it[0]<<", \"errorcode\": "<<errorcode[0]<<", \"cm_calls\": "<<estart_cm_calls<<"}"; estart_write(eend.str()); }
#endif


/********************************************************************/
/* Wrinting out the data in a way, so that Mathematica could use it*/
/******************************************************************/


stringstream strm; 

strm<<"{"<<errorcode[0]<<","<<realpart(g)<<"+I*"<<imagpart(g)<<",";

strm<<"{{"<<bareDelta<<","<<S0<<","<<R1<<","<<R2<<"},{"<<multiplicity<<","<<multiplicitynew<<"}},";

//strm<<"{{"<<nb[0]<<","<<nb[1]<<",{"<<nf[0]<<","<<nf[1]<<","<<nf[2]<<","<<nf[3]<<"},"<<na[0]<<","<<na[1]<<"},"<<multiplicity<<"},";

strm<<realpart(Delta)<<"+I*"<<imagpart(Delta)<<",{";

/* c_{1,n} */

strm<<realpart(c[0][0])<<"+I*"<<imagpart(c[0][0]);

for(n=1;n<=N0;n++){ strm<<","<<realpart(c[0][n])<<"+I*"<<imagpart(c[0][n]);     }/*n*/

  
  strm<<"},{";
  
/* c_{2,n} */

strm<<realpart(c[1][0])<<"+I*"<<imagpart(c[1][0]);

for(n=1;n<=N0;n++){ strm<<","<<realpart(c[1][n])<<"+I*"<<imagpart(c[1][n]);     }/*n*/

  
  strm<<"},{"; 
  
/* c_{3,n} */

strm<<realpart(c[2][0])<<"+I*"<<imagpart(c[2][0]);

for(n=1;n<=N0;n++){ strm<<","<<realpart(c[2][n])<<"+I*"<<imagpart(c[2][n]);     }/*n*/

  
  strm<<"},{";  
  
/* c_{4,n} */

strm<<realpart(c[3][0])<<"+I*"<<imagpart(c[3][0]);

for(n=1;n<=N0;n++){ strm<<","<<realpart(c[3][n])<<"+I*"<<imagpart(c[3][n]);     }/*n*/

  
  strm<<"},{";  
  
  
/* running parameters */ 


strm<<it[0]<<","<<realpart(Enormainf)<<","<<realpart(DDelta)<<","<<N0<<","<<NCb<<","<<NIcutoff<<","<<lc<<","<<DH<<","<<pontossag<<","
<<precDelta<<","<<precssf<<","<<maxiter[0]<<","<<Evnorma<<"},{";

/*Q shift deviations*/

strm<<Qalfadevout[0*2+0];

for(i=1;i<=(it[0]+1)-1;i++){ 
  strm<<","<<Qalfadevout[i*2+0]; }//i

strm<<"},{";


/*Deviations of Q/Qtilde ratios from the gluing constant */

strm<<Qalfadevout[0*2+1];


for(i=1;i<=(it[0]+1)-1;i++){ strm<<","<<Qalfadevout[i*2+1]; }//i


strm<<"}}"; 
  
  

string textout;

textout=strm.str(); 



long int strlen=textout.length();

for(i=0;i<=strlen;i++){
 if(textout[i]=='L'){    if(i>=3 && textout[i-1]=='0' && textout[i-2]=='.' && textout[i-3]=='0' ){ textout.replace(i,1,"0"); strlen=textout.length();/*strlen-=3;*/ }  else{ textout.replace(i,1,"*10^"); strlen=textout.length();/*strlen+=3*/;} } 
}/*i*/



cout<<textout;

/* Deleting previously allocated memory*/

delete [] it;
delete [] maxiter;

delete [] Ev;

delete [] Qalfadev;
delete [] Qalfadevout;

delete [] errorcode;

for(a=0;a<=3;a++){ delete [] c[a];
                   
		   delete [] SigmaSub[a];
		   
}/*a*/


delete [] uA;
delete [] m4k;
delete [] m1p4k;

delete [] TXm;
delete [] TXmi;

delete [] PaT;
delete [] PtaT;


delete [] PujT;


for(i=0;i<=3;i++){ delete [] TuANIn[i]; }



delete [] NIT;


delete [] TuMiMaNI;

for(i=0;i<=3;i++){ delete [] TuANInshift[i]; }




delete [] TuMiMaNIshift;


delete [] Qlower;


delete [] Qtlower;


delete [] V;
delete [] V0;

delete [] E;
delete [] E0;

delete [] PhiV;

delete [] DEplus;


delete [] t41;
delete [] t2;
delete [] t1;
delete [] s1;
delete [] s31;



for(i=0;i<=3;i++){
delete [] alfaais[i];
delete [] T5[i];
delete [] T3[i];
delete [] S1n[i];
delete [] S32[i];  }




delete [] suA;
delete [] deltaP;
delete [] deltaPt;
delete [] CU;
delete [] CT;
delete [] Xrealaux;
//delete [] Xrealauxhalf; 

delete [] shT;


delete [] dc;


PT_STOP(PT_OUTPUT,pt_output);
PT_STOP(PT_TOTAL,pt_total);
#ifdef PROTO_TIMERS
proto_print_timers();
#endif


return 0;
}
/******************************************************************************************/
