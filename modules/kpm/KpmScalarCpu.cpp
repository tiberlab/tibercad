/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#include "KpmScalarCpu.h"
#include "KpmMemory.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#define KPM_CPU_AVX2 1
#define KPM_AVX2_TARGET __attribute__((target("avx2,fma")))
#endif
namespace {
struct Matrix {
  const int *rows,*columns,*mr,*mc,*me,*pr,*pc;
  const double *values,*diagonal,*re,*im;
};
bool avx2_available() {
#ifdef KPM_CPU_AVX2
  static const bool available=[] {
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
  }();
  return available;
#else
  return false;
#endif
}
// All indices are the original one-based compacted CSR indices. Packing
// appends conjugate mirror entries to each row without changing basis order.
template<bool Packed,bool Mirror,class Add>
inline void visit_row(const Matrix& h,int row,const Add& add) {
  if(Packed) {
    for(int e=h.pr[row]-1;e<h.pr[row+1]-1;++e)add(h.pc[e]-1,h.re[e],h.im[e]);
  } else {
    for(int e=h.rows[row]-1;e<h.rows[row+1]-1;++e) {
      const auto entry=static_cast<std::size_t>(e)*2;
      add(h.columns[e]-1,h.values[entry],h.values[entry+1]);
    }
    if(Mirror)for(int e=h.mr[row]-1;e<h.mr[row+1]-1;++e) {
      const auto entry=static_cast<std::size_t>(h.me[e]-1)*2;
      add(h.mc[e]-1,h.values[entry],-h.values[entry+1]);
    }
  }
}
template<int L,bool Packed,bool Mirror>
void portable_rows(const Matrix& h,int n,int first,int last,const double* input,double* previous,
    double alpha,double beta,double* inner,double* norm) {
  const auto plane=static_cast<std::size_t>(n)*L;
  for(int lane=0;lane<L;++lane){inner[lane]=0;norm[lane]=0;}
  for(int row=first;row<last;++row) {
    double re[L],im[L];
    const auto offset=static_cast<std::size_t>(row)*L;
    for(int lane=0;lane<L;++lane) {
      re[lane]=h.diagonal[row]*input[offset+lane];
      im[lane]=h.diagonal[row]*input[plane+offset+lane];
    }
    visit_row<Packed,Mirror>(h,row,[&](int col,double hr,double hi) {
      const auto neighbor=static_cast<std::size_t>(col)*L;
#pragma omp simd
      for(int lane=0;lane<L;++lane) {
        const double xr=input[neighbor+lane],xi=input[plane+neighbor+lane];
        re[lane]+=hr*xr-hi*xi;im[lane]+=hr*xi+hi*xr;
      }
    });
#pragma omp simd
    for(int lane=0;lane<L;++lane) {
      const double yr=alpha*re[lane]+beta*previous[offset+lane];
      const double yi=alpha*im[lane]+beta*previous[plane+offset+lane];
      previous[offset+lane]=yr;previous[plane+offset+lane]=yi;
      inner[lane]+=input[offset+lane]*yr+input[plane+offset+lane]*yi;
      norm[lane]+=yr*yr+yi*yi;
    }
  }
}
#ifdef KPM_CPU_AVX2
// Keep each complex vector as separate contiguous real/imaginary planes.
// No global -march flag: an older CPU never enters this function.
template<int L,bool Packed,bool Mirror>
KPM_AVX2_TARGET void avx2_rows(const Matrix& h,int n,int first,int last,const double* input,
    double* previous,double alpha,double beta,double* inner,double* norm) {
  constexpr int parts=L/4;
  const auto plane=static_cast<std::size_t>(n)*L;
  __m256d dots[parts],norms[parts];
  for(int p=0;p<parts;++p){dots[p]=_mm256_setzero_pd();norms[p]=_mm256_setzero_pd();}
  const auto a=_mm256_set1_pd(alpha),b=_mm256_set1_pd(beta);
  for(int row=first;row<last;++row) {
    const auto offset=static_cast<std::size_t>(row)*L;
    __m256d re[parts],im[parts];
    const auto diagonal=_mm256_set1_pd(h.diagonal[row]);
    for(int p=0;p<parts;++p) {
      re[p]=_mm256_mul_pd(diagonal,_mm256_loadu_pd(input+offset+4*p));
      im[p]=_mm256_mul_pd(diagonal,_mm256_loadu_pd(input+plane+offset+4*p));
    }
    // Explicit edge loops keep all AVX operations inside the targeted function;
    // a generic lambda's call operator would otherwise lose its target ISA.
    const int passes=Packed?1:(Mirror?2:1);
    for(int pass=0;pass<passes;++pass) {
      const int* rows=Packed?h.pr:(pass?h.mr:h.rows);
      const int* cols=Packed?h.pc:(pass?h.mc:h.columns);
      for(int e=rows[row]-1;e<rows[row+1]-1;++e) {
        const auto entry=static_cast<std::size_t>(Packed?e:(pass?h.me[e]-1:e));
        const auto hr=_mm256_set1_pd(Packed?h.re[entry]:h.values[2*entry]);
        const auto hi=_mm256_set1_pd(Packed?h.im[entry]:(pass?-h.values[2*entry+1]:h.values[2*entry+1]));
        const auto neighbor=static_cast<std::size_t>(cols[e]-1)*L;
        for(int p=0;p<parts;++p) {
          const auto xr=_mm256_loadu_pd(input+neighbor+4*p);
          const auto xi=_mm256_loadu_pd(input+plane+neighbor+4*p);
          re[p]=_mm256_fnmadd_pd(hi,xi,_mm256_fmadd_pd(hr,xr,re[p]));
          im[p]=_mm256_fmadd_pd(hi,xr,_mm256_fmadd_pd(hr,xi,im[p]));
        }
      }
    }
    for(int p=0;p<parts;++p) {
      const auto index=offset+4*p;
      const auto yr=_mm256_fmadd_pd(a,re[p],_mm256_mul_pd(b,_mm256_loadu_pd(previous+index)));
      const auto yi=_mm256_fmadd_pd(a,im[p],_mm256_mul_pd(b,_mm256_loadu_pd(previous+plane+index)));
      _mm256_storeu_pd(previous+index,yr);_mm256_storeu_pd(previous+plane+index,yi);
      dots[p]=_mm256_fmadd_pd(_mm256_loadu_pd(input+index),yr,dots[p]);
      dots[p]=_mm256_fmadd_pd(_mm256_loadu_pd(input+plane+index),yi,dots[p]);
      norms[p]=_mm256_fmadd_pd(yr,yr,norms[p]);norms[p]=_mm256_fmadd_pd(yi,yi,norms[p]);
    }
  }
  for(int p=0;p<parts;++p){_mm256_storeu_pd(inner+4*p,dots[p]);_mm256_storeu_pd(norm+4*p,norms[p]);}
}
#endif
template<int L,bool Packed,bool Mirror>
void rows(const Matrix& h,int n,int first,int last,const double* input,double* previous,
    double alpha,double beta,double* inner,double* norm) {
#ifdef KPM_CPU_AVX2
  if(avx2_available()){avx2_rows<L,Packed,Mirror>(h,n,first,last,input,previous,alpha,beta,inner,norm);return;}
#endif
  portable_rows<L,Packed,Mirror>(h,n,first,last,input,previous,alpha,beta,inner,norm);
}
template<int L>
void dispatch(const Matrix& h,int n,int first,int last,const double* input,double* previous,
    double alpha,double beta,double* inner,double* norm) {
  if(h.pr)rows<L,true,false>(h,n,first,last,input,previous,alpha,beta,inner,norm);
  else if(h.mr)rows<L,false,true>(h,n,first,last,input,previous,alpha,beta,inner,norm);
  else rows<L,false,false>(h,n,first,last,input,previous,alpha,beta,inner,norm);
}
}
extern "C" std::int64_t kpm_cpu_workspace_budget() {
  constexpr std::int64_t maximum=256LL*1024*1024;
  try {
    const double headroom=kpm::host_memory_headroom();
    if(std::isfinite(headroom))
      return static_cast<std::int64_t>(std::max(1.0,std::min<double>(maximum,headroom*0.25)));
  }catch(...){}
  return maximum;
}
extern "C" std::int64_t kpm_cpu_pack_budget(std::int64_t reserved) {
  try {
    const double headroom=kpm::host_memory_headroom();
    const double spare=std::isfinite(headroom)?std::max(0.0,headroom-reserved):0;
    return static_cast<std::int64_t>(std::min(256.0*1024*1024,spare*0.125));
  }catch(...){return 0;} // Optional packing must retain its low-memory fallback.
}
extern "C" const char* kpm_cpu_scalar_kernel(){return avx2_available()?"AVX2/FMA":"portable SIMD";}
extern "C" void kpm_cpu_scalar_rows(int n,int lanes,int first,int last,const int* row,const int* col,
    const void* values,const double* diagonal,const void* mr,const void* mc,const void* me,
    const void* pr,const void* pc,const void* hr,const void* hi,const double* input,double* previous,
    double alpha,double beta,double* inner,double* norm) {
  Matrix h{row,col,static_cast<const int*>(mr),static_cast<const int*>(mc),static_cast<const int*>(me),
      static_cast<const int*>(pr),static_cast<const int*>(pc),static_cast<const double*>(values),diagonal,
      static_cast<const double*>(hr),static_cast<const double*>(hi)};
  if(lanes==8)dispatch<8>(h,n,first-1,last,input,previous,alpha,beta,inner,norm);
  else dispatch<4>(h,n,first-1,last,input,previous,alpha,beta,inner,norm);
}
