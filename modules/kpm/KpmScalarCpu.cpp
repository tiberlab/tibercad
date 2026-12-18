/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#include "KpmScalarCpu.h"
#include "KpmCpuKQueue.h"
#include "KpmMemory.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>
#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#define KPM_CPU_AVX2 1
#define KPM_AVX2_TARGET __attribute__((target("avx2,fma")))
#define KPM_AVX512_TARGET __attribute__((target("avx512f,avx2,fma")))
#endif
// One TLS slot in the numeric-core DSO: the module's K controllers and
// the core's C row bridge must observe the SAME scheduler context.
extern "C" void* kpm_cpu_pool_context() {
  static thread_local kpm::cpu_tasks::Context context;
  return &context;
}
namespace {
struct FactorData {
  std::vector<int> rows,cuts,starts,columns;
  std::vector<double> re,im;
  std::int64_t edges=0,saved_products=0;
  std::size_t bytes=0;
};
struct Matrix {
  const int *rows,*columns,*mr,*mc,*me,*pr,*pc;
  const double *values,*diagonal,*re,*im;
  const int* cuts; // one-based ends of real, imaginary and complex segments
  const FactorData* factors;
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
bool avx512_available() {
#ifdef KPM_CPU_AVX2
  static const bool available=[] {
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx2") &&
        __builtin_cpu_supports("fma");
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
template<int L,bool Packed,bool Mirror,bool Real=false,bool Classified=false>
void portable_rows(const Matrix& h,int n,int first,int last,const double* input,const double* previous,double* output,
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
    if(Classified) {
      for(int e=h.pr[row]-1;e<h.cuts[3*row+0]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const double hr=h.re[e];
#pragma omp simd
        for(int lane=0;lane<L;++lane) {
          const double xr=input[neighbor+lane],xi=input[plane+neighbor+lane];
          re[lane]+=hr*xr;im[lane]+=hr*xi;
        }
      }
      for(int e=h.cuts[3*row+0]-1;e<h.cuts[3*row+1]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const double hi=h.im[e];
#pragma omp simd
        for(int lane=0;lane<L;++lane) {
          const double xr=input[neighbor+lane],xi=input[plane+neighbor+lane];
          re[lane]-=hi*xi;im[lane]+=hi*xr;
        }
      }
      for(int e=h.cuts[3*row+1]-1;e<h.cuts[3*row+2]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const double hr=h.re[e];
        const double hi=h.im[e];
#pragma omp simd
        for(int lane=0;lane<L;++lane) {
          const double xr=input[neighbor+lane],xi=input[plane+neighbor+lane];
          re[lane]+=hr*xr;im[lane]+=hr*xi;
          re[lane]-=hi*xi;im[lane]+=hi*xr;
        }
      }
    } else {
      visit_row<Packed,Mirror>(h,row,[&](int col,double hr,double hi) {
        const auto neighbor=static_cast<std::size_t>(col)*L;
#pragma omp simd
        for(int lane=0;lane<L;++lane) {
          const double xr=input[neighbor+lane],xi=input[plane+neighbor+lane];
          if(Real){re[lane]+=hr*xr;im[lane]+=hr*xi;}
          else {re[lane]+=hr*xr-hi*xi;im[lane]+=hr*xi+hi*xr;}
        }
      });
    }
#pragma omp simd
    for(int lane=0;lane<L;++lane) {
      const double yr=alpha*re[lane]+beta*previous[offset+lane];
      const double yi=alpha*im[lane]+beta*previous[plane+offset+lane];
      output[offset+lane]=yr;output[plane+offset+lane]=yi;
      inner[lane]+=input[offset+lane]*yr+input[plane+offset+lane]*yi;
      norm[lane]+=yr*yr+yi*yi;
    }
  }
}
#ifdef KPM_CPU_AVX2
// Keep each complex vector as separate contiguous real/imaginary planes.
// No global -march flag: an older CPU never enters this function.
template<int L,bool Packed,bool Mirror,bool Real=false,bool Classified=false>
KPM_AVX2_TARGET void avx2_rows(const Matrix& h,int n,int first,int last,const double* input,
    const double* previous,double* output,double alpha,double beta,double* inner,double* norm) {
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
    if(Classified) {
      for(int e=h.pr[row]-1;e<h.cuts[3*row+0]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const auto hr=_mm256_set1_pd(h.re[e]);
        for(int p=0;p<parts;++p) {
          const auto xr=_mm256_loadu_pd(input+neighbor+4*p);
          const auto xi=_mm256_loadu_pd(input+plane+neighbor+4*p);
          re[p]=_mm256_fmadd_pd(hr,xr,re[p]);
          im[p]=_mm256_fmadd_pd(hr,xi,im[p]);
        }
      }
      for(int e=h.cuts[3*row+0]-1;e<h.cuts[3*row+1]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const auto hi=_mm256_set1_pd(h.im[e]);
        for(int p=0;p<parts;++p) {
          const auto xr=_mm256_loadu_pd(input+neighbor+4*p);
          const auto xi=_mm256_loadu_pd(input+plane+neighbor+4*p);
          re[p]=_mm256_fnmadd_pd(hi,xi,re[p]);
          im[p]=_mm256_fmadd_pd(hi,xr,im[p]);
        }
      }
      for(int e=h.cuts[3*row+1]-1;e<h.cuts[3*row+2]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const auto hr=_mm256_set1_pd(h.re[e]);
        const auto hi=_mm256_set1_pd(h.im[e]);
        for(int p=0;p<parts;++p) {
          const auto xr=_mm256_loadu_pd(input+neighbor+4*p);
          const auto xi=_mm256_loadu_pd(input+plane+neighbor+4*p);
          re[p]=_mm256_fmadd_pd(hr,xr,re[p]);
          im[p]=_mm256_fmadd_pd(hr,xi,im[p]);
          re[p]=_mm256_fnmadd_pd(hi,xi,re[p]);
          im[p]=_mm256_fmadd_pd(hi,xr,im[p]);
        }
      }
    } else {
      const int passes=Packed?1:(Mirror?2:1);
      for(int pass=0;pass<passes;++pass) {
        const int* rows=Packed?h.pr:(pass?h.mr:h.rows);
        const int* cols=Packed?h.pc:(pass?h.mc:h.columns);
        for(int e=rows[row]-1;e<rows[row+1]-1;++e) {
          const auto entry=static_cast<std::size_t>(Packed?e:(pass?h.me[e]-1:e));
          const auto hr=_mm256_set1_pd(Packed?h.re[entry]:h.values[2*entry]);
          const auto hi=Real?_mm256_setzero_pd():
              _mm256_set1_pd(Packed?h.im[entry]:(pass?-h.values[2*entry+1]:h.values[2*entry+1]));
          const auto neighbor=static_cast<std::size_t>(cols[e]-1)*L;
          for(int p=0;p<parts;++p) {
            const auto xr=_mm256_loadu_pd(input+neighbor+4*p);
            const auto xi=_mm256_loadu_pd(input+plane+neighbor+4*p);
            re[p]=_mm256_fmadd_pd(hr,xr,re[p]);im[p]=_mm256_fmadd_pd(hr,xi,im[p]);
            if(!Real){re[p]=_mm256_fnmadd_pd(hi,xi,re[p]);im[p]=_mm256_fmadd_pd(hi,xr,im[p]);}
          }
        }
      }
    }
    for(int p=0;p<parts;++p) {
      const auto index=offset+4*p;
      const auto yr=_mm256_fmadd_pd(a,re[p],_mm256_mul_pd(b,_mm256_loadu_pd(previous+index)));
      const auto yi=_mm256_fmadd_pd(a,im[p],_mm256_mul_pd(b,_mm256_loadu_pd(previous+plane+index)));
      _mm256_storeu_pd(output+index,yr);_mm256_storeu_pd(output+plane+index,yi);
      dots[p]=_mm256_fmadd_pd(_mm256_loadu_pd(input+index),yr,dots[p]);
      dots[p]=_mm256_fmadd_pd(_mm256_loadu_pd(input+plane+index),yi,dots[p]);
      norms[p]=_mm256_fmadd_pd(yr,yr,norms[p]);norms[p]=_mm256_fmadd_pd(yi,yi,norms[p]);
    }
  }
  for(int p=0;p<parts;++p){_mm256_storeu_pd(inner+4*p,dots[p]);_mm256_storeu_pd(norm+4*p,norms[p]);}
}
#endif
template<int L,bool Packed,bool Mirror,bool Real=false>
void rows(const Matrix& h,int n,int first,int last,const double* input,const double* previous,double* output,
    double alpha,double beta,double* inner,double* norm) {
#ifdef KPM_CPU_AVX2
  if(avx2_available()){avx2_rows<L,Packed,Mirror,Real>(h,n,first,last,input,previous,output,alpha,beta,inner,norm);return;}
#endif
  portable_rows<L,Packed,Mirror,Real>(h,n,first,last,input,previous,output,alpha,beta,inner,norm);
}
template<int L>
void dispatch(const Matrix& h,int n,int first,int last,const double* input,const double* previous,double* output,
    double alpha,double beta,double* inner,double* norm) {
  if(h.pr)rows<L,true,false>(h,n,first,last,input,previous,output,alpha,beta,inner,norm);
  else if(h.mr)rows<L,false,true>(h,n,first,last,input,previous,output,alpha,beta,inner,norm);
  else rows<L,false,false>(h,n,first,last,input,previous,output,alpha,beta,inner,norm);
}
#ifdef KPM_CPU_AVX2
// Two independent probe tiles share each CSR index and H coefficient load.
// Keep dot/norm partials in L1 between rows so the edge loop does not need
// live reduction registers in addition to the two complex accumulator sets.
template<int L,bool Packed,bool Mirror,bool Real,bool Classified=false>
KPM_AVX2_TARGET void paired_rows(const Matrix& h,int n,int first,int last,const double* input,
    const double* previous,double* output,double alpha,double beta,double* inner,double* norm,
    std::size_t vector_stride,std::size_t past_stride,std::size_t output_stride,std::size_t partial_stride) {
  constexpr int parts=L/4;
  const auto plane=static_cast<std::size_t>(n)*L;
  for(int b=0;b<2;++b)for(int lane=0;lane<L;++lane){
    inner[b*partial_stride+lane]=0;norm[b*partial_stride+lane]=0;
  }
  const auto a=_mm256_set1_pd(alpha),beta_v=_mm256_set1_pd(beta);
  for(int row=first;row<last;++row) {
    const auto offset=static_cast<std::size_t>(row)*L;
    __m256d re[2][parts],im[2][parts];
    const auto diagonal=_mm256_set1_pd(h.diagonal[row]);
    for(int b=0;b<2;++b)for(int p=0;p<parts;++p){
      const auto pos=b*vector_stride+offset+4*p;
      re[b][p]=_mm256_mul_pd(diagonal,_mm256_loadu_pd(input+pos));
      im[b][p]=_mm256_mul_pd(diagonal,_mm256_loadu_pd(input+plane+pos));
    }
    if(Classified) {
      for(int e=h.pr[row]-1;e<h.cuts[3*row+0]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const auto hr=_mm256_set1_pd(h.re[e]);
        for(int b=0;b<2;++b)for(int p=0;p<parts;++p) {
          const auto pos=b*vector_stride+neighbor+4*p;
          const auto xr=_mm256_loadu_pd(input+pos),xi=_mm256_loadu_pd(input+plane+pos);
          re[b][p]=_mm256_fmadd_pd(hr,xr,re[b][p]);
          im[b][p]=_mm256_fmadd_pd(hr,xi,im[b][p]);
        }
      }
      for(int e=h.cuts[3*row+0]-1;e<h.cuts[3*row+1]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const auto hi=_mm256_set1_pd(h.im[e]);
        for(int b=0;b<2;++b)for(int p=0;p<parts;++p) {
          const auto pos=b*vector_stride+neighbor+4*p;
          const auto xr=_mm256_loadu_pd(input+pos),xi=_mm256_loadu_pd(input+plane+pos);
          re[b][p]=_mm256_fnmadd_pd(hi,xi,re[b][p]);
          im[b][p]=_mm256_fmadd_pd(hi,xr,im[b][p]);
        }
      }
      for(int e=h.cuts[3*row+1]-1;e<h.cuts[3*row+2]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const auto hr=_mm256_set1_pd(h.re[e]);
        const auto hi=_mm256_set1_pd(h.im[e]);
        for(int b=0;b<2;++b)for(int p=0;p<parts;++p) {
          const auto pos=b*vector_stride+neighbor+4*p;
          const auto xr=_mm256_loadu_pd(input+pos),xi=_mm256_loadu_pd(input+plane+pos);
          re[b][p]=_mm256_fmadd_pd(hr,xr,re[b][p]);
          im[b][p]=_mm256_fmadd_pd(hr,xi,im[b][p]);
          re[b][p]=_mm256_fnmadd_pd(hi,xi,re[b][p]);
          im[b][p]=_mm256_fmadd_pd(hi,xr,im[b][p]);
        }
      }
    } else {
      const int passes=Packed?1:(Mirror?2:1);
      for(int pass=0;pass<passes;++pass) {
        const int* rows=Packed?h.pr:(pass?h.mr:h.rows);
        const int* cols=Packed?h.pc:(pass?h.mc:h.columns);
        for(int e=rows[row]-1;e<rows[row+1]-1;++e) {
          const auto entry=static_cast<std::size_t>(Packed?e:(pass?h.me[e]-1:e));
          const auto hr=_mm256_set1_pd(Packed?h.re[entry]:h.values[2*entry]);
          const auto hi=Real?_mm256_setzero_pd():
              _mm256_set1_pd(Packed?h.im[entry]:(pass?-h.values[2*entry+1]:h.values[2*entry+1]));
          const auto neighbor=static_cast<std::size_t>(cols[e]-1)*L;
          for(int b=0;b<2;++b)for(int p=0;p<parts;++p) {
            const auto pos=b*vector_stride+neighbor+4*p;
            const auto xr=_mm256_loadu_pd(input+pos),xi=_mm256_loadu_pd(input+plane+pos);
            re[b][p]=_mm256_fmadd_pd(hr,xr,re[b][p]);im[b][p]=_mm256_fmadd_pd(hr,xi,im[b][p]);
            if(!Real){
              re[b][p]=_mm256_fnmadd_pd(hi,xi,re[b][p]);
              im[b][p]=_mm256_fmadd_pd(hi,xr,im[b][p]);
            }
          }
        }
      }
    }
    for(int b=0;b<2;++b)for(int p=0;p<parts;++p) {
      const auto pos=b*vector_stride+offset+4*p,part=b*partial_stride+4*p;
      const auto old=b*past_stride+offset+4*p,out=b*output_stride+offset+4*p;
      const auto yr=_mm256_fmadd_pd(a,re[b][p],_mm256_mul_pd(beta_v,_mm256_loadu_pd(previous+old)));
      const auto yi=_mm256_fmadd_pd(a,im[b][p],_mm256_mul_pd(beta_v,_mm256_loadu_pd(previous+plane+old)));
      _mm256_storeu_pd(output+out,yr);_mm256_storeu_pd(output+plane+out,yi);
      auto dot=_mm256_loadu_pd(inner+part),square=_mm256_loadu_pd(norm+part);
      dot=_mm256_fmadd_pd(_mm256_loadu_pd(input+pos),yr,dot);
      dot=_mm256_fmadd_pd(_mm256_loadu_pd(input+plane+pos),yi,dot);
      square=_mm256_fmadd_pd(yr,yr,square);square=_mm256_fmadd_pd(yi,yi,square);
      _mm256_storeu_pd(inner+part,dot);_mm256_storeu_pd(norm+part,square);
    }
  }
}
#endif
#ifdef KPM_CPU_AVX2
// A register holds all eight SIMD lanes. Single/pair variants share the same
// arithmetic; paired probes reuse H/index loads and keep dot/norm accumulators
// in registers rather than loading/storing them after every sparse row.
// Four-lane batches use masked memory accesses, including the final H row.
template<int L,int B,bool Packed,bool Mirror,bool Real,bool Classified=false>
KPM_AVX512_TARGET void wide_rows(const Matrix& h,int n,int first,int last,const double* input,
    const double* previous,double* output,double alpha,double beta,double* inner,double* norm,
    std::size_t vector_stride,std::size_t past_stride,std::size_t output_stride,std::size_t partial_stride) {
  constexpr __mmask8 mask=L==8?0xff:0x0f;
  const auto plane=static_cast<std::size_t>(n)*L;
  __m512d dots[B],norms[B];
  for(int b=0;b<B;++b){dots[b]=_mm512_setzero_pd();norms[b]=_mm512_setzero_pd();}
  const auto a=_mm512_set1_pd(alpha),beta_v=_mm512_set1_pd(beta);
  for(int row=first;row<last;++row) {
    const auto offset=static_cast<std::size_t>(row)*L;
    __m512d re[B],im[B];
    const auto diagonal=_mm512_set1_pd(h.diagonal[row]);
    for(int b=0;b<B;++b) {
      const auto pos=b*vector_stride+offset;
      re[b]=_mm512_mul_pd(diagonal,_mm512_maskz_loadu_pd(mask,input+pos));
      im[b]=_mm512_mul_pd(diagonal,_mm512_maskz_loadu_pd(mask,input+plane+pos));
    }
    if(Classified) {
      for(int e=h.pr[row]-1;e<h.cuts[3*row+0]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const auto hr=_mm512_set1_pd(h.re[e]);
        for(int b=0;b<B;++b) {
          const auto pos=b*vector_stride+neighbor;
          const auto xr=_mm512_maskz_loadu_pd(mask,input+pos);
          const auto xi=_mm512_maskz_loadu_pd(mask,input+plane+pos);
          re[b]=_mm512_fmadd_pd(hr,xr,re[b]);
          im[b]=_mm512_fmadd_pd(hr,xi,im[b]);
        }
      }
      for(int e=h.cuts[3*row+0]-1;e<h.cuts[3*row+1]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const auto hi=_mm512_set1_pd(h.im[e]);
        for(int b=0;b<B;++b) {
          const auto pos=b*vector_stride+neighbor;
          const auto xr=_mm512_maskz_loadu_pd(mask,input+pos);
          const auto xi=_mm512_maskz_loadu_pd(mask,input+plane+pos);
          re[b]=_mm512_fnmadd_pd(hi,xi,re[b]);
          im[b]=_mm512_fmadd_pd(hi,xr,im[b]);
        }
      }
      for(int e=h.cuts[3*row+1]-1;e<h.cuts[3*row+2]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const auto hr=_mm512_set1_pd(h.re[e]);
        const auto hi=_mm512_set1_pd(h.im[e]);
        for(int b=0;b<B;++b) {
          const auto pos=b*vector_stride+neighbor;
          const auto xr=_mm512_maskz_loadu_pd(mask,input+pos);
          const auto xi=_mm512_maskz_loadu_pd(mask,input+plane+pos);
          re[b]=_mm512_fmadd_pd(hr,xr,re[b]);
          im[b]=_mm512_fmadd_pd(hr,xi,im[b]);
          re[b]=_mm512_fnmadd_pd(hi,xi,re[b]);
          im[b]=_mm512_fmadd_pd(hi,xr,im[b]);
        }
      }
    } else {
      const int passes=Packed?1:(Mirror?2:1);
      for(int pass=0;pass<passes;++pass) {
        const int* rows=Packed?h.pr:(pass?h.mr:h.rows);
        const int* cols=Packed?h.pc:(pass?h.mc:h.columns);
        for(int e=rows[row]-1;e<rows[row+1]-1;++e) {
          const auto entry=static_cast<std::size_t>(Packed?e:(pass?h.me[e]-1:e));
          const auto hr=_mm512_set1_pd(Packed?h.re[entry]:h.values[2*entry]);
          const auto hi=Real?_mm512_setzero_pd():
              _mm512_set1_pd(Packed?h.im[entry]:(pass?-h.values[2*entry+1]:h.values[2*entry+1]));
          const auto neighbor=static_cast<std::size_t>(cols[e]-1)*L;
          for(int b=0;b<B;++b) {
            const auto pos=b*vector_stride+neighbor;
            const auto xr=_mm512_maskz_loadu_pd(mask,input+pos);
            const auto xi=_mm512_maskz_loadu_pd(mask,input+plane+pos);
            re[b]=_mm512_fmadd_pd(hr,xr,re[b]);im[b]=_mm512_fmadd_pd(hr,xi,im[b]);
            if(!Real) {
              re[b]=_mm512_fnmadd_pd(hi,xi,re[b]);im[b]=_mm512_fmadd_pd(hi,xr,im[b]);
            }
          }
        }
      }
    }
    for(int b=0;b<B;++b) {
      const auto pos=b*vector_stride+offset;
      const auto old=b*past_stride+offset,out=b*output_stride+offset;
      const auto yr=_mm512_fmadd_pd(a,re[b],_mm512_mul_pd(beta_v,_mm512_maskz_loadu_pd(mask,previous+old)));
      const auto yi=_mm512_fmadd_pd(a,im[b],_mm512_mul_pd(beta_v,_mm512_maskz_loadu_pd(mask,previous+plane+old)));
      _mm512_mask_storeu_pd(output+out,mask,yr);_mm512_mask_storeu_pd(output+plane+out,mask,yi);
      dots[b]=_mm512_fmadd_pd(_mm512_maskz_loadu_pd(mask,input+pos),yr,dots[b]);
      dots[b]=_mm512_fmadd_pd(_mm512_maskz_loadu_pd(mask,input+plane+pos),yi,dots[b]);
      norms[b]=_mm512_fmadd_pd(yr,yr,norms[b]);norms[b]=_mm512_fmadd_pd(yi,yi,norms[b]);
    }
  }
  for(int b=0;b<B;++b) {
    _mm512_mask_storeu_pd(inner+b*partial_stride,mask,dots[b]);
    _mm512_mask_storeu_pd(norm+b*partial_stride,mask,norms[b]);
  }
}
template<int L,bool Packed,bool Mirror,bool Real,bool Classified=false>
KPM_AVX512_TARGET void wide_single(const Matrix& h,int n,int first,int last,const double* input,
    const double* previous,double* output,double alpha,double beta,double* inner,double* norm) {
  wide_rows<L,1,Packed,Mirror,Real,Classified>(h,n,first,last,input,previous,output,alpha,beta,inner,norm,0,0,0,0);
}
template<int L,bool Packed,bool Mirror,bool Real,bool Classified=false>
KPM_AVX512_TARGET void wide_pair(const Matrix& h,int n,int first,int last,const double* input,
    const double* previous,double* output,double alpha,double beta,double* inner,double* norm,
    std::size_t vector_stride,std::size_t past_stride,std::size_t output_stride,std::size_t partial_stride) {
  wide_rows<L,2,Packed,Mirror,Real,Classified>(h,n,first,last,input,previous,output,alpha,beta,inner,norm,
      vector_stride,past_stride,output_stride,partial_stride);
}
// Four SIMD probe groups reuse one H/index traversal. This is only an
// autotuned candidate; scalar/pair tails keep every remaining probe.
template<int L,bool Packed,bool Mirror,bool Real,bool Classified=false>
KPM_AVX512_TARGET void wide_quad(const Matrix& h,int n,int first,int last,const double* input,
    const double* previous,double* output,double alpha,double beta,double* inner,double* norm,
    std::size_t vector_stride,std::size_t past_stride,std::size_t output_stride,std::size_t partial_stride) {
  wide_rows<L,4,Packed,Mirror,Real,Classified>(h,n,first,last,input,previous,output,alpha,beta,inner,norm,
      vector_stride,past_stride,output_stride,partial_stride);
}
#endif
// Group only exactly equal coefficients (up to sign). No tolerance is used.
template<int L>
void factor_portable(const Matrix& h,int n,int first,int last,int active,const double* input,
    const double* past,double* output,double alpha,double beta,double* inner,double* norm) {
  const auto plane=static_cast<std::size_t>(n)*L;
  const auto& g=*h.factors;
  std::fill_n(inner,L,0.0);std::fill_n(norm,L,0.0);
  for(int row=first;row<last;++row) {
    const auto offset=static_cast<std::size_t>(row)*L;
    double re[L]{},im[L]{};
    for(int lane=0;lane<active;++lane) {
      re[lane]=h.diagonal[row]*input[offset+lane];im[lane]=h.diagonal[row]*input[plane+offset+lane];
    }
    for(int type=0;type<3;++type)for(int group=type?g.cuts[3*row+type-1]:g.rows[row];group<g.cuts[3*row+type];++group) {
      double xr[L]{},xi[L]{};
      for(int e=g.starts[group];e<g.starts[group+1];++e) {
        const int col=g.columns[e];const auto pos=static_cast<std::size_t>(std::abs(col)-1)*L;
        const double sign=col<0?-1.0:1.0;
#pragma omp simd
        for(int lane=0;lane<active;++lane){xr[lane]+=sign*input[pos+lane];xi[lane]+=sign*input[plane+pos+lane];}
      }
#pragma omp simd
      for(int lane=0;lane<active;++lane) {
        if(type!=1){re[lane]+=g.re[group]*xr[lane];im[lane]+=g.re[group]*xi[lane];}
        if(type!=0){re[lane]-=g.im[group]*xi[lane];im[lane]+=g.im[group]*xr[lane];}
      }
    }
    for(int lane=0;lane<active;++lane) {
      const double yr=alpha*re[lane]+beta*past[offset+lane],yi=alpha*im[lane]+beta*past[plane+offset+lane];
      output[offset+lane]=yr;output[plane+offset+lane]=yi;
      inner[lane]+=input[offset+lane]*yr+input[plane+offset+lane]*yi;norm[lane]+=yr*yr+yi*yi;
    }
  }
}
#ifdef KPM_CPU_AVX2
template<int L,bool Packed,bool Mirror,bool Real,bool Classified>
KPM_AVX2_TARGET void tail_4(const Matrix& h,int n,int first,int last,const double* input,
    const double* past,double* output,double alpha,double beta,double* inner,double* norm) {
  const auto plane=static_cast<std::size_t>(n)*L;
  auto dot=_mm256_setzero_pd(),square=_mm256_setzero_pd();
  const auto a=_mm256_set1_pd(alpha),b=_mm256_set1_pd(beta);
  for(int row=first;row<last;++row) {
    const auto offset=static_cast<std::size_t>(row)*L;
    auto re=_mm256_mul_pd(_mm256_set1_pd(h.diagonal[row]),_mm256_loadu_pd(input+offset));
    auto im=_mm256_mul_pd(_mm256_set1_pd(h.diagonal[row]),_mm256_loadu_pd(input+plane+offset));
    if(Classified) {
      for(int e=h.pr[row]-1;e<h.cuts[3*row+0]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const double hr=h.re[e];
        const auto xr=_mm256_loadu_pd(input+neighbor),xi=_mm256_loadu_pd(input+plane+neighbor);
        re=_mm256_fmadd_pd(_mm256_set1_pd(hr),xr,re);im=_mm256_fmadd_pd(_mm256_set1_pd(hr),xi,im);
      }
      for(int e=h.cuts[3*row+0]-1;e<h.cuts[3*row+1]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const double hi=h.im[e];
        const auto xr=_mm256_loadu_pd(input+neighbor),xi=_mm256_loadu_pd(input+plane+neighbor);
        re=_mm256_fnmadd_pd(_mm256_set1_pd(hi),xi,re);im=_mm256_fmadd_pd(_mm256_set1_pd(hi),xr,im);
      }
      for(int e=h.cuts[3*row+1]-1;e<h.cuts[3*row+2]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const double hr=h.re[e];
        const double hi=h.im[e];
        const auto xr=_mm256_loadu_pd(input+neighbor),xi=_mm256_loadu_pd(input+plane+neighbor);
        re=_mm256_fmadd_pd(_mm256_set1_pd(hr),xr,re);im=_mm256_fmadd_pd(_mm256_set1_pd(hr),xi,im);
        re=_mm256_fnmadd_pd(_mm256_set1_pd(hi),xi,re);im=_mm256_fmadd_pd(_mm256_set1_pd(hi),xr,im);
      }
    } else {
      const int passes=Packed?1:(Mirror?2:1);
      for(int pass=0;pass<passes;++pass) {
        const int* rows=Packed?h.pr:(pass?h.mr:h.rows);
        const int* columns=Packed?h.pc:(pass?h.mc:h.columns);
        for(int e=rows[row]-1;e<rows[row+1]-1;++e) {
          const auto entry=static_cast<std::size_t>(Packed?e:(pass?h.me[e]-1:e));
          const auto neighbor=static_cast<std::size_t>(columns[e]-1)*L;
          const double hr=Packed?h.re[entry]:h.values[2*entry];
          const double hi=Real?0:(Packed?h.im[entry]:(pass?-h.values[2*entry+1]:h.values[2*entry+1]));
        const auto xr=_mm256_loadu_pd(input+neighbor),xi=_mm256_loadu_pd(input+plane+neighbor);
        re=_mm256_fmadd_pd(_mm256_set1_pd(hr),xr,re);im=_mm256_fmadd_pd(_mm256_set1_pd(hr),xi,im);
        if(!Real){
        re=_mm256_fnmadd_pd(_mm256_set1_pd(hi),xi,re);im=_mm256_fmadd_pd(_mm256_set1_pd(hi),xr,im);
        }
      }
    }
    }
    const auto yr=_mm256_fmadd_pd(a,re,_mm256_mul_pd(b,_mm256_loadu_pd(past+offset)));
    const auto yi=_mm256_fmadd_pd(a,im,_mm256_mul_pd(b,_mm256_loadu_pd(past+plane+offset)));
    _mm256_storeu_pd(output+offset,yr);_mm256_storeu_pd(output+plane+offset,yi);
    dot=_mm256_fmadd_pd(_mm256_loadu_pd(input+offset),yr,dot);
    dot=_mm256_fmadd_pd(_mm256_loadu_pd(input+plane+offset),yi,dot);
    square=_mm256_fmadd_pd(yr,yr,square);square=_mm256_fmadd_pd(yi,yi,square);
  }
  _mm256_storeu_pd(inner,dot);_mm256_storeu_pd(norm,square);
}
template<int L,bool Packed,bool Mirror,bool Real,bool Classified>
KPM_AVX2_TARGET void tail_2(const Matrix& h,int n,int first,int last,const double* input,
    const double* past,double* output,double alpha,double beta,double* inner,double* norm) {
  const auto plane=static_cast<std::size_t>(n)*L;
  auto dot=_mm256_setzero_pd(),square=_mm256_setzero_pd();
  const auto a=_mm256_set1_pd(alpha),b=_mm256_set1_pd(beta);
  for(int row=first;row<last;++row) {
    const auto offset=static_cast<std::size_t>(row)*L;
    auto value=_mm256_mul_pd(_mm256_set1_pd(h.diagonal[row]),_mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_loadu_pd(input+offset)),_mm_loadu_pd(input+plane+offset),1));
    if(Classified) {
      for(int e=h.pr[row]-1;e<h.cuts[3*row+0]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const double hr=h.re[e];
        const auto x=_mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_loadu_pd(input+neighbor)),_mm_loadu_pd(input+plane+neighbor),1);
        value=_mm256_fmadd_pd(_mm256_set1_pd(hr),x,value);
      }
      for(int e=h.cuts[3*row+0]-1;e<h.cuts[3*row+1]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const double hi=h.im[e];
        const auto x=_mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_loadu_pd(input+neighbor)),_mm_loadu_pd(input+plane+neighbor),1);
        value=_mm256_fmadd_pd(_mm256_set_pd(hi,hi,-hi,-hi),_mm256_permute2f128_pd(x,x,1),value);
      }
      for(int e=h.cuts[3*row+1]-1;e<h.cuts[3*row+2]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const double hr=h.re[e];
        const double hi=h.im[e];
        const auto x=_mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_loadu_pd(input+neighbor)),_mm_loadu_pd(input+plane+neighbor),1);
        value=_mm256_fmadd_pd(_mm256_set1_pd(hr),x,value);
        value=_mm256_fmadd_pd(_mm256_set_pd(hi,hi,-hi,-hi),_mm256_permute2f128_pd(x,x,1),value);
      }
    } else {
      const int passes=Packed?1:(Mirror?2:1);
      for(int pass=0;pass<passes;++pass) {
        const int* rows=Packed?h.pr:(pass?h.mr:h.rows);
        const int* columns=Packed?h.pc:(pass?h.mc:h.columns);
        for(int e=rows[row]-1;e<rows[row+1]-1;++e) {
          const auto entry=static_cast<std::size_t>(Packed?e:(pass?h.me[e]-1:e));
          const auto neighbor=static_cast<std::size_t>(columns[e]-1)*L;
          const double hr=Packed?h.re[entry]:h.values[2*entry];
          const double hi=Real?0:(Packed?h.im[entry]:(pass?-h.values[2*entry+1]:h.values[2*entry+1]));
        const auto x=_mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_loadu_pd(input+neighbor)),_mm_loadu_pd(input+plane+neighbor),1);
        value=_mm256_fmadd_pd(_mm256_set1_pd(hr),x,value);
        if(!Real){
        value=_mm256_fmadd_pd(_mm256_set_pd(hi,hi,-hi,-hi),_mm256_permute2f128_pd(x,x,1),value);
        }
      }
    }
    }
    const auto y=_mm256_fmadd_pd(a,value,_mm256_mul_pd(b,_mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_loadu_pd(past+offset)),_mm_loadu_pd(past+plane+offset),1)));
    _mm_storeu_pd(output+offset,_mm256_castpd256_pd128(y));
    _mm_storeu_pd(output+plane+offset,_mm256_extractf128_pd(y,1));
    dot=_mm256_fmadd_pd(_mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_loadu_pd(input+offset)),_mm_loadu_pd(input+plane+offset),1),y,dot);square=_mm256_fmadd_pd(y,y,square);
  }
  _mm_storeu_pd(inner,_mm_add_pd(_mm256_castpd256_pd128(dot),_mm256_extractf128_pd(dot,1)));
  _mm_storeu_pd(norm,_mm_add_pd(_mm256_castpd256_pd128(square),_mm256_extractf128_pd(square,1)));
}
template<int L,bool Packed,bool Mirror,bool Real,bool Classified>
KPM_AVX2_TARGET void tail_1(const Matrix& h,int n,int first,int last,const double* input,
    const double* past,double* output,double alpha,double beta,double* inner,double* norm) {
  const auto plane=static_cast<std::size_t>(n)*L;
  auto dot=_mm_setzero_pd(),square=_mm_setzero_pd();
  const auto a=_mm_set1_pd(alpha),b=_mm_set1_pd(beta);
  for(int row=first;row<last;++row) {
    const auto offset=static_cast<std::size_t>(row)*L;
    auto value=_mm_mul_pd(_mm_set1_pd(h.diagonal[row]),_mm_set_pd(input[plane+offset],input[offset]));
    if(Classified) {
      for(int e=h.pr[row]-1;e<h.cuts[3*row+0]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const double hr=h.re[e];
        const auto x=_mm_set_pd(input[plane+neighbor],input[neighbor]);
        value=_mm_fmadd_pd(_mm_set1_pd(hr),x,value);
      }
      for(int e=h.cuts[3*row+0]-1;e<h.cuts[3*row+1]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const double hi=h.im[e];
        const auto x=_mm_set_pd(input[plane+neighbor],input[neighbor]);
        value=_mm_fmadd_pd(_mm_set_pd(hi,-hi),_mm_shuffle_pd(x,x,1),value);
      }
      for(int e=h.cuts[3*row+1]-1;e<h.cuts[3*row+2]-1;++e) {
        const auto neighbor=static_cast<std::size_t>(h.pc[e]-1)*L;
        const double hr=h.re[e];
        const double hi=h.im[e];
        const auto x=_mm_set_pd(input[plane+neighbor],input[neighbor]);
        value=_mm_fmadd_pd(_mm_set1_pd(hr),x,value);
        value=_mm_fmadd_pd(_mm_set_pd(hi,-hi),_mm_shuffle_pd(x,x,1),value);
      }
    } else {
      const int passes=Packed?1:(Mirror?2:1);
      for(int pass=0;pass<passes;++pass) {
        const int* rows=Packed?h.pr:(pass?h.mr:h.rows);
        const int* columns=Packed?h.pc:(pass?h.mc:h.columns);
        for(int e=rows[row]-1;e<rows[row+1]-1;++e) {
          const auto entry=static_cast<std::size_t>(Packed?e:(pass?h.me[e]-1:e));
          const auto neighbor=static_cast<std::size_t>(columns[e]-1)*L;
          const double hr=Packed?h.re[entry]:h.values[2*entry];
          const double hi=Real?0:(Packed?h.im[entry]:(pass?-h.values[2*entry+1]:h.values[2*entry+1]));
        const auto x=_mm_set_pd(input[plane+neighbor],input[neighbor]);
        value=_mm_fmadd_pd(_mm_set1_pd(hr),x,value);
        if(!Real){
        value=_mm_fmadd_pd(_mm_set_pd(hi,-hi),_mm_shuffle_pd(x,x,1),value);
        }
      }
    }
    }
    const auto y=_mm_fmadd_pd(a,value,_mm_mul_pd(b,_mm_set_pd(past[plane+offset],past[offset])));
    output[offset]=_mm_cvtsd_f64(y);output[plane+offset]=_mm_cvtsd_f64(_mm_unpackhi_pd(y,y));
    dot=_mm_fmadd_pd(_mm_set_pd(input[plane+offset],input[offset]),y,dot);square=_mm_fmadd_pd(y,y,square);
  }
  inner[0]=_mm_cvtsd_f64(_mm_add_sd(dot,_mm_unpackhi_pd(dot,dot)));
  norm[0]=_mm_cvtsd_f64(_mm_add_sd(square,_mm_unpackhi_pd(square,square)));
}
template<int L,int B>
KPM_AVX2_TARGET void factor_base(const Matrix& h,int n,int first,int last,const double* input,
    const double* past,double* output,double alpha,double beta,double* inner,double* norm,
    std::size_t input_stride,std::size_t past_stride,std::size_t output_stride,std::size_t partial_stride) {
  constexpr int parts=L/4;
  const auto plane=static_cast<std::size_t>(n)*L;
  const auto& groups=*h.factors;
  __m256d dot[B][parts],square[B][parts];
  for(int b=0;b<B;++b)for(int part=0;part<parts;++part){dot[b][part]=_mm256_setzero_pd();square[b][part]=_mm256_setzero_pd();}
  const auto a=_mm256_set1_pd(alpha),beta_v=_mm256_set1_pd(beta);
  for(int row=first;row<last;++row) {
    const auto offset=static_cast<std::size_t>(row)*L;
    __m256d re[B][parts],im[B][parts];
    for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
      const auto pos=b*input_stride+offset+4*part;
      re[b][part]=_mm256_mul_pd(_mm256_set1_pd(h.diagonal[row]),_mm256_loadu_pd(input+pos));
      im[b][part]=_mm256_mul_pd(_mm256_set1_pd(h.diagonal[row]),_mm256_loadu_pd(input+plane+pos));
    }
    for(int group=groups.rows[row];group<groups.cuts[3*row+0];++group) {
      __m256d xr[B][parts],xi[B][parts];
      const int begin=groups.starts[group],end=groups.starts[group+1];
      int col=groups.columns[begin];
      auto neighbor=static_cast<std::size_t>(std::abs(col)-1)*L;
      for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
        const auto pos=b*input_stride+neighbor+4*part;
        xr[b][part]=_mm256_loadu_pd(input+pos);xi[b][part]=_mm256_loadu_pd(input+plane+pos);
        if(col<0){xr[b][part]=_mm256_sub_pd(_mm256_setzero_pd(),xr[b][part]);xi[b][part]=_mm256_sub_pd(_mm256_setzero_pd(),xi[b][part]);}
      }
      for(int e=begin+1;e<end;++e){
        col=groups.columns[e];neighbor=static_cast<std::size_t>(std::abs(col)-1)*L;
        for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
          const auto pos=b*input_stride+neighbor+4*part;
          const auto r=_mm256_loadu_pd(input+pos),i=_mm256_loadu_pd(input+plane+pos);
          if(col<0){xr[b][part]=_mm256_sub_pd(xr[b][part],r);xi[b][part]=_mm256_sub_pd(xi[b][part],i);}
          else {xr[b][part]=_mm256_add_pd(xr[b][part],r);xi[b][part]=_mm256_add_pd(xi[b][part],i);}
        }
      }
      const auto hr=_mm256_set1_pd(groups.re[group]);
      for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
        re[b][part]=_mm256_fmadd_pd(hr,xr[b][part],re[b][part]);im[b][part]=_mm256_fmadd_pd(hr,xi[b][part],im[b][part]);
      }
    }
    for(int group=groups.cuts[3*row+0];group<groups.cuts[3*row+1];++group) {
      __m256d xr[B][parts],xi[B][parts];
      const int begin=groups.starts[group],end=groups.starts[group+1];
      int col=groups.columns[begin];
      auto neighbor=static_cast<std::size_t>(std::abs(col)-1)*L;
      for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
        const auto pos=b*input_stride+neighbor+4*part;
        xr[b][part]=_mm256_loadu_pd(input+pos);xi[b][part]=_mm256_loadu_pd(input+plane+pos);
        if(col<0){xr[b][part]=_mm256_sub_pd(_mm256_setzero_pd(),xr[b][part]);xi[b][part]=_mm256_sub_pd(_mm256_setzero_pd(),xi[b][part]);}
      }
      for(int e=begin+1;e<end;++e){
        col=groups.columns[e];neighbor=static_cast<std::size_t>(std::abs(col)-1)*L;
        for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
          const auto pos=b*input_stride+neighbor+4*part;
          const auto r=_mm256_loadu_pd(input+pos),i=_mm256_loadu_pd(input+plane+pos);
          if(col<0){xr[b][part]=_mm256_sub_pd(xr[b][part],r);xi[b][part]=_mm256_sub_pd(xi[b][part],i);}
          else {xr[b][part]=_mm256_add_pd(xr[b][part],r);xi[b][part]=_mm256_add_pd(xi[b][part],i);}
        }
      }
      const auto hi=_mm256_set1_pd(groups.im[group]);
      for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
        re[b][part]=_mm256_fnmadd_pd(hi,xi[b][part],re[b][part]);im[b][part]=_mm256_fmadd_pd(hi,xr[b][part],im[b][part]);
      }
    }
    for(int group=groups.cuts[3*row+1];group<groups.cuts[3*row+2];++group) {
      __m256d xr[B][parts],xi[B][parts];
      const int begin=groups.starts[group],end=groups.starts[group+1];
      int col=groups.columns[begin];
      auto neighbor=static_cast<std::size_t>(std::abs(col)-1)*L;
      for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
        const auto pos=b*input_stride+neighbor+4*part;
        xr[b][part]=_mm256_loadu_pd(input+pos);xi[b][part]=_mm256_loadu_pd(input+plane+pos);
        if(col<0){xr[b][part]=_mm256_sub_pd(_mm256_setzero_pd(),xr[b][part]);xi[b][part]=_mm256_sub_pd(_mm256_setzero_pd(),xi[b][part]);}
      }
      for(int e=begin+1;e<end;++e){
        col=groups.columns[e];neighbor=static_cast<std::size_t>(std::abs(col)-1)*L;
        for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
          const auto pos=b*input_stride+neighbor+4*part;
          const auto r=_mm256_loadu_pd(input+pos),i=_mm256_loadu_pd(input+plane+pos);
          if(col<0){xr[b][part]=_mm256_sub_pd(xr[b][part],r);xi[b][part]=_mm256_sub_pd(xi[b][part],i);}
          else {xr[b][part]=_mm256_add_pd(xr[b][part],r);xi[b][part]=_mm256_add_pd(xi[b][part],i);}
        }
      }
      const auto hr=_mm256_set1_pd(groups.re[group]);
      const auto hi=_mm256_set1_pd(groups.im[group]);
      for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
        re[b][part]=_mm256_fmadd_pd(hr,xr[b][part],re[b][part]);im[b][part]=_mm256_fmadd_pd(hr,xi[b][part],im[b][part]);
        re[b][part]=_mm256_fnmadd_pd(hi,xi[b][part],re[b][part]);im[b][part]=_mm256_fmadd_pd(hi,xr[b][part],im[b][part]);
      }
    }
    for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
      const auto pos=b*input_stride+offset+4*part,old=b*past_stride+offset+4*part,out=b*output_stride+offset+4*part;
      const auto yr=_mm256_fmadd_pd(a,re[b][part],_mm256_mul_pd(beta_v,_mm256_loadu_pd(past+old)));
      const auto yi=_mm256_fmadd_pd(a,im[b][part],_mm256_mul_pd(beta_v,_mm256_loadu_pd(past+plane+old)));
      _mm256_storeu_pd(output+out,yr);_mm256_storeu_pd(output+plane+out,yi);
      dot[b][part]=_mm256_fmadd_pd(_mm256_loadu_pd(input+pos),yr,dot[b][part]);
      dot[b][part]=_mm256_fmadd_pd(_mm256_loadu_pd(input+plane+pos),yi,dot[b][part]);
      square[b][part]=_mm256_fmadd_pd(yr,yr,square[b][part]);square[b][part]=_mm256_fmadd_pd(yi,yi,square[b][part]);
    }
  }
  for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
    _mm256_storeu_pd(inner+b*partial_stride+4*part,dot[b][part]);_mm256_storeu_pd(norm+b*partial_stride+4*part,square[b][part]);
  }
}
template<int L>
KPM_AVX2_TARGET void factor_base_single(const Matrix& h,int n,int first,int last,const double* input,
    const double* past,double* output,double alpha,double beta,double* inner,double* norm){
  factor_base<L,1>(h,n,first,last,input,past,output,alpha,beta,inner,norm,0,0,0,0);
}
template<int L,int B>
KPM_AVX512_TARGET void factor_wide(const Matrix& h,int n,int first,int last,const double* input,
    const double* past,double* output,double alpha,double beta,double* inner,double* norm,
    std::size_t input_stride,std::size_t past_stride,std::size_t output_stride,std::size_t partial_stride) {
  constexpr int parts=1;
  constexpr __mmask8 mask=L==8?0xff:0x0f;
  const auto plane=static_cast<std::size_t>(n)*L;
  const auto& groups=*h.factors;
  __m512d dot[B][parts],square[B][parts];
  for(int b=0;b<B;++b)for(int part=0;part<parts;++part){dot[b][part]=_mm512_setzero_pd();square[b][part]=_mm512_setzero_pd();}
  const auto a=_mm512_set1_pd(alpha),beta_v=_mm512_set1_pd(beta);
  for(int row=first;row<last;++row) {
    const auto offset=static_cast<std::size_t>(row)*L;
    __m512d re[B][parts],im[B][parts];
    for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
      const auto pos=b*input_stride+offset+4*part;
      re[b][part]=_mm512_mul_pd(_mm512_set1_pd(h.diagonal[row]),_mm512_maskz_loadu_pd(mask,input+pos));
      im[b][part]=_mm512_mul_pd(_mm512_set1_pd(h.diagonal[row]),_mm512_maskz_loadu_pd(mask,input+plane+pos));
    }
    for(int group=groups.rows[row];group<groups.cuts[3*row+0];++group) {
      __m512d xr[B][parts],xi[B][parts];
      const int begin=groups.starts[group],end=groups.starts[group+1];
      int col=groups.columns[begin];
      auto neighbor=static_cast<std::size_t>(std::abs(col)-1)*L;
      for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
        const auto pos=b*input_stride+neighbor+4*part;
        xr[b][part]=_mm512_maskz_loadu_pd(mask,input+pos);xi[b][part]=_mm512_maskz_loadu_pd(mask,input+plane+pos);
        if(col<0){xr[b][part]=_mm512_sub_pd(_mm512_setzero_pd(),xr[b][part]);xi[b][part]=_mm512_sub_pd(_mm512_setzero_pd(),xi[b][part]);}
      }
      for(int e=begin+1;e<end;++e){
        col=groups.columns[e];neighbor=static_cast<std::size_t>(std::abs(col)-1)*L;
        for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
          const auto pos=b*input_stride+neighbor+4*part;
          const auto r=_mm512_maskz_loadu_pd(mask,input+pos),i=_mm512_maskz_loadu_pd(mask,input+plane+pos);
          if(col<0){xr[b][part]=_mm512_sub_pd(xr[b][part],r);xi[b][part]=_mm512_sub_pd(xi[b][part],i);}
          else {xr[b][part]=_mm512_add_pd(xr[b][part],r);xi[b][part]=_mm512_add_pd(xi[b][part],i);}
        }
      }
      const auto hr=_mm512_set1_pd(groups.re[group]);
      for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
        re[b][part]=_mm512_fmadd_pd(hr,xr[b][part],re[b][part]);im[b][part]=_mm512_fmadd_pd(hr,xi[b][part],im[b][part]);
      }
    }
    for(int group=groups.cuts[3*row+0];group<groups.cuts[3*row+1];++group) {
      __m512d xr[B][parts],xi[B][parts];
      const int begin=groups.starts[group],end=groups.starts[group+1];
      int col=groups.columns[begin];
      auto neighbor=static_cast<std::size_t>(std::abs(col)-1)*L;
      for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
        const auto pos=b*input_stride+neighbor+4*part;
        xr[b][part]=_mm512_maskz_loadu_pd(mask,input+pos);xi[b][part]=_mm512_maskz_loadu_pd(mask,input+plane+pos);
        if(col<0){xr[b][part]=_mm512_sub_pd(_mm512_setzero_pd(),xr[b][part]);xi[b][part]=_mm512_sub_pd(_mm512_setzero_pd(),xi[b][part]);}
      }
      for(int e=begin+1;e<end;++e){
        col=groups.columns[e];neighbor=static_cast<std::size_t>(std::abs(col)-1)*L;
        for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
          const auto pos=b*input_stride+neighbor+4*part;
          const auto r=_mm512_maskz_loadu_pd(mask,input+pos),i=_mm512_maskz_loadu_pd(mask,input+plane+pos);
          if(col<0){xr[b][part]=_mm512_sub_pd(xr[b][part],r);xi[b][part]=_mm512_sub_pd(xi[b][part],i);}
          else {xr[b][part]=_mm512_add_pd(xr[b][part],r);xi[b][part]=_mm512_add_pd(xi[b][part],i);}
        }
      }
      const auto hi=_mm512_set1_pd(groups.im[group]);
      for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
        re[b][part]=_mm512_fnmadd_pd(hi,xi[b][part],re[b][part]);im[b][part]=_mm512_fmadd_pd(hi,xr[b][part],im[b][part]);
      }
    }
    for(int group=groups.cuts[3*row+1];group<groups.cuts[3*row+2];++group) {
      __m512d xr[B][parts],xi[B][parts];
      const int begin=groups.starts[group],end=groups.starts[group+1];
      int col=groups.columns[begin];
      auto neighbor=static_cast<std::size_t>(std::abs(col)-1)*L;
      for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
        const auto pos=b*input_stride+neighbor+4*part;
        xr[b][part]=_mm512_maskz_loadu_pd(mask,input+pos);xi[b][part]=_mm512_maskz_loadu_pd(mask,input+plane+pos);
        if(col<0){xr[b][part]=_mm512_sub_pd(_mm512_setzero_pd(),xr[b][part]);xi[b][part]=_mm512_sub_pd(_mm512_setzero_pd(),xi[b][part]);}
      }
      for(int e=begin+1;e<end;++e){
        col=groups.columns[e];neighbor=static_cast<std::size_t>(std::abs(col)-1)*L;
        for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
          const auto pos=b*input_stride+neighbor+4*part;
          const auto r=_mm512_maskz_loadu_pd(mask,input+pos),i=_mm512_maskz_loadu_pd(mask,input+plane+pos);
          if(col<0){xr[b][part]=_mm512_sub_pd(xr[b][part],r);xi[b][part]=_mm512_sub_pd(xi[b][part],i);}
          else {xr[b][part]=_mm512_add_pd(xr[b][part],r);xi[b][part]=_mm512_add_pd(xi[b][part],i);}
        }
      }
      const auto hr=_mm512_set1_pd(groups.re[group]);
      const auto hi=_mm512_set1_pd(groups.im[group]);
      for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
        re[b][part]=_mm512_fmadd_pd(hr,xr[b][part],re[b][part]);im[b][part]=_mm512_fmadd_pd(hr,xi[b][part],im[b][part]);
        re[b][part]=_mm512_fnmadd_pd(hi,xi[b][part],re[b][part]);im[b][part]=_mm512_fmadd_pd(hi,xr[b][part],im[b][part]);
      }
    }
    for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
      const auto pos=b*input_stride+offset+4*part,old=b*past_stride+offset+4*part,out=b*output_stride+offset+4*part;
      const auto yr=_mm512_fmadd_pd(a,re[b][part],_mm512_mul_pd(beta_v,_mm512_maskz_loadu_pd(mask,past+old)));
      const auto yi=_mm512_fmadd_pd(a,im[b][part],_mm512_mul_pd(beta_v,_mm512_maskz_loadu_pd(mask,past+plane+old)));
      _mm512_mask_storeu_pd(output+out,mask,yr);_mm512_mask_storeu_pd(output+plane+out,mask,yi);
      dot[b][part]=_mm512_fmadd_pd(_mm512_maskz_loadu_pd(mask,input+pos),yr,dot[b][part]);
      dot[b][part]=_mm512_fmadd_pd(_mm512_maskz_loadu_pd(mask,input+plane+pos),yi,dot[b][part]);
      square[b][part]=_mm512_fmadd_pd(yr,yr,square[b][part]);square[b][part]=_mm512_fmadd_pd(yi,yi,square[b][part]);
    }
  }
  for(int b=0;b<B;++b)for(int part=0;part<parts;++part){
    _mm512_mask_storeu_pd(inner+b*partial_stride+4*part,mask,dot[b][part]);_mm512_mask_storeu_pd(norm+b*partial_stride+4*part,mask,square[b][part]);
  }
}
template<int L>
KPM_AVX512_TARGET void factor_wide_single(const Matrix& h,int n,int first,int last,const double* input,
    const double* past,double* output,double alpha,double beta,double* inner,double* norm){
  factor_wide<L,1>(h,n,first,last,input,past,output,alpha,beta,inner,norm,0,0,0,0);
}
#endif
template<int L,bool Packed,bool Mirror,bool Real,bool Classified>
void tail_rows(const Matrix& h,int n,int first,int last,int active,const double* input,
    const double* past,double* output,double alpha,double beta,double* inner,double* norm) {
  std::fill_n(inner,L,0.0);std::fill_n(norm,L,0.0);
  if(h.factors)factor_portable<L>(h,n,first,last,active,input,past,output,alpha,beta,inner,norm);
  else {
#ifdef KPM_CPU_AVX2
    if(avx2_available()) {
      int offset=0;
      if(active>=4){tail_4<L,Packed,Mirror,Real,Classified>(h,n,first,last,input,past,output,alpha,beta,inner,norm);offset=4;}
      if(active-offset>=2){tail_2<L,Packed,Mirror,Real,Classified>(h,n,first,last,input+offset,past+offset,
          output+offset,alpha,beta,inner+offset,norm+offset);offset+=2;}
      if(active>offset)tail_1<L,Packed,Mirror,Real,Classified>(h,n,first,last,input+offset,past+offset,
          output+offset,alpha,beta,inner+offset,norm+offset);
    } else
#endif
    {
      const auto plane=static_cast<std::size_t>(n)*L;
      for(int row=first;row<last;++row) {
        const auto offset=static_cast<std::size_t>(row)*L;
        double re[L]{},im[L]{};
        for(int lane=0;lane<active;++lane){re[lane]=h.diagonal[row]*input[offset+lane];im[lane]=h.diagonal[row]*input[plane+offset+lane];}
        // The portable tail also avoids arithmetic on every padded lane.
        visit_row<Packed,Mirror>(h,row,[&](int col,double hr,double hi) {
          const auto pos=static_cast<std::size_t>(col)*L;
          for(int lane=0;lane<active;++lane){
            re[lane]+=hr*input[pos+lane]-hi*input[plane+pos+lane];
            im[lane]+=hr*input[plane+pos+lane]+hi*input[pos+lane];
          }
        });
        for(int lane=0;lane<active;++lane){
          const double yr=alpha*re[lane]+beta*past[offset+lane],yi=alpha*im[lane]+beta*past[plane+offset+lane];
          output[offset+lane]=yr;output[plane+offset+lane]=yi;
          inner[lane]+=input[offset+lane]*yr+input[plane+offset+lane]*yi;norm[lane]+=yr*yr+yi*yi;
        }
      }
    }
  }
  const auto plane=static_cast<std::size_t>(n)*L;
  for(int row=first;row<last;++row)for(int lane=active;lane<L;++lane){
    const auto pos=static_cast<std::size_t>(row)*L+lane;output[pos]=output[plane+pos]=0;
  }
}
using RowKernel=void(*)(const Matrix&,int,int,int,const double*,const double*,double*,double,double,double*,double*);
using PairKernel=void(*)(const Matrix&,int,int,int,const double*,const double*,double*,double,double,double*,double*,
    std::size_t,std::size_t,std::size_t,std::size_t);
using TailKernel=void(*)(const Matrix&,int,int,int,int,const double*,const double*,double*,double,double,double*,double*);
struct TemporalState;
struct CpuPlan {
  Matrix h;int n,lanes;bool real=false,guard_fallback=false,use_pair=true,wide=false,use_quad=false,classified=false;
  bool use_tail=false,use_factor=false,factor_inspected=false;
  int tail_size=0,width=0,optimized_width=-1;
  bool selected_tail=false,selected_factor=false;
  std::size_t storage_bytes=0;
  std::vector<int> cuts,class_rows,class_columns;
  std::vector<double> class_real,class_imag;
  std::unique_ptr<FactorData> factors;
  std::shared_ptr<TemporalState> temporal;
  RowKernel single=nullptr,reference=nullptr,base_single=nullptr,wide_single=nullptr,factor_single=nullptr;
  PairKernel pair=nullptr,base_pair=nullptr,wide_pair=nullptr,wide_quad=nullptr,factor_pair=nullptr,factor_quad=nullptr;
  TailKernel tail=nullptr;
  void reference_fallback() {
    single=base_single=reference;pair=base_pair=nullptr;
    wide_single=nullptr;wide_pair=nullptr;wide_quad=nullptr;wide=false;use_quad=false;
    real=false;classified=false;use_tail=false;use_factor=false;h.factors=nullptr;guard_fallback=true;
  }
  int group_width() const {
    return use_quad && wide_quad?4:(use_pair && pair?2:1);
  }
  void advance(int first,int last,int blocks,int partial_stride,const double* input,
      const double* past,double* output,double alpha,double beta,double* inner,double* norm,
      std::size_t input_stride,std::size_t past_stride,std::size_t output_stride,int final_active=0) const {
    const auto one=use_factor?factor_single:single;
    const auto two=use_factor?factor_pair:pair;
    const auto four=use_factor?factor_quad:wide_quad;
    const int full=blocks-(use_tail && final_active?1:0);
    int b=0;
    if(use_quad && four)for(;b+3<full;b+=4)four(h,n,first,last,
        input+b*input_stride,past+b*past_stride,output+b*output_stride,alpha,beta,
        inner+static_cast<std::size_t>(b)*partial_stride,norm+static_cast<std::size_t>(b)*partial_stride,
        input_stride,past_stride,output_stride,partial_stride);
    if(two && use_pair)for(;b+1<full;b+=2)two(h,n,first,last,input+b*input_stride,
        past+b*past_stride,output+b*output_stride,alpha,beta,
        inner+static_cast<std::size_t>(b)*partial_stride,norm+static_cast<std::size_t>(b)*partial_stride,
        input_stride,past_stride,output_stride,partial_stride);
    for(;b<full;++b)one(h,n,first,last,input+b*input_stride,past+b*past_stride,output+b*output_stride,
        alpha,beta,inner+static_cast<std::size_t>(b)*partial_stride,norm+static_cast<std::size_t>(b)*partial_stride);
    if(full<blocks)tail(h,n,first,last,final_active,input+b*input_stride,past+b*past_stride,
        output+b*output_stride,alpha,beta,inner+static_cast<std::size_t>(b)*partial_stride,
        norm+static_cast<std::size_t>(b)*partial_stride);
  }
};
template<int L,bool Packed,bool Mirror,bool Real,bool Classified=false>
void bind_plan(CpuPlan& p) {
  p.tail=&tail_rows<L,Packed,Mirror,Real,Classified>;
#ifdef KPM_CPU_AVX2
  if(avx2_available()){
    p.single=&avx2_rows<L,Packed,Mirror,Real,Classified>;
    p.reference=&avx2_rows<L,Packed,Mirror,false>;
    p.pair=&paired_rows<L,Packed,Mirror,Real,Classified>;
    if(avx512_available()) {
      p.wide_single=&wide_single<L,Packed,Mirror,Real,Classified>;
      p.wide_pair=&wide_pair<L,Packed,Mirror,Real,Classified>;
      p.wide_quad=&wide_quad<L,Packed,Mirror,Real,Classified>;
    }
    return;
  }
#endif
  p.single=&portable_rows<L,Packed,Mirror,Real,Classified>;
  p.reference=&portable_rows<L,Packed,Mirror,false>;
}
template<int L,bool Real>
void choose_plan(CpuPlan& p){
  if(p.h.pr)bind_plan<L,true,false,Real>(p);
  else if(p.h.mr)bind_plan<L,false,true,Real>(p);
  else bind_plan<L,false,false,Real>(p);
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
extern "C" const char* kpm_cpu_scalar_kernel(){
  return avx512_available()?"AVX2/FMA + AVX-512 candidates":(avx2_available()?"AVX2/FMA":"portable SIMD");
}
extern "C" void kpm_cpu_scalar_rows(int n,int lanes,int first,int last,const int* row,const int* col,
    const void* values,const double* diagonal,const void* mr,const void* mc,const void* me,
    const void* pr,const void* pc,const void* hr,const void* hi,const double* input,double* previous,
    double alpha,double beta,double* inner,double* norm) {
  Matrix h{row,col,static_cast<const int*>(mr),static_cast<const int*>(mc),static_cast<const int*>(me),
      static_cast<const int*>(pr),static_cast<const int*>(pc),static_cast<const double*>(values),diagonal,
      static_cast<const double*>(hr),static_cast<const double*>(hi),nullptr,nullptr};
  if(lanes==8)dispatch<8>(h,n,first-1,last,input,previous,previous,alpha,beta,inner,norm);
  else dispatch<4>(h,n,first-1,last,input,previous,previous,alpha,beta,inner,norm);
}

extern "C" void* kpm_cpu_plan_create(int n,int lanes,const int* row,const int* col,const void* values,
    const double* diagonal,const void* mr,const void* mc,const void* me,
    const void* pr,const void* pc,const void* hr,const void* hi) {
  try {
    std::unique_ptr<CpuPlan> p(new CpuPlan);
    p->h={row,col,static_cast<const int*>(mr),static_cast<const int*>(mc),static_cast<const int*>(me),
        static_cast<const int*>(pr),static_cast<const int*>(pc),static_cast<const double*>(values),diagonal,
        static_cast<const double*>(hr),static_cast<const double*>(hi),nullptr,nullptr};
    p->n=n;p->lanes=lanes;p->real=true;
    if(pr)p->storage_bytes=static_cast<std::size_t>(p->h.pr[n]-1)*20+(static_cast<std::size_t>(n)+1)*4;
    if(!pr) {
      std::int64_t count[4]{};
      for(int e=0;e<row[n]-1;++e) {
        const double re=p->h.values[2*static_cast<std::size_t>(e)];
        const double im=p->h.values[2*static_cast<std::size_t>(e)+1];
        ++count[re==0?(im==0?3:1):(im==0?0:2)];
      }
      kpm_profile_cpu_coefficients(count[0],count[1],count[2],count[3]);
    }
    const auto entries=static_cast<std::size_t>((p->h.pr?p->h.pr[n]:row[n])-1);
    for(std::size_t e=0;e<entries;++e)
      if((p->h.pr?p->h.im[e]:p->h.values[2*e+1])!=0){p->real=false;break;}
    if(lanes==8){if(p->real)choose_plan<8,true>(*p);else choose_plan<8,false>(*p);}
    else {if(p->real)choose_plan<4,true>(*p);else choose_plan<4,false>(*p);}
    p->base_single=p->single;p->base_pair=p->pair;
    return p.release();
  }catch(...){return nullptr;}
}
// Own a separately permuted copy. Both original CSR and the ordinary packed
// candidate retain their traversal order, including when classification loses.
extern "C" void* kpm_cpu_plan_classified(void* packed,std::int64_t reserved) {
  if(!packed)return nullptr;
  auto& base=*static_cast<CpuPlan*>(packed);
  if(!base.h.pr || base.real)return nullptr; // global real-H kernel already saves these operations
  bool useful=false;
  for(int e=0;e<base.h.pr[base.n]-1;++e)
    if(base.h.re[e]==0 || base.h.im[e]==0){useful=true;break;}
  if(!useful)return nullptr;
  const auto entries=static_cast<std::size_t>(base.h.pr[base.n]-1);
  // Existing pack + classified copy + boundaries share the optional pack cap.
  const auto bytes=entries*40+(static_cast<std::size_t>(base.n)+1)*8+static_cast<std::size_t>(base.n)*12;
  if(bytes>static_cast<std::size_t>(kpm_cpu_pack_budget(reserved)))return nullptr;
  try {
    std::unique_ptr<CpuPlan> p(new CpuPlan);
    p->h=base.h;p->n=base.n;p->lanes=base.lanes;p->classified=true;
    p->cuts.resize(static_cast<std::size_t>(base.n)*3);
    p->class_rows.assign(base.h.pr,base.h.pr+base.n+1);
    p->h.pr=p->class_rows.data();
    p->storage_bytes=entries*20+(static_cast<std::size_t>(base.n)+1)*4+static_cast<std::size_t>(base.n)*12;
    p->class_columns.assign(base.h.pc,base.h.pc+entries);
    p->class_real.assign(base.h.re,base.h.re+entries);
    p->class_imag.assign(base.h.im,base.h.im+entries);
    auto* columns=p->class_columns.data();
    auto* re=p->class_real.data();
    auto* im=p->class_imag.data();
    p->h.pc=columns;p->h.re=re;p->h.im=im;
    const auto kind=[&](int e){return re[e]==0?(im[e]==0?3:1):(im[e]==0?0:2);};
    for(int row=0;row<base.n;++row) {
      int next=base.h.pr[row]-1;
      const int end=base.h.pr[row+1]-1;
      for(int type=0;type<3;++type) {
        for(int e=next;e<end;++e)if(kind(e)==type) {
          std::swap(columns[e],columns[next]);std::swap(re[e],re[next]);std::swap(im[e],im[next]);++next;
        }
        p->cuts[3*static_cast<std::size_t>(row)+type]=next+1;
      }
    }
    p->h.cuts=p->cuts.data();
    if(p->lanes==8)bind_plan<8,true,false,false,true>(*p);
    else bind_plan<4,true,false,false,true>(*p);
    p->base_single=p->single;p->base_pair=p->pair;
    return p.release();
  }catch(...){return nullptr;} // Optional classification never removes the base plan.
}
extern "C" void kpm_cpu_plan_destroy(void* plan){delete static_cast<CpuPlan*>(plan);}
extern "C" void kpm_cpu_plan_rows(void* plan,int first,int last,int blocks,int partial_stride,
    const double* input,double* previous,double alpha,double beta,double* inner,double* norm) {
  const auto& p=*static_cast<const CpuPlan*>(plan);
  const auto stride=static_cast<std::size_t>(p.n)*p.lanes*4;
  p.advance(first-1,last,blocks,partial_stride,input,previous,previous,alpha,beta,inner,norm,
      stride,stride,stride,p.tail_size);
}
extern "C" int kpm_cpu_plan_validate(void* plan,int blocks,const double* input,double* previous) {
  auto& p=*static_cast<CpuPlan*>(plan);
  try {
    const auto count=static_cast<std::size_t>(blocks)*p.lanes;
    std::vector<double> dot(count),norm(count),ref_dot(count),ref_norm(count);
    const int end=std::min(p.n,4); // Bounded check, not a throughput pilot.
    const auto stride=static_cast<std::size_t>(p.n)*p.lanes*4;
    p.advance(0,end,blocks,p.lanes,input,previous,previous,1,0,dot.data(),norm.data(),
        stride,stride,stride,p.tail_size);
    for(int b=0;b<blocks;++b)p.reference(p.h,p.n,0,end,input+b*stride,previous+b*stride,previous+b*stride,1,0,
        ref_dot.data()+b*p.lanes,ref_norm.data()+b*p.lanes);
    for(std::size_t i=0;i<count;++i)
      if(!std::isfinite(dot[i]) || !std::isfinite(norm[i]) ||
          !std::isfinite(ref_dot[i]) || !std::isfinite(ref_norm[i]) ||
          std::abs(dot[i]-ref_dot[i])>1e-10*std::max(1.0,std::abs(ref_dot[i])) ||
          std::abs(norm[i]-ref_norm[i])>1e-10*std::max(1.0,std::abs(ref_norm[i]))) {
        p.reference_fallback();return 0;
      }
    return 1;
  }catch(...){p.reference_fallback();return 0;}
}
extern "C" int kpm_cpu_plan_wide_available(void* plan) {
  return plan && static_cast<const CpuPlan*>(plan)->wide_single!=nullptr;
}
extern "C" void kpm_cpu_plan_isa(void* plan,int wide) {
  auto& p=*static_cast<CpuPlan*>(plan);
  p.wide=wide && p.wide_single;
  if(!p.wide)p.use_quad=false;
  p.single=p.wide?p.wide_single:p.base_single;
  p.pair=p.wide?p.wide_pair:p.base_pair;
}
extern "C" void kpm_cpu_plan_groups(void* plan,int groups) {
  auto& p=*static_cast<CpuPlan*>(plan);
  p.use_pair=groups>=2;
  p.use_quad=groups>=4 && p.wide && p.wide_quad;
}
extern "C" void kpm_cpu_plan_pair(void* plan,int enabled) {
  kpm_cpu_plan_groups(plan,enabled?2:1);
}
extern "C" int kpm_cpu_plan_flags(void* plan) {
  if(!plan)return 0;
  const auto& p=*static_cast<const CpuPlan*>(plan);
  return (p.real?1:0)+(p.pair && p.use_pair?2:0)+(p.guard_fallback?4:0)+(p.wide?8:0)+
      (p.use_quad && p.wide_quad?16:0)+(p.classified?32:0)+(p.use_tail && p.tail_size?64:0)+
      (p.use_factor?128:0)+(p.temporal?256:0)+(p.h.pr || p.use_factor?512:0);
}

// Called by the K controller; helpers only touch disjoint row/probe outputs.
extern "C" int kpm_cpu_pool_threads() {
  auto* pool=kpm::cpu_tasks::context().pool;
  return pool?pool->workers():0;
}
extern "C" double kpm_cpu_pool_last_work() {
  return kpm::cpu_tasks::context().last_work;
}
extern "C" void kpm_cpu_pool_rows(void* plan,int tiles,const int* first,const int* last,
    int blocks,const double* input,double* previous,double alpha,double beta,double* inner,double* norm) {
  const auto& p=*static_cast<const CpuPlan*>(plan);
  struct Work {
    const CpuPlan& p;int tiles;const int *first,*last;int blocks,grain;
    const double* input;double* previous;double alpha,beta;double *inner,*norm;
  } work{p,tiles,first,last,blocks,p.group_width(),input,previous,alpha,beta,inner,norm};
  const auto groups=(blocks+work.grain-1)/work.grain;
  const auto count=static_cast<std::size_t>(tiles)*groups;
  const auto run=[](void* data,std::size_t index) {
    const auto& w=*static_cast<const Work*>(data);
    const int tile=index%w.tiles,block=(index/w.tiles)*w.grain;
    const auto vectors=static_cast<std::size_t>(block)*w.p.n*w.p.lanes*4;
    const auto partial=(static_cast<std::size_t>(block)*w.tiles+tile)*w.p.lanes;
    w.p.advance(w.first[tile]-1,w.last[tile],std::min(w.grain,w.blocks-block),w.p.lanes*w.tiles,
        w.input+vectors,w.previous+vectors,w.previous+vectors,w.alpha,w.beta,w.inner+partial,w.norm+partial,
        static_cast<std::size_t>(w.p.n)*w.p.lanes*4,static_cast<std::size_t>(w.p.n)*w.p.lanes*4,
        static_cast<std::size_t>(w.p.n)*w.p.lanes*4,block+w.grain>=w.blocks?w.p.tail_size:0);
  };
  auto* pool=kpm::cpu_tasks::context().pool;
  if(pool)kpm::cpu_tasks::context().last_work=pool->rows(count,run,&work);
  else for(std::size_t i=0;i<count;++i)run(&work,i);
}

// First-touch vector storage through the same pool as the recurrence.
extern "C" void kpm_cpu_pool_zero(int n,int lanes,int tiles,const int* first,const int* last,
    int blocks,double* vectors) {
  struct Work {int n,lanes,tiles;const int *first,*last;double* vectors;};
  Work work{n,lanes,tiles,first,last,vectors};
  const auto run=[](void* data,std::size_t index) {
    const auto& w=*static_cast<const Work*>(data);
    const auto tile=index%w.tiles,block=index/w.tiles;
    const auto plane=static_cast<std::size_t>(w.n)*w.lanes;
    const auto begin=static_cast<std::size_t>(w.first[tile]-1)*w.lanes;
    const auto end=static_cast<std::size_t>(w.last[tile])*w.lanes;
    for(int p=0;p<4;++p)std::fill(w.vectors+(block*4+p)*plane+begin,w.vectors+(block*4+p)*plane+end,0.0);
  };
  const auto count=static_cast<std::size_t>(tiles)*blocks;
  auto* pool=kpm::cpu_tasks::context().pool;
  if(pool)pool->rows(count,run,&work,1);
  else for(std::size_t i=0;i<count;++i)run(&work,i);
}

// A linear dependency is insufficient for moment reuse: cross moments would
// also be needed. We share only actual q0 vectors equal modulo a Z4 phase.
extern "C" int kpm_cpu_unique_probes(int n,int lanes,int width,int orders,double* vectors,int* owners) {
  const double began=kpm_wall_seconds();
  for(int p=0;p<width;++p)owners[p]=p;
  int result=width;
  if(width>1 && orders>=128)try {
    const auto reduce=[&]() -> int {
      const auto bucket_count=2*static_cast<std::size_t>(width)+1;
      std::vector<std::uint64_t> hashes(width);
      std::vector<int> rotations(width),head(bucket_count,-1),next(width,-1),representative(width);
      const auto plane=static_cast<std::size_t>(n)*lanes;
      const auto offset=[&](int p,int row) {
        return static_cast<std::size_t>(p/lanes)*plane*4+static_cast<std::size_t>(row)*lanes+p%lanes;
      };
      struct Value {double re,im;};
      const auto canonical=[](double re,double im,int rotation) {
        Value v;
        if(rotation==0)v={re,im};
        else if(rotation==1)v={im,-re};
        else if(rotation==2)v={-re,-im};
        else v={-im,re};
        if(v.re==0)v.re=0;
        if(v.im==0)v.im=0;
        return v;
      };
      // Allocate and compare before moving any vector. Failures leave q0 intact.
      for(int p=0;p<width;++p) {
        int rotation=0,pivot=n;
        for(int row=0;row<n;++row) {
          const auto pos=offset(p,row);
          const double re=vectors[pos],im=vectors[pos+plane];
          if(!std::isfinite(re) || !std::isfinite(im))return width;
          if(re!=0 || im!=0) {
            pivot=row;
            rotation=re>0 && im>=0?0:(re<=0 && im>0?1:(re<0 && im<=0?2:3));
            break;
          }
        }
        rotations[p]=rotation;
        // Cheap rejection fingerprint; exact full-vector comparison below
        // is the proof. Typical distinct projectors do not require O(n) hashing.
        std::uint64_t hash=14695981039346656037ULL^static_cast<std::uint64_t>(pivot);
        const int samples=std::min(n,32);
        for(int sample=0;sample<samples;++sample) {
          const int row=samples==1?0:static_cast<int>(static_cast<std::size_t>(sample)*(n-1)/(samples-1));
          const auto pos=offset(p,row);
          const double re=vectors[pos],im=vectors[pos+plane];
          if(!std::isfinite(re) || !std::isfinite(im))return width;
          const auto v=canonical(re,im,rotation);
          std::uint64_t r=0,i=0;
          std::memcpy(&r,&v.re,sizeof(r));std::memcpy(&i,&v.im,sizeof(i));
          hash=(hash^r)*1099511628211ULL;hash=(hash^i)*1099511628211ULL;
        }
        hashes[p]=hash;
      }
      int unique=0;
      std::uint64_t compared=0;
      const auto comparison_budget=4*static_cast<std::uint64_t>(n)*width;
      for(int p=0;p<width;++p) {
        const auto bucket=hashes[p]%bucket_count;
        int found=-1;
        for(int candidate=head[bucket];candidate>=0;candidate=next[candidate]) {
          const int q=representative[candidate];
          if(hashes[p]!=hashes[q])continue;
          bool same=true;
          for(int row=0;row<n;++row) {
            // Adversarial fingerprint collisions must not turn this optional
            // scan into quadratic work. No q0 has been moved at this point.
            if(++compared>comparison_budget) {
              for(int i=0;i<width;++i)owners[i]=i;
              return width;
            }
            const auto a=offset(p,row),b=offset(q,row);
            const auto x=canonical(vectors[a],vectors[a+plane],rotations[p]);
            const auto y=canonical(vectors[b],vectors[b+plane],rotations[q]);
            if(!std::isfinite(x.re) || !std::isfinite(x.im) ||
                !std::isfinite(y.re) || !std::isfinite(y.im) ||
                x.re!=y.re || x.im!=y.im){same=false;break;}
          }
          if(same){found=candidate;break;} // hash matches always get a full comparison
        }
        if(found<0) {
          found=unique++;representative[found]=p;
          next[found]=head[bucket];head[bucket]=found;
        }
        owners[p]=found;
      }
      if(unique==width)return unique;
      // Increasing representative indices make forward compaction safe.
      for(int p=0;p<unique;++p)if(representative[p]!=p)
        for(int row=0;row<n;++row) {
          const auto from=offset(representative[p],row),to=offset(p,row);
          const double re=vectors[from],im=vectors[from+plane];
          vectors[to]=re;vectors[to+plane]=im;
        }
      const int padded=lanes*(1+(unique-1)/lanes);
      for(int p=unique;p<padded;++p)for(int row=0;row<n;++row) {
        const auto pos=offset(p,row);vectors[pos]=vectors[pos+plane]=0;
      }
      return unique;
    };
    result=reduce();
  }catch(...) {
    // All potentially throwing work precedes q0 compaction.
    for(int p=0;p<width;++p)owners[p]=p;
  }
  kpm_profile_cpu_probe_reuse(width,result,kpm_wall_seconds()-began);
  return result;
}
extern "C" void kpm_cpu_expand_probes(int orders,int width,const int* owners,double* moments) {
  // owner[p] <= p: descending expansion preserves every unread source column.
  for(int p=width-1;p>=0;--p)if(owners[p]!=p)
    std::copy_n(moments+static_cast<std::size_t>(owners[p])*orders,orders,
        moments+static_cast<std::size_t>(p)*orders);
}

#include "KpmScalarCpuPlans.h"
