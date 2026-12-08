/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#include <cuda_runtime.h>
#include <cuComplex.h>
#include <cublas_v2.h>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
namespace {
void cuda_check(cudaError_t s) { if (s != cudaSuccess) throw std::runtime_error(cudaGetErrorString(s)); }
void blas_check(cublasStatus_t s) { if (s != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("cuBLAS optical contraction failed"); }
template<class T> struct Device {
  T* p = nullptr;
  explicit Device(std::size_t n) { if (n) cuda_check(cudaMalloc(reinterpret_cast<void**>(&p),n*sizeof(T))); }
  ~Device() { if (p) cudaFree(p); }
  Device(const Device&)=delete;
  void put(const void* v,std::size_t n,cudaStream_t q) { if(n) cuda_check(cudaMemcpyAsync(p,v,n*sizeof(T),cudaMemcpyHostToDevice,q)); }
};
struct Context {
  cudaStream_t stream=nullptr; cublasHandle_t blas=nullptr;
  Context() {
    cuda_check(cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking));
    const auto status=cublasCreate(&blas);
    if(status!=CUBLAS_STATUS_SUCCESS) { cudaStreamDestroy(stream); blas_check(status); }
    const auto queue_status=cublasSetStream(blas,stream);
    if(queue_status!=CUBLAS_STATUS_SUCCESS) { cublasDestroy(blas); cudaStreamDestroy(stream); blas_check(queue_status); }
  }
  ~Context() { if(blas)cublasDestroy(blas); if(stream)cudaStreamDestroy(stream); }
};
struct Matrix {
  Device<int> rows,cols; Device<cuDoubleComplex> values;
  Matrix(int n,const int* r,const int* c,const void* v,cudaStream_t q)
      :rows(static_cast<std::size_t>(n)+1),cols(r[n]-1),values(r[n]-1) {
    rows.put(r,n+1,q);cols.put(c,r[n]-1,q);values.put(v,r[n]-1,q);
  }
};
__global__ void apply(int n,const int* rows,const int* cols,const cuDoubleComplex* values,
    const cuDoubleComplex* x,const cuDoubleComplex* previous,cuDoubleComplex* y,double a,double b) {
  const int lane=threadIdx.x%32;
  const auto row=(static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x)/32;
  if(row>=static_cast<std::size_t>(n))return;
  cuDoubleComplex sum=make_cuDoubleComplex(0,0);
  for(std::int64_t k=std::int64_t(rows[row])-1+lane;k<std::int64_t(rows[row+1])-1;k+=32)
    sum=cuCadd(sum,cuCmul(values[k],x[cols[k]-1]));
  for(int d=16;d;d/=2) {
    sum.x+=__shfl_down_sync(0xffffffff,sum.x,d);
    sum.y+=__shfl_down_sync(0xffffffff,sum.y,d);
  }
  if(lane==0) {
    sum.x*=a;sum.y*=a;
    if(b!=0) {sum.x+=b*previous[row].x;sum.y+=b*previous[row].y;}
    y[row]=sum;
  }
}
__global__ void add_source(int n,cuDoubleComplex* y,const cuDoubleComplex* x,const double* coefficients,int order) {
  const auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
  if(i<static_cast<std::size_t>(n)) {
    y[i].x+=coefficients[order]*x[i].x;y[i].y+=coefficients[order]*x[i].y;
  }
}
void multiply(const Matrix& a,int n,const cuDoubleComplex* x,const cuDoubleComplex* previous,
    cuDoubleComplex* y,double alpha,double beta,cudaStream_t q) {
  apply<<<1+(n-1)/8,256,0,q>>>(n,a.rows.p,a.cols.p,a.values.p,x,previous,y,alpha,beta);
  cuda_check(cudaGetLastError());
}
void filter(const Matrix& h,int n,const cuDoubleComplex* x,cuDoubleComplex* y,
    const Device<double>& coefficients,int count,Device<cuDoubleComplex>& workspace,cudaStream_t q) {
  auto* b1=workspace.p;auto* b2=workspace.p+n;auto* b0=workspace.p+2*static_cast<std::size_t>(n);
  cuda_check(cudaMemsetAsync(b1,0,static_cast<std::size_t>(n)*2*sizeof(*b1),q));
  for(int m=count-1;m>=1;--m) {
    multiply(h,n,b1,b2,b0,2,-1,q);
    add_source<<<1+(n-1)/256,256,0,q>>>(n,b0,x,coefficients.p,m);cuda_check(cudaGetLastError());
    auto* spare=b2;b2=b1;b1=b0;b0=spare;
  }
  multiply(h,n,b1,b2,y,1,-1,q);
  add_source<<<1+(n-1)/256,256,0,q>>>(n,y,x,coefficients.p,0);cuda_check(cudaGetLastError());
}
}
extern "C" int kpm_optical_cuda(int n,const int* hr,const int* hc,const void* hv,
    const int* pr,const int* pc,const void* pv,int orders,int probes,std::int64_t seed,int tile,
    int hole_orders,const double* hole,int electron_orders,const double* electron,
    void* history_raw,double* moments,char* error,int error_size) {
  try {
    Context context;const auto q=context.stream;
    Matrix h(n,hr,hc,hv,q),p(n,pr,pc,pv,q);
    Device<double> hole_coefficients(hole_orders),electron_coefficients(electron_orders);
    hole_coefficients.put(hole,hole_orders,q);electron_coefficients.put(electron,electron_orders,q);
    std::size_t available,total;cuda_check(cudaMemGetInfo(&available,&total));
    int width=std::min(tile,orders);
    while(width>1 && 16.0*(static_cast<double>(n)*(2*width+(hole_orders?6:3))+static_cast<double>(width)*width)>0.8*available) width/=2;
    Device<cuDoubleComplex> work(static_cast<std::size_t>(n)*3),left(static_cast<std::size_t>(n)*width),
        right(static_cast<std::size_t>(n)*width),product(static_cast<std::size_t>(width)*width);
    Device<cuDoubleComplex> filter_work(hole_orders?static_cast<std::size_t>(n)*3:0);
    std::vector<cuDoubleComplex> start(n),host_product(static_cast<std::size_t>(width)*width);
    auto* history=static_cast<cuDoubleComplex*>(history_raw);
    std::uint64_t state=static_cast<std::uint64_t>(seed);if(!state)state=1;
    const cuDoubleComplex phases[4]={{1,0},{0,1},{-1,0},{0,-1}};
    const auto one=make_cuDoubleComplex(1,0),zero=make_cuDoubleComplex(0,0);
    double emission_mass=0;
    for(int probe=0;probe<probes;++probe) {
      for(auto& value:start) {state^=state<<13;state^=state>>7;state^=state<<17;value=phases[state>>62];}
      auto* previous=work.p;auto* current=work.p+n;auto* next=work.p+2*static_cast<std::size_t>(n);
      cuda_check(cudaMemcpyAsync(current,start.data(),static_cast<std::size_t>(n)*sizeof(*current),cudaMemcpyHostToDevice,q));
      if(hole_orders) {
        filter(h,n,current,previous,hole_coefficients,hole_orders,filter_work,q);
        std::swap(current,previous);
      }
      for(int m=0;m<orders;++m) {
        const int slot=m%width;
        multiply(p,n,current,nullptr,left.p+static_cast<std::size_t>(slot)*n,1,0,q);
        if(slot+1==width || m+1==orders) {
          const int count=slot+1;
          cuda_check(cudaMemcpyAsync(history+static_cast<std::size_t>(m-slot)*n,left.p,
              static_cast<std::size_t>(count)*n*sizeof(*history),cudaMemcpyDeviceToHost,q));
          cuda_check(cudaStreamSynchronize(q));
        }
        if(m+1<orders) {
          multiply(h,n,current,previous,next,m==0?1:2,m==0?0:-1,q);
          auto* spare=previous;previous=current;current=next;next=spare;
        }
      }
      previous=work.p;current=work.p+n;next=work.p+2*static_cast<std::size_t>(n);
      cuda_check(cudaMemcpyAsync(current,history,static_cast<std::size_t>(n)*sizeof(*current),cudaMemcpyHostToDevice,q));
      if(electron_orders) {
        filter(h,n,current,previous,electron_coefficients,electron_orders,filter_work,q);
        std::swap(current,previous);
        double norm=0;blas_check(cublasDznrm2(context.blas,n,current,1,&norm));
        emission_mass+=norm*norm;
        filter(h,n,current,previous,electron_coefficients,electron_orders,filter_work,q);
        std::swap(current,previous);
      }
      for(int first=0;first<orders;first+=width) {
        const int count=std::min(width,orders-first);
        for(int j=0;j<count;++j) {
          const int m=first+j;
          cuda_check(cudaMemcpyAsync(right.p+static_cast<std::size_t>(j)*n,current,
              static_cast<std::size_t>(n)*sizeof(*current),cudaMemcpyDeviceToDevice,q));
          if(m+1<orders) {
            multiply(h,n,current,previous,next,m==0?1:2,m==0?0:-1,q);
            auto* spare=previous;previous=current;current=next;next=spare;
          }
        }
        for(int m=0;m<orders;m+=width) {
          const int rows=std::min(width,orders-m);
          left.put(history+static_cast<std::size_t>(m)*n,static_cast<std::size_t>(rows)*n,q);
          blas_check(cublasZgemm(context.blas,CUBLAS_OP_C,CUBLAS_OP_N,rows,count,n,&one,
              left.p,n,right.p,n,&zero,product.p,width));
          cuda_check(cudaMemcpyAsync(host_product.data(),product.p,static_cast<std::size_t>(width)*count*sizeof(*product.p),
              cudaMemcpyDeviceToHost,q));
          cuda_check(cudaStreamSynchronize(q));
          for(int j=0;j<count;++j)for(int i=0;i<rows;++i)
            moments[static_cast<std::size_t>(first+j)*orders+m+i]+=host_product[static_cast<std::size_t>(j)*width+i].x;
        }
      }
    }
    if(hole_orders)moments[0]=emission_mass;
    return 0;
  }catch(const std::exception& e){std::snprintf(error,error_size,"KPM optics CUDA: %s",e.what());return 4;}
}

// Matrix-function trace prepass. Lanczos vectors are tiled through the same
// reclaimable host mapping as on CPU; VRAM does not grow as dimension*steps.
extern "C" int kpm_carrier_cuda(int n,const int* hr,const int* hc,const void* hv,
    int filter_orders,const double* coefficients,int steps,int probes,std::int64_t seed,
    void* history_raw,double* diagonal,double* off_diagonal,double* mass,int* counts,char* error,int error_size) {
  try {
    Context context;const auto q=context.stream;
    Matrix h(n,hr,hc,hv,q);
    Device<double> filter_coefficients(filter_orders);filter_coefficients.put(coefficients,filter_orders,q);
    std::size_t available,total;cuda_check(cudaMemGetInfo(&available,&total));
    int tile=std::min(32,steps);
    while(tile>1 && 16.0*n*(tile+8)>0.8*available)tile/=2;
    Device<cuDoubleComplex> state(static_cast<std::size_t>(n)*5),filter_work(static_cast<std::size_t>(n)*3),
        basis(static_cast<std::size_t>(n)*tile),projection(tile);
    auto* original=state.p;auto* valence=state.p+n;auto* conduction=state.p+std::size_t(n)*2;
    auto* current=state.p+std::size_t(n)*3;auto* residual=state.p+std::size_t(n)*4;
    auto* history=static_cast<cuDoubleComplex*>(history_raw);
    std::vector<cuDoubleComplex> start(n);
    const cuDoubleComplex phases[4]={{1,0},{0,1},{-1,0},{0,-1}};
    const auto one=make_cuDoubleComplex(1,0),minus=make_cuDoubleComplex(-1,0),zero=make_cuDoubleComplex(0,0);
    std::uint64_t random=static_cast<std::uint64_t>(seed);if(!random)random=1;
    std::fill(diagonal,diagonal+std::size_t(steps)*2*probes,0);
    std::fill(off_diagonal,off_diagonal+std::size_t(steps)*2*probes,0);
    std::fill(mass,mass+2*probes,0);std::fill(counts,counts+2*probes,0);
    for(int probe=0;probe<probes;++probe) {
      if(probes==n) {std::fill(start.begin(),start.end(),zero);start[probe]=one;}
      else for(auto& x:start){random^=random<<13;random^=random>>7;random^=random<<17;x=phases[random>>62];}
      cuda_check(cudaMemcpyAsync(original,start.data(),std::size_t(n)*sizeof(*original),cudaMemcpyHostToDevice,q));
      filter(h,n,original,valence,filter_coefficients,filter_orders,filter_work,q);
      blas_check(cublasZcopy(context.blas,n,original,1,conduction,1));
      blas_check(cublasZaxpy(context.blas,n,&minus,valence,1,conduction,1));
      for(int band=0;band<2;++band) {
        const auto* source=band==0?valence:conduction;
        double norm=0;blas_check(cublasDznrm2(context.blas,n,source,1,&norm));
        if(!std::isfinite(norm))throw std::runtime_error("Non-finite band-projected probe norm");
        mass[2*probe+band]=norm*norm;
        if(norm<=std::numeric_limits<double>::min())continue;
        blas_check(cublasZcopy(context.blas,n,source,1,current,1));
        double scale=1/norm;blas_check(cublasZdscal(context.blas,n,&scale,current,1));
        for(int j=0;j<steps;++j) {
          cuda_check(cudaMemcpyAsync(history+std::size_t(j)*n,current,std::size_t(n)*sizeof(*history),cudaMemcpyDeviceToHost,q));
          cuda_check(cudaStreamSynchronize(q));
          multiply(h,n,current,nullptr,residual,1,0,q);
          cuDoubleComplex alpha;blas_check(cublasZdotc(context.blas,n,current,1,residual,1,&alpha));
          if(!std::isfinite(alpha.x))throw std::runtime_error("Non-finite Lanczos diagonal");
          diagonal[std::size_t(steps)*(2*probe+band)+j]=alpha.x;
          for(int pass=0;pass<2;++pass)for(int first=0;first<=j;first+=tile) {
            const int count=std::min(tile,j-first+1);
            basis.put(history+std::size_t(first)*n,std::size_t(n)*count,q);
            blas_check(cublasZgemv(context.blas,CUBLAS_OP_C,n,count,&one,basis.p,n,residual,1,&zero,projection.p,1));
            blas_check(cublasZgemv(context.blas,CUBLAS_OP_N,n,count,&minus,basis.p,n,projection.p,1,&one,residual,1));
          }
          double beta=0;blas_check(cublasDznrm2(context.blas,n,residual,1,&beta));
          if(!std::isfinite(beta))throw std::runtime_error("Non-finite Lanczos residual");
          counts[2*probe+band]=j+1;
          if(j+1==steps || beta<=128*std::numeric_limits<double>::epsilon())break;
          off_diagonal[std::size_t(steps)*(2*probe+band)+j]=beta;
          blas_check(cublasZcopy(context.blas,n,residual,1,current,1));
          scale=1/beta;blas_check(cublasZdscal(context.blas,n,&scale,current,1));
        }
      }
    }
    return 0;
  }catch(const std::exception& e){std::snprintf(error,error_size,"KPM carrier CUDA: %s",e.what());return 4;}
}
