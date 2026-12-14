/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#include "KpmCudaTiming.h"
#include <cuda_runtime.h>
#include <cuComplex.h>
#include <cublas_v2.h>
#include <cufft.h>
#include "KpmFastChebData.h"
#include <string>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>
#include <array>
#include <cstring>
#include <utility>
namespace {
void cuda_check(cudaError_t s) { if (s != cudaSuccess) throw std::runtime_error(cudaGetErrorString(s)); }
void blas_check(cublasStatus_t s) { if (s != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("cuBLAS optical contraction failed"); }
template<class T> struct Device {
  T* p = nullptr;
  explicit Device(std::size_t n=0,bool optional=false) {
    if(n) {
      const auto status=cudaMalloc(reinterpret_cast<void**>(&p),n*sizeof(T));
      if(optional && status==cudaErrorMemoryAllocation){cudaGetLastError();p=nullptr;return;}
      cuda_check(status);kpm_profile_count(kpm::Allocations,1);
    }
  }
  ~Device() { if (p) cudaFree(p); }
  Device(const Device&)=delete;
  void put(const void* v,std::size_t n,cudaStream_t q) { if(n) cuda_check(cudaMemcpyAsync(p,v,n*sizeof(T),cudaMemcpyHostToDevice,q)); }
};
struct Matrix;
struct SmallBuffers;
struct FastFFT;
struct Context {
  // One H per K, shared by polarization/occupation channels; never a k-grid cache.
  Matrix* hamiltonian=nullptr;
  SmallBuffers* small=nullptr;
  FastFFT* fast=nullptr;
  std::int64_t h_tag=0;
  int h_dimension=0,h_nonzeros=0;
  bool h_valid=false;
  // Optional sums over k/polarization, one table per physical weight.
  // Cache-enabled runs keep per-record host output instead.
  std::array<std::unique_ptr<Device<double>>,3> sums;
  std::size_t sum_count=0,sum_bytes=0;
  int sum_kind=-1;
  double sum_factor=0;
  bool sum_consumed=false;
  cudaStream_t stream=nullptr,upload=nullptr; cublasHandle_t blas=nullptr;
  kpm::CudaEventPool events,upload_events;
  int device=0;
  Context() {
    cuda_check(cudaGetDevice(&device));
    cuda_check(cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking));
    const auto status=cublasCreate(&blas);
    if(status!=CUBLAS_STATUS_SUCCESS) { cudaStreamDestroy(stream); blas_check(status); }
    const auto queue_status=cublasSetStream(blas,stream);
    if(queue_status!=CUBLAS_STATUS_SUCCESS) { cublasDestroy(blas); cudaStreamDestroy(stream); blas_check(queue_status); }
  }
  ~Context();
};
thread_local std::unique_ptr<Context> shared_context;
void release_context() {
  if(!shared_context)return;
  int previous=0;const bool known=cudaGetDevice(&previous)==cudaSuccess;
  if(known && previous!=shared_context->device)cudaSetDevice(shared_context->device);
  shared_context.reset();
  if(known)cudaSetDevice(previous);
}
Context& get_context() {
  int device=0;cuda_check(cudaGetDevice(&device));
  if(shared_context && shared_context->device!=device)release_context();
  if(!shared_context)shared_context.reset(new Context);
  return *shared_context;
}
struct Pinned {
  void* p=nullptr;
  explicit Pinned(std::size_t bytes) {
    if(!bytes)return;
    const auto status=cudaHostAlloc(&p,bytes,cudaHostAllocPortable);
    // Pinning is optional (driver/OS limits may disallow it).
    if(status!=cudaSuccess){cudaGetLastError();p=nullptr;}
  }
  ~Pinned(){if(p)cudaFreeHost(p);}
  Pinned(const Pinned&)=delete;
};
struct CopyEvents {
  std::array<cudaEvent_t,2> ready{{nullptr,nullptr}},free{{nullptr,nullptr}};
  CopyEvents() {
    try {
      for(int i=0;i<2;++i){cuda_check(cudaEventCreateWithFlags(&ready[i],cudaEventDisableTiming));
        cuda_check(cudaEventCreateWithFlags(&free[i],cudaEventDisableTiming));}
    }catch(...){clear();throw;}
  }
  ~CopyEvents(){clear();}
  void clear(){for(auto e:ready)if(e)cudaEventDestroy(e);for(auto e:free)if(e)cudaEventDestroy(e);}
};
struct StreamFence {
  cudaStream_t compute,upload;
  ~StreamFence(){cudaStreamSynchronize(compute);if(upload)cudaStreamSynchronize(upload);}
};
struct Matrix {
  Device<int> rows,cols; Device<cuDoubleComplex> values;
  Matrix(int n,const int* r)
      :rows(static_cast<std::size_t>(n)+1),cols(r[n]-1),values(r[n]-1) {}
  void put(int n,const int* r,const int* c,const void* v,cudaStream_t q) {
    rows.put(r,n+1,q);cols.put(c,r[n]-1,q);values.put(v,r[n]-1,q);
  }
};
// Validate each output while it is still on the GPU. Weighted trace sums
// are normalized in DGEMM, avoiding multiple full M*M host passes.
__global__ void optical_finite(std::size_t count,const double* values,int* invalid) {
  const auto stride=std::size_t(blockDim.x)*gridDim.x;
  for(auto i=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;i<count;i+=stride)
    if(!isfinite(values[i]))atomicExch(invalid,1);
}
void check_optical(std::size_t count,const double* values,int* invalid,cudaStream_t q) {
  const auto blocks=std::min<std::size_t>(65535,(count+255)/256);
  if(blocks){optical_finite<<<unsigned(blocks),256,0,q>>>(count,values,invalid);cuda_check(cudaGetLastError());}
}
// The positive trace mass replaces mu_00 just as on the host path.
__global__ void add_optical(std::size_t count,std::size_t offset,const double* record,
    double* total,double factor,const double* mass,int probes) {
  const auto stride=std::size_t(blockDim.x)*gridDim.x;
  for(auto i=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;i<count;i+=stride) {
    double value=record[i];
    if(offset+i==0) {
      value=0;for(int r=0;r<probes;++r)value+=mass[r];
      value/=probes;
    }
    total[offset+i]+=factor*value;
  }
}
__global__ void apply(int n,const int* rows,const int* cols,const cuDoubleComplex* values,
    const cuDoubleComplex* x,const cuDoubleComplex* previous,cuDoubleComplex* y,double a,double b,
    const cuDoubleComplex* source,const double* coefficients,int order) {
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
    if(source) {sum.x+=coefficients[order]*source[row].x;sum.y+=coefficients[order]*source[row].y;}
    y[row]=sum;
  }
}
void multiply(const Matrix& a,int n,const cuDoubleComplex* x,const cuDoubleComplex* previous,
    cuDoubleComplex* y,double alpha,double beta,cudaStream_t q,
    const cuDoubleComplex* source=nullptr,const double* coefficients=nullptr,int order=0) {
  apply<<<1+(n-1)/8,256,0,q>>>(n,a.rows.p,a.cols.p,a.values.p,x,previous,y,alpha,beta,source,coefficients,order);
  cuda_check(cudaGetLastError());
}
void filter(const Matrix& h,int n,const cuDoubleComplex* x,cuDoubleComplex* y,
    const Device<double>& coefficients,int count,Device<cuDoubleComplex>& workspace,cudaStream_t q) {
  auto* b1=workspace.p;auto* b2=workspace.p+n;auto* b0=workspace.p+2*static_cast<std::size_t>(n);
  cuda_check(cudaMemsetAsync(b1,0,static_cast<std::size_t>(n)*2*sizeof(*b1),q));
  for(int m=count-1;m>=1;--m) {
    multiply(h,n,b1,b2,b0,2,-1,q,x,coefficients.p,m);
    auto* spare=b2;b2=b1;b1=b0;b0=spare;
  }
  multiply(h,n,b1,b2,y,1,-1,q,x,coefficients.p,0);
}
// When a whole probe fits in one CTA, the Clenshaw and Chebyshev steps
// can synchronize through shared memory. The polynomial, CSR entries, probe
// stream and two trace legs are the same as in the multi-block kernels.
constexpr int small_n=64, lanes=8;
using Z=cuDoubleComplex;
struct CsrView {
  const int* rows;
  const int* cols;
  const Z* values;
};
CsrView view(const Matrix& a) {return {a.rows.p,a.cols.p,a.values.p};}
// Reuse fixed-shape batch buffers across k points and population channels.
struct SmallBuffers {
  int n,orders,probes,result_columns;
  bool vectors_only;
  Device<Z> seeds,left,right;
  Device<double> result,mass;
  Device<int> invalid;
  std::unique_ptr<Matrix> optical;
  int optical_nnz=0;
  struct Filter {
    std::vector<double> host;
    Device<double> device;
    Filter(const double* source,int count):host(source,source+count),device(count) {}
  };
  std::vector<std::unique_ptr<Filter>> coefficients;
  std::vector<Z> start;
  std::vector<double> norms;
  SmallBuffers(int dimension,int count,int vectors,bool only_vectors=false,int columns=-1)
      :n(dimension),orders(count),probes(vectors),
       result_columns(only_vectors?0:(columns<0?count:columns)),vectors_only(only_vectors),
       seeds(std::size_t(n)*probes),left(std::size_t(n)*probes*orders),right(std::size_t(n)*probes*orders),
       result(std::size_t(orders)*result_columns),mass(probes),invalid(1),start(std::size_t(n)*probes),norms(probes) {}
  std::size_t bytes() const {
    return sizeof(Z)*std::size_t(n)*probes*(2*std::size_t(orders)+1)+
        sizeof(double)*(std::size_t(orders)*result_columns+probes)+sizeof(int);
  }
  bool matches(int dimension,int count,int vectors,bool only_vectors=false,int columns=-1) const {
    return n==dimension && orders==count && probes==vectors && vectors_only==only_vectors &&
        result_columns==(only_vectors?0:(columns<0?count:columns));
  }
  const double* filter(const double* source,int count,cudaStream_t q) {
    if(!count)return nullptr;
    for(const auto& entry:coefficients)
      if(entry->host.size()==std::size_t(count) && entry->host.front()==source[0] &&
          std::memcmp(entry->host.data(),source,std::size_t(count)*sizeof(double))==0) {
        kpm_profile_count(kpm::OpticalFilterReuses,1);
        return entry->device.p;
      }
    auto entry=std::unique_ptr<Filter>(new Filter(source,count));
    entry->device.put(entry->host.data(),entry->host.size(),q);
    const auto* result=entry->device.p;
    coefficients.push_back(std::move(entry));
    return result;
  }
};
__device__ __forceinline__ Z scale_z(double a,Z x) {return make_cuDoubleComplex(a*x.x,a*x.y);}
__device__ __forceinline__ Z group_sum(Z x) {
  // All lanes participate, including padded rows of the last warp.
  for(int d=lanes/2;d;d/=2) {
    x.x+=__shfl_down_sync(0xffffffffu,x.x,d,lanes);
    x.y+=__shfl_down_sync(0xffffffffu,x.y,d,lanes);
  }
  return x;
}
struct LocalH {
  int row,lane;
  int column[small_n/lanes];
  Z value[small_n/lanes];
  __device__ __forceinline__ void load(int n,CsrView h) {
    row=threadIdx.x/lanes;lane=threadIdx.x%lanes;
    const int first=row<n?h.rows[row]-1:0,end=row<n?h.rows[row+1]-1:0;
#pragma unroll
    for(int j=0;j<small_n/lanes;++j) {
      const int p=first+lane+j*lanes;
      column[j]=p<end?h.cols[p]-1:0;
      value[j]=p<end?h.values[p]:make_cuDoubleComplex(0,0);
    }
  }
  __device__ __forceinline__ Z product(const Z* x) const {
    Z sum=make_cuDoubleComplex(0,0);
#pragma unroll
    for(int j=0;j<small_n/lanes;++j)sum=cuCadd(sum,cuCmul(value[j],x[column[j]]));
    return group_sum(sum);
  }
  __device__ __forceinline__ Z polynomial(Z source,const double* coeff,int count,Z* scratch) const {
    if(!count)return source;
    Z* b1=scratch;Z* b2=scratch+small_n;Z* b0=scratch+2*small_n;
    if(!lane){b1[row]=scale_z(coeff[count-1],source);b2[row]=make_cuDoubleComplex(0,0);}
    __syncthreads();
    for(int j=count-2;j>=0;--j) {
      Z sum=product(b1);
      if(!lane)b0[row]=cuCadd(cuCsub(scale_z(j?2.0:1.0,sum),b2[row]),scale_z(coeff[j],source));
      __syncthreads();
      Z* temp=b2;b2=b1;b1=b0;b0=temp;
    }
    const Z result=b1[row];
    __syncthreads();
    return result;
  }
};

__global__ void __launch_bounds__(512) optical_probe(int n,int orders,int stride,CsrView h,CsrView p,
    const Z* seeds,const double* initial,int ni,const double* final,int nf,Z* left,Z* right,double* mass) {
  __shared__ Z scratch[3*small_n];
  __shared__ double weights[small_n];
  LocalH a;a.load(n,h);
  const int r=a.row,l=a.lane,base=blockIdx.x*n;
  const Z zero=make_cuDoubleComplex(0,0);
  Z start=r<n?seeds[base+r]:zero;
  for(int leg=0;leg<2;++leg) {
    if(leg==0)start=a.polynomial(start,initial,ni,scratch);
    else {
      start=a.polynomial(start,final,nf,scratch);
      if(!l)weights[r]=start.x*start.x+start.y*start.y;
      __syncthreads();
      if(threadIdx.x==0) {
        double sum=0;
        for(int i=0;i<n;++i)sum+=weights[i];
        mass[blockIdx.x]=sum;
      }
      start=a.polynomial(start,final,nf,scratch);
    }
    Z* current=scratch;Z* previous=scratch+small_n;Z* next=scratch+2*small_n;
    if(!l){current[r]=start;previous[r]=zero;}
    __syncthreads();
    for(int m=0;m<orders;++m) {
      const auto offset=std::size_t(m)*stride+base+r;
      if(leg==0) {
        Z sum=zero;
        if(r<n)for(int j=p.rows[r]-1+l;j<p.rows[r+1]-1;j+=lanes)
          sum=cuCadd(sum,cuCmul(p.values[j],current[p.cols[j]-1]));
        sum=group_sum(sum);
        if(!l && r<n)left[offset]=sum;
        if(m==0)start=sum; // Only lane zero supplies each filter input.
      }else if(!l && r<n)right[offset]=current[r];
      if(m+1<orders) {
        const Z y=a.product(current);
        if(!l)next[r]=m?cuCsub(scale_z(2,y),previous[r]):y;
        __syncthreads();
        Z* temp=previous;previous=current;current=next;next=temp;
      }
    }
    __syncthreads();
  }
}

void probe_stream(std::vector<Z>& start,std::int64_t seed,int n,bool complete) {
  std::uint64_t state=static_cast<std::uint64_t>(seed);if(!state)state=1;
  const Z phases[4]={{1,0},{0,1},{-1,0},{0,-1}};
  if(complete) {
    std::fill(start.begin(),start.end(),make_cuDoubleComplex(0,0));
    for(int i=0;i<n;++i)start[std::size_t(i)*n+i]=phases[0];
  }else for(auto& x:start){state^=state<<13;state^=state>>7;state^=state<<17;x=phases[state>>62];}
}

// Same projected Lanczos prepass, with both complete reorthogonalization
// passes performed on device. No per-step norm or dot product crosses PCIe.
__global__ void __launch_bounds__(512) carrier_probe(int n,int steps,CsrView h,const Z* seeds,
    const double* coeff,int orders,Z* history,double* diag,double* off,double* mass,int* counts) {
  __shared__ Z scratch[3*small_n],projection[small_n];
  __shared__ double parts[small_n],norm;
  LocalH a;a.load(n,h);
  const int r=a.row,l=a.lane,probe=blockIdx.x;
  const Z zero=make_cuDoubleComplex(0,0);
  const Z original=r<n?seeds[probe*n+r]:zero;
  const Z valence=a.polynomial(original,coeff,orders,scratch);
  Z* current=scratch;Z* residual=scratch+small_n;
  Z* basis=history+std::size_t(probe)*steps*n;
  for(int band=0;band<2;++band) {
    const int id=2*probe+band;
    const Z x=band?cuCsub(original,valence):valence;
    if(!l)parts[r]=x.x*x.x+x.y*x.y;
    __syncthreads();
    if(threadIdx.x==0) {
      double sum=0;
      for(int i=0;i<n;++i)sum+=parts[i];
      norm=sqrt(sum);mass[id]=sum;counts[id]=0;
    }
    __syncthreads();
    if(norm==0)continue;
    if(!l)current[r]=scale_z(1/norm,x);
    __syncthreads();
    for(int j=0;j<steps;++j) {
      const int offset=id*steps+j;
      const Z y=a.product(current);
      if(!l) {
        if(r<n)basis[j*n+r]=current[r];
        residual[r]=y;
        parts[r]=current[r].x*y.x+current[r].y*y.y;
      }
      __syncthreads();
      if(threadIdx.x==0) {
        double sum=0;
        for(int i=0;i<n;++i)sum+=parts[i];
        diag[offset]=sum;
      }
      for(int pass=0;pass<2;++pass) {
        Z dot=zero;
        if(r<=j)for(int i=l;i<n;i+=lanes)
          dot=cuCadd(dot,cuCmul(cuConj(basis[r*n+i]),residual[i]));
        dot=group_sum(dot);
        if(!l)projection[r]=dot;
        __syncthreads();
        Z update=zero;
        if(r<n)for(int i=l;i<=j;i+=lanes)
          update=cuCadd(update,cuCmul(basis[i*n+r],projection[i]));
        update=group_sum(update);
        if(!l)residual[r]=cuCsub(residual[r],update);
        __syncthreads();
      }
      if(!l)parts[r]=residual[r].x*residual[r].x+residual[r].y*residual[r].y;
      __syncthreads();
      if(threadIdx.x==0) {
        double sum=0;
        for(int i=0;i<n;++i)sum+=parts[i];
        norm=sqrt(sum);counts[id]=j+1;
        if(j+1<steps)off[offset]=norm;
      }
      __syncthreads();
      if(j+1==steps || norm<=128*2.2204460492503131e-16)break;
      if(!l)current[r]=scale_z(1/norm,residual[r]);
      __syncthreads();
    }
    __syncthreads();
  }
}

void fft_check(cufftResult s) {
  if(s!=CUFFT_SUCCESS)throw std::runtime_error("FastCheb cuFFT failed (code "+std::to_string(int(s))+").");
}
struct FftPlan {
  cufftHandle handle=0;
  std::size_t workspace=0;
  FftPlan(int size,int batch,cudaStream_t q) {
    fft_check(cufftCreate(&handle));
    try {
      fft_check(cufftSetAutoAllocation(handle,0));
      fft_check(cufftMakePlan1d(handle,size,CUFFT_Z2Z,batch,&workspace));
      fft_check(cufftSetStream(handle,q));
    }catch(...){cufftDestroy(handle);handle=0;throw;}
  }
  ~FftPlan(){if(handle)cufftDestroy(handle);}
};
__device__ Z fast_node(const kpm::FastChebNode& node,const Z* values,std::size_t mask,Z constant) {
  Z result=scale_z(node.theta,constant);
#pragma unroll
  for(int j=0;j<kpm::fastcheb_stencil;++j)
    result=cuCadd(result,scale_z(node.weights[j],values[(node.first+j)&mask]));
  return result;
}
__global__ void fast_angular(int orders,std::size_t size,int batch,int active,int stride,int first,
    const Z* left,const Z* right,const double* jackson,Z* angular) {
  const auto index=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
  if(index>=2*std::size_t(batch)*size)return;
  const auto row=index/size,k=index%size;
  const int probe=int(row%batch),axis=int(row/batch);
  Z x=make_cuDoubleComplex(0,0);
  if(probe<active && k && (k<std::size_t(orders) || size-k<std::size_t(orders))) {
    const int m=int(k<std::size_t(orders)?k:size-k);
    const auto c=(axis?right:left)[std::size_t(m)*stride+first+probe];
    const double sign=k<std::size_t(orders)?-1:1;
    // cuFFT's inverse is unnormalized. CPU FFT normalizes by size and
    // correspondingly scales the input coefficients by size.
    const double a=sign*jackson[m]/m;
    x=make_cuDoubleComplex(-a*c.y,a*c.x);
  }
  angular[index]=x;
}
__global__ void fast_bins(kpm::FastChebData d,int batch,int active,int stride,int first,
    const Z* left,const Z* right,const kpm::FastChebNode* ni,const kpm::FastChebNode* nf,
    const double* bi,const double* bf,const Z* angular,Z* energy,Z* ends) {
  const auto index=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
  if(index>=2*std::size_t(batch)*d.correlation_size)return;
  const auto row=index/d.correlation_size,j=index%d.correlation_size;
  const int probe=int(row%batch),axis=int(row/batch);
  const int count=axis?d.final_bins:d.initial_bins,full=axis?d.final_full:d.initial_full;
  const double tail=axis?d.final_tail:d.initial_tail;
  Z x=make_cuDoubleComplex(0,0);
  if(probe<active && j<std::size_t(count)) {
    const Z constant=(axis?right:left)[first+probe];
    const auto* nodes=axis?nf:ni;
    const auto* values=angular+row*d.angular_size;
    if(j==std::size_t(full) && tail>0) {
      const auto* basis=axis?bf:bi;const auto* c=axis?right:left;
      for(int m=0;m<d.orders;++m)x=cuCadd(x,scale_z(basis[m],c[std::size_t(m)*stride+first+probe]));
    }else {
      const Z zero=make_cuDoubleComplex(0,0);
      const Z a=fast_node(nodes[j],values,d.angular_size-1,zero);
      const Z b=fast_node(nodes[j+1],values,d.angular_size-1,zero);
      x=scale_z(1/(3.1415926535897932384626433832795*d.step),
          cuCadd(scale_z(nodes[j].theta-nodes[j+1].theta,constant),cuCsub(a,b)));
    }
  }
  if(j==std::size_t(full) && tail>0){ends[row]=x;x=make_cuDoubleComplex(0,0);}
  if(j==0 && tail==0)ends[row]=make_cuDoubleComplex(0,0);
  energy[index]=x;
}
// cuBLAS produces (orbital/probe, energy bin) columns. Pack rows for
// the energy FFT, excluding partial last bins exactly as fast_bins does.
__global__ void fast_projected_bins(kpm::FastChebData d,int batch,int active,int pitch,
    const Z* projected,Z* energy,Z* ends) {
  const auto index=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
  if(index>=2*std::size_t(batch)*d.correlation_size)return;
  const auto row=index/d.correlation_size,j=index%d.correlation_size;
  const int probe=int(row%batch),axis=int(row/batch);
  const int count=axis?d.final_bins:d.initial_bins,full=axis?d.final_full:d.initial_full;
  const double tail=axis?d.final_tail:d.initial_tail;
  Z x=make_cuDoubleComplex(0,0);
  if(probe<active && j<std::size_t(count))
    x=projected[std::size_t(axis)*batch*pitch+j*batch+probe];
  if(j==std::size_t(full) && tail>0){ends[row]=x;x=make_cuDoubleComplex(0,0);}
  if(j==0 && tail==0)ends[row]=make_cuDoubleComplex(0,0);
  energy[index]=x;
}
__global__ void fast_edges(kpm::FastChebData d,int batch,const Z* energy,const Z* ends,double* edges) {
  const int j=blockIdx.x*blockDim.x+threadIdx.x;
  if(j>=(d.initial_full>d.final_full?d.initial_full:d.final_full))return;
  double a=0,b=0,c=0;
  for(int r=0;r<batch;++r) {
    const auto* x=energy+std::size_t(r)*d.correlation_size;
    const auto* y=energy+std::size_t(batch+r)*d.correlation_size;
    if(d.initial_tail>0 && j<d.final_full)
      a+=cuCreal(cuCmul(cuConj(ends[r]),y[j]));
    if(d.final_tail>0 && j<d.initial_full)
      b+=cuCreal(cuCmul(cuConj(x[j]),ends[batch+r]));
    if(j==0 && d.initial_tail>0 && d.final_tail>0)
      c+=cuCreal(cuCmul(cuConj(ends[r]),ends[batch+r]));
  }
  if(j<d.final_full)edges[j]+=a;
  if(j<d.initial_full)edges[std::size_t(d.final_full)+j]+=b;
  if(j==0)edges[std::size_t(d.final_full)+d.initial_full]+=c;
}
__global__ void fast_product(std::size_t count,int batch,const Z* energy,Z* product) {
  const auto j=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
  if(j>=count)return;
  Z x=make_cuDoubleComplex(0,0);
  for(int r=0;r<batch;++r)
    x=cuCadd(x,cuCmul(cuConj(energy[std::size_t(r)*count+j]),energy[std::size_t(batch+r)*count+j]));
  product[j]=cuCadd(product[j],x);
}
struct FastFFT {
  kpm::FastChebData shape;
  int batch=128;
  bool direct=false;
  std::unique_ptr<Device<double>> initial_bin,final_bin;
  std::unique_ptr<Device<Z>> projected;
  Device<kpm::FastChebNode> initial,final;
  Device<double> jackson,edges,initial_basis,final_basis;
  Device<Z> product;
  Device<int> invalid;
  std::unique_ptr<Device<Z>> angular,energy,ends,coefficients;
  std::unique_ptr<Device<char>> workspace;
  std::unique_ptr<FftPlan> angular_plan,energy_plan;
  bool matches(const kpm::FastChebData& d) const {
    return d.orders==shape.orders && d.angular_size==shape.angular_size && d.correlation_size==shape.correlation_size &&
        d.initial_full==shape.initial_full && d.final_full==shape.final_full &&
        d.initial_bins==shape.initial_bins && d.final_bins==shape.final_bins &&
        d.center==shape.center && d.half==shape.half && d.step==shape.step &&
        d.initial_origin==shape.initial_origin && d.initial_end==shape.initial_end &&
        d.final_origin==shape.final_origin && d.final_end==shape.final_end && d.workspace_mb==shape.workspace_mb &&
        bool(d.initial_bin_basis)==bool(shape.initial_bin_basis) &&
        bool(d.final_bin_basis)==bool(shape.final_bin_basis);
  }
  FastFFT(const kpm::FastChebData& d,cudaStream_t q,int rows)
      :shape(d),initial(std::size_t(d.initial_bins)+1),final(std::size_t(d.final_bins)+1),
       jackson(d.orders),edges(std::size_t(d.initial_full)+d.final_full+1),
       initial_basis(d.initial_tail>0?d.orders:0),final_basis(d.final_tail>0?d.orders:0),product(d.correlation_size),invalid(1) {
    if(d.angular_size>std::size_t(std::numeric_limits<int>::max()) ||
       d.correlation_size>std::size_t(std::numeric_limits<int>::max()))
      throw std::runtime_error("FastCheb cuFFT dimensions exceed 32 bits.");
    batch=1;while(batch<std::min(128,rows))batch*=2;
    std::size_t available,total;cuda_check(cudaMemGetInfo(&available,&total));
    const double limit=std::min(0.7*double(available),d.workspace_mb*1048576.0);
    const double basis_bytes=sizeof(double)*double(d.orders)*(double(d.initial_bins)+d.final_bins);
    direct=d.initial_bin_basis && d.final_bin_basis && basis_bytes<=0.4*limit;
    if(direct) {
      initial_bin.reset(new Device<double>(std::size_t(d.orders)*d.initial_bins,true));
      final_bin.reset(new Device<double>(std::size_t(d.orders)*d.final_bins,true));
      if(!initial_bin->p || !final_bin->p){initial_bin.reset();final_bin.reset();direct=false;}
    }
    if(direct)while(batch<std::min(1024,rows))batch*=2;
    const double fixed=sizeof(kpm::FastChebNode)*(double(d.initial_bins)+d.final_bins+2)+
        sizeof(double)*(double(d.orders)*(1+(d.initial_tail>0)+(d.final_tail>0))+
            d.initial_full+double(d.final_full)+1)+sizeof(Z)*double(d.correlation_size)+(direct?basis_bytes:0);
    const double budget=limit-fixed;
    const auto projection_pitch=std::max(d.initial_bins,d.final_bins);
    for(;;) {
      if(!direct)angular_plan.reset(new FftPlan(int(d.angular_size),2*batch,q));
      energy_plan.reset(new FftPlan(int(d.correlation_size),2*batch,q));
      const auto bytes=std::max(angular_plan?angular_plan->workspace:std::size_t(0),energy_plan->workspace);
      const double need=sizeof(Z)*2.0*batch*((direct?double(projection_pitch):double(d.angular_size))+
          double(d.correlation_size)+d.orders+1)+bytes;
      if(need<=budget) {
        workspace.reset(new Device<char>(bytes));
        if(angular_plan)fft_check(cufftSetWorkArea(angular_plan->handle,workspace->p));
        fft_check(cufftSetWorkArea(energy_plan->handle,workspace->p));
        break;
      }
      angular_plan.reset();energy_plan.reset();
      if(batch==1)throw std::runtime_error("optics.workspace_mb cannot hold one FastCheb cuFFT row pair.");
      batch/=2;
    }
    if(direct)projected.reset(new Device<Z>(2*std::size_t(batch)*projection_pitch));
    else angular.reset(new Device<Z>(2*std::size_t(batch)*d.angular_size));
    energy.reset(new Device<Z>(2*std::size_t(batch)*d.correlation_size));
    ends.reset(new Device<Z>(2*std::size_t(batch)));
    coefficients.reset(new Device<Z>(2*std::size_t(batch)*d.orders));
    initial.put(d.initial_nodes,std::size_t(d.initial_bins)+1,q);
    final.put(d.final_nodes,std::size_t(d.final_bins)+1,q);
    jackson.put(d.jackson,d.orders,q);
    if(d.initial_tail>0)initial_basis.put(d.initial_tail_basis,d.orders,q);
    if(d.final_tail>0)final_basis.put(d.final_tail_basis,d.orders,q);
    if(direct) {
      initial_bin->put(d.initial_bin_basis,std::size_t(d.orders)*d.initial_bins,q);
      final_bin->put(d.final_bin_basis,std::size_t(d.orders)*d.final_bins,q);
    }
  }
};
void fast_cuda_add(Context& context,const kpm::FastChebData& d,int rows,
    const Z* left,const Z* right,bool resident) {
  kpm::PhaseTimer whole(kpm::FastChebTransform);(void)whole;
  const auto q=context.stream;
  StreamFence fence{q,nullptr};(void)fence;
  if(context.fast && !context.fast->matches(d)){delete context.fast;context.fast=nullptr;}
  if(!context.fast)context.fast=new FastFFT(d,q,rows);
  auto& f=*context.fast;
  kpm::CudaTimeline timing(q,context.events);
  timing.begin(kpm::GpuKernels);
  if(d.reset) {
    cuda_check(cudaMemsetAsync(f.invalid.p,0,sizeof(int),q));
    cuda_check(cudaMemsetAsync(f.product.p,0,d.correlation_size*sizeof(Z),q));
    cuda_check(cudaMemsetAsync(f.edges.p,0,(std::size_t(d.initial_full)+d.final_full+1)*sizeof(double),q));
  }
  for(int first=0;first<rows;) {
    const int active=std::min(f.batch,rows-first);
    auto* a=left;auto* b=right;int stride=rows,offset=first;
    if(!resident) {
      timing.end();timing.begin(kpm::GpuUpload);
      const auto pitch=std::size_t(f.batch)*sizeof(Z),width=std::size_t(active)*sizeof(Z);
      a=f.coefficients->p;b=a+std::size_t(f.batch)*d.orders;
      cuda_check(cudaMemcpy2DAsync(const_cast<Z*>(a),pitch,left+first,std::size_t(rows)*sizeof(Z),
          width,d.orders,cudaMemcpyHostToDevice,q));
      cuda_check(cudaMemcpy2DAsync(const_cast<Z*>(b),pitch,right+first,std::size_t(rows)*sizeof(Z),
          width,d.orders,cudaMemcpyHostToDevice,q));
      stride=f.batch;offset=0;
      timing.end();timing.begin(kpm::GpuKernels);
    }
    const auto energy_count=2*std::size_t(f.batch)*d.correlation_size;
    if(f.direct) {
      timing.end();timing.begin(kpm::FastChebGpuProjection,kpm::GpuKernels);
      const int pitch=std::max(d.initial_bins,d.final_bins);
      const double one=1,zero=0;
      for(int axis=0;axis<2;++axis) {
        const auto* input=(axis?b:a)+offset;
        const int bins=axis?d.final_bins:d.initial_bins;
        const auto* basis=axis?f.final_bin->p:f.initial_bin->p;
        auto* output=f.projected->p+std::size_t(axis)*f.batch*pitch;
        blas_check(cublasDgemm(context.blas,CUBLAS_OP_N,CUBLAS_OP_N,2*active,bins,d.orders,&one,
            reinterpret_cast<const double*>(input),2*stride,basis,d.orders,&zero,
            reinterpret_cast<double*>(output),2*f.batch));
        kpm_profile_count(kpm::OpticalGemmCalls,1);
      }
      fast_projected_bins<<<unsigned((energy_count+255)/256),256,0,q>>>(d,f.batch,active,pitch,
          f.projected->p,f.energy->p,f.ends->p);
      cuda_check(cudaGetLastError());
      timing.end();timing.begin(kpm::GpuKernels);
      kpm_profile_count(kpm::FastChebGpuBlasRows,active);
    }else {
      const auto angular_count=2*std::size_t(f.batch)*d.angular_size;
      fast_angular<<<unsigned((angular_count+255)/256),256,0,q>>>(d.orders,d.angular_size,f.batch,active,
          stride,offset,a,b,f.jackson.p,f.angular->p);
      cuda_check(cudaGetLastError());
      fft_check(cufftExecZ2Z(f.angular_plan->handle,f.angular->p,f.angular->p,CUFFT_INVERSE));
      fast_bins<<<unsigned((energy_count+255)/256),256,0,q>>>(d,f.batch,active,stride,offset,a,b,
          f.initial.p,f.final.p,f.initial_basis.p,f.final_basis.p,f.angular->p,f.energy->p,f.ends->p);
      cuda_check(cudaGetLastError());
      kpm_profile_count(kpm::FastChebGpuFftRows,active);
    }
    if(d.initial_tail>0 || d.final_tail>0) {
      const auto count=std::max(d.initial_full,d.final_full);
      fast_edges<<<1+(count-1)/256,256,0,q>>>(d,f.batch,f.energy->p,f.ends->p,f.edges.p);
      cuda_check(cudaGetLastError());
    }
    fft_check(cufftExecZ2Z(f.energy_plan->handle,f.energy->p,f.energy->p,CUFFT_FORWARD));
    fast_product<<<unsigned((d.correlation_size+255)/256),256,0,q>>>(d.correlation_size,f.batch,f.energy->p,f.product.p);
    cuda_check(cudaGetLastError());
    first+=active;
    // Pageable mapped histories may otherwise be reused while a transfer is pending.
    if(!resident){timing.end();timing.collect();timing.begin(kpm::GpuKernels);}
  }
  if(d.download) {
    check_optical(2*d.correlation_size,reinterpret_cast<const double*>(f.product.p),f.invalid.p,q);
    check_optical(std::size_t(d.initial_full)+d.final_full+1,f.edges.p,f.invalid.p,q);
  }
  timing.end();
  int invalid_host=0;
  if(d.download) {
    timing.begin(kpm::GpuDownload);
    cuda_check(cudaMemcpyAsync(&invalid_host,f.invalid.p,sizeof(int),cudaMemcpyDeviceToHost,q));
    cuda_check(cudaMemcpyAsync(d.product,f.product.p,d.correlation_size*sizeof(Z),cudaMemcpyDeviceToHost,q));
    cuda_check(cudaMemcpyAsync(d.initial_edge,f.edges.p,std::size_t(d.final_full)*sizeof(double),cudaMemcpyDeviceToHost,q));
    cuda_check(cudaMemcpyAsync(d.final_edge,f.edges.p+d.final_full,std::size_t(d.initial_full)*sizeof(double),cudaMemcpyDeviceToHost,q));
    cuda_check(cudaMemcpyAsync(d.corner,f.edges.p+std::size_t(d.final_full)+d.initial_full,sizeof(double),cudaMemcpyDeviceToHost,q));
    timing.end();
  }
  timing.collect();
  if(invalid_host)throw std::runtime_error("Non-finite CUDA FastCheb contraction.");
  kpm_profile_count(kpm::FastChebRows,rows);
}

Context::~Context() {
  delete fast;
  delete small;
  delete hamiltonian;
  if(blas)cublasDestroy(blas);if(upload)cudaStreamDestroy(upload);if(stream)cudaStreamDestroy(stream);
}

}
extern "C" int kpm_optical_cuda(int n,const int* hr,const int* hc,const void* hv,
    const int* pr,const int* pc,const void* pv,int orders,int probes,std::int64_t seed,int tile,
    int hole_orders,const double* hole,int electron_orders,const double* electron,
    void* history_raw,double* moments,char* error,int error_size,double workspace_mb,std::int64_t operator_tag) {
  try {
    kpm::PhaseTimer whole(kpm::GpuWall),work_time(kpm::GpuWork),setup(kpm::GpuSetup);(void)whole;(void)work_time;(void)setup;
    auto& context=get_context();const auto q=context.stream;
    if(!context.upload)cuda_check(cudaStreamCreateWithFlags(&context.upload,cudaStreamNonBlocking));
    const auto upload=context.upload;
    const bool reuse_h=context.h_valid && context.hamiltonian && context.h_tag==operator_tag &&
        context.h_dimension==n && context.h_nonzeros==hr[n]-1;
    if(!reuse_h) {
      context.h_valid=false;delete context.hamiltonian;context.hamiltonian=nullptr;
      context.hamiltonian=new Matrix(n,hr);
    }else kpm_profile_count(kpm::OpticalHReuses,1);
    auto& h=*context.hamiltonian;
    std::size_t available,total;cuda_check(cudaMemGetInfo(&available,&total));
    const auto vector_bytes=static_cast<std::size_t>(n)*sizeof(cuDoubleComplex);
    const auto moment_count=static_cast<std::size_t>(orders)*orders;
    const auto table_bytes=moment_count*sizeof(double);
    if(n>std::numeric_limits<int>::max()/2)throw std::runtime_error("Optical BLAS dimension exceeds 32 bits");
    // Keep the fused recurrence whenever both histories fit. Only the
    // output of the trace contraction needs to be tiled when M*M exceeds
    // workspace_mb; falling back here would relaunch every filter order.
    const double histories_bytes=double(vector_bytes)*probes*(2.0*orders+1)+sizeof(double)*double(probes)+sizeof(int);
    const double recoverable=available+(context.small?double(context.small->bytes()):0);
    const double batch_budget=std::min(0.6*recoverable,std::max(0.0,workspace_mb*1024*1024-context.sum_bytes));
    const double column_bytes=sizeof(double)*double(orders);
    const int result_columns=batch_budget>=histories_bytes+column_bytes?
        int(std::min(double(orders),std::floor((batch_budget-histories_bytes)/column_bytes))):0;
    if(n<=small_n && probes<=std::numeric_limits<int>::max()/(2*n) && result_columns>0) {
      const int stride=n*probes,threads=32*((n*lanes+31)/32);
      if(context.small && !context.small->matches(n,orders,probes,false,result_columns)) {
        delete context.small;context.small=nullptr;
      }
      if(!context.small)context.small=new SmallBuffers(n,orders,probes,false,result_columns);
      if(!context.small->optical || context.small->optical_nnz!=pr[n]-1) {
        context.small->optical.reset(new Matrix(n,pr));context.small->optical_nnz=pr[n]-1;
      }
      auto& seeds=context.small->seeds;auto& left=context.small->left;auto& right=context.small->right;
      auto& result=context.small->result;auto& mass=context.small->mass;
      auto& start=context.small->start;auto& norms=context.small->norms;
      auto& invalid=context.small->invalid;int invalid_host=0;
      StreamFence fence{q,nullptr};(void)fence;
      setup.stop();
      {kpm::PhaseTimer seeds_time(kpm::GpuSeeds);(void)seeds_time;probe_stream(start,seed,n,false);}
      kpm::CudaTimeline timing(q,context.events);
      timing.begin(kpm::GpuUpload);
      if(!reuse_h)h.put(n,hr,hc,hv,q);
      context.small->optical->put(n,pr,pc,pv,q);
      const auto* initial=context.small->filter(hole,hole_orders,q);
      const auto* final=context.small->filter(electron,electron_orders,q);
      seeds.put(start.data(),stride,q);
      timing.end();timing.begin(kpm::OpticalGpuVectors,kpm::GpuKernels);
      cuda_check(cudaMemsetAsync(invalid.p,0,sizeof(int),q));
      optical_probe<<<probes,threads,0,q>>>(n,orders,stride,view(h),view(*context.small->optical),seeds.p,
          initial,hole_orders,final,electron_orders,left.p,right.p,mass.p);
      cuda_check(cudaGetLastError());
      timing.end();
      const double trace_scale=hole_orders?1.0/probes:1.0,zero=0;
      const bool accumulate=hole_orders>0 && context.sum_kind>=0 && context.sum_kind<3 &&
          context.sum_count==moment_count && bool(context.sums[context.sum_kind]);
      int gemms=0;
      for(int first=0;first<orders;) {
        const int columns=std::min(result_columns,orders-first);
        timing.begin(kpm::OpticalGpuContract,kpm::GpuKernels);
        blas_check(cublasDgemm(context.blas,CUBLAS_OP_T,CUBLAS_OP_N,orders,columns,2*stride,&trace_scale,
            reinterpret_cast<const double*>(left.p),2*stride,
            reinterpret_cast<const double*>(right.p+std::size_t(first)*stride),2*stride,
            &zero,result.p,orders));
        const auto count=std::size_t(columns)*orders;
        check_optical(count,result.p,invalid.p,q);
        if(accumulate) {
          const auto blocks=std::min<std::size_t>(65535,(count+255)/256);
          add_optical<<<unsigned(blocks),256,0,q>>>(count,std::size_t(first)*orders,result.p,
              context.sums[context.sum_kind]->p,context.sum_factor,mass.p,probes);
          cuda_check(cudaGetLastError());
        }
        timing.end();timing.begin(kpm::GpuDownload);
        if(!accumulate)cuda_check(cudaMemcpyAsync(moments+std::size_t(first)*orders,result.p,
            count*sizeof(double),cudaMemcpyDeviceToHost,q));
        first+=columns;++gemms;
        if(first==orders) {
          if(hole_orders)cuda_check(cudaMemcpyAsync(norms.data(),mass.p,probes*sizeof(double),cudaMemcpyDeviceToHost,q));
          cuda_check(cudaMemcpyAsync(&invalid_host,invalid.p,sizeof(int),cudaMemcpyDeviceToHost,q));
        }
        timing.end();
      }
      timing.collect();
      if(invalid_host)throw std::runtime_error("Non-finite CUDA optical moments.");
      if(hole_orders) {
        moments[0]=0;for(double v:norms)moments[0]+=v;
        moments[0]/=probes;
        if(!std::isfinite(moments[0]))throw std::runtime_error("Non-finite CUDA optical trace mass.");
      }
      if(accumulate){context.sum_consumed=true;kpm_profile_count(kpm::OpticalDeviceRecords,1);}
      context.h_tag=operator_tag;context.h_dimension=n;context.h_nonzeros=hr[n]-1;context.h_valid=true;
      kpm_profile_count(kpm::OpticalHistoryCalls,1);kpm_profile_count(kpm::OpticalCachedOrders,orders);
      kpm_profile_count(kpm::OpticalProbeBatches,1);kpm_profile_count(kpm::OpticalGemmCalls,gemms);
      if(result_columns<orders)kpm_profile_count(kpm::OpticalTiledBatches,1);
      kpm_profile_count(kpm::OpticalFilterSteps,static_cast<long long>(probes)*
          (std::max(0,hole_orders-1)+2*std::max(0,electron_orders-1)));
      kpm_profile_count(kpm::OpticalRecurrenceSteps,static_cast<long long>(probes)*(3*orders-2));
      kpm_profile_count(kpm::OpticalCustomLaunches,1);
      return 0;
    }
    if(context.small) {
      delete context.small;context.small=nullptr;
      cuda_check(cudaMemGetInfo(&available,&total));
    }
    Matrix p(n,pr);
    Device<double> hole_coefficients(hole_orders),electron_coefficients(electron_orders);
    cuda_check(cudaMemGetInfo(&available,&total));
    // Reserve room for the live vectors before deciding how much of the
    // history fits. A resident prefix is contracted in one call per right tile.
    const std::size_t usable=std::min(available-available/5,
        static_cast<std::size_t>(std::max(0.0,workspace_mb*1048576.0-context.sum_bytes)));
    const bool device_sum=table_bytes<=usable/4;
    int width=std::min(tile,orders),cached_orders=0;
    for(;;) {
      const auto accumulation=device_sum?table_bytes:static_cast<std::size_t>(orders)*width*sizeof(double);
      const auto work_vectors=(hole_orders||electron_orders)?6:3;
      const auto capacity=accumulation<usable?(usable-accumulation)/vector_bytes:0;
      if(capacity>=std::size_t(work_vectors)+width+orders) {
        cached_orders=orders;
        break;
      }
      const auto live=std::size_t(work_vectors)+3*std::size_t(width);
      if(capacity>=live) {
        cached_orders=static_cast<int>(std::min<std::size_t>(orders,capacity-live));
        cached_orders-=cached_orders%width;
        break;
      }
      if(width==1)throw std::runtime_error("Insufficient GPU memory for one optical recurrence/contraction tile");
      width=std::max(1,width/2);
    }
    Device<cuDoubleComplex> history_device(static_cast<std::size_t>(cached_orders)*n,true);
    if(cached_orders && !history_device.p) {
      cached_orders=0;
      // The resident layout did not reserve two staging buffers. Shrink
      // the tile if the optional full allocation failed due to fragmentation.
      while(width>1 && (3.0*width+6)*vector_bytes+
          (device_sum?table_bytes:std::size_t(orders)*width*sizeof(double))>usable)width=std::max(1,width/2);
    }
    // Status 5 asks the caller for spill space before any computation.
    if(cached_orders<orders && !history_raw)return 5;
    const auto staging=cached_orders<orders?static_cast<std::size_t>(n)*width:0;
    Device<cuDoubleComplex> work(static_cast<std::size_t>(n)*3),left0(staging),left1(staging),
        right(static_cast<std::size_t>(n)*width);
    Device<cuDoubleComplex> filter_work((hole_orders||electron_orders)?static_cast<std::size_t>(n)*3:0);
    Device<double> summed(device_sum?moment_count:static_cast<std::size_t>(orders)*width);
    Device<int> invalid(1);int invalid_host=0;
    std::vector<cuDoubleComplex> start(n);
    std::vector<double> host_slab(device_sum?0:static_cast<std::size_t>(orders)*width);
    const auto tile_bytes=vector_bytes*width;
    const auto pin_budget=static_cast<std::size_t>(std::min(double(64u*1024u*1024u),workspace_mb*131072.0));
    const bool can_pin=cached_orders<orders && tile_bytes<=pin_budget;
    Pinned pin0(can_pin?tile_bytes:0),pin1(can_pin?tile_bytes:0);
    const bool pinned=pin0.p && pin1.p;
    CopyEvents copy;
    StreamFence fence{q,upload};(void)fence; // Also protects staging/device buffers on exception.
    auto* history=static_cast<cuDoubleComplex*>(history_raw);
    std::uint64_t state=static_cast<std::uint64_t>(seed);if(!state)state=1;
    const cuDoubleComplex phases[4]={{1,0},{0,1},{-1,0},{0,-1}};
    const double one=1.0,trace_scale=hole_orders?1.0/probes:1.0;
    double emission_mass=0;
    kpm_profile_count(kpm::OpticalHistoryCalls,1);
    kpm_profile_count(kpm::OpticalCachedOrders,cached_orders);
    setup.stop();
    kpm::CudaTimeline timing(q,context.events),copies(upload,context.upload_events);
    timing.begin(kpm::GpuUpload);
    if(!reuse_h)h.put(n,hr,hc,hv,q);
    p.put(n,pr,pc,pv,q);
    hole_coefficients.put(hole,hole_orders,q);electron_coefficients.put(electron,electron_orders,q);
    timing.end();
    cuda_check(cudaMemsetAsync(invalid.p,0,sizeof(int),q));
    if(device_sum)cuda_check(cudaMemsetAsync(summed.p,0,table_bytes,q));

    for(int slot=0;slot<2;++slot) {
      cuda_check(cudaEventRecord(copy.ready[slot],q));cuda_check(cudaEventRecord(copy.free[slot],q));
    }
    for(int probe=0;probe<probes;++probe) {
      {
        kpm::PhaseTimer seeds(kpm::GpuSeeds);(void)seeds;
        for(auto& value:start){state^=state<<13;state^=state>>7;state^=state<<17;value=phases[state>>62];}
      }
      auto* previous=work.p;auto* current=work.p+n;auto* next=work.p+2*static_cast<std::size_t>(n);
      timing.begin(kpm::GpuUpload);
      cuda_check(cudaMemcpyAsync(current,start.data(),vector_bytes,cudaMemcpyHostToDevice,q));
      timing.end();timing.begin(kpm::GpuKernels);
      if(hole_orders){filter(h,n,current,previous,hole_coefficients,hole_orders,filter_work,q);std::swap(current,previous);}
      for(int m=0;m<orders;++m) {
        const int slot=m%width;
        auto* destination=m<cached_orders?history_device.p+static_cast<std::size_t>(m)*n:
            left0.p+static_cast<std::size_t>(slot)*n;
        multiply(p,n,current,nullptr,destination,1,0,q);
        if((slot+1==width || m+1==orders) && m-slot>=cached_orders) {
          timing.end();timing.begin(kpm::GpuDownload);
          cuda_check(cudaMemcpyAsync(history+static_cast<std::size_t>(m-slot)*n,left0.p,
              static_cast<std::size_t>(slot+1)*vector_bytes,cudaMemcpyDeviceToHost,q));
          timing.end();timing.begin(kpm::GpuKernels);
        }
        if(m+1<orders){multiply(h,n,current,previous,next,m==0?1:2,m==0?0:-1,q);
          auto* spare=previous;previous=current;current=next;next=spare;}
      }
      timing.end();
      if(cached_orders<orders)timing.collect(); // Host staging reads this history.
      previous=work.p;current=work.p+n;next=work.p+2*static_cast<std::size_t>(n);
      timing.begin(cached_orders?kpm::GpuKernels:kpm::GpuUpload);
      cuda_check(cudaMemcpyAsync(current,cached_orders?static_cast<void*>(history_device.p):static_cast<void*>(history),
          vector_bytes,cached_orders?cudaMemcpyDeviceToDevice:cudaMemcpyHostToDevice,q));
      timing.end();timing.begin(kpm::GpuKernels);
      if(electron_orders) {
        filter(h,n,current,previous,electron_coefficients,electron_orders,filter_work,q);std::swap(current,previous);
        double norm=0;blas_check(cublasDznrm2(context.blas,n,current,1,&norm));emission_mass+=norm*norm;
        filter(h,n,current,previous,electron_coefficients,electron_orders,filter_work,q);std::swap(current,previous);
      }
      timing.end();
      std::array<int,2> loaded{{-1,-1}};
      const auto stage=[&](int m) {
        if(m>=orders || m<cached_orders)return;
        const int slot=(m/width)%2;
        if(loaded[slot]==m)return;
        const int rows=std::min(width,orders-m);
        const auto bytes=static_cast<std::size_t>(rows)*vector_bytes;
        const void* source=history+static_cast<std::size_t>(m)*n;
        if(pinned) {
          cuda_check(cudaEventSynchronize(copy.ready[slot]));
          void* host=slot?pin1.p:pin0.p;std::memcpy(host,source,bytes);source=host;
        }
        cuda_check(cudaStreamWaitEvent(upload,copy.free[slot],0));
        copies.begin(kpm::GpuUpload);
        cuda_check(cudaMemcpyAsync(slot?left1.p:left0.p,source,bytes,cudaMemcpyHostToDevice,upload));
        copies.end();cuda_check(cudaEventRecord(copy.ready[slot],upload));loaded[slot]=m;
        kpm_profile_count(kpm::OpticalOverlapTiles,1);
      };
      for(int first=0;first<orders;first+=width) {
        const int count=std::min(width,orders-first);
        timing.begin(kpm::GpuKernels);
        if(!device_sum)cuda_check(cudaMemsetAsync(summed.p,0,static_cast<std::size_t>(orders)*count*sizeof(double),q));
        for(int j=0;j<count;++j) {
          const int m=first+j;
          cuda_check(cudaMemcpyAsync(right.p+static_cast<std::size_t>(j)*n,current,vector_bytes,cudaMemcpyDeviceToDevice,q));
          if(m+1<orders){multiply(h,n,current,previous,next,m==0?1:2,m==0?0:-1,q);
            auto* spare=previous;previous=current;current=next;next=spare;}
        }
        timing.end();
        const auto contract=[&](const cuDoubleComplex* left,int offset,int rows) {
          // Re(A^H B) = [Re,Im](A)^T [Re,Im](B) with interleaved rows.
          // Accumulate directly, including the last partial tile and probe.
          auto* result=summed.p+(device_sum?std::size_t(first)*orders:0)+offset;
          blas_check(cublasDgemm(context.blas,CUBLAS_OP_T,CUBLAS_OP_N,rows,count,2*n,&trace_scale,
              reinterpret_cast<const double*>(left),2*n,reinterpret_cast<const double*>(right.p),2*n,
              &one,result,orders));
          kpm_profile_count(kpm::OpticalGemmCalls,1);
        };
        stage(cached_orders);
        if(cached_orders) {
          timing.begin(kpm::GpuKernels);
          contract(history_device.p,0,cached_orders);
          timing.end();
        }
        for(int m=cached_orders;m<orders;m+=width) {
          const int slot=(m/width)%2;
          stage(m);cuda_check(cudaStreamWaitEvent(q,copy.ready[slot],0));
          timing.begin(kpm::GpuKernels);
          contract(slot?left1.p:left0.p,m,std::min(width,orders-m));
          cuda_check(cudaEventRecord(copy.free[slot],q));
          timing.end();
          stage(m+width);
        }
        if(!device_sum) {
          timing.begin(kpm::GpuKernels);
          check_optical(static_cast<std::size_t>(orders)*count,summed.p,invalid.p,q);
          timing.end();timing.begin(kpm::GpuDownload);
          cuda_check(cudaMemcpyAsync(host_slab.data(),summed.p,static_cast<std::size_t>(orders)*count*sizeof(double),
              cudaMemcpyDeviceToHost,q));
          timing.end();timing.collect();copies.collect();
          for(std::size_t i=0;i<static_cast<std::size_t>(orders)*count;++i) {
            auto& value=moments[static_cast<std::size_t>(first)*orders+i];
            if(probe==0)value=host_slab[i];else value+=host_slab[i];
            if(!std::isfinite(value))throw std::runtime_error("Non-finite accumulated CUDA optical moments.");
          }
        }
      }
      timing.collect(); // The next probe reuses the host seed vector.
      if(cached_orders<orders)copies.collect();
    }
    if(device_sum) {
      timing.begin(kpm::GpuKernels);check_optical(moment_count,summed.p,invalid.p,q);timing.end();
      timing.begin(kpm::GpuDownload);
      cuda_check(cudaMemcpyAsync(moments,summed.p,table_bytes,cudaMemcpyDeviceToHost,q));timing.end();
    }
    timing.begin(kpm::GpuDownload);
    cuda_check(cudaMemcpyAsync(&invalid_host,invalid.p,sizeof(int),cudaMemcpyDeviceToHost,q));timing.end();
    timing.collect();copies.collect();
    if(invalid_host)throw std::runtime_error("Non-finite CUDA optical moments.");
    context.h_tag=operator_tag;context.h_dimension=n;context.h_nonzeros=hr[n]-1;context.h_valid=true;
    if(hole_orders) {
      moments[0]=emission_mass/probes;
      if(!std::isfinite(moments[0]))throw std::runtime_error("Non-finite CUDA optical trace mass.");
    }
    const auto filter_steps=static_cast<long long>(probes)*(hole_orders+2*electron_orders);
    const auto recurrence_steps=static_cast<long long>(probes)*(3*orders-2);
    kpm_profile_count(kpm::OpticalFilterSteps,filter_steps);
    kpm_profile_count(kpm::OpticalRecurrenceSteps,recurrence_steps);
    kpm_profile_count(kpm::OpticalCustomLaunches,filter_steps+recurrence_steps);
    return 0;
  }catch(const std::exception& e){std::snprintf(error,error_size,"KPM optics CUDA: %s",e.what());return 4;}
}

// FastCheb exports the same polynomial vectors as two_energy, without a
// quadratic product buffer. Small resident histories go straight to cuFFT.
extern "C" int kpm_optical_vectors_cuda(int n,const int* hr,const int* hc,const void* hv,
    const int* pr,const int* pc,const void* pv,int orders,int batch,int ni,const double* initial,
    int nf,const double* final,const void* starts,void* left_raw,void* right_raw,double* masses,
    char* error,int error_size,double workspace_mb,std::int64_t operator_tag,const void* fast_plan) {
  try {
    kpm::PhaseTimer whole(kpm::GpuWall),work_time(kpm::GpuWork),setup(kpm::GpuSetup);(void)whole;(void)work_time;(void)setup;
    auto& context=get_context();const auto q=context.stream;
    bool resident=false;
    const bool reuse_h=context.h_valid && context.hamiltonian && context.h_tag==operator_tag &&
        context.h_dimension==n && context.h_nonzeros==hr[n]-1;
    if(!reuse_h) {
      context.h_valid=false;delete context.hamiltonian;context.hamiltonian=nullptr;
      context.hamiltonian=new Matrix(n,hr);
    }else kpm_profile_count(kpm::OpticalHReuses,1);
    auto& h=*context.hamiltonian;
    std::size_t available,total;cuda_check(cudaMemGetInfo(&available,&total));
    const auto vector_bytes=std::size_t(n)*sizeof(Z),stride=std::size_t(n)*batch;
    const double batch_bytes=double(vector_bytes)*batch*(2.0*orders+1)+sizeof(double)*double(batch);
    const double recoverable=available+(context.small?double(context.small->bytes()):0);
    if(n<=small_n && stride<=std::size_t(std::numeric_limits<int>::max()) &&
        batch_bytes<=std::min(0.6*recoverable,workspace_mb*1048576.0)) {
      if(context.small && !context.small->matches(n,orders,batch,true)) {
        delete context.small;context.small=nullptr;
      }
      if(!context.small)context.small=new SmallBuffers(n,orders,batch,true);
      auto& b=*context.small;
      if(!b.optical || b.optical_nnz!=pr[n]-1) {
        b.optical.reset(new Matrix(n,pr));b.optical_nnz=pr[n]-1;
      }
      StreamFence fence{q,nullptr};(void)fence;
      setup.stop();
      kpm::CudaTimeline timing(q,context.events);
      timing.begin(kpm::GpuUpload);
      if(!reuse_h)h.put(n,hr,hc,hv,q);
      b.optical->put(n,pr,pc,pv,q);
      const auto* ci=b.filter(initial,ni,q);const auto* cf=b.filter(final,nf,q);
      b.seeds.put(starts,stride,q);
      timing.end();timing.begin(kpm::OpticalGpuVectors,kpm::GpuKernels);
      const int threads=32*((n*lanes+31)/32);
      optical_probe<<<batch,threads,0,q>>>(n,orders,int(stride),view(h),view(*b.optical),b.seeds.p,
          ci,ni,cf,nf,b.left.p,b.right.p,b.mass.p);
      cuda_check(cudaGetLastError());
      timing.end();timing.begin(kpm::GpuDownload);
      const auto bytes=stride*orders*sizeof(Z);
      if(!fast_plan) {
        cuda_check(cudaMemcpyAsync(left_raw,b.left.p,bytes,cudaMemcpyDeviceToHost,q));
        cuda_check(cudaMemcpyAsync(right_raw,b.right.p,bytes,cudaMemcpyDeviceToHost,q));
      }
      resident=true;
      cuda_check(cudaMemcpyAsync(masses,b.mass.p,batch*sizeof(double),cudaMemcpyDeviceToHost,q));
      timing.end();timing.collect();
      kpm_profile_count(kpm::OpticalCachedOrders,orders);
      kpm_profile_count(kpm::OpticalCustomLaunches,1);
    }else {
      if(context.small){delete context.small;context.small=nullptr;}
      Matrix p(n,pr);
      Device<double> ci(ni),cf(nf);
      cuda_check(cudaMemGetInfo(&available,&total));
      const double usable=std::min(0.7*double(available),(fast_plan?0.25:1.0)*workspace_mb*1048576.0);
      if(usable<8.0*vector_bytes)throw std::runtime_error("FastCheb GPU workspace cannot hold recurrence vectors.");
      const int width=int(std::min(double(orders),std::floor(usable/vector_bytes)-7));
      Device<Z> work(std::size_t(n)*3),filter_work(std::size_t(n)*3),
          source(n),tile(std::size_t(n)*width);
      StreamFence fence{q,nullptr};(void)fence;
      setup.stop();
      kpm::CudaTimeline timing(q,context.events);
      timing.begin(kpm::GpuUpload);
      if(!reuse_h)h.put(n,hr,hc,hv,q);p.put(n,pr,pc,pv,q);
      ci.put(initial,ni,q);cf.put(final,nf,q);
      timing.end();
      for(int r=0;r<batch;++r) {
        auto* previous=work.p;auto* current=work.p+n;auto* next=work.p+2*std::size_t(n);
        timing.begin(kpm::GpuUpload);
        cuda_check(cudaMemcpyAsync(current,static_cast<const Z*>(starts)+std::size_t(r)*n,
            vector_bytes,cudaMemcpyHostToDevice,q));
        timing.end();timing.begin(kpm::GpuKernels);
        filter(h,n,current,previous,ci,ni,filter_work,q);std::swap(current,previous);
        for(int leg=0;leg<2;++leg) {
          if(leg==1) {
            cuda_check(cudaMemcpyAsync(current,source.p,vector_bytes,cudaMemcpyDeviceToDevice,q));
            filter(h,n,current,previous,cf,nf,filter_work,q);std::swap(current,previous);
            double norm=0;blas_check(cublasDznrm2(context.blas,n,current,1,&norm));masses[r]=norm*norm;
            filter(h,n,current,previous,cf,nf,filter_work,q);std::swap(current,previous);
          }
          for(int m=0;m<orders;++m) {
            const int slot=m%width;
            auto* destination=tile.p+std::size_t(slot)*n;
            if(leg==0) {
              multiply(p,n,current,nullptr,destination,1,0,q);
              if(m==0)cuda_check(cudaMemcpyAsync(source.p,destination,vector_bytes,cudaMemcpyDeviceToDevice,q));
            }else cuda_check(cudaMemcpyAsync(destination,current,vector_bytes,cudaMemcpyDeviceToDevice,q));
            if(slot+1==width || m+1==orders) {
              timing.end();timing.begin(kpm::GpuDownload);
              auto* host=static_cast<Z*>(leg?right_raw:left_raw)+std::size_t(m-slot)*stride+std::size_t(r)*n;
              cuda_check(cudaMemcpy2DAsync(host,stride*sizeof(Z),tile.p,vector_bytes,vector_bytes,
                  slot+1,cudaMemcpyDeviceToHost,q));
              timing.end();timing.begin(kpm::GpuKernels);
            }
            if(m+1<orders) {
              multiply(h,n,current,previous,next,m?2:1,m?-1:0,q);
              auto* temp=previous;previous=current;current=next;next=temp;
            }
          }
        }
        timing.end();timing.collect();
      }
      const auto launches=static_cast<long long>(batch)*(ni+2*nf+3*orders-2);
      kpm_profile_count(kpm::OpticalCustomLaunches,launches);
    }
    if(fast_plan)fast_cuda_add(context,*static_cast<const kpm::FastChebData*>(fast_plan),int(stride),
        resident?context.small->left.p:static_cast<const Z*>(left_raw),
        resident?context.small->right.p:static_cast<const Z*>(right_raw),resident);
    context.h_tag=operator_tag;context.h_dimension=n;context.h_nonzeros=hr[n]-1;context.h_valid=true;
    kpm_profile_count(kpm::OpticalHistoryCalls,1);kpm_profile_count(kpm::OpticalProbeBatches,1);
    kpm_profile_count(kpm::OpticalFilterSteps,static_cast<long long>(batch)*
        (std::max(0,ni-1)+2*std::max(0,nf-1)));
    kpm_profile_count(kpm::OpticalRecurrenceSteps,static_cast<long long>(batch)*(3*orders-2));
    return 0;
  }catch(const std::exception& e){std::snprintf(error,error_size,"KPM FastCheb CUDA: %s",e.what());return 4;}
}

// Matrix-function trace prepass. Histories that exceed the device budget
// use the same host backing as the CPU implementation.
extern "C" int kpm_carrier_cuda(int n,const int* hr,const int* hc,const void* hv,
    int filter_orders,const double* coefficients,int steps,int probes,std::int64_t seed,
    void* history_raw,double* diagonal,double* off_diagonal,double* mass,int* counts,char* error,int error_size) {
  try {
    kpm::PhaseTimer whole(kpm::GpuWall),work_time(kpm::GpuWork),setup(kpm::GpuSetup);(void)whole;(void)work_time;(void)setup;
    auto& context=get_context();const auto q=context.stream;
    delete context.small;context.small=nullptr;
    Matrix h(n,hr);
    Device<double> filter_coefficients(filter_orders);
    std::size_t available,total;cuda_check(cudaMemGetInfo(&available,&total));
    const auto vector_bytes=static_cast<std::size_t>(n)*sizeof(cuDoubleComplex);
    if(n<=small_n && double(vector_bytes)*probes*(steps+8)<0.6*available) {
      const int entries=2*probes*steps,threads=32*((n*lanes+31)/32);
      Device<Z> seeds(n*probes),history(std::size_t(n)*steps*probes);
      Device<double> d(entries),b(entries),weights(2*probes);
      Device<int> lengths(2*probes);
      std::vector<Z> start(n*probes);
      StreamFence fence{q,nullptr};(void)fence;
      setup.stop();
      {kpm::PhaseTimer seeds_time(kpm::GpuSeeds);(void)seeds_time;probe_stream(start,seed,n,probes==n);}
      kpm::CudaTimeline timing(q,context.events);
      timing.begin(kpm::GpuUpload);
      h.put(n,hr,hc,hv,q);filter_coefficients.put(coefficients,filter_orders,q);
      seeds.put(start.data(),start.size(),q);
      timing.end();timing.begin(kpm::GpuKernels);
      cuda_check(cudaMemsetAsync(d.p,0,entries*sizeof(double),q));
      cuda_check(cudaMemsetAsync(b.p,0,entries*sizeof(double),q));
      carrier_probe<<<probes,threads,0,q>>>(n,steps,view(h),seeds.p,filter_coefficients.p,filter_orders,
          history.p,d.p,b.p,weights.p,lengths.p);
      cuda_check(cudaGetLastError());
      timing.end();timing.begin(kpm::GpuDownload);
      cuda_check(cudaMemcpyAsync(diagonal,d.p,entries*sizeof(double),cudaMemcpyDeviceToHost,q));
      cuda_check(cudaMemcpyAsync(off_diagonal,b.p,entries*sizeof(double),cudaMemcpyDeviceToHost,q));
      cuda_check(cudaMemcpyAsync(mass,weights.p,2*probes*sizeof(double),cudaMemcpyDeviceToHost,q));
      cuda_check(cudaMemcpyAsync(counts,lengths.p,2*probes*sizeof(int),cudaMemcpyDeviceToHost,q));
      timing.end();timing.collect();
      for(int i=0;i<entries;++i)if(!std::isfinite(diagonal[i]) || !std::isfinite(off_diagonal[i]))
        throw std::runtime_error("Non-finite Lanczos recurrence");
      for(int i=0;i<2*probes;++i)if(!std::isfinite(mass[i]))throw std::runtime_error("Non-finite carrier mass");
      kpm_profile_count(kpm::CarrierHistoryCalls,1);kpm_profile_count(kpm::CarrierCachedSteps,steps);
      kpm_profile_count(kpm::CarrierProbeBatches,1);
      return 0;
    }
    int tile=std::min(32,steps),cached_steps=0;
    for(;;) {
      const auto capacity=(available-available/5)/vector_bytes;
      cached_steps=static_cast<int>(std::min<std::size_t>(steps,capacity>std::size_t(tile+9)?capacity-tile-9:0));
      if(cached_steps<steps)cached_steps-=cached_steps%tile;
      if(capacity>=std::size_t(tile+9)+cached_steps)break;
      if(tile==1)throw std::runtime_error("Insufficient GPU memory for carrier Lanczos work vectors");
      tile=std::max(1,tile/2);
    }
    Device<cuDoubleComplex> history_device(static_cast<std::size_t>(cached_steps)*n,true);
    if(cached_steps && !history_device.p)cached_steps=0;
    if(cached_steps<steps && !history_raw)return 5;
    kpm_profile_count(kpm::CarrierHistoryCalls,1);kpm_profile_count(kpm::CarrierCachedSteps,cached_steps);
    Device<cuDoubleComplex> state(static_cast<std::size_t>(n)*5),filter_work(static_cast<std::size_t>(n)*3),
        basis(cached_steps<steps?static_cast<std::size_t>(n)*tile:0),projection(steps);
    auto* original=state.p;auto* valence=state.p+n;auto* conduction=state.p+std::size_t(n)*2;
    auto* current=state.p+std::size_t(n)*3;auto* residual=state.p+std::size_t(n)*4;
    auto* history=static_cast<cuDoubleComplex*>(history_raw);
    std::vector<cuDoubleComplex> start(n);
    StreamFence fence{q,nullptr};(void)fence;
    const cuDoubleComplex phases[4]={{1,0},{0,1},{-1,0},{0,-1}};
    const auto one=make_cuDoubleComplex(1,0),minus=make_cuDoubleComplex(-1,0),zero=make_cuDoubleComplex(0,0);
    std::uint64_t random=static_cast<std::uint64_t>(seed);if(!random)random=1;
    std::fill(diagonal,diagonal+std::size_t(steps)*2*probes,0);
    std::fill(off_diagonal,off_diagonal+std::size_t(steps)*2*probes,0);
    std::fill(mass,mass+2*probes,0);std::fill(counts,counts+2*probes,0);
    setup.stop();
    kpm::CudaTimeline timing(q,context.events);
    timing.begin(kpm::GpuUpload);
    h.put(n,hr,hc,hv,q);filter_coefficients.put(coefficients,filter_orders,q);
    timing.end();
    for(int probe=0;probe<probes;++probe) {
      kpm::PhaseTimer seeds(kpm::GpuSeeds);(void)seeds;
      if(probes==n) {std::fill(start.begin(),start.end(),zero);start[probe]=one;}
      else for(auto& x:start){random^=random<<13;random^=random>>7;random^=random<<17;x=phases[random>>62];}
      seeds.stop();timing.begin(kpm::GpuUpload);
      cuda_check(cudaMemcpyAsync(original,start.data(),std::size_t(n)*sizeof(*original),cudaMemcpyHostToDevice,q));
      timing.end();timing.begin(kpm::GpuKernels);
      filter(h,n,original,valence,filter_coefficients,filter_orders,filter_work,q);
      blas_check(cublasZcopy(context.blas,n,original,1,conduction,1));
      blas_check(cublasZaxpy(context.blas,n,&minus,valence,1,conduction,1));
      timing.end();
      for(int band=0;band<2;++band) {
        timing.begin(kpm::GpuKernels);
        const auto* source=band==0?valence:conduction;
        double norm=0;blas_check(cublasDznrm2(context.blas,n,source,1,&norm));
        if(!std::isfinite(norm))throw std::runtime_error("Non-finite band-projected probe norm");
        mass[2*probe+band]=norm*norm;
        if(norm<=std::numeric_limits<double>::min()){timing.end();continue;}
        blas_check(cublasZcopy(context.blas,n,source,1,current,1));
        double scale=1/norm;blas_check(cublasZdscal(context.blas,n,&scale,current,1));
        timing.end();
        for(int j=0;j<steps;++j) {
          timing.begin(j<cached_steps?kpm::GpuKernels:kpm::GpuDownload);
          cuda_check(cudaMemcpyAsync(j<cached_steps?history_device.p+std::size_t(j)*n:history+std::size_t(j)*n,
              current,vector_bytes,j<cached_steps?cudaMemcpyDeviceToDevice:cudaMemcpyDeviceToHost,q));
          timing.end();
          if(j>=cached_steps)timing.collect();
          timing.begin(kpm::GpuKernels);
          multiply(h,n,current,nullptr,residual,1,0,q);
          cuDoubleComplex alpha;blas_check(cublasZdotc(context.blas,n,current,1,residual,1,&alpha));
          if(!std::isfinite(alpha.x))throw std::runtime_error("Non-finite Lanczos diagonal");
          diagonal[std::size_t(steps)*(2*probe+band)+j]=alpha.x;
          timing.end();
          for(int pass=0;pass<2;++pass)for(int first=0;first<=j;) {
            const int count=std::min(first<cached_steps?cached_steps-first:tile,j-first+1);
            const cuDoubleComplex* vectors=basis.p;
            if(first<cached_steps) vectors=history_device.p+std::size_t(first)*n;
            else {
              timing.begin(kpm::GpuUpload);basis.put(history+std::size_t(first)*n,std::size_t(n)*count,q);timing.end();
              vectors=basis.p;
            }
            timing.begin(kpm::GpuKernels);
            blas_check(cublasZgemv(context.blas,CUBLAS_OP_C,n,count,&one,vectors,n,residual,1,&zero,projection.p,1));
            blas_check(cublasZgemv(context.blas,CUBLAS_OP_N,n,count,&minus,vectors,n,projection.p,1,&one,residual,1));
            first+=count;
            timing.end();
          }
          timing.begin(kpm::GpuKernels);
          double beta=0;blas_check(cublasDznrm2(context.blas,n,residual,1,&beta));
          if(!std::isfinite(beta))throw std::runtime_error("Non-finite Lanczos residual");
          counts[2*probe+band]=j+1;
          if(j+1==steps || beta<=128*std::numeric_limits<double>::epsilon()){timing.end();timing.collect();break;}
          off_diagonal[std::size_t(steps)*(2*probe+band)+j]=beta;
          blas_check(cublasZcopy(context.blas,n,residual,1,current,1));
          scale=1/beta;blas_check(cublasZdscal(context.blas,n,&scale,current,1));
          timing.end();timing.collect();
        }
      }
    }
    timing.collect();
    return 0;
  }catch(const std::exception& e){std::snprintf(error,error_size,"KPM carrier CUDA: %s",e.what());return 4;}
}

extern "C" void kpm_optical_cuda_end() {
  if(!shared_context)return;
  auto& c=*shared_context;
  for(auto& sum:c.sums)sum.reset();
  c.sum_count=c.sum_bytes=0;c.sum_kind=-1;c.sum_factor=0;c.sum_consumed=false;
}
extern "C" int kpm_optical_cuda_begin(int count,int mask,double workspace_mb) {
  try {
    kpm_optical_cuda_end();
    if(count<=0 || !(mask&7))return 0;
    auto& c=get_context();
    std::size_t available=0,total=0;cuda_check(cudaMemGetInfo(&available,&total));
    const int tables=bool(mask&1)+bool(mask&2)+bool(mask&4);
    const double bytes=double(count)*sizeof(double)*tables;
    // Leave at least half the workspace for fused histories and contraction.
    if(bytes>0.5*workspace_mb*1048576.0 || bytes>0.25*available)return 0;
    for(int kind=0;kind<3;++kind)if(mask&(1<<kind)) {
      c.sums[kind].reset(new Device<double>(std::size_t(count),true));
      if(!c.sums[kind]->p){kpm_optical_cuda_end();return 0;}
      cuda_check(cudaMemsetAsync(c.sums[kind]->p,0,std::size_t(count)*sizeof(double),c.stream));
    }
    cuda_check(cudaStreamSynchronize(c.stream));
    c.sum_count=std::size_t(count);c.sum_bytes=std::size_t(bytes);
    return 1;
  }catch(...){kpm_optical_cuda_end();return 0;}
}
extern "C" void kpm_optical_cuda_select(int kind,double factor) {
  if(!shared_context)return;
  auto& c=*shared_context;c.sum_kind=kind;c.sum_factor=factor;c.sum_consumed=false;
}
extern "C" int kpm_optical_cuda_consumed() {
  return shared_context && shared_context->sum_consumed;
}
extern "C" int kpm_optical_cuda_download(int kind,double* values) {
  try {
    if(!shared_context || kind<0 || kind>=3 || !values)return 1;
    auto& c=*shared_context;
    if(!c.sums[kind])return 1;
    kpm::PhaseTimer whole(kpm::GpuWall),work_time(kpm::GpuWork);(void)whole;(void)work_time;
    Device<int> invalid(1);int flag=0;
    kpm::CudaTimeline timing(c.stream,c.events);
    timing.begin(kpm::GpuKernels);
    cuda_check(cudaMemsetAsync(invalid.p,0,sizeof(int),c.stream));
    check_optical(c.sum_count,c.sums[kind]->p,invalid.p,c.stream);
    timing.end();timing.begin(kpm::GpuDownload);
    cuda_check(cudaMemcpyAsync(values,c.sums[kind]->p,c.sum_count*sizeof(double),cudaMemcpyDeviceToHost,c.stream));
    cuda_check(cudaMemcpyAsync(&flag,invalid.p,sizeof(int),cudaMemcpyDeviceToHost,c.stream));
    timing.end();timing.collect();
    if(flag)return 1;
    kpm_profile_count(kpm::OpticalDeviceTables,1);
    return 0;
  }catch(...){return 1;}
}
extern "C" double kpm_optical_cuda_memory_mb() {
  std::size_t free=0,total=0;
  if(cudaMemGetInfo(&free,&total)!=cudaSuccess){cudaGetLastError();return 0;}
  return double(free)/1048576.0;
}
extern "C" void kpm_optical_cuda_release_workspace() { release_context(); }
