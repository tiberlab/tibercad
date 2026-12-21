/*
 * This file is part of the tiberCAD module kpm.
 *
 * tiberCAD modules are licensed under the GNU General Public License v3.
 *
 * tiberCAD is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published
 * by the Free Software Foundation, either version 3 of the License,
 * or (at your option) any later version.
 *
 * tiberCAD is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with tiberCAD. If not, see <https://www.gnu.org/licenses/>.
 */

/*!
 * \file OpticalKpmCuda.cu
 * \brief CUDA optical recurrences, transforms and time propagation.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#include "KpmCudaTiming.h"
#include <cuda_runtime.h>
#include <cooperative_groups.h>
#include <cuComplex.h>
#include <cublas_v2.h>
#include <cufft.h>
#include "KpmFastChebData.h"
#include "KpmOpticalBatch.h"
#include "KpmTbpmCore.h"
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
struct TbpmBuffers;
void release_tbpm(TbpmBuffers*);
struct SmallBuffers;
struct FastFFT;
struct BatchBuffers;
struct StreamBuffers;
struct Context {
  // One H per K, shared by polarization/occupation channels; never a k-grid cache.
  Matrix* hamiltonian=nullptr;
  TbpmBuffers* tbpm=nullptr;
  SmallBuffers* small=nullptr;
  FastFFT* fast=nullptr;
  FastFFT* auxiliary_fast=nullptr;
  BatchBuffers* batch=nullptr;
  StreamBuffers* streaming=nullptr;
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
  int device=0,cooperative=-1,multiprocessors=0,filter_capacity=-1,recurrence_capacity=-1;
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
  int dimension,capacity;
  Device<int> rows,cols; Device<cuDoubleComplex> values;
  Matrix(int n,const int* r)
      :dimension(n),capacity(r[n]-1),rows(static_cast<std::size_t>(n)+1),cols(capacity),values(capacity) {}
  bool fits(int n,const int* r)const{return dimension==n && capacity>=r[n]-1;}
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
  Device<Z> seeds,left,right,block_work;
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
       block_work(n>small_n?4*std::size_t(n)*probes:0),
       result(std::size_t(orders)*result_columns),mass(probes),invalid(1),start(std::size_t(n)*probes),norms(probes) {}
  std::size_t bytes() const {
    return sizeof(Z)*std::size_t(n)*probes*(2*std::size_t(orders)+1+(n>small_n?4:0))+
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
template<int Entries=small_n/lanes> struct LocalH {
  int row,lane;
  int column[Entries];
  Z value[Entries];
  __device__ __forceinline__ void load(int n,CsrView h) {
    row=threadIdx.x/lanes;lane=threadIdx.x%lanes;
    const int first=row<n?h.rows[row]-1:0,end=row<n?h.rows[row+1]-1:0;
#pragma unroll
    for(int j=0;j<Entries;++j) {
      const int p=first+lane+j*lanes;
      column[j]=p<end?h.cols[p]-1:0;
      value[j]=p<end?h.values[p]:make_cuDoubleComplex(0,0);
    }
  }
  __device__ __forceinline__ Z product(const Z* x) const {
    Z sum=make_cuDoubleComplex(0,0);
#pragma unroll
    for(int j=0;j<Entries;++j)sum=cuCadd(sum,cuCmul(value[j],x[column[j]]));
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

template<int Entries=small_n/lanes>
__device__ __forceinline__ void optical_local(int n,int orders,int stride,CsrView h,CsrView p,
    const Z* seeds,const double* initial,int ni,const double* final,int nf,Z* left,Z* right,double* mass,
    int probe,Z* scratch,double* weights) {
  LocalH<Entries> a;a.load(n,h);
  const int r=a.row,l=a.lane,base=probe*n;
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
        mass[probe]=sum;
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

template<int Entries>
__global__ void __launch_bounds__(512) optical_probe(int n,int orders,int stride,CsrView h,CsrView p,
    const Z* seeds,const double* initial,int ni,const double* final,int nf,Z* left,Z* right,double* mass) {
  __shared__ Z scratch[3*small_n];
  __shared__ double weights[small_n];
  optical_local<Entries>(n,orders,stride,h,p,seeds,initial,ni,final,nf,left,right,mass,int(blockIdx.x),scratch,weights);
}
struct BatchView {CsrView h,p;const double *initial,*final;int ni,nf;};
template<int Entries>
__global__ void __launch_bounds__(512) optical_records(int n,int orders,int probes,int pitch,const BatchView* records,
    const Z* seeds,Z* left,Z* right,double* mass) {
  __shared__ Z scratch[3*small_n];
  __shared__ double weights[small_n];
  const int job=blockIdx.x/probes,probe=blockIdx.x%probes,stride=n*probes;
  const auto& d=records[job];
  const auto offset=std::size_t(job)*stride*(pitch?1:orders);
  optical_local<Entries>(n,orders,pitch?pitch:stride,d.h,d.p,seeds+std::size_t(job)*stride,d.initial,d.ni,d.final,d.nf,
      left+offset,right+offset,mass+std::size_t(job)*probes,probe,scratch,weights);
}
// Cache enough entries for the longest actual CSR row. Never truncate a
// row to fit a smaller specialization; the generic CSR path has no row cap.
int optical_cache_entries(int maximum_row) {
  if(maximum_row<0 || maximum_row>small_n)throw std::runtime_error("Invalid fused optical CSR row length");
  return std::max(1,(maximum_row+lanes-1)/lanes);
}
int optical_maximum_row(int n,const int* rows) {
  int maximum=0;
  for(int row=0;row<n;++row) {
    const int count=rows[row+1]-rows[row];
    if(count<0 || count>n)throw std::runtime_error("Optical CSR rows must be sorted and coalesced");
    maximum=std::max(maximum,count);
  }
  return maximum;
}
template<int Entries> int optical_record_residency(int threads,bool report) {
  int resident=0;
  const auto kernel=reinterpret_cast<const void*>(optical_records<Entries>);
  cuda_check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&resident,kernel,threads,0));
  if(report) {
    cudaFuncAttributes attributes{};cuda_check(cudaFuncGetAttributes(&attributes,kernel));
    kpm_profile_max(kpm::OpticalGpuBatchResidentBlocks,resident);
    kpm_profile_max(kpm::OpticalGpuMaxRegisters,attributes.numRegs);
    if(Entries<small_n/lanes)kpm_profile_count(kpm::OpticalGpuNarrowCacheBatches,1);
  }
  return resident;
}
int optical_record_residency(int n,int maximum_row,bool report) {
  const int threads=32*((n*lanes+31)/32);
  switch(optical_cache_entries(maximum_row)) {
    case 1:return optical_record_residency<1>(threads,report);
    case 2:return optical_record_residency<2>(threads,report);
    case 4:return optical_record_residency<4>(threads,report);
    case 3:return optical_record_residency<3>(threads,report);
    case 5:return optical_record_residency<5>(threads,report);
    case 6:return optical_record_residency<6>(threads,report);
    case 7:return optical_record_residency<7>(threads,report);
    default:return optical_record_residency<8>(threads,report);
  }
}
void launch_optical_records(int n,int orders,int probes,int count,int maximum_row,int pitch,
    const BatchView* records,const Z* seeds,Z* left,Z* right,double* mass,cudaStream_t q) {
  const int threads=32*((n*lanes+31)/32);
  switch(optical_cache_entries(maximum_row)) {
    case 1:optical_records<1><<<count*probes,threads,0,q>>>(n,orders,probes,pitch,records,seeds,left,right,mass);break;
    case 2:optical_records<2><<<count*probes,threads,0,q>>>(n,orders,probes,pitch,records,seeds,left,right,mass);break;
    case 4:optical_records<4><<<count*probes,threads,0,q>>>(n,orders,probes,pitch,records,seeds,left,right,mass);break;
    case 3:optical_records<3><<<count*probes,threads,0,q>>>(n,orders,probes,pitch,records,seeds,left,right,mass);break;
    case 5:optical_records<5><<<count*probes,threads,0,q>>>(n,orders,probes,pitch,records,seeds,left,right,mass);break;
    case 6:optical_records<6><<<count*probes,threads,0,q>>>(n,orders,probes,pitch,records,seeds,left,right,mass);break;
    case 7:optical_records<7><<<count*probes,threads,0,q>>>(n,orders,probes,pitch,records,seeds,left,right,mass);break;
    default:optical_records<8><<<count*probes,threads,0,q>>>(n,orders,probes,pitch,records,seeds,left,right,mass);break;
  }
}
void launch_optical_probe(int n,int orders,int stride,int probes,int maximum_row,CsrView h,CsrView p,
    const Z* seeds,const double* initial,int ni,const double* final,int nf,Z* left,Z* right,double* mass,cudaStream_t q) {
  const int threads=32*((n*lanes+31)/32);
  switch(optical_cache_entries(maximum_row)) {
    case 1:optical_probe<1><<<probes,threads,0,q>>>(n,orders,stride,h,p,seeds,initial,ni,final,nf,left,right,mass);break;
    case 2:optical_probe<2><<<probes,threads,0,q>>>(n,orders,stride,h,p,seeds,initial,ni,final,nf,left,right,mass);break;
    case 4:optical_probe<4><<<probes,threads,0,q>>>(n,orders,stride,h,p,seeds,initial,ni,final,nf,left,right,mass);break;
    case 3:optical_probe<3><<<probes,threads,0,q>>>(n,orders,stride,h,p,seeds,initial,ni,final,nf,left,right,mass);break;
    case 5:optical_probe<5><<<probes,threads,0,q>>>(n,orders,stride,h,p,seeds,initial,ni,final,nf,left,right,mass);break;
    case 6:optical_probe<6><<<probes,threads,0,q>>>(n,orders,stride,h,p,seeds,initial,ni,final,nf,left,right,mass);break;
    case 7:optical_probe<7><<<probes,threads,0,q>>>(n,orders,stride,h,p,seeds,initial,ni,final,nf,left,right,mass);break;
    default:optical_probe<8><<<probes,threads,0,q>>>(n,orders,stride,h,p,seeds,initial,ni,final,nf,left,right,mass);break;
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

// CSR block SpMM: eight sparse lanes share each H/P entry with four probes.
// Work vectors are probe-fast; exported histories retain (orbital,probe,order).
__device__ Z block_product(CsrView h,int row,int probe,int width,const Z* x) {
  const int lane=threadIdx.x&31,sparse=lane>>2,owner=lane&~3;
  Z sum=make_cuDoubleComplex(0,0);
  for(std::int64_t first=std::int64_t(h.rows[row])-1;first<std::int64_t(h.rows[row+1])-1;first+=8) {
    const auto entry=first+sparse;
    int col=0;Z v=make_cuDoubleComplex(0,0);
    if(!(lane&3) && entry<std::int64_t(h.rows[row+1])-1){col=h.cols[entry]-1;v=h.values[entry];}
    col=__shfl_sync(0xffffffff,col,owner);
    v.x=__shfl_sync(0xffffffff,v.x,owner);v.y=__shfl_sync(0xffffffff,v.y,owner);
    if(probe<width)sum=cuCadd(sum,cuCmul(v,x[std::size_t(col)*width+probe]));
  }
  for(int d=16;d>=4;d/=2) {
    sum.x+=__shfl_down_sync(0xffffffff,sum.x,d);sum.y+=__shfl_down_sync(0xffffffff,sum.y,d);
  }
  return sum;
}
__global__ void block_seed(std::size_t size,int n,int width,const Z* input,Z* source) {
  for(auto id=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;id<size;id+=std::size_t(gridDim.x)*blockDim.x)
    source[id]=input[(id%width)*n+id/width];
}
__global__ void block_init(std::size_t size,const Z* source,Z* a,Z* b,const double* coeff,int last) {
  for(auto id=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;id<size;id+=std::size_t(gridDim.x)*blockDim.x) {
    a[id]=scale_z(coeff[last],source[id]);b[id]=make_cuDoubleComplex(0,0);
  }
}
// mode 0: Clenshaw; mode 1/2: left/right Chebyshev leg.
__device__ void block_step(int n,int width,CsrView h,CsrView p,const Z* current,
    const Z* previous,Z* next,Z* source,const double* coeff,int order,int mode,Z* history,int slot) {
  const auto groups=(std::size_t(width)+3)/4,tasks=std::size_t(n)*groups;
  const auto warp=(std::size_t(blockIdx.x)*blockDim.x+threadIdx.x)/32;
  const auto warps=std::size_t(gridDim.x)*blockDim.x/32;
  const int lane=threadIdx.x&31;
  for(auto task=warp;task<tasks;task+=warps) {
    const int row=int(task/groups),probe=int(task%groups)*4+(lane&3);
    Z value=make_cuDoubleComplex(0,0);
    if(mode!=2)value=block_product(mode==0?h:p,row,probe,width,current);
    if(mode==1 && order==0 && lane<4 && probe<width)
      source[std::size_t(row)*width+probe]=value;
    if(mode!=0 && lane<4 && probe<width)
      history[std::size_t(slot)*n*width+std::size_t(probe)*n+row]=
          mode==1?value:current[std::size_t(row)*width+probe];
    if(mode!=0 && next)value=block_product(h,row,probe,width,current);
    if(lane<4 && probe<width && next) {
      const auto id=std::size_t(row)*width+probe;
      Z out=scale_z(order==0?1:2,value);
      if(mode==0 || order>0)out=cuCsub(out,previous[id]);
      if(mode==0)out=cuCadd(out,scale_z(coeff[order],source[id]));
      next[id]=out;
    }
  }
}
__global__ void block_polynomial_step(int n,int width,CsrView h,Z* a,Z* b,Z* c,
    Z* source,const double* coeff,int order) {
  block_step(n,width,h,h,a,b,c,source,coeff,order,0,nullptr,0);
}
#if CUDART_VERSION >= 11000
__global__ void block_polynomial_coop(int n,int width,CsrView h,Z* a,Z* b,Z* c,
    Z* source,const double* coeff,int count) {
  auto grid=cooperative_groups::this_grid();
  Z* current=a;Z* previous=b;Z* next=c;
  for(int order=count-2;order>=0;--order) {
    block_step(n,width,h,h,current,previous,next,source,coeff,order,0,nullptr,0);
    grid.sync();
    Z* spare=previous;previous=current;current=next;next=spare;
  }
  const auto size=std::size_t(n)*width;
  if(current!=a)for(auto id=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;id<size;
      id+=std::size_t(gridDim.x)*blockDim.x)a[id]=current[id];
}
#endif
__global__ void block_chebyshev_step(int n,int width,CsrView h,CsrView p,Z* a,Z* b,Z* c,
    Z* source,int order,int mode,Z* history,int slot) {
  block_step(n,width,h,p,a,b,c,source,nullptr,order,mode,history,slot);
}
#if CUDART_VERSION >= 11000
__global__ void block_chebyshev_coop(int n,int width,CsrView h,CsrView p,Z* a,Z* b,Z* c,
    Z* source,int first,int count,int orders,int mode,Z* history) {
  auto grid=cooperative_groups::this_grid();
  for(int j=0;j<count;++j) {
    const int order=first+j;
    block_step(n,width,h,p,a,b,order+1<orders?c:nullptr,source,nullptr,order,mode,history,j);
    grid.sync();
    Z* spare=b;b=a;a=c;c=spare;
  }
}
#endif
// Positive norm with scaling before squaring (no signed cancellation).
__global__ void block_mass(int n,int width,const Z* values,double* mass) {
  __shared__ double parts[256];
  const int probe=blockIdx.x,t=threadIdx.x;
  double maximum=0;
  for(int i=t;i<n;i+=blockDim.x){const Z v=values[std::size_t(i)*width+probe];
    maximum=fmax(maximum,fmax(fabs(v.x),fabs(v.y)));}
  parts[t]=maximum;__syncthreads();
  for(int d=128;d;d/=2){if(t<d)parts[t]=fmax(parts[t],parts[t+d]);__syncthreads();}
  maximum=parts[0];double sum=0;
  for(int i=t;i<n;i+=blockDim.x){const Z v=values[std::size_t(i)*width+probe];
    if(maximum>0){const double x=v.x/maximum,y=v.y/maximum;sum+=x*x+y*y;}}
  parts[t]=sum;__syncthreads();
  for(int d=128;d;d/=2){if(t<d)parts[t]+=parts[t+d];__syncthreads();}
  if(!t)mass[probe]=maximum*(maximum*parts[0]);
}
#if CUDART_VERSION >= 11000
int cooperative_blocks(Context& c,const void* kernel,std::size_t tasks,int& capacity) {
  if(c.cooperative<0) {
    cudaDeviceProp property{};cuda_check(cudaGetDeviceProperties(&property,c.device));
    c.cooperative=property.cooperativeLaunch && !property.kernelExecTimeoutEnabled;
    c.multiprocessors=property.multiProcessorCount;
  }
  if(!c.cooperative)return 0;
  if(capacity<0) {
    int active=0;cuda_check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active,kernel,256,0));
    capacity=active*c.multiprocessors;
  }
  return int(std::min(std::size_t(capacity),(tasks+7)/8));
}
#endif
struct BlockEngine {
  Context& context;int n,width,blocks,filter_blocks,recurrence_blocks;
  CsrView h,p;Z *source,*a,*b,*c;long long launches=0;
  BlockEngine(Context& ctx,int dim,int batch,CsrView hv,CsrView pv,Z* work)
      :context(ctx),n(dim),width(batch),h(hv),p(pv),source(work),
       a(work+std::size_t(n)*width),b(a+std::size_t(n)*width),c(b+std::size_t(n)*width) {
    const auto tasks=std::size_t(n)*((std::size_t(width)+3)/4);
    blocks=int(std::min<std::size_t>(65535,(tasks+7)/8));
    filter_blocks=recurrence_blocks=0;
#if CUDART_VERSION >= 11000
    filter_blocks=cooperative_blocks(ctx,reinterpret_cast<const void*>(block_polynomial_coop),tasks,ctx.filter_capacity);
    recurrence_blocks=cooperative_blocks(ctx,reinterpret_cast<const void*>(block_chebyshev_coop),tasks,ctx.recurrence_capacity);
#endif
  }
#if CUDART_VERSION >= 11000
  bool launch_cooperative(const void* kernel,int blocks,void** args) {
    if(!blocks || !context.cooperative)return false;
    const auto status=cudaLaunchCooperativeKernel(kernel,dim3(blocks),dim3(256),args,0,context.stream);
    if(status==cudaErrorCooperativeLaunchTooLarge || status==cudaErrorNotSupported) {
      // These errors mean no cooperative grid was submitted.
      cudaGetLastError();context.cooperative=0;filter_blocks=recurrence_blocks=0;return false;
    }
    cuda_check(status);++launches;kpm_profile_count(kpm::OpticalCooperativeLaunches,1);return true;
  }
#endif
  void polynomial(const double* coeff,int count) {
    const auto q=context.stream;const auto size=std::size_t(n)*width;
    block_init<<<blocks,256,0,q>>>(size,source,a,b,coeff,count-1);++launches;
#if CUDART_VERSION >= 11000
    if(count>1) {
      void* args[]={&n,&width,&h,&a,&b,&c,&source,&coeff,&count};
      if(launch_cooperative(reinterpret_cast<const void*>(block_polynomial_coop),filter_blocks,args))return;
    }
#endif
    if(count>1) {
      Z* current=a;Z* previous=b;Z* next=c;
      for(int order=count-2;order>=0;--order) {
        block_polynomial_step<<<blocks,256,0,q>>>(n,width,h,current,previous,next,source,coeff,order);++launches;
        Z* spare=previous;previous=current;current=next;next=spare;
      }
      if(current!=a)cuda_check(cudaMemcpyAsync(a,current,size*sizeof(Z),cudaMemcpyDeviceToDevice,q));
    }
    cuda_check(cudaGetLastError());
  }
  void begin() {cuda_check(cudaMemsetAsync(b,0,std::size_t(n)*width*sizeof(Z),context.stream));}
  void recurrence(int first,int count,int orders,int mode,Z* history) {
    const auto q=context.stream;
#if CUDART_VERSION >= 11000
    void* args[]={&n,&width,&h,&p,&a,&b,&c,&source,&first,&count,&orders,&mode,&history};
    if(launch_cooperative(reinterpret_cast<const void*>(block_chebyshev_coop),recurrence_blocks,args)) {
      for(int j=0;j<count;++j){Z* spare=b;b=a;a=c;c=spare;}
      return;
    }
#endif
    for(int j=0;j<count;++j) {
      const int order=first+j;
      block_chebyshev_step<<<blocks,256,0,q>>>(n,width,h,p,a,b,order+1<orders?c:nullptr,
          source,order,mode,history,j);++launches;
      Z* spare=b;b=a;a=c;c=spare;
    }
    cuda_check(cudaGetLastError());
  }
  void final_source(double* mass) {
    block_mass<<<width,256,0,context.stream>>>(n,width,a,mass);++launches;
    cuda_check(cudaMemcpyAsync(source,a,std::size_t(n)*width*sizeof(Z),cudaMemcpyDeviceToDevice,context.stream));
  }
};
long long block_optical(Context& ctx,int n,int width,int orders,CsrView h,CsrView p,const Z* seeds,
    const double* initial,int ni,const double* final,int nf,Z* work,Z* left,Z* right,double* mass) {
  BlockEngine engine(ctx,n,width,h,p,work);
  kpm_profile_count(kpm::OpticalBlockRecords,1);
  block_seed<<<engine.blocks,256,0,ctx.stream>>>(std::size_t(n)*width,n,width,seeds,engine.source);
  ++engine.launches;engine.polynomial(initial,ni);engine.begin();
  engine.recurrence(0,orders,orders,1,left);
  engine.polynomial(final,nf);engine.final_source(mass);engine.polynomial(final,nf);engine.begin();
  engine.recurrence(0,orders,orders,2,right);
  return engine.launches;
}

// Fold weights into one trace leg. Ratios relative to the largest
// batch weight avoid introducing an unnecessarily small intermediate scale.
__global__ void scale_record_histories(std::size_t count,int records,int stride,
    const double* factors,Z* left) {
  const auto step=std::size_t(blockDim.x)*gridDim.x;
  for(auto i=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;i<count;i+=step) {
    const auto job=(i/stride)%records;
    if(factors[job]!=1)left[i]=scale_z(factors[job],left[i]);
  }
}
__global__ void add_optical_group(std::size_t count,const double* value,double* total,const double* mass) {
  const auto step=std::size_t(blockDim.x)*gridDim.x;
  for(auto i=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;i<count;i+=step)
    total[i]+=(i?value[i]:*mass);
}

// Bounded persistent storage for independent small-H records. Flattened
// CSR slots allow each CTA to select its own H/P without provider access.
struct BatchBuffers {
  int n,orders,probes,capacity;bool fast;
  Device<int> hr,hc,pr,pc,invalid;
  Device<Z> hv,pv,seeds,left,right;
  Device<double> mass,result,factors,group_mass;
  Device<BatchView> records;
  std::vector<int> host_hr,host_hc,host_pr,host_pc;
  std::vector<Z> host_hv,host_pv,host_seeds,start;
  std::vector<double> norms,host_factors;
  std::vector<int> order,inverse;
  std::vector<BatchView> host_records;
  std::vector<std::unique_ptr<SmallBuffers::Filter>> coefficients;
  BatchBuffers(int dim,int m,int r,int count,bool photon)
      :n(dim),orders(m),probes(r),capacity(count),fast(photon),
       hr(std::size_t(count)*(n+1)),hc(std::size_t(count)*n*n),
       pr(std::size_t(count)*(n+1)),pc(std::size_t(count)*n*n),invalid(1),
       hv(std::size_t(count)*n*n),pv(std::size_t(count)*n*n),
       seeds(std::size_t(count)*n*probes),left(std::size_t(count)*n*probes*orders),
       right(std::size_t(count)*n*probes*orders),mass(std::size_t(count)*probes),
       result(photon?0:std::size_t(orders)*orders),factors(photon?0:count),group_mass(photon?0:3),records(count),
       host_hr(std::size_t(count)*(n+1)),host_hc(std::size_t(count)*n*n),
       host_pr(std::size_t(count)*(n+1)),host_pc(std::size_t(count)*n*n),
       host_hv(std::size_t(count)*n*n),host_pv(std::size_t(count)*n*n),
       host_seeds(std::size_t(count)*n*probes),start(std::size_t(n)*probes),
       norms(std::size_t(count)*probes),host_factors(count),order(count),inverse(count),host_records(count) {}
  bool matches(int dim,int m,int r,int cap,bool photon) const {
    return n==dim && orders==m && probes==r && capacity==cap && fast==photon;
  }
  static double record_bytes(int n,int m,int r) {
    return sizeof(Z)*double(n)*r*(2.0*m+1)+sizeof(double)*double(r)+
        2.0*n*n*(sizeof(int)+sizeof(Z))+2.0*(n+1)*sizeof(int)+sizeof(BatchView);
  }
  double bytes() const {
    // At most six distinct filters: initial/final for three physical weights.
    return capacity*record_bytes(n,orders,probes)+sizeof(int)+
        (fast?0.0:sizeof(double)*(double(orders)*orders+capacity+3))+
        6.0*kpm::optical_batch_max_filter*sizeof(double);
  }
  const double* filter(const double* source,int count,cudaStream_t q) {
    for(const auto& entry:coefficients)
      if(entry->host.size()==std::size_t(count) &&
          std::memcmp(entry->host.data(),source,std::size_t(count)*sizeof(double))==0) {
        kpm_profile_count(kpm::OpticalFilterReuses,1);return entry->device.p;
      }
    if(coefficients.size()==6)throw std::runtime_error("Optical record batch filter cache is full");
    auto entry=std::unique_ptr<SmallBuffers::Filter>(new SmallBuffers::Filter(source,count));
    entry->device.put(entry->host.data(),entry->host.size(),q);
    const auto* pointer=entry->device.p;coefficients.push_back(std::move(entry));return pointer;
  }
};

// Same projected Lanczos prepass, with both complete reorthogonalization
// passes performed on device. No per-step norm or dot product crosses PCIe.
__global__ void __launch_bounds__(512) carrier_probe(int n,int steps,CsrView h,const Z* seeds,
    const double* coeff,int orders,Z* history,double* diag,double* off,double* mass,int* counts) {
  __shared__ Z scratch[3*small_n],projection[small_n];
  __shared__ double parts[small_n],norm;
  LocalH<> a;a.load(n,h);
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
// Streaming projection already holds (orbital/probe,bin) columns.
__global__ void fast_binned_rows(kpm::FastChebData d,int batch,int active,int rows,int first,
    const Z* left,const Z* right,Z* energy,Z* ends) {
  const auto index=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
  if(index>=2*std::size_t(batch)*d.correlation_size)return;
  const auto row=index/d.correlation_size,j=index%d.correlation_size;
  const int probe=int(row%batch),axis=int(row/batch);
  const int count=axis?d.final_bins:d.initial_bins,full=axis?d.final_full:d.initial_full;
  const double tail=axis?d.final_tail:d.initial_tail;
  Z x=make_cuDoubleComplex(0,0);
  if(probe<active && j<std::size_t(count))x=(axis?right:left)[j*rows+first+probe];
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
        d.preprojected==shape.preprojected &&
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
// Stream Chebyshev order tiles into bin vectors. No N*R*M history or
// disk mapping is required; capacity follows sparse size, bins and live VRAM.
struct StreamBuffers {
  int n,orders,probes,width,tile,ni,nf;
  double budget;
  std::unique_ptr<Matrix> optical;
  Device<Z> work,seeds,history,left,right;
  Device<double> mass;
  std::vector<Z> starts;
  std::vector<double> norms;
  std::vector<std::unique_ptr<SmallBuffers::Filter>> coefficients;
  StreamBuffers(int dim,int m,int r,int b,int t,int i,int f,double memory,const int* pr)
      :n(dim),orders(m),probes(r),width(b),tile(t),ni(i),nf(f),budget(memory),
       optical(new Matrix(n,pr)),work(4*std::size_t(n)*width),seeds(std::size_t(n)*width),
       history(std::size_t(n)*width*tile),left(std::size_t(n)*width*ni),
       right(std::size_t(n)*width*nf),mass(width),starts(std::size_t(n)*width),norms(width) {}
  bool matches(int dim,int m,int r,int i,int f,double memory)const {
    return n==dim && orders==m && probes==r && ni==i && nf==f && budget==memory;
  }
  const double* filter(const double* source,int count,cudaStream_t q) {
    for(const auto& entry:coefficients)if(entry->host.size()==std::size_t(count) &&
        std::memcmp(entry->host.data(),source,std::size_t(count)*sizeof(double))==0) {
      kpm_profile_count(kpm::OpticalFilterReuses,1);return entry->device.p;
    }
    // Coefficients depend on the common spectral scale, not on k.
    auto entry=std::unique_ptr<SmallBuffers::Filter>(new SmallBuffers::Filter(source,count));
    entry->device.put(entry->host.data(),entry->host.size(),q);
    const auto* result=entry->device.p;coefficients.push_back(std::move(entry));return result;
  }
};

void fast_cuda_add_one(Context& context,const kpm::FastChebData& d,int rows,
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
    if(!resident && !d.preprojected) {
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
    if(d.preprojected) {
      fast_binned_rows<<<unsigned((energy_count+255)/256),256,0,q>>>(d,f.batch,active,rows,first,
          left,right,f.energy->p,f.ends->p);
      cuda_check(cudaGetLastError());
      kpm_profile_count(kpm::FastChebGpuBlasRows,active);
    }else if(f.direct) {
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
void fast_cuda_add(Context& context,const kpm::FastChebData& d,int rows,
    const Z* left,const Z* right,bool resident) {
  fast_cuda_add_one(context,d,rows,left,right,resident);
  if(d.auxiliary) {
    // A streamed/preprojected bin grid no longer contains Chebyshev orders.
    if(d.preprojected || d.auxiliary->orders>d.orders)
      throw std::runtime_error("Invalid CUDA auxiliary FastCheb history.");
    auto auxiliary=*d.auxiliary;
    auxiliary.auxiliary=nullptr;auxiliary.reset=d.reset;auxiliary.download=d.download;
    // Keep both plans resident. Replacing the main plan with the guide on
    // every record would repeatedly recreate FFT plans and projection bases.
    std::swap(context.fast,context.auxiliary_fast);
    try {fast_cuda_add_one(context,auxiliary,rows,left,right,resident);}
    catch(...){std::swap(context.fast,context.auxiliary_fast);throw;}
    std::swap(context.fast,context.auxiliary_fast);
  }
}

Context::~Context() {
  release_tbpm(tbpm);
  delete streaming;
  delete batch;
  delete fast;
  delete auxiliary_fast;
  delete small;
  delete hamiltonian;
  if(blas)cublasDestroy(blas);if(upload)cudaStreamDestroy(upload);if(stream)cudaStreamDestroy(stream);
}

}
extern "C" int kpm_optical_cuda_stream(int n,int orders,int probes,const kpm::OpticalBatchRecord* record,
    double workspace_mb,const kpm::FastChebData* plan,double* trace_mass,char* error,int error_size) {
  bool launched=false;
  try {
    if(n<=small_n || orders<2 || probes<1 || !record || !plan || !trace_mass ||
        !plan->initial_bin_basis || !plan->final_bin_basis || n>std::numeric_limits<int>::max()/2)return 6;
    if(double(plan->initial_bins)+plan->final_bins+std::min(64,orders)>=2.0*orders)return 6;
    const auto& d=*record;
    if(d.ni<1 || d.nf<1 || !d.initial || !d.final)return 6;
    kpm::PhaseTimer whole(kpm::GpuWall),work_time(kpm::GpuWork),setup(kpm::GpuSetup);
    (void)whole;(void)work_time;(void)setup;
    auto& ctx=get_context();const auto q=ctx.stream;
    StreamFence fence{q,nullptr};(void)fence;
    if(ctx.small){delete ctx.small;ctx.small=nullptr;}
    kpm::FastChebData photon=*plan;
    photon.preprojected=true;photon.workspace_mb=0.3*workspace_mb;
    if(ctx.fast && !ctx.fast->matches(photon)){delete ctx.fast;ctx.fast=nullptr;}
    if(!ctx.fast)ctx.fast=new FastFFT(photon,q,n);
    if(!ctx.fast->direct)throw std::runtime_error("Streaming bin basis exceeds the CUDA projection budget");
    auto& fft=*ctx.fast;
    if(ctx.streaming && !ctx.streaming->matches(n,orders,probes,photon.initial_bins,photon.final_bins,workspace_mb)) {
      delete ctx.streaming;ctx.streaming=nullptr;
    }
    const bool reuse_h=ctx.h_valid && ctx.hamiltonian && ctx.h_tag==d.operator_tag &&
        ctx.h_dimension==n && ctx.h_nonzeros==d.hr[n]-1;
    if(ctx.hamiltonian && !ctx.hamiltonian->fits(n,d.hr)){delete ctx.hamiltonian;ctx.hamiltonian=nullptr;}
    if(!ctx.hamiltonian)ctx.hamiltonian=new Matrix(n,d.hr);
    if(!reuse_h)ctx.h_valid=false;
    if(!ctx.streaming) {
      std::size_t available=0,total=0;cuda_check(cudaMemGetInfo(&available,&total));
      const int minimum_tile=std::min(64,orders);
      const double filters=6.0*sizeof(double)*std::max(d.ni,d.nf);
      const double sparse=double(d.pr[n]-1)*(sizeof(int)+sizeof(Z))+sizeof(int)*(double(n)+1);
      const double budget=std::min(0.7*double(available),0.65*workspace_mb*1048576.0)-filters-sparse;
      const double per_probe=sizeof(Z)*double(n)*(5.0+minimum_tile+photon.initial_bins+photon.final_bins)+sizeof(double);
      const int width=int(std::min({double(probes),double(std::numeric_limits<int>::max()/2/n),
          std::max(0.0,std::floor(budget/per_probe))}));
      if(width<1)throw std::runtime_error("Streaming bin vectors exceed the CUDA workspace");
      const double remaining=(budget-width*sizeof(double))/(sizeof(Z)*double(n)*width)-
          5-photon.initial_bins-photon.final_bins;
      const int tile=int(std::max(double(minimum_tile),std::min({double(orders),1024.0,std::floor(remaining)})));
      ctx.streaming=new StreamBuffers(n,orders,probes,width,tile,photon.initial_bins,photon.final_bins,workspace_mb,d.pr);
    }
    auto& b=*ctx.streaming;
    if(!b.optical->fits(n,d.pr))b.optical.reset(new Matrix(n,d.pr));
    if(b.coefficients.size()>=6)b.coefficients.clear();
    const auto* ci=b.filter(d.initial,d.ni,q);
    const auto* cf=b.filter(d.final,d.nf,q);
    if(!reuse_h)ctx.hamiltonian->put(n,d.hr,d.hc,d.hv,q);
    else kpm_profile_count(kpm::OpticalHReuses,1);
    b.optical->put(n,d.pr,d.pc,d.pv,q);
    std::uint64_t state=static_cast<std::uint64_t>(d.seed);if(!state)state=1;
    const Z phases[4]={{1,0},{0,1},{-1,0},{0,-1}};
    double mass=0;long long launches=0;
    setup.stop();
    for(int first_probe=0;first_probe<probes;) {
      const int width=std::min(b.width,probes-first_probe),rows=n*width;
      for(int i=0;i<rows;++i){state^=state<<13;state^=state>>7;state^=state<<17;b.starts[i]=phases[state>>62];}
      b.seeds.put(b.starts.data(),rows,q);
      BlockEngine engine(ctx,n,width,view(*ctx.hamiltonian),view(*b.optical),b.work.p);
      kpm::CudaTimeline timing(q,ctx.events);
      timing.begin(kpm::OpticalGpuVectors,kpm::GpuKernels);
      launched=true; // No fallback/replay after recurrence starts.
      block_seed<<<engine.blocks,256,0,q>>>(std::size_t(rows),n,width,b.seeds.p,engine.source);
      ++engine.launches;engine.polynomial(ci,d.ni);
      for(int leg=0;leg<2;++leg) {
        if(leg){engine.polynomial(cf,d.nf);engine.final_source(b.mass.p);engine.polynomial(cf,d.nf);}
        engine.begin();
        for(int first=0;first<orders;first+=b.tile) {
          const int count=std::min(b.tile,orders-first);
          engine.recurrence(first,count,orders,leg?2:1,b.history.p);
          timing.end();timing.begin(kpm::FastChebGpuProjection,kpm::GpuKernels);
          const double one=1,beta=first?1:0;
          const int bins=leg?photon.final_bins:photon.initial_bins;
          const auto* basis=(leg?fft.final_bin->p:fft.initial_bin->p)+first;
          auto* output=leg?b.right.p:b.left.p;
          blas_check(cublasDgemm(ctx.blas,CUBLAS_OP_N,CUBLAS_OP_N,2*rows,bins,count,&one,
              reinterpret_cast<const double*>(b.history.p),2*rows,basis,orders,&beta,
              reinterpret_cast<double*>(output),2*rows));
          kpm_profile_count(kpm::OpticalGemmCalls,1);
          timing.end();timing.begin(kpm::OpticalGpuVectors,kpm::GpuKernels);
        }
      }
      timing.end();timing.begin(kpm::GpuDownload);
      cuda_check(cudaMemcpyAsync(b.norms.data(),b.mass.p,width*sizeof(double),cudaMemcpyDeviceToHost,q));
      timing.end();timing.collect(); // FastCheb reuses the event pool.
      for(int r=0;r<width;++r){if(!std::isfinite(b.norms[r]))throw std::runtime_error("Non-finite streaming trace norm");mass+=b.norms[r];}
      photon.reset=first_probe==0;photon.download=first_probe+width==probes;
      fast_cuda_add(ctx,photon,rows,b.left.p,b.right.p,true);
      launches+=engine.launches;first_probe+=width;
    }
    if(!std::isfinite(mass))throw std::runtime_error("Non-finite streaming trace mass");
    *trace_mass=mass;
    ctx.h_tag=d.operator_tag;ctx.h_dimension=n;ctx.h_nonzeros=d.hr[n]-1;ctx.h_valid=true;
    kpm_profile_count(kpm::OpticalCustomLaunches,launches);
    kpm_profile_count(kpm::OpticalFilterSteps,static_cast<long long>(probes)*(d.ni-1+2LL*(d.nf-1)));
    kpm_profile_count(kpm::OpticalRecurrenceSteps,static_cast<long long>(probes)*(3LL*orders-2));
    kpm_profile_count(kpm::OpticalHistoryCalls,1);kpm_profile_count(kpm::OpticalProbeBatches,1);
    kpm_profile_count(kpm::OpticalStreamRecords,1);
    kpm_profile_count(kpm::OpticalBlockRecords,1);
    return 0;
  }catch(const std::exception& e) {
    if(!launched) {
      cudaGetLastError();
      if(shared_context) {
        delete shared_context->streaming;shared_context->streaming=nullptr;
        if(shared_context->fast && shared_context->fast->shape.preprojected) {
          delete shared_context->fast;shared_context->fast=nullptr;
        }
      }
    }
    std::snprintf(error,error_size,"KPM FastCheb streaming CUDA: %s",e.what());return launched?4:6;
  }
}

extern "C" int kpm_optical_cuda_batch_capacity(int n,int orders,int probes,double workspace_mb,int fast,int maximum_row) {
  try {
    if(n<1 || n>small_n || orders<2 || probes<1 || probes>std::numeric_limits<int>::max()/(2*n))return 1;
    auto& c=get_context();
    std::size_t available=0,total=0;cuda_check(cudaMemGetInfo(&available,&total));
    cudaDeviceProp property{};cuda_check(cudaGetDeviceProperties(&property,c.device));
    const double reserve=sizeof(int)+6.0*kpm::optical_batch_max_filter*sizeof(double)+
        (fast?0.35*workspace_mb*1048576.0:sizeof(double)*(double(orders)*orders+67));
    const double budget=std::min(0.7*double(available),workspace_mb*1048576.0-c.sum_bytes)-reserve;
    const int resident=optical_record_residency(n,maximum_row,false);
    if(resident<1)return 1;
    // optical_records is an ordinary launch, not a grid-synchronizing
    // cooperative kernel. Occupancy limits simultaneous residency only.
    // Queue two resident waves so rounding to whole records and differing
    // filter lengths do not leave every launch with a mostly empty tail.
    const auto queued_ctas=2LL*resident*property.multiProcessorCount;
    const int desired=int(std::min({64LL,(queued_ctas+probes-1)/probes,
        std::numeric_limits<int>::max()/(2LL*n*probes)}));
    if(desired<2 || budget<2*BatchBuffers::record_bytes(n,orders,probes))return 1;
    return std::min(desired,int(std::min(double(desired),std::floor(budget/BatchBuffers::record_bytes(n,orders,probes)))));
  }catch(...){cudaGetLastError();return 1;}
}
extern "C" void kpm_optical_cuda_batch_release() {
  if(shared_context){delete shared_context->batch;shared_context->batch=nullptr;}
}
extern "C" int kpm_optical_cuda_batch(int n,int orders,int probes,int capacity,int count,
    const kpm::OpticalBatchRecord* input,double workspace_mb,const kpm::FastChebData* plan,
    kpm::OpticalBatchConsumer consume,void* state,char* error,int error_size) {
  bool launched=false;
  try {
    if(n<1 || n>small_n || orders<2 || probes<1 || capacity<2 || capacity>64 ||
        count<1 || count>capacity || probes>std::numeric_limits<int>::max()/(2*n) ||
        capacity>std::numeric_limits<int>::max()/(2LL*n*probes) || !input || !consume)return 6;
    kpm::PhaseTimer whole(kpm::GpuWall),work_time(kpm::GpuWork),setup(kpm::GpuSetup);
    (void)whole;(void)work_time;(void)setup;
    auto& c=get_context();const auto q=c.stream;
    StreamFence fence{q,nullptr};(void)fence;
    const bool fast=plan!=nullptr;
    const bool per_record=!fast && input[0].table!=nullptr;
    const auto table_count=std::size_t(orders)*orders,stride=std::size_t(n)*probes;
    int maximum_row=0;
    for(int j=0;j<count;++j) {
      const auto& d=input[j];
      if(!d.hr || !d.hc || !d.hv || !d.pr || !d.pc || !d.pv || !d.initial || !d.final ||
          d.ni<1 || d.nf<1 || d.ni>kpm::optical_batch_max_filter || d.nf>kpm::optical_batch_max_filter ||
          d.hr[n]<1 || d.hr[n]>n*n+1 || d.pr[n]<1 || d.pr[n]>n*n+1 ||
          d.kind<0 || d.kind>=3 || !std::isfinite(d.factor))return 6;
      maximum_row=std::max(maximum_row,optical_maximum_row(n,d.hr));
      if(!fast && ((d.table!=nullptr)!=per_record))return 6;
      if(!fast && !per_record && (c.sum_count!=table_count || !c.sums[d.kind]))return 6;
    }
    const double required=capacity*BatchBuffers::record_bytes(n,orders,probes)+sizeof(int)+
        6.0*kpm::optical_batch_max_filter*sizeof(double)+(fast?0.0:sizeof(double)*(double(table_count)+capacity+3));
    if(required+c.sum_bytes>=workspace_mb*1048576.0)return 6;
    if(c.batch && !c.batch->matches(n,orders,probes,capacity,fast)) {
      delete c.batch;c.batch=nullptr;
    }
    if(c.small){delete c.small;c.small=nullptr;}
    if(!c.batch)c.batch=new BatchBuffers(n,orders,probes,capacity,fast);
    auto& b=*c.batch;
    for(int j=0;j<count;++j)b.order[j]=j;
    if(!fast)std::stable_sort(b.order.begin(),b.order.begin()+count,[&](int a,int d){return input[a].kind<input[d].kind;});
    double weight_scale=0;
    if(!fast && !per_record)for(int j=0;j<count;++j)weight_scale=std::max(weight_scale,std::abs(input[j].factor));
    if(!fast && !per_record && weight_scale>0) {
      if(!std::isnormal(weight_scale/probes))return 6;
      for(int j=0;j<count;++j)if(input[j].factor!=0 && !std::isnormal(input[j].factor/weight_scale))return 6;
    }
    kpm::FastChebData photon;
    if(fast) {
      photon=*plan;photon.reset=true;photon.download=true;
      photon.workspace_mb=std::min(photon.workspace_mb,workspace_mb-(b.bytes()+c.sum_bytes)/1048576.0);
      if(!(photon.workspace_mb>0))return 6;
      if(c.fast && !c.fast->matches(photon)){delete c.fast;c.fast=nullptr;}
      if(!c.fast)c.fast=new FastFFT(photon,q,int(stride));
    }
    kpm::CudaTimeline timing(q,c.events);
    timing.begin(kpm::GpuUpload);
    for(int j=0;j<count;++j) {
      const auto& d=input[b.order[j]];b.inverse[b.order[j]]=j;
      b.host_factors[j]=weight_scale?d.factor/weight_scale:0;
      const auto row=std::size_t(j)*(n+1),slot=std::size_t(j)*n*n;
      const auto nh=std::size_t(d.hr[n]-1),np=std::size_t(d.pr[n]-1);
      std::copy(d.hr,d.hr+n+1,b.host_hr.begin()+row);std::copy(d.hc,d.hc+nh,b.host_hc.begin()+slot);
      std::copy(d.pr,d.pr+n+1,b.host_pr.begin()+row);std::copy(d.pc,d.pc+np,b.host_pc.begin()+slot);
      std::memcpy(b.host_hv.data()+slot,d.hv,nh*sizeof(Z));std::memcpy(b.host_pv.data()+slot,d.pv,np*sizeof(Z));
      probe_stream(b.start,d.seed,n,false);
      std::copy(b.start.begin(),b.start.end(),b.host_seeds.begin()+std::size_t(j)*stride);
      b.host_records[j]={{b.hr.p+row,b.hc.p+slot,b.hv.p+slot},{b.pr.p+row,b.pc.p+slot,b.pv.p+slot},
          b.filter(d.initial,d.ni,q),b.filter(d.final,d.nf,q),d.ni,d.nf};
    }
    b.hr.put(b.host_hr.data(),std::size_t(count)*(n+1),q);b.hc.put(b.host_hc.data(),std::size_t(count)*n*n,q);
    b.pr.put(b.host_pr.data(),std::size_t(count)*(n+1),q);b.pc.put(b.host_pc.data(),std::size_t(count)*n*n,q);
    b.hv.put(b.host_hv.data(),std::size_t(count)*n*n,q);b.pv.put(b.host_pv.data(),std::size_t(count)*n*n,q);
    b.seeds.put(b.host_seeds.data(),std::size_t(count)*stride,q);b.records.put(b.host_records.data(),count,q);
    if(!fast && !per_record)b.factors.put(b.host_factors.data(),count,q);
    timing.end();
    optical_record_residency(n,maximum_row,true);setup.stop();
    timing.begin(kpm::OpticalGpuVectors,kpm::GpuKernels);
    launched=true; // No serial retry is permitted after this point.
    launch_optical_records(n,orders,probes,count,maximum_row,fast?0:int(stride)*count,b.records.p,
        b.seeds.p,b.left.p,b.right.p,b.mass.p,q);
    cuda_check(cudaGetLastError());timing.end();timing.begin(kpm::GpuDownload);
    cuda_check(cudaMemcpyAsync(b.norms.data(),b.mass.p,std::size_t(count)*probes*sizeof(double),cudaMemcpyDeviceToHost,q));
    timing.end();timing.collect(); // Recycle events before FastCheb's timeline.
    for(int j=0;j<count;++j)for(int r=0;r<probes;++r)
      if(!std::isfinite(b.norms[std::size_t(j)*probes+r]))throw std::runtime_error("Non-finite optical batch trace mass");
    if(!fast && !per_record && weight_scale>0) {
      std::array<double,3> group_mass{{0,0,0}};
      for(int slot=0;slot<count;++slot) {
        const auto& d=input[b.order[slot]];
        for(int r=0;r<probes;++r)group_mass[d.kind]+=d.factor*(b.norms[std::size_t(slot)*probes+r]/probes);
      }
      for(double mass:group_mass)if(!std::isfinite(mass))throw std::runtime_error("Non-finite grouped optical trace");
      timing.begin(kpm::GpuUpload);b.group_mass.put(group_mass.data(),3,q);timing.end();
      timing.begin(kpm::OpticalGpuContract,kpm::GpuKernels);
      bool weighted=false;
      for(int j=0;j<count;++j)weighted=weighted || b.host_factors[j]!=1;
      if(weighted) {
        const auto history_count=std::size_t(count)*stride*orders;
        const auto scale_blocks=std::min<std::size_t>(65535,(history_count+255)/256);
        scale_record_histories<<<unsigned(scale_blocks),256,0,q>>>(history_count,count,int(stride),b.factors.p,b.left.p);
        cuda_check(cudaGetLastError());
      }
      timing.end();
      // Concatenated rows contract matching records only: sum_j L_j^T R_j.
      for(int first=0;first<count;) {
        int end=first+1;const int kind=input[b.order[first]].kind;
        while(end<count && input[b.order[end]].kind==kind)++end;
        const double alpha=weight_scale/probes,zero=0;
        const int pitch=2*int(stride)*count,rows=2*int(stride)*(end-first);
        const auto offset=std::size_t(first)*stride;
        timing.begin(kpm::OpticalGpuContract,kpm::GpuKernels);
        cuda_check(cudaMemsetAsync(b.invalid.p,0,sizeof(int),q));
        blas_check(cublasDgemm(c.blas,CUBLAS_OP_T,CUBLAS_OP_N,orders,orders,rows,&alpha,
            reinterpret_cast<const double*>(b.left.p+offset),pitch,
            reinterpret_cast<const double*>(b.right.p+offset),pitch,&zero,b.result.p,orders));
        check_optical(table_count,b.result.p,b.invalid.p,q);
        const auto blocks=std::min<std::size_t>(65535,(table_count+255)/256);
        add_optical_group<<<unsigned(blocks),256,0,q>>>(table_count,b.result.p,c.sums[kind]->p,b.group_mass.p+kind);
        cuda_check(cudaGetLastError());timing.end();timing.begin(kpm::GpuDownload);
        int invalid=0;cuda_check(cudaMemcpyAsync(&invalid,b.invalid.p,sizeof(int),cudaMemcpyDeviceToHost,q));
        timing.end();timing.collect();
        if(invalid)throw std::runtime_error("Non-finite grouped optical moments");
        kpm_profile_count(kpm::OpticalGemmCalls,1);kpm_profile_count(kpm::OpticalGpuGroupedGemms,1);
        first=end;
      }
    }
    for(int j=0;j<count;++j) {
      const auto& d=input[j];const int slot=b.inverse[j];
      if(per_record) {
        const double alpha=1.0/probes,zero=0;
        const int pitch=2*int(stride)*count;
        const auto offset=std::size_t(slot)*stride;
        timing.begin(kpm::OpticalGpuContract,kpm::GpuKernels);
        cuda_check(cudaMemsetAsync(b.invalid.p,0,sizeof(int),q));
        blas_check(cublasDgemm(c.blas,CUBLAS_OP_T,CUBLAS_OP_N,orders,orders,2*int(stride),&alpha,
            reinterpret_cast<const double*>(b.left.p+offset),pitch,
            reinterpret_cast<const double*>(b.right.p+offset),pitch,&zero,b.result.p,orders));
        check_optical(table_count,b.result.p,b.invalid.p,q);
        timing.end();timing.begin(kpm::GpuDownload);
        int invalid=0;
        cuda_check(cudaMemcpyAsync(d.table,b.result.p,table_count*sizeof(double),cudaMemcpyDeviceToHost,q));
        cuda_check(cudaMemcpyAsync(&invalid,b.invalid.p,sizeof(int),cudaMemcpyDeviceToHost,q));
        timing.end();timing.collect();
        if(invalid)throw std::runtime_error("Non-finite cached optical moments");
        kpm_profile_count(kpm::OpticalGemmCalls,1);
      }
      if(fast) {
        const auto offset=std::size_t(slot)*stride*orders;
        fast_cuda_add(c,photon,int(stride),b.left.p+offset,b.right.p+offset,true);
      }else kpm_profile_count(kpm::OpticalDeviceRecords,1);
      double mass=0;for(int r=0;r<probes;++r)mass+=b.norms[std::size_t(slot)*probes+r];
      if(!std::isfinite(mass))throw std::runtime_error("Non-finite optical batch mass sum");
      if(per_record)d.table[0]=mass/probes;
      consume(j,mass,state);
      kpm_profile_count(kpm::OpticalFilterSteps,static_cast<long long>(probes)*(d.ni-1+2LL*(d.nf-1)));
      kpm_profile_count(kpm::OpticalRecurrenceSteps,static_cast<long long>(probes)*(3LL*orders-2));
    }
    kpm_profile_count(kpm::OpticalCustomLaunches,1);
    kpm_profile_count(kpm::OpticalHistoryCalls,count);kpm_profile_count(kpm::OpticalCachedOrders,static_cast<long long>(count)*orders);
    kpm_profile_count(kpm::OpticalProbeBatches,count);kpm_profile_count(kpm::OpticalRecordBatches,1);
    kpm_profile_count(kpm::OpticalBatchedRecords,count);kpm_profile_max(kpm::OpticalMaxBatchRecords,count);
    kpm_profile_max(kpm::OpticalMaxBatchBlocks,static_cast<long long>(count)*probes);
    return 0;
  }catch(const std::exception& e) {
    // Allocation/setup errors are recoverable; do not carry a stale CUDA
    // last-error value into the serial launch's error check.
    if(!launched)cudaGetLastError();
    std::snprintf(error,error_size,"KPM optical CUDA batch: %s",e.what());return launched?4:6;
  }
}

extern "C" int kpm_optical_cuda(int n,const int* hr,const int* hc,const void* hv,
    const int* pr,const int* pc,const void* pv,int orders,int probes,std::int64_t seed,int tile,
    int hole_orders,const double* hole,int electron_orders,const double* electron,
    void* history_raw,double* moments,char* error,int error_size,double workspace_mb,std::int64_t operator_tag) {
  try {
    kpm::PhaseTimer whole(kpm::GpuWall),work_time(kpm::GpuWork),setup(kpm::GpuSetup);(void)whole;(void)work_time;(void)setup;
    auto& context=get_context();const auto q=context.stream;
    if(context.streaming){delete context.streaming;context.streaming=nullptr;}
    if(context.fast && context.fast->shape.preprojected){delete context.fast;context.fast=nullptr;}
    if(!context.upload)cuda_check(cudaStreamCreateWithFlags(&context.upload,cudaStreamNonBlocking));
    const auto upload=context.upload;
    const bool reuse_h=context.h_valid && context.hamiltonian && context.h_tag==operator_tag &&
        context.h_dimension==n && context.h_nonzeros==hr[n]-1;
    if(!reuse_h) {
      context.h_valid=false;
      if(context.hamiltonian && !context.hamiltonian->fits(n,hr)) {
        delete context.hamiltonian;context.hamiltonian=nullptr;
      }
      if(!context.hamiltonian)context.hamiltonian=new Matrix(n,hr);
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
    const double histories_bytes=double(vector_bytes)*probes*(2.0*orders+1+(n>small_n?4:0))+sizeof(double)*double(probes)+sizeof(int);
    const double recoverable=available+(context.small?double(context.small->bytes()):0);
    const double batch_budget=std::min(0.6*recoverable,std::max(0.0,workspace_mb*1024*1024-context.sum_bytes));
    const double column_bytes=sizeof(double)*double(orders);
    const int result_columns=batch_budget>=histories_bytes+column_bytes?
        int(std::min(double(orders),std::floor((batch_budget-histories_bytes)/column_bytes))):0;
    if(probes<=std::numeric_limits<int>::max()/(2LL*n) && result_columns>0 && hole_orders>0 && electron_orders>0) {
      const int stride=n*probes;
      if(context.small && !context.small->matches(n,orders,probes,false,result_columns)) {
        delete context.small;context.small=nullptr;
      }
      if(!context.small)context.small=new SmallBuffers(n,orders,probes,false,result_columns);
      if(!context.small->optical || !context.small->optical->fits(n,pr)) {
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
      long long vector_launches=1;
      if(n<=small_n)launch_optical_probe(n,orders,stride,probes,optical_maximum_row(n,hr),
          view(h),view(*context.small->optical),seeds.p,initial,hole_orders,final,electron_orders,
          left.p,right.p,mass.p,q);
      else vector_launches=block_optical(context,n,probes,orders,view(h),view(*context.small->optical),seeds.p,
          initial,hole_orders,final,electron_orders,context.small->block_work.p,left.p,right.p,mass.p);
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
      kpm_profile_count(kpm::OpticalCustomLaunches,vector_launches);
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
      const int work_vectors=4;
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
      while(width>1 && (3.0*width+4)*vector_bytes+
          (device_sum?table_bytes:std::size_t(orders)*width*sizeof(double))>usable)width=std::max(1,width/2);
    }
    // Status 5 asks the caller for spill space before any computation.
    if(cached_orders<orders && !history_raw)return 5;
    const auto staging=cached_orders<orders?static_cast<std::size_t>(n)*width:0;
    Device<cuDoubleComplex> work(static_cast<std::size_t>(n)*4),left0(staging),left1(staging),
        right(static_cast<std::size_t>(n)*width);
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
    double emission_mass=0;long long vector_launches=0;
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
      BlockEngine engine(context,n,1,view(h),view(p),work.p);
      timing.begin(kpm::GpuUpload);
      cuda_check(cudaMemcpyAsync(engine.source,start.data(),vector_bytes,cudaMemcpyHostToDevice,q));
      timing.end();timing.begin(kpm::OpticalGpuVectors,kpm::GpuKernels);
      if(hole_orders)engine.polynomial(hole_coefficients.p,hole_orders);
      else cuda_check(cudaMemcpyAsync(engine.a,engine.source,vector_bytes,cudaMemcpyDeviceToDevice,q));
      engine.begin();
      for(int first=0;first<orders;) {
        const int count=std::min({width,orders-first,first<cached_orders?cached_orders-first:orders-first});
        auto* destination=first<cached_orders?history_device.p+std::size_t(first)*n:left0.p;
        engine.recurrence(first,count,orders,1,destination);
        if(first>=cached_orders) {
          timing.end();timing.begin(kpm::GpuDownload);
          cuda_check(cudaMemcpyAsync(history+std::size_t(first)*n,left0.p,
              std::size_t(count)*vector_bytes,cudaMemcpyDeviceToHost,q));
          timing.end();timing.begin(kpm::OpticalGpuVectors,kpm::GpuKernels);
        }
        first+=count;
      }
      timing.end();
      if(cached_orders<orders)timing.collect();
      timing.begin(kpm::OpticalGpuVectors,kpm::GpuKernels);
      if(electron_orders) {
        engine.polynomial(electron_coefficients.p,electron_orders);
        double norm=0;blas_check(cublasDznrm2(context.blas,n,engine.a,1,&norm));emission_mass+=norm*norm;
        cuda_check(cudaMemcpyAsync(engine.source,engine.a,vector_bytes,cudaMemcpyDeviceToDevice,q));
        engine.polynomial(electron_coefficients.p,electron_orders);
      }else cuda_check(cudaMemcpyAsync(engine.a,engine.source,vector_bytes,cudaMemcpyDeviceToDevice,q));
      engine.begin();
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
        engine.recurrence(first,count,orders,2,right.p);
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
      vector_launches+=engine.launches;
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
    const auto filter_steps=static_cast<long long>(probes)*(std::max(0,hole_orders-1)+2LL*std::max(0,electron_orders-1));
    const auto recurrence_steps=static_cast<long long>(probes)*(3*orders-2);
    kpm_profile_count(kpm::OpticalFilterSteps,filter_steps);
    kpm_profile_count(kpm::OpticalRecurrenceSteps,recurrence_steps);
    kpm_profile_count(kpm::OpticalCustomLaunches,vector_launches);
    kpm_profile_count(kpm::OpticalBlockRecords,1);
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
    if(context.streaming){delete context.streaming;context.streaming=nullptr;}
    if(context.fast && context.fast->shape.preprojected){delete context.fast;context.fast=nullptr;}
    bool resident=false;
    const bool reuse_h=context.h_valid && context.hamiltonian && context.h_tag==operator_tag &&
        context.h_dimension==n && context.h_nonzeros==hr[n]-1;
    if(!reuse_h) {
      context.h_valid=false;
      if(context.hamiltonian && !context.hamiltonian->fits(n,hr)) {
        delete context.hamiltonian;context.hamiltonian=nullptr;
      }
      if(!context.hamiltonian)context.hamiltonian=new Matrix(n,hr);
    }else kpm_profile_count(kpm::OpticalHReuses,1);
    auto& h=*context.hamiltonian;
    std::size_t available,total;cuda_check(cudaMemGetInfo(&available,&total));
    const auto vector_bytes=std::size_t(n)*sizeof(Z),stride=std::size_t(n)*batch;
    const double batch_bytes=double(vector_bytes)*batch*(2.0*orders+1+(n>small_n?4:0))+sizeof(double)*double(batch);
    const double recoverable=available+(context.small?double(context.small->bytes()):0);
    if(stride<=std::size_t(std::numeric_limits<int>::max()/2) &&
        batch_bytes<=std::min(0.6*recoverable,(fast_plan?0.6:1.0)*workspace_mb*1048576.0)) {
      if(context.small && !context.small->matches(n,orders,batch,true)) {
        delete context.small;context.small=nullptr;
      }
      if(!context.small)context.small=new SmallBuffers(n,orders,batch,true);
      auto& b=*context.small;
      if(!b.optical || !b.optical->fits(n,pr)) {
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
      long long vector_launches=1;
      if(n<=small_n)launch_optical_probe(n,orders,int(stride),batch,optical_maximum_row(n,hr),
          view(h),view(*b.optical),b.seeds.p,ci,ni,cf,nf,b.left.p,b.right.p,b.mass.p,q);
      else vector_launches=block_optical(context,n,batch,orders,view(h),view(*b.optical),b.seeds.p,
          ci,ni,cf,nf,b.block_work.p,b.left.p,b.right.p,b.mass.p);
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
      kpm_profile_count(kpm::OpticalCustomLaunches,vector_launches);
    }else {
      if(context.small){delete context.small;context.small=nullptr;}
      Matrix p(n,pr);
      Device<double> ci(ni),cf(nf);
      cuda_check(cudaMemGetInfo(&available,&total));
      const double usable=std::min(0.7*double(available),(fast_plan?0.25:1.0)*workspace_mb*1048576.0);
      if(usable<8.0*vector_bytes)throw std::runtime_error("FastCheb GPU workspace cannot hold recurrence vectors.");
      const int width=int(std::min(double(orders),std::floor(usable/vector_bytes)-7));
      Device<Z> work(std::size_t(n)*4),tile(std::size_t(n)*width);
      StreamFence fence{q,nullptr};(void)fence;
      setup.stop();
      kpm::CudaTimeline timing(q,context.events);
      timing.begin(kpm::GpuUpload);
      if(!reuse_h)h.put(n,hr,hc,hv,q);p.put(n,pr,pc,pv,q);
      ci.put(initial,ni,q);cf.put(final,nf,q);
      timing.end();long long launches=0;
      for(int r=0;r<batch;++r) {
        BlockEngine engine(context,n,1,view(h),view(p),work.p);
        timing.begin(kpm::GpuUpload);
        cuda_check(cudaMemcpyAsync(engine.source,static_cast<const Z*>(starts)+std::size_t(r)*n,
            vector_bytes,cudaMemcpyHostToDevice,q));
        timing.end();timing.begin(kpm::OpticalGpuVectors,kpm::GpuKernels);
        engine.polynomial(ci.p,ni);
        for(int leg=0;leg<2;++leg) {
          if(leg==1) {
            engine.polynomial(cf.p,nf);
            double norm=0;blas_check(cublasDznrm2(context.blas,n,engine.a,1,&norm));masses[r]=norm*norm;
            cuda_check(cudaMemcpyAsync(engine.source,engine.a,vector_bytes,cudaMemcpyDeviceToDevice,q));
            engine.polynomial(cf.p,nf);
          }
          engine.begin();
          for(int first=0;first<orders;first+=width) {
            const int count=std::min(width,orders-first);
            engine.recurrence(first,count,orders,leg?2:1,tile.p);
            timing.end();timing.begin(kpm::GpuDownload);
            auto* host=static_cast<Z*>(leg?right_raw:left_raw)+std::size_t(first)*stride+std::size_t(r)*n;
            cuda_check(cudaMemcpy2DAsync(host,stride*sizeof(Z),tile.p,vector_bytes,vector_bytes,
                count,cudaMemcpyDeviceToHost,q));
            timing.end();timing.begin(kpm::OpticalGpuVectors,kpm::GpuKernels);
          }
        }
        launches+=engine.launches;
        timing.end();timing.collect();
      }
      kpm_profile_count(kpm::OpticalCustomLaunches,launches);
      kpm_profile_count(kpm::OpticalBlockRecords,1);
    }
    if(fast_plan) {
      auto photon=*static_cast<const kpm::FastChebData*>(fast_plan);
      // Recurrence and FFT buffers coexist; budget their combined footprint.
      photon.workspace_mb=std::min(photon.workspace_mb,(resident?0.35:0.7)*workspace_mb);
      fast_cuda_add(context,photon,int(stride),
          resident?context.small->left.p:static_cast<const Z*>(left_raw),
          resident?context.small->right.p:static_cast<const Z*>(right_raw),resident);
    }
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

// TBPM keeps only four propagated legs (+/- time, two vectors each), not
// Chebyshev/time vector histories. Scalar correlations are retained for FFT.
namespace {
__global__ void tbpm_recur(CsrView h,CsrView p,int n,std::size_t count,const Z* x,
    const Z* previous,Z* y,double a,double b,const Z* source,double c,bool momentum) {
  const auto i=(std::size_t(blockIdx.x)*blockDim.x+threadIdx.x)/32;
  const int lane=threadIdx.x&31;
  if(i>=count)return;
  const auto matrix=momentum?p:h;const int row=int(i%n);const auto base=i-row;
  Z sum=make_cuDoubleComplex(0,0);
  for(int k=matrix.rows[row]-1+lane;k<matrix.rows[row+1]-1;k+=32)
    sum=cuCadd(sum,cuCmul(matrix.values[k],x[base+matrix.cols[k]-1]));
  for(int shift=16;shift;shift/=2) {
    sum.x+=__shfl_down_sync(0xffffffff,sum.x,shift);
    sum.y+=__shfl_down_sync(0xffffffff,sum.y,shift);
  }
  if(!lane) {
    sum.x*=a;sum.y*=a;
    if(b!=0){sum.x+=b*previous[i].x;sum.y+=b*previous[i].y;}
    if(source){sum.x+=c*source[i].x;sum.y+=c*source[i].y;}
    y[i]=sum;
  }
}
__global__ void tbpm_combine(std::size_t count,std::size_t leg_size,const Z* x,Z* y,
    double re,double im,bool first) {
  const auto i=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
  if(i<count) {
    const auto c=make_cuDoubleComplex(re,i>=2*leg_size?-im:im);
    const auto value=cuCmul(c,x[i]);
    y[i]=first?value:cuCadd(y[i],value);
  }
}
__global__ void tbpm_norm(int n,int count,const Z* x,double* norms,bool check,int* invalid) {
  const int r=blockIdx.x;
  __shared__ double sum[256];
  double value=0;
  for(int i=threadIdx.x;i<n;i+=blockDim.x) {
    const auto z=x[std::size_t(r)*n+i];value+=z.x*z.x+z.y*z.y;
  }
  sum[threadIdx.x]=value;__syncthreads();
  for(int d=128;d;d/=2){if(threadIdx.x<d)sum[threadIdx.x]+=sum[threadIdx.x+d];__syncthreads();}
  if(!threadIdx.x) {
    if(!check)norms[r]=sum[0];
    else if(!isfinite(sum[0]) || fabs(sum[0]-norms[r])>1e-7*fmax(norms[r],1e-300))atomicExch(invalid,1);
  }
  (void)count;
}
__global__ void tbpm_measure(CsrView p,int n,int batch,int steps,int time,const Z* states,
    Z* correlation,const double* mass) {
  const int r=blockIdx.x;const auto leg_size=std::size_t(n)*batch;
  __shared__ Z partial[256];Z value=make_cuDoubleComplex(0,0);
  for(int i=threadIdx.x;i<n;i+=blockDim.x) {
    Z vp=make_cuDoubleComplex(0,0),vm=vp;
    for(int k=p.rows[i]-1;k<p.rows[i+1]-1;++k) {
      vp=cuCadd(vp,cuCmul(p.values[k],states[leg_size+std::size_t(r)*n+p.cols[k]-1]));
      vm=cuCadd(vm,cuCmul(p.values[k],states[3*leg_size+std::size_t(r)*n+p.cols[k]-1]));
    }
    const auto forward=cuCmul(cuConj(states[std::size_t(r)*n+i]),vp);
    const auto backward=cuConj(cuCmul(cuConj(states[2*leg_size+std::size_t(r)*n+i]),vm));
    value=cuCadd(value,cuCadd(forward,backward));
  }
  partial[threadIdx.x]=value;__syncthreads();
  for(int d=128;d;d/=2){if(threadIdx.x<d)partial[threadIdx.x]=cuCadd(partial[threadIdx.x],partial[threadIdx.x+d]);__syncthreads();}
  if(!threadIdx.x)correlation[std::size_t(r)*steps+time]=time?
      make_cuDoubleComplex(0.5*partial[0].x,0.5*partial[0].y):make_cuDoubleComplex(mass[r],0);
}
struct TbpmOps {
  using Value=Z;
  CsrView h,p;int n;cudaStream_t q;int* invalid;
  void zero(std::size_t count,Z* y){cuda_check(cudaMemsetAsync(y,0,count*sizeof(Z),q));}
  void copy(std::size_t count,const Z* x,Z* y){cuda_check(cudaMemcpyAsync(y,x,count*sizeof(Z),cudaMemcpyDeviceToDevice,q));}
  void recur(bool momentum,std::size_t count,const Z* x,const Z* previous,Z* y,
      double a,double b,const Z* source,double c) {
    tbpm_recur<<<unsigned((count+7)/8),256,0,q>>>(h,p,n,count,x,previous,y,a,b,source,c,momentum);
    cuda_check(cudaGetLastError());
  }
  void combine(std::size_t count,std::size_t leg_size,const Z* x,Z* y,std::complex<double> c,bool first) {
    tbpm_combine<<<unsigned((count+255)/256),256,0,q>>>(count,leg_size,x,y,c.real(),c.imag(),first);
    cuda_check(cudaGetLastError());
  }
  void mass(int dimension,int batch,const Z* x,double* mass) {
    tbpm_norm<<<batch,256,0,q>>>(dimension,batch,x,mass,false,invalid);cuda_check(cudaGetLastError());
  }
};
struct TbpmSmallOps {
  CsrView h,p;int n;
  __device__ void copy(int count,const Z* x,Z* y) {
    for(int i=threadIdx.x;i<count;i+=blockDim.x)y[i]=x[i];__syncthreads();
  }
  __device__ void zero(int count,Z* y) {
    for(int i=threadIdx.x;i<count;i+=blockDim.x)y[i]=make_cuDoubleComplex(0,0);__syncthreads();
  }
  __device__ void recur(bool momentum,int count,const Z* x,const Z* previous,Z* y,
      double a,double b,const Z* source,double c) {
    const auto matrix=momentum?p:h;
    for(int i=threadIdx.x;i<count;i+=blockDim.x) {
      const int row=i%n,base=i-row;Z sum=make_cuDoubleComplex(0,0);
      for(int k=matrix.rows[row]-1;k<matrix.rows[row+1]-1;++k)
        sum=cuCadd(sum,cuCmul(matrix.values[k],x[base+matrix.cols[k]-1]));
      sum.x*=a;sum.y*=a;
      if(b!=0){sum.x+=b*previous[i].x;sum.y+=b*previous[i].y;}
      if(source){sum.x+=c*source[i].x;sum.y+=c*source[i].y;}
      y[i]=sum;
    }__syncthreads();
  }
  __device__ void combine(int count,const Z* x,Z* y,Z c,bool first) {
    for(int i=threadIdx.x;i<count;i+=blockDim.x) {
      const auto value=cuCmul(i>=2*n?cuConj(c):c,x[i]);
      y[i]=first?value:cuCadd(y[i],value);
    }__syncthreads();
  }
  __device__ void filter(const Z* source,Z* output,const double* c,int orders,Z* scratch) {
    auto *b1=scratch,*b2=scratch+n,*b0=scratch+2*n;
    zero(2*n,b1);
    for(int m=orders-1;m>=1;--m) {
      recur(false,n,b1,b2,b0,2,-1,source,c[m]);auto* spare=b2;b2=b1;b1=b0;b0=spare;
    }
    recur(false,n,b1,b2,output,1,-1,source,c[0]);
  }
};
// One CTA per probe avoids thousands of tiny launches for primitive cells.
__global__ void tbpm_small(CsrView h,CsrView p,int n,int steps,int orders,const Z* coefficients,
    const double* initial,int ni,const double* final,int nf,const double* wi,const double* wf,int nw,
    const Z* seeds,Z* correlation,double* mass,int* invalid) {
  __shared__ Z values[25*64];
  __shared__ double norms[4];
  auto* states=values;auto* scratch=values+20*n;
  auto *temp=scratch+3*n,*other=scratch+4*n;
  const int r=blockIdx.x;TbpmSmallOps ops{h,p,n};
  ops.filter(seeds+std::size_t(r)*n,temp,wi,nw,scratch);
  ops.filter(temp,states,initial,ni,scratch);
  ops.recur(true,n,states,nullptr,states+n,1,0,nullptr,0);
  ops.filter(states+n,temp,wf,nw,scratch);ops.filter(temp,other,final,nf,scratch);
  if(!threadIdx.x) {
    double sum=0;for(int i=0;i<n;++i)sum+=other[i].x*other[i].x+other[i].y*other[i].y;
    mass[r]=sum;
  }__syncthreads();
  ops.filter(other,temp,final,nf,scratch);ops.filter(temp,states+n,wf,nw,scratch);
  ops.copy(2*n,states,states+2*n);
  if(!threadIdx.x)for(int leg=0;leg<4;++leg) {
    double sum=0;for(int i=0;i<n;++i){const auto z=states[leg*n+i];sum+=z.x*z.x+z.y*z.y;}norms[leg]=sum;
  }__syncthreads();
  for(int t=0;t<steps;++t) {
    for(int i=threadIdx.x;i<n;i+=blockDim.x) {
      Z vp=make_cuDoubleComplex(0,0),vm=vp;
      for(int k=p.rows[i]-1;k<p.rows[i+1]-1;++k) {
        vp=cuCadd(vp,cuCmul(p.values[k],states[n+p.cols[k]-1]));
        vm=cuCadd(vm,cuCmul(p.values[k],states[3*n+p.cols[k]-1]));
      }
      temp[i]=cuCadd(cuCmul(cuConj(states[i]),vp),cuConj(cuCmul(cuConj(states[2*n+i]),vm)));
    }__syncthreads();
    if(!threadIdx.x) {
      Z sum=make_cuDoubleComplex(0,0);for(int i=0;i<n;++i)sum=cuCadd(sum,temp[i]);
      correlation[std::size_t(r)*steps+t]=t?make_cuDoubleComplex(0.5*sum.x,0.5*sum.y):make_cuDoubleComplex(mass[r],0);
    }__syncthreads();
    if(t+1==steps)break;
    auto *previous=values+4*n,*current=values+8*n,*next=values+12*n,*sum=values+16*n;
    ops.copy(4*n,states,previous);ops.recur(false,4*n,states,nullptr,current,1,0,nullptr,0);
    ops.combine(4*n,previous,sum,coefficients[0],true);
    ops.combine(4*n,current,sum,coefficients[1],false);
    for(int m=2;m<orders;++m) {
      ops.recur(false,4*n,current,previous,next,2,-1,nullptr,0);
      ops.combine(4*n,next,sum,coefficients[m],false);
      auto* spare=previous;previous=current;current=next;next=spare;
    }
    ops.copy(4*n,sum,states);
  }
  if(!threadIdx.x)for(int leg=0;leg<4;++leg) {
    double sum=0;for(int i=0;i<n;++i){const auto z=states[leg*n+i];sum+=z.x*z.x+z.y*z.y;}
    if(!isfinite(sum) || fabs(sum-norms[leg])>1e-7*fmax(norms[leg],1e-300))atomicExch(invalid,1);
  }
}
__global__ void tbpm_accumulate(int steps,int batch,int fft_size,const Z* values,Z* total) {
  const int t=blockIdx.x*blockDim.x+threadIdx.x;if(t>=steps)return;
  Z sum=make_cuDoubleComplex(0,0);
  for(int r=0;r<batch;++r)sum=cuCadd(sum,values[std::size_t(r)*steps+t]);
  total[t]=cuCadd(total[t],sum);(void)fft_size;
}
__global__ void tbpm_window(int steps,int fft_size,double sigma_dt,Z* values) {
  const int t=blockIdx.x*blockDim.x+threadIdx.x;if(t>=steps)return;
  const double u=sigma_dt*t,w=exp(-0.5*u*u);
  const auto x=make_cuDoubleComplex(w*values[t].x,w*values[t].y);
  values[t]=x;if(t)values[fft_size-t]=cuConj(x);
}
struct TbpmGraph {
  cudaGraph_t graph=nullptr;cudaGraphExec_t executable=nullptr;
  ~TbpmGraph(){if(executable)cudaGraphExecDestroy(executable);if(graph)cudaGraphDestroy(graph);}
};
struct TbpmBuffers {
  int n,batch,steps,fft_size,filter_capacity,propagation_count;
  std::unique_ptr<Matrix> p;
  Device<Z> work,seeds,correlation,fft,propagation;
  Device<double> filters,mass,norms;
  Device<int> invalid;
  std::unique_ptr<Device<char>> fft_work;
  cufftHandle plan=0;std::size_t plan_bytes=0;
  TbpmBuffers(int dimension,int capacity,const kpm::TbpmData& d,int coefficients,cudaStream_t q)
      :n(dimension),batch(capacity),steps(d.steps),fft_size(d.fft_size),filter_capacity(coefficients),propagation_count(d.orders),
       work(dimension<=64?0:25*std::size_t(dimension)*capacity),seeds(std::size_t(dimension)*capacity),
       correlation(std::size_t(capacity)*d.steps),fft(d.fft_size),propagation(d.orders),
       filters(coefficients),mass(capacity),norms(4*std::size_t(capacity)),invalid(1) {
    fft_check(cufftCreate(&plan));
    try {
      fft_check(cufftSetAutoAllocation(plan,0));fft_check(cufftMakePlan1d(plan,d.fft_size,CUFFT_Z2Z,1,&plan_bytes));
      fft_work.reset(new Device<char>(plan_bytes));fft_check(cufftSetWorkArea(plan,fft_work->p));
      fft_check(cufftSetStream(plan,q));
    }catch(...){cufftDestroy(plan);plan=0;throw;}
  }
  ~TbpmBuffers(){if(plan)cufftDestroy(plan);}
  bool matches(int dimension,int capacity,const kpm::TbpmData& d,int coefficients)const {
    return n==dimension && batch==capacity && steps==d.steps && fft_size==d.fft_size &&
        filter_capacity>=coefficients && propagation_count>=d.orders;
  }

};
void release_tbpm(TbpmBuffers* buffers){delete buffers;}
}
extern "C" int kpm_tbpm_cuda(int n,const kpm::OpticalBatchRecord* record,const kpm::TbpmData* data,
    int probes,double workspace,void* spectrum,double* trace_mass,char* error,int error_size) {
  try {
    kpm::PhaseTimer whole(kpm::GpuWall),task(kpm::GpuWork),setup(kpm::GpuSetup);
    auto& context=get_context();const auto q=context.stream;StreamFence fence{q,nullptr};
    delete context.small;context.small=nullptr;
    delete context.fast;context.fast=nullptr;
    delete context.auxiliary_fast;context.auxiliary_fast=nullptr;
    delete context.batch;context.batch=nullptr;
    delete context.streaming;context.streaming=nullptr;
    const auto& d=*data;const auto& r=*record;
    // Keep at least 20% for matrices, coefficient arrays, plan workspace and driver allocations.
    const double per_probe=16.0*((n<=64?1.0:26.0)*n+d.steps)+40;
    const double fixed=32.0*d.fft_size+8.0*(r.ni+r.nf+2.0*d.window_orders)+4096;
    const auto h_capacity=context.hamiltonian && context.hamiltonian->dimension==n?
        std::max(r.hr[n]-1,context.hamiltonian->capacity):r.hr[n]-1;
    const auto p_capacity=context.tbpm && context.tbpm->p && context.tbpm->p->dimension==n?
        std::max(r.pr[n]-1,context.tbpm->p->capacity):r.pr[n]-1;
    const double matrix_bytes=20.0*(double(h_capacity)+p_capacity)+8.0*(n+1.0);
    const double available=0.8*workspace*1048576-fixed-matrix_bytes;
    if(available<per_probe)throw std::runtime_error("TBPM CUDA workspace cannot hold one probe and Fourier grid.");
    const int capacity=int(std::min(double(probes),std::floor(available/per_probe)));
    const int filter_count=r.ni+r.nf+2*d.window_orders;
    if(context.tbpm && !context.tbpm->matches(n,capacity,d,filter_count)){delete context.tbpm;context.tbpm=nullptr;}
    if(!context.tbpm)context.tbpm=new TbpmBuffers(n,capacity,d,filter_count,q);
    auto& b=*context.tbpm;
    if(b.plan_bytes+16.0*b.fft_size+per_probe*capacity+8.0*filter_count+matrix_bytes>workspace*1048576)
      throw std::runtime_error("TBPM CUDA FFT workspace exceeds optics.workspace_mb.");
    if(!context.hamiltonian || !context.hamiltonian->fits(n,r.hr)) {
      delete context.hamiltonian;context.hamiltonian=nullptr;context.h_valid=false;
      context.hamiltonian=new Matrix(n,r.hr);
    }
    if(!b.p || !b.p->fits(n,r.pr))b.p.reset(new Matrix(n,r.pr));
    setup.stop();
    kpm::CudaTimeline timing(q,context.events);
    timing.begin(kpm::GpuUpload);
    if(!context.h_valid || context.h_tag!=r.operator_tag || context.h_dimension!=n || context.h_nonzeros!=r.hr[n]-1) {
      context.hamiltonian->put(n,r.hr,r.hc,r.hv,q);context.h_tag=r.operator_tag;
      context.h_dimension=n;context.h_nonzeros=r.hr[n]-1;context.h_valid=true;
    }
    b.p->put(n,r.pr,r.pc,r.pv,q);b.propagation.put(d.propagation,d.orders,q);
    std::vector<double> coefficients;coefficients.reserve(filter_count);
    coefficients.insert(coefficients.end(),r.initial,r.initial+r.ni);
    coefficients.insert(coefficients.end(),r.final,r.final+r.nf);
    coefficients.insert(coefficients.end(),d.initial_window,d.initial_window+d.window_orders);
    coefficients.insert(coefficients.end(),d.final_window,d.final_window+d.window_orders);
    b.filters.put(coefficients.data(),filter_count,q);
    cuda_check(cudaMemsetAsync(b.fft.p,0,std::size_t(d.fft_size)*sizeof(Z),q));
    cuda_check(cudaMemsetAsync(b.invalid.p,0,sizeof(int),q));timing.end();
    std::vector<Z> seeds(std::size_t(n)*capacity);std::vector<double> mass(capacity);
    std::uint64_t state=std::uint64_t(r.seed);if(!state)state=1;
    const Z phases[4]={{1,0},{0,1},{-1,0},{0,-1}};
    double total_mass=0;
    for(int first=0;first<probes;first+=capacity) {
      const int batch=std::min(capacity,probes-first);const auto count=std::size_t(n)*batch;
      for(std::size_t i=0;i<count;++i){state^=state<<13;state^=state>>7;state^=state<<17;seeds[i]=phases[state>>62];}
      timing.begin(kpm::GpuUpload);b.seeds.put(seeds.data(),count,q);timing.end();
      TbpmGraph graph;
      timing.begin(kpm::TbpmPropagation,kpm::GpuKernels);
      if(n<=64) {
        tbpm_small<<<batch,128,0,q>>>(view(*context.hamiltonian),view(*b.p),n,d.steps,d.orders,b.propagation.p,
            b.filters.p,r.ni,b.filters.p+r.ni,r.nf,b.filters.p+r.ni+r.nf,
            b.filters.p+r.ni+r.nf+d.window_orders,d.window_orders,b.seeds.p,b.correlation.p,b.mass.p,b.invalid.p);
        cuda_check(cudaGetLastError());
      }else {
        TbpmOps ops{view(*context.hamiltonian),view(*b.p),n,q,b.invalid.p};
        auto *values=b.work.p,*scratch=values+20*count,*recurrence=values+4*count;
        kpm::tbpm_detail::initialize(ops,n,batch,r,d,b.seeds.p,values,scratch,b.mass.p);
        tbpm_norm<<<4*batch,256,0,q>>>(n,4*batch,values,b.norms.p,false,b.invalid.p);
        // Capture the fixed propagation step once; all its vector addresses
        // and matrix storage stay resident until the synchronous call returns.
        cuda_check(cudaStreamBeginCapture(q,cudaStreamCaptureModeThreadLocal));
        try {kpm::tbpm_detail::step(ops,count,d,values,recurrence);}
        catch(...){cudaGraph_t failed=nullptr;cudaStreamEndCapture(q,&failed);if(failed)cudaGraphDestroy(failed);throw;}
        cuda_check(cudaStreamEndCapture(q,&graph.graph));
        cuda_check(cudaGraphInstantiate(&graph.executable,graph.graph,nullptr,nullptr,0));
        for(int t=0;t<d.steps;++t) {
          tbpm_measure<<<batch,256,0,q>>>(view(*b.p),n,batch,d.steps,t,values,b.correlation.p,b.mass.p);
          cuda_check(cudaGetLastError());
          if(t+1<d.steps)cuda_check(cudaGraphLaunch(graph.executable,q));
        }
        tbpm_norm<<<4*batch,256,0,q>>>(n,4*batch,values,b.norms.p,true,b.invalid.p);
        cuda_check(cudaGetLastError());
      }
      tbpm_accumulate<<<(d.steps+255)/256,256,0,q>>>(d.steps,batch,d.fft_size,b.correlation.p,b.fft.p);
      cuda_check(cudaGetLastError());timing.end();
      timing.begin(kpm::GpuDownload);
      cuda_check(cudaMemcpyAsync(mass.data(),b.mass.p,batch*sizeof(double),cudaMemcpyDeviceToHost,q));
      timing.end();cuda_check(cudaStreamSynchronize(q));
      for(int i=0;i<batch;++i)total_mass+=mass[i];
    }
    timing.begin(kpm::TbpmFourier,kpm::GpuKernels);
    tbpm_window<<<(d.steps+255)/256,256,0,q>>>(d.steps,d.fft_size,d.sigma*d.dt,b.fft.p);
    cuda_check(cudaGetLastError());fft_check(cufftExecZ2Z(b.plan,b.fft.p,b.fft.p,CUFFT_INVERSE));timing.end();
    int invalid=0;timing.begin(kpm::GpuDownload);
    cuda_check(cudaMemcpyAsync(spectrum,b.fft.p,std::size_t(d.fft_size)*sizeof(Z),cudaMemcpyDeviceToHost,q));
    cuda_check(cudaMemcpyAsync(&invalid,b.invalid.p,sizeof(int),cudaMemcpyDeviceToHost,q));
    timing.end();cuda_check(cudaStreamSynchronize(q));
    // CudaTimeline does not collect in its destructor. Flush the final event
    // segments before this record returns and the shared pool is reused.
    timing.collect();
    if(invalid)throw std::runtime_error("TBPM CUDA propagator failed the endpoint norm check; check spectral bounds/time step.");
    *trace_mass=total_mass;return 0;
  }catch(const std::exception& e){if(error && error_size>0)std::snprintf(error,error_size,"%s",e.what());return 1;}
}
