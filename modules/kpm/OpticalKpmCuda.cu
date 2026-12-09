/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#include "KpmCudaTiming.h"
#include <cuda_runtime.h>
#include <cuComplex.h>
#include <cublas_v2.h>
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
namespace {
void cuda_check(cudaError_t s) { if (s != cudaSuccess) throw std::runtime_error(cudaGetErrorString(s)); }
void blas_check(cublasStatus_t s) { if (s != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("cuBLAS optical contraction failed"); }
template<class T> struct Device {
  T* p = nullptr;
  explicit Device(std::size_t n,bool optional=false) {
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
struct Context {
  // One H per K, shared by polarization/occupation channels; never a k-grid cache.
  Matrix* hamiltonian=nullptr;
  std::int64_t h_tag=0;
  int h_dimension=0,h_nonzeros=0;
  bool h_valid=false;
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
Context::~Context() {
  delete hamiltonian;
  if(blas)cublasDestroy(blas);if(upload)cudaStreamDestroy(upload);if(stream)cudaStreamDestroy(stream);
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
__global__ void add_optical_tile(int rows,int columns,int leading,int orders,int first_row,int first_column,
    const cuDoubleComplex* product,double* moments) {
  const auto count=static_cast<std::size_t>(rows)*columns;
  for(std::size_t i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
      i<count;i+=static_cast<std::size_t>(gridDim.x)*blockDim.x) {
    const auto row=i%rows,column=i/rows;
    moments[(first_column+column)*orders+first_row+row]+=product[column*leading+row].x;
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
}
extern "C" int kpm_optical_cuda(int n,const int* hr,const int* hc,const void* hv,
    const int* pr,const int* pc,const void* pv,int orders,int probes,std::int64_t seed,int tile,
    int hole_orders,const double* hole,int electron_orders,const double* electron,
    void* history_raw,double* moments,char* error,int error_size,double workspace_mb,std::int64_t operator_tag) {
  try {
    kpm::PhaseTimer whole(kpm::GpuWall),work_time(kpm::GpuWork),setup(kpm::GpuSetup);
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
    Matrix p(n,pr);
    Device<double> hole_coefficients(hole_orders),electron_coefficients(electron_orders);
    std::size_t available,total;cuda_check(cudaMemGetInfo(&available,&total));
    const auto vector_bytes=static_cast<std::size_t>(n)*sizeof(cuDoubleComplex);
    const auto moment_count=static_cast<std::size_t>(orders)*orders;
    const auto table_bytes=moment_count*sizeof(double);
    const bool device_sum=table_bytes<=std::min<std::size_t>(64u*1024u*1024u,available/8);
    const auto table_budget=std::min<std::size_t>(64u*1024u*1024u,available/8);
    int width=std::min(tile,orders),cached_orders=0;
    for(;;) {
      const auto accumulation=device_sum?table_bytes:static_cast<std::size_t>(orders)*width*sizeof(double);
      cached_orders=static_cast<int>(std::min<std::size_t>(orders,(available/3)/vector_bytes));
      if(cached_orders<orders)cached_orders-=cached_orders%width;
      const auto remaining=available-static_cast<std::size_t>(cached_orders)*vector_bytes-accumulation;
      const double vectors=static_cast<double>(vector_bytes)*(3.0*width+((hole_orders||electron_orders)?6:3));
      const double required=vectors+16.0*width*width;
      if(accumulation<=table_budget && required<=0.8*remaining)break;
      if(width==1)throw std::runtime_error("Insufficient GPU memory for one optical recurrence/contraction tile");
      width=std::max(1,width/2);
    }
    Device<cuDoubleComplex> history_device(static_cast<std::size_t>(cached_orders)*n,true);
    if(cached_orders && !history_device.p)cached_orders=0; // Optional cache, never required for correctness.
    Device<cuDoubleComplex> work(static_cast<std::size_t>(n)*3),left0(static_cast<std::size_t>(n)*width),
        left1(static_cast<std::size_t>(n)*width),right(static_cast<std::size_t>(n)*width),
        product(static_cast<std::size_t>(width)*width);
    Device<cuDoubleComplex> filter_work((hole_orders||electron_orders)?static_cast<std::size_t>(n)*3:0);
    Device<double> summed(device_sum?moment_count:static_cast<std::size_t>(orders)*width);
    std::vector<cuDoubleComplex> start(n);
    std::vector<double> host_slab(device_sum?0:static_cast<std::size_t>(orders)*width);
    const auto tile_bytes=vector_bytes*width;
    const auto pin_budget=static_cast<std::size_t>(std::min(double(64u*1024u*1024u),workspace_mb*131072.0));
    const bool can_pin=cached_orders<orders && tile_bytes<=pin_budget;
    Pinned pin0(can_pin?tile_bytes:0),pin1(can_pin?tile_bytes:0);
    const bool pinned=pin0.p && pin1.p;
    CopyEvents copy;
    StreamFence fence{q,upload}; // Also protects staging/device buffers on exception.
    auto* history=static_cast<cuDoubleComplex*>(history_raw);
    std::uint64_t state=static_cast<std::uint64_t>(seed);if(!state)state=1;
    const cuDoubleComplex phases[4]={{1,0},{0,1},{-1,0},{0,-1}};
    const auto one=make_cuDoubleComplex(1,0),zero=make_cuDoubleComplex(0,0);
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
    if(device_sum)cuda_check(cudaMemsetAsync(summed.p,0,table_bytes,q));
    for(int slot=0;slot<2;++slot) {
      cuda_check(cudaEventRecord(copy.ready[slot],q));cuda_check(cudaEventRecord(copy.free[slot],q));
    }
    for(int probe=0;probe<probes;++probe) {
      {
        kpm::PhaseTimer seeds(kpm::GpuSeeds);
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
      timing.end();timing.collect(); // Uncached history is now visible to the host.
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
        stage(cached_orders);
        for(int m=0;m<orders;m+=width) {
          const int rows=std::min(width,orders-m);
          const bool cached=m<cached_orders;
          const int slot=(m/width)%2;
          const cuDoubleComplex* left=cached?history_device.p+static_cast<std::size_t>(m)*n:(slot?left1.p:left0.p);
          if(!cached){stage(m);cuda_check(cudaStreamWaitEvent(q,copy.ready[slot],0));}
          timing.begin(kpm::GpuKernels);
          blas_check(cublasZgemm(context.blas,CUBLAS_OP_C,CUBLAS_OP_N,rows,count,n,&one,
              left,n,right.p,n,&zero,product.p,width));
          if(!cached)cuda_check(cudaEventRecord(copy.free[slot],q));
          const auto blocks=std::min<std::size_t>(512,1+(static_cast<std::size_t>(rows)*count-1)/256);
          add_optical_tile<<<blocks,256,0,q>>>(rows,count,width,orders,m,device_sum?first:0,product.p,summed.p);
          cuda_check(cudaGetLastError());timing.end();
          stage(m+width); // DMA of the next tile overlaps the current contraction.
        }
        if(!device_sum) {
          timing.begin(kpm::GpuDownload);
          cuda_check(cudaMemcpyAsync(host_slab.data(),summed.p,static_cast<std::size_t>(orders)*count*sizeof(double),
              cudaMemcpyDeviceToHost,q));
          timing.end();timing.collect();copies.collect();
          for(std::size_t i=0;i<static_cast<std::size_t>(orders)*count;++i)
            moments[static_cast<std::size_t>(first)*orders+i]+=host_slab[i];
        }
      }
      timing.collect();copies.collect(); // History may be overwritten only after all readers finish.
    }
    if(device_sum){timing.begin(kpm::GpuDownload);
      cuda_check(cudaMemcpyAsync(moments,summed.p,table_bytes,cudaMemcpyDeviceToHost,q));timing.end();}
    timing.collect();copies.collect();
    context.h_tag=operator_tag;context.h_dimension=n;context.h_nonzeros=hr[n]-1;context.h_valid=true;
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
    kpm::PhaseTimer whole(kpm::GpuWall),work_time(kpm::GpuWork),setup(kpm::GpuSetup);
    auto& context=get_context();const auto q=context.stream;
    Matrix h(n,hr);
    Device<double> filter_coefficients(filter_orders);
    std::size_t available,total;cuda_check(cudaMemGetInfo(&available,&total));
    const auto vector_bytes=static_cast<std::size_t>(n)*sizeof(cuDoubleComplex);
    int tile=std::min(32,steps),cached_steps=0;
    for(;;) {
      cached_steps=static_cast<int>(std::min<std::size_t>(steps,(available/3)/vector_bytes));
      if(cached_steps<steps)cached_steps-=cached_steps%tile;
      const auto remaining=available-static_cast<std::size_t>(cached_steps)*vector_bytes;
      if(16.0*n*(tile+8)<=0.8*remaining)break;
      if(tile==1)throw std::runtime_error("Insufficient GPU memory for carrier Lanczos work vectors");
      tile=std::max(1,tile/2);
    }
    Device<cuDoubleComplex> history_device(static_cast<std::size_t>(cached_steps)*n,true);
    if(cached_steps && !history_device.p)cached_steps=0;
    kpm_profile_count(kpm::CarrierHistoryCalls,1);kpm_profile_count(kpm::CarrierCachedSteps,cached_steps);
    Device<cuDoubleComplex> state(static_cast<std::size_t>(n)*5),filter_work(static_cast<std::size_t>(n)*3),
        basis(static_cast<std::size_t>(n)*tile),projection(tile);
    auto* original=state.p;auto* valence=state.p+n;auto* conduction=state.p+std::size_t(n)*2;
    auto* current=state.p+std::size_t(n)*3;auto* residual=state.p+std::size_t(n)*4;
    auto* history=static_cast<cuDoubleComplex*>(history_raw);
    std::vector<cuDoubleComplex> start(n);
    StreamFence fence{q,nullptr};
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
      kpm::PhaseTimer seeds(kpm::GpuSeeds);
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
          for(int pass=0;pass<2;++pass)for(int first=0;first<=j;first+=tile) {
            const int count=std::min(tile,j-first+1);
            const cuDoubleComplex* vectors=basis.p;
            if(first<cached_steps) vectors=history_device.p+std::size_t(first)*n;
            else {
              timing.begin(kpm::GpuUpload);basis.put(history+std::size_t(first)*n,std::size_t(n)*count,q);timing.end();
              vectors=basis.p;
            }
            timing.begin(kpm::GpuKernels);
            blas_check(cublasZgemv(context.blas,CUBLAS_OP_C,n,count,&one,vectors,n,residual,1,&zero,projection.p,1));
            blas_check(cublasZgemv(context.blas,CUBLAS_OP_N,n,count,&minus,vectors,n,projection.p,1,&one,residual,1));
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

extern "C" void kpm_optical_cuda_release_workspace() { release_context(); }
