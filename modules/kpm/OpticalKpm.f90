! This file is part of TiberCAD and is licensed under GPL-3.0-or-later.
! Short CSR rows fit in cache. Give each thread entire probe recurrences,
! avoiding an OpenMP team launch for every term of a long carrier filter.
! Keep native complex CSR accumulation in probe-private kernels. Forcing
! SIMD reductions over indirect columns can cost more on short sparse rows.
! The block kernel below vectorizes contiguous probe lanes instead.
recursive subroutine kpm_local_filter(n,hr,hc,hv,count,coeff,x,y)
  use, intrinsic :: iso_c_binding
  implicit none
  integer(c_int), intent(in) :: n,hr(*),hc(*),count
  complex(c_double_complex), intent(in) :: hv(*),x(n)
  real(c_double), intent(in) :: coeff(*)
  complex(c_double_complex), intent(out) :: y(n)
  complex(c_double_complex), allocatable :: b(:,:)
  if(count==1)then
    y=coeff(1)*x
    return
  end if
  allocate(b(n,3))
  call kpm_local_filter_work(n,hr,hc,hv,count,coeff,x,y,b)
end subroutine

! Caller-owned Clenshaw states let probe workers reuse their allocations.
recursive subroutine kpm_local_filter_work(n,hr,hc,hv,count,coeff,x,y,b)
  use, intrinsic :: iso_c_binding
#ifdef _OPENMP
  use omp_lib, only: omp_in_parallel
#endif
  implicit none
  integer(c_int), intent(in) :: n,hr(*),hc(*),count
  complex(c_double_complex), intent(in) :: hv(*),x(n)
  real(c_double), intent(in) :: coeff(*)
  complex(c_double_complex), intent(out) :: y(n)
  complex(c_double_complex), intent(inout) :: b(n,3)
  complex(c_double_complex) :: s
  integer :: a,d,t,temp,i,j,k
  real(c_double) :: factor
  logical :: parallel_rows
  parallel_rows=.false.
#ifdef _OPENMP
  parallel_rows=n>=1024 .and. .not.omp_in_parallel()
#endif
  if(count==1)then
    y=coeff(1)*x
    return
  end if
  a=1
  d=2
  t=3
  b(:,a)=coeff(count)*x
  b(:,d)=0
  if(.not.parallel_rows)then
    ! A serialized OpenMP region still executes work-sharing/barrier calls
    ! at every polynomial order. Probe workers need plain serial loops.
    do j=count-1,1,-1
      factor=merge(1.0_c_double,2.0_c_double,j==1)
      do i=1,n
        s=0
        do k=hr(i),hr(i+1)-1
          s=s+hv(k)*b(hc(k),a)
        end do
        b(i,t)=factor*s-b(i,d)+coeff(j)*x(i)
      end do
      temp=d;d=a;a=t;t=temp
    end do
    y=b(:,a)
    return
  end if
!$omp parallel private(j,factor,s,k,temp)
  do j=count-1,1,-1
    factor=merge(1.0_c_double,2.0_c_double,j==1)
!$omp do schedule(static)
    do i=1,n
      s=0
      do k=hr(i),hr(i+1)-1
        s=s+hv(k)*b(hc(k),a)
      end do
      b(i,t)=factor*s-b(i,d)+coeff(j)*x(i)
    end do
!$omp end do
!$omp single
    temp=d
    d=a
    a=t
    t=temp
!$omp end single
  end do
!$omp end parallel
  y=b(:,a)
end subroutine

! Shared recurrence for two_energy CPU probe batches and FastCheb.
! The history layout is (orbital, probe, order) on CPU and CUDA.
recursive subroutine kpm_probe_vectors(n,hr,hc,hv,pr,pc,pv,orders,batch,r, &
    ni,initial,nf,final,start,left,right,mass,status)
  use, intrinsic :: iso_c_binding
  implicit none
  integer(c_int), intent(in) :: n,hr(*),hc(*),pr(*),pc(*),orders,batch,r,ni,nf
  complex(c_double_complex), intent(in) :: hv(*),pv(*),start(n)
  real(c_double), intent(in) :: initial(*),final(*)
  complex(c_double_complex), intent(inout) :: left(n,batch,orders),right(n,batch,orders)
  real(c_double), intent(out) :: mass
  integer, intent(out) :: status
  complex(c_double_complex), allocatable :: work(:,:)
  interface
    recursive subroutine kpm_probe_vectors_work(n,hr,hc,hv,pr,pc,pv,orders,batch,r, &
        ni,initial,nf,final,start,left,right,mass,status,work)
      import c_int,c_double,c_double_complex
      integer(c_int),intent(in) :: n,hr(*),hc(*),pr(*),pc(*),orders,batch,r,ni,nf
      complex(c_double_complex),intent(in) :: hv(*),pv(*),start(n)
      real(c_double),intent(in) :: initial(*),final(*)
      complex(c_double_complex),intent(inout) :: left(n,batch,orders),right(n,batch,orders)
      real(c_double),intent(out) :: mass
      integer,intent(out) :: status
      complex(c_double_complex),intent(inout) :: work(n,6)
    end subroutine
  end interface
  allocate(work(n,6),stat=status)
  if(status/=0)then
    status=2
    return
  end if
  call kpm_probe_vectors_work(n,hr,hc,hv,pr,pc,pv,orders,batch,r, &
      ni,initial,nf,final,start,left,right,mass,status,work)
end subroutine

recursive subroutine kpm_probe_vectors_work(n,hr,hc,hv,pr,pc,pv,orders,batch,r, &
    ni,initial,nf,final,start,left,right,mass,status,work)
  use, intrinsic :: iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#ifdef _OPENMP
  use omp_lib, only: omp_in_parallel
#endif
  implicit none
  integer(c_int), intent(in) :: n,hr(*),hc(*),pr(*),pc(*),orders,batch,r,ni,nf
  complex(c_double_complex), intent(in) :: hv(*),pv(*),start(n)
  real(c_double), intent(in) :: initial(*),final(*)
  complex(c_double_complex), intent(inout) :: left(n,batch,orders),right(n,batch,orders)
  real(c_double), intent(out) :: mass
  integer, intent(out) :: status
  ! Explicit state columns avoid TARGET/pointer aliases between recurrence,
  ! filter scratch and history outputs. The caller still reuses this storage.
  complex(c_double_complex), intent(inout) :: work(n,6)
  complex(c_double_complex) :: s
  integer :: i,j,k,leg,a,d,t,spare
  real(c_double) :: alpha
  logical :: parallel_rows
  parallel_rows=.false.
#ifdef _OPENMP
  parallel_rows=n>=1024 .and. .not.omp_in_parallel()
#endif
  status=0
  a=1;d=2;t=3
  call kpm_local_filter_work(n,hr,hc,hv,ni,initial,start,work(:,a),work(:,4:6))
  do leg=1,2
    if(leg==2)then
      call kpm_local_filter_work(n,hr,hc,hv,nf,final,left(:,r,1),work(:,d),work(:,4:6))
      mass=sum(real(work(:,d),c_double)**2+aimag(work(:,d))**2)
      call kpm_local_filter_work(n,hr,hc,hv,nf,final,work(:,d),work(:,a),work(:,4:6))
    end if
    work(:,d)=0
    if(.not.parallel_rows)then
      do j=1,orders
        if(leg==1)then
          do i=1,n
            s=0
            do k=pr(i),pr(i+1)-1
              s=s+pv(k)*work(pc(k),a)
            end do
            left(i,r,j)=s
            if(.not.ieee_is_finite(real(s,c_double)) .or. .not.ieee_is_finite(aimag(s)))status=3
          end do
        else
          do i=1,n
            s=work(i,a)
            right(i,r,j)=s
            if(.not.ieee_is_finite(real(s,c_double)) .or. .not.ieee_is_finite(aimag(s)))status=3
          end do
        end if
        if(j==orders)exit
        alpha=merge(1.0_c_double,2.0_c_double,j==1)
        do i=1,n
          s=0
          do k=hr(i),hr(i+1)-1
            s=s+hv(k)*work(hc(k),a)
          end do
          work(i,t)=alpha*s-work(i,d)
        end do
        spare=d;d=a;a=t;t=spare
      end do
      if(status/=0)return
      cycle
    end if
!$omp parallel private(j,alpha,s,k,spare) reduction(max:status)
    do j=1,orders
      if(leg==1)then
!$omp do schedule(static)
        do i=1,n
          s=0
          do k=pr(i),pr(i+1)-1
            s=s+pv(k)*work(pc(k),a)
          end do
          left(i,r,j)=s
          if(.not.ieee_is_finite(real(s,c_double)) .or. .not.ieee_is_finite(aimag(s)))status=3
        end do
!$omp end do
      else
!$omp do schedule(static)
        do i=1,n
          s=work(i,a)
          right(i,r,j)=s
          if(.not.ieee_is_finite(real(s,c_double)) .or. .not.ieee_is_finite(aimag(s)))status=3
        end do
!$omp end do
      end if
      if(j<orders)then
        alpha=merge(1.0_c_double,2.0_c_double,j==1)
!$omp do schedule(static)
        do i=1,n
          s=0
          do k=hr(i),hr(i+1)-1
            s=s+hv(k)*work(hc(k),a)
          end do
          work(i,t)=alpha*s-work(i,d)
        end do
!$omp end do
!$omp single
        spare=d;d=a;a=t;t=spare
!$omp end single
      end if
    end do
!$omp end parallel
    if(status/=0)return
  end do
end subroutine

! Row-parallel CSR SpMM. Probe-contiguous work vectors reuse each matrix
! entry across the block; one persistent OpenMP team advances each polynomial.
! Histories keep (orbital, probe, order), as required by both BLAS backends.
logical function kpm_use_block_vectors(n,nnz,probes)
  use, intrinsic :: iso_c_binding
#ifdef _OPENMP
  use omp_lib, only: omp_get_max_threads,omp_in_parallel
#endif
  implicit none
  integer, intent(in) :: n,nnz,probes
  integer :: threads
  threads=1
#ifdef _OPENMP
  threads=omp_get_max_threads()
  if(omp_in_parallel())then
    kpm_use_block_vectors=.false.
    return
  end if
#endif
  kpm_use_block_vectors=n>=8*threads .and. &
      (probes<threads .or. real(nnz,c_double)*probes>=16384.0_c_double)
end function

recursive subroutine kpm_block_vectors(n,hr,hc,hv,pr,pc,pv,orders,batch,width, &
    ni,initial,nf,final,starts,left,right,masses,status)
  use, intrinsic :: iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer(c_int), intent(in) :: n,hr(*),hc(*),pr(*),pc(*),orders,batch,width,ni,nf
  complex(c_double_complex), intent(in) :: hv(*),pv(*),starts(n,width)
  real(c_double), intent(in) :: initial(*),final(*)
  complex(c_double_complex), intent(inout) :: left(n,batch,orders),right(n,batch,orders)
  real(c_double), intent(out) :: masses(width)
  integer, intent(out) :: status
  complex(c_double_complex), allocatable :: work(:,:,:)
  complex(c_double_complex) :: v
  integer :: i,r,k,j,leg,a,d,t,spare,col
  real(c_double) :: alpha
  interface
    subroutine kpm_profile_optical_cpu_block(probes) bind(C)
      import c_int
      integer(c_int),value :: probes
    end subroutine
  end interface
  ! Slot 1 is the immutable filter source; slots 2..4 are Clenshaw states.
  allocate(work(width,n,4),stat=status)
  if(status/=0)then
    status=2
    return
  end if
  call kpm_profile_optical_cpu_block(width)
!$omp parallel do schedule(static) private(r)
  do i=1,n
    do r=1,width
      work(r,i,1)=starts(i,r)
    end do
  end do
!$omp end parallel do
  call polynomial(ni,initial)
  do leg=1,2
    if(leg==2)then
      call polynomial(nf,final)
      ! Positive trace norm uses sqrt(w_f) once, before its second application.
!$omp parallel do schedule(static) private(i)
      do r=1,width
        masses(r)=0
        do i=1,n
          masses(r)=masses(r)+real(work(r,i,2),c_double)**2+aimag(work(r,i,2))**2
        end do
      end do
!$omp end parallel do
!$omp parallel do schedule(static) private(r)
      do i=1,n
        do r=1,width
          work(r,i,1)=work(r,i,2)
        end do
      end do
!$omp end parallel do
      call polynomial(nf,final)
    end if
!$omp parallel private(a,d,t,spare,j,i,k,r,v,col,alpha) reduction(max:status)
    a=2;d=3;t=4
!$omp do schedule(static)
    do i=1,n
      work(:,i,d)=0
    end do
!$omp end do
    do j=1,orders
      alpha=merge(1.0_c_double,2.0_c_double,j==1)
!$omp do schedule(static)
      do i=1,n
        if(leg==1)then
          left(i,1:width,j)=0
          do k=pr(i),pr(i+1)-1
            col=pc(k);v=pv(k)
!$omp simd
            do r=1,width
              left(i,r,j)=left(i,r,j)+v*work(r,col,a)
            end do
          end do
!$omp simd reduction(max:status)
          do r=1,width
            if(.not.ieee_is_finite(real(left(i,r,j),c_double)) .or. &
                .not.ieee_is_finite(aimag(left(i,r,j))))status=3
            if(j==1)work(r,i,1)=left(i,r,j)
          end do
        else
!$omp simd private(v) reduction(max:status)
          do r=1,width
            v=work(r,i,a)
            right(i,r,j)=v
            if(.not.ieee_is_finite(real(v,c_double)) .or. .not.ieee_is_finite(aimag(v)))status=3
          end do
        end if
        if(j==orders)cycle
        work(:,i,t)=-work(:,i,d)
        do k=hr(i),hr(i+1)-1
          col=hc(k);v=alpha*hv(k)
!$omp simd
          do r=1,width
            work(r,i,t)=work(r,i,t)+v*work(r,col,a)
          end do
        end do
      end do
!$omp end do
      spare=d;d=a;a=t;t=spare
    end do
!$omp end parallel
    if(status/=0)return
  end do
contains
  subroutine polynomial(count,coeff)
    integer, intent(in) :: count
    real(c_double), intent(in) :: coeff(*)
    integer :: a,d,t,spare,j,i,k,r,col
    complex(c_double_complex) :: v
    real(c_double) :: alpha
!$omp parallel private(a,d,t,spare,j,i,k,r,col,v,alpha)
    a=2;d=3;t=4
!$omp do schedule(static)
    do i=1,n
      work(:,i,a)=coeff(count)*work(:,i,1)
      work(:,i,d)=0
    end do
!$omp end do
    do j=count-1,1,-1
      alpha=merge(1.0_c_double,2.0_c_double,j==1)
!$omp do schedule(static)
      do i=1,n
        work(:,i,t)=coeff(j)*work(:,i,1)-work(:,i,d)
        do k=hr(i),hr(i+1)-1
          col=hc(k);v=alpha*hv(k)
!$omp simd
          do r=1,width
            work(r,i,t)=work(r,i,t)+v*work(r,col,a)
          end do
        end do
      end do
!$omp end do
      spare=d;d=a;a=t;t=spare
    end do
    if(a/=2)then
!$omp do schedule(static)
      do i=1,n
        work(:,i,2)=work(:,i,a)
      end do
!$omp end do
    end if
!$omp end parallel
  end subroutine
end subroutine

! Export polynomial vectors without forming an orders-by-orders moment table.
function kpm_optical_vectors(n,hr,hc,hv,pr,pc,pv,orders,batch,gpu,ni,initial,nf,final, &
    starts,left,right,masses,error,error_size,workspace_mb,operator_tag,fast_plan) result(status) bind(C)
  use, intrinsic :: iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer(c_int) :: status
  integer(c_int), value :: n,orders,batch,gpu,ni,nf,error_size
  type(c_ptr), value :: fast_plan
  integer(c_int64_t), value :: operator_tag
  real(c_double), value :: workspace_mb
  integer(c_int), intent(in) :: hr(*),hc(*),pr(*),pc(*)
  complex(c_double_complex), intent(in) :: hv(*),pv(*),starts(n,batch)
  real(c_double), intent(in) :: initial(*),final(*)
  complex(c_double_complex), intent(out) :: left(n,batch,orders),right(n,batch,orders)
  real(c_double), intent(out) :: masses(batch)
  character(c_char), intent(inout) :: error(*)
  integer :: r,block_status
  logical, external :: kpm_use_block_vectors
  integer, allocatable :: statuses(:)
#include "KpmTiming.fh"
#ifdef KPM_WITH_CUDA
  interface
    function kpm_optical_vectors_cuda(n,hr,hc,hv,pr,pc,pv,orders,batch,ni,initial,nf,final, &
        starts,left,right,masses,error,error_size,workspace_mb,operator_tag,fast_plan) result(code) bind(C)
      import
      integer(c_int) :: code
      integer(c_int), value :: n,orders,batch,ni,nf,error_size
      type(c_ptr), value :: fast_plan
      integer(c_int64_t), value :: operator_tag
      real(c_double), value :: workspace_mb
      integer(c_int), intent(in) :: hr(*),hc(*),pr(*),pc(*)
      complex(c_double_complex), intent(in) :: hv(*),pv(*),starts(*)
      real(c_double), intent(in) :: initial(*),final(*)
      complex(c_double_complex), intent(out) :: left(*),right(*)
      real(c_double), intent(out) :: masses(*)
      character(c_char), intent(inout) :: error(*)
    end function
  end interface
#endif
  status=1
  if(n<1 .or. orders<2 .or. batch<1 .or. ni<1 .or. nf<1)return
  if(gpu/=0)then
#ifdef KPM_WITH_CUDA
    status=kpm_optical_vectors_cuda(n,hr,hc,hv,pr,pc,pv,orders,batch,ni,initial,nf,final, &
        starts,left,right,masses,error,error_size,workspace_mb,operator_tag,fast_plan)
#else
    status=4
#endif
    return
  end if
  allocate(statuses(batch),stat=status)
  if(status/=0)then
    status=2
    return
  end if
  kpm_mark=kpm_wall_seconds()
  block_status=1
  if(kpm_use_block_vectors(n,hr(n+1)-1,batch)) &
      call kpm_block_vectors(n,hr,hc,hv,pr,pc,pv,orders,batch,batch,ni,initial,nf,final, &
          starts,left,right,masses,block_status)
  if(block_status==3)then
    status=3
    call kpm_profile_add(kpm_t_opticalcpu,kpm_wall_seconds()-kpm_mark)
    return
  else if(block_status==0)then
    statuses=0
  else
!$omp parallel do schedule(static) if(batch>1)
  do r=1,batch
    call kpm_probe_vectors(n,hr,hc,hv,pr,pc,pv,orders,batch,r,ni,initial,nf,final, &
        starts(:,r),left,right,masses(r),statuses(r))
  end do
!$omp end parallel do
  end if
  status=2
  if(any(statuses==3))then
    status=3
  else if(all(statuses==0))then
    ! CPU history stores include finite checks. Masses need a separate check;
    ! their squared-norm reduction can overflow even with finite vectors.
    status=3
    if(all(ieee_is_finite(masses)))status=0
  end if
  call kpm_profile_add(kpm_t_opticalcpu,kpm_wall_seconds()-kpm_mark)
end function

! Two-energy current matrix-element density, Weisse et al., RMP 78, Eq.155.
function kpm_optical_moments(n, hr, hc, hv, pr, pc, pv, orders, probes, seed, &
    tile, gpu, hole_orders, hole, electron_orders, electron, history_ptr, moments, error, error_size, &
    workspace_mb, operator_tag, auto_block, accumulate, factor, trace_mass) &
    result(status) bind(C)
  use, intrinsic :: iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer(c_int) :: status
  integer(c_int), value :: n, orders, probes, tile, gpu, hole_orders, electron_orders, error_size, auto_block, accumulate
  real(c_double), value :: workspace_mb, factor
  real(c_double), intent(out) :: trace_mass
  integer(c_int64_t), value :: seed, operator_tag
  integer(c_int), intent(in) :: hr(*), hc(*), pr(*), pc(*)
  complex(c_double_complex), intent(in) :: hv(*), pv(*)
  real(c_double), intent(in) :: hole(*), electron(*)
  type(c_ptr), value :: history_ptr
  complex(c_double_complex), contiguous, pointer :: history(:,:)
  real(c_double), intent(inout) :: moments(orders, orders)
  character(c_char), intent(inout) :: error(*)
  complex(c_double_complex), allocatable, target :: work(:,:), beta(:,:)
  real(c_double), contiguous, pointer :: left_ri(:,:), right_ri(:,:)
  complex(c_double_complex), pointer :: prev(:), curr(:), next(:), spare(:)
  complex(c_double_complex), parameter :: one=(1.0_c_double,0.0_c_double), zero=(0.0_c_double,0.0_c_double)
  complex(c_double_complex), parameter :: phases(0:3)=[one,(0.0_c_double,1.0_c_double), &
      (-1.0_c_double,0.0_c_double),(0.0_c_double,-1.0_c_double)]
  integer :: allocation_status, probe, m, j, first, width, row, batch_status
  integer(c_int64_t) :: state
  real(c_double) :: value, emission_mass, accumulation, old_mass
#include "KpmTiming.fh"
#ifdef KPM_WITH_CUDA
  interface
    function kpm_optical_cuda(n, hr, hc, hv, pr, pc, pv, orders, probes, seed, tile, &
        hole_orders, hole, electron_orders, electron, history, moments, error, error_size, workspace_mb, operator_tag) &
        result(status) bind(C)
      import
      integer(c_int) :: status
      integer(c_int), value :: n, orders, probes, tile, hole_orders, electron_orders, error_size
      real(c_double), value :: workspace_mb
      integer(c_int64_t), value :: seed, operator_tag
      integer(c_int), intent(in) :: hr(*), hc(*), pr(*), pc(*)
      complex(c_double_complex), intent(in) :: hv(*), pv(*)
      real(c_double), intent(in) :: hole(*), electron(*)
      type(c_ptr), value :: history
      real(c_double), intent(inout) :: moments(*)
      character(c_char), intent(inout) :: error(*)
    end function
  end interface
#endif
  ! CUDA returns normalized, validated weighted moments; the legacy
  ! unweighted entry point retains host symmetrization below.
  status = 1
  if (n < 1 .or. orders < 2 .or. probes < 1 .or. tile < 1) return
  if ((hole_orders > 0) .neqv. (electron_orders > 0)) return
  emission_mass = 0.0_c_double
  trace_mass=0.0_c_double
  old_mass=0.0_c_double
  if(accumulate/=0)then
    ! Accumulation is transactional: only the all-probe CPU batch may use it.
    ! Status 6 requests an ordinary record without changing the target table.
    if(gpu/=0 .or. hole_orders<=0)then
      status=6
      return
    end if
    old_mass=moments(1,1)
  end if
  if (gpu /= 0) then
#ifdef KPM_WITH_CUDA
    status = kpm_optical_cuda(n, hr, hc, hv, pr, pc, pv, orders, probes, seed, tile, &
        hole_orders, hole, electron_orders, electron, history_ptr, moments, error, error_size, workspace_mb, operator_tag)
    if(status==0)trace_mass=moments(1,1)
    if (status /= 0 .or. hole_orders>0) return
#else
    status = 4
    return
#endif
  else
    kpm_mark = kpm_wall_seconds()
    state=seed
    if(state==0)state=1
    allocation_status=1
    batch_status=0
    if(hole_orders>0 .and. n<=huge(n)/2)call batch_moments()
    if(allocation_status==0)then
      ! Batched DGEMM already normalized and validated every output column.
      trace_mass=emission_mass/probes
      moments(1,1)=trace_mass
      if(accumulate/=0)moments(1,1)=old_mass+factor*trace_mass
      status=batch_status
      if(.not.ieee_is_finite(trace_mass))status=3
      if(.not.ieee_is_finite(moments(1,1)))status=3
      call kpm_profile_add(kpm_t_opticalcpu,kpm_wall_seconds()-kpm_mark)
      return
    end if
    if(accumulate/=0)then
      status=6
      call kpm_profile_add(kpm_t_opticalcpu,kpm_wall_seconds()-kpm_mark)
      return
    end if
    if(allocation_status/=0)then
      emission_mass=0.0_c_double
      state=seed
      if(state==0)state=1
      if(.not.c_associated(history_ptr))then
        status=5
        return
      end if
      allocate(work(n,3), beta(n,tile), stat=allocation_status)
      status = 2
      if (allocation_status /= 0) return
      if (n > huge(n)/2 .or. .not.c_associated(history_ptr)) return
      call c_f_pointer(history_ptr,history,[n,orders])
      ! Re(A^H B) is the real dot product of the interleaved components.
      call c_f_pointer(history_ptr,left_ri,[2*n,orders])
      call c_f_pointer(c_loc(beta(1,1)),right_ri,[2*n,tile])
      do probe = 1, probes
        accumulation=merge(0.0_c_double,1.0_c_double,probe==1)
        prev => work(:,1)
        curr => work(:,2)
        next => work(:,3)
        prev = zero
        do row = 1, n
          state = ieor(state, ishft(state,13))
          state = ieor(state, ishft(state,-7))
          state = ieor(state, ishft(state,17))
          curr(row) = phases(ibits(state,62,2))
        end do
        if (hole_orders > 0) then
          call apply_filter(curr, hole, hole_orders, prev)
          curr = prev
          prev = zero
        end if
        ! Keep only O T_m(H) r, in a caller-owned, reclaimable temporary mapping.
        do m = 1, orders
          call multiply(pr, pc, pv, curr, history(:,m))
          if (m == orders) exit
          call advance(curr, prev, next, merge(1.0_c_double,2.0_c_double,m == 1), &
              merge(0.0_c_double,-1.0_c_double,m == 1))
          spare => prev
          prev => curr
          curr => next
          next => spare
        end do
        prev => work(:,1)
        curr => work(:,2)
        next => work(:,3)
        prev = zero
        if (electron_orders > 0) then
          ! mu_mn = Tr[w_i(H) T_m(H) O w_f(H) T_n(H) O].
          ! Apply sqrt(w_f(H)) twice. Squaring an amplitude filter avoids the
          ! absolute-error floor of directly approximating tiny populations.
          call apply_filter(history(:,1), electron, electron_orders, prev)
          emission_mass = emission_mass + sum(real(prev,c_double)**2 + aimag(prev)**2)
          call apply_filter(prev, electron, electron_orders, curr)
          prev = zero
        else
          curr = history(:,1)
        end if
        first = 1
        do while (first <= orders)
          width = min(tile, orders-first+1)
          do j = 1, width
            m = first+j-1
            beta(:,j) = curr
            if (m == orders) cycle
            call advance(curr, prev, next, merge(1.0_c_double,2.0_c_double,m == 1), &
                merge(0.0_c_double,-1.0_c_double,m == 1))
            spare => prev
            prev => curr
            curr => next
            next => spare
          end do
          call dgemm('T','N',orders,width,2*n,1.0_c_double,left_ri,2*n,right_ri,2*n, &
              accumulation,moments(1,first),orders)
          first = first+width
        end do
      end do
    end if
  end if
  status=0
  if (hole_orders > 0) then
    ! Normalize and validate in one parallel pass, with no logical array
    ! temporary. Interband axes must not be symmetrized.
    moments(1,1)=emission_mass
!$omp parallel do collapse(2) schedule(static) reduction(max:status)
    do j=1,orders
      do m=1,orders
        moments(m,j)=moments(m,j)/probes
        if(.not.ieee_is_finite(moments(m,j)))status=3
      end do
    end do
!$omp end parallel do
  else
!$omp parallel do private(m,value) schedule(static) reduction(max:status)
    do j = 1, orders
      do m = 1, j
        value = (moments(m,j)/probes + moments(j,m)/probes)*0.5_c_double
        moments(m,j) = value
        moments(j,m) = value
        if(.not.ieee_is_finite(value))status=3
      end do
    end do
!$omp end parallel do
  end if
  trace_mass=moments(1,1)
  if (gpu == 0) call kpm_profile_add(kpm_t_opticalcpu, kpm_wall_seconds() - kpm_mark)
contains
  subroutine batch_moments()
    complex(c_double_complex), allocatable, target :: left(:,:,:),right(:,:,:)
    complex(c_double_complex), allocatable :: starts(:,:)
    real(c_double), allocatable :: masses(:)
    integer, allocatable :: statuses(:)
    integer :: r,i,j,batch,first_probe,width,first_order,columns,outer_threads,contract_tile,invalid,block_status
    logical, external :: kpm_use_block_vectors
    real(c_double) :: beta_factor,capacity,mark,trace_scale
    interface
      function kpm_blas_outer_threads() result(threads) bind(C)
        import
        integer(c_int) :: threads
      end function
    end interface
    ! Chunk probes rather than abandoning whole-probe recurrences when the
    ! complete R histories exceed RAM. Keep the random stream unchanged.
    capacity=(workspace_mb*1048576.0_c_double/(16.0_c_double*n)-orders)/(2.0_c_double*orders+8)
    batch=int(min(real(probes,c_double),real(huge(n)/2/n,c_double),max(0.0_c_double,capacity)))
    if(batch<1)return
    if(accumulate/=0 .and. batch<probes)return
    allocate(left(n,batch,orders),right(n,batch,orders),starts(n,batch),masses(batch), &
        statuses(batch),stat=allocation_status)
    if(allocation_status/=0)return
    call c_f_pointer(c_loc(left(1,1,1)),left_ri,[2*n*batch,orders])
    call c_f_pointer(c_loc(right(1,1,1)),right_ri,[2*n*batch,orders])
    outer_threads=kpm_blas_outer_threads()
    contract_tile=tile
    ! Give a threaded/unknown BLAS one full contraction instead of repeatedly
    ! starting its team for narrow column slabs.
    if(outer_threads==1 .and. auto_block/=0)contract_tile=orders
    trace_scale=1.0_c_double/probes
    if(accumulate/=0)trace_scale=factor/probes
    emission_mass=0
    invalid=0
    do first_probe=1,probes,batch
      width=min(batch,probes-first_probe+1)
      do r=1,width
        do i=1,n
          state=ieor(state,ishft(state,13))
          state=ieor(state,ishft(state,-7))
          state=ieor(state,ishft(state,17))
          starts(i,r)=phases(ibits(state,62,2))
        end do
      end do
      mark=kpm_wall_seconds()
      block_status=1
      if(kpm_use_block_vectors(n,hr(n+1)-1,width)) &
          call kpm_block_vectors(n,hr,hc,hv,pr,pc,pv,orders,batch,width,hole_orders,hole, &
              electron_orders,electron,starts,left,right,masses,block_status)
      if(block_status==3)then
        batch_status=3
        call kpm_profile_add(kpm_t_opticalvectors,kpm_wall_seconds()-mark)
        return
      else if(block_status==0)then
        statuses(1:width)=0
      else
!$omp parallel do schedule(static) if(width>1)
      do r=1,width
        call kpm_probe_vectors(n,hr,hc,hv,pr,pc,pv,orders,batch,r,hole_orders,hole, &
            electron_orders,electron,starts(:,r),left,right,masses(r),statuses(r))
      end do
!$omp end parallel do
      end if
      call kpm_profile_add(kpm_t_opticalvectors,kpm_wall_seconds()-mark)
      if(any(statuses(1:width)/=0))then
        if(any(statuses(1:width)==3))then
          ! Numerical failure must not request replay as an allocation fallback.
          batch_status=3
        else
          allocation_status=1
        end if
        return
      end if
      emission_mass=emission_mass+sum(masses(1:width))
      beta_factor=merge(0.0_c_double,1.0_c_double,first_probe==1 .and. accumulate==0)
      mark=kpm_wall_seconds()
      ! Known single-thread BLAS: independent output columns on outer workers.
!$omp parallel do private(columns,i,j) reduction(max:invalid) schedule(static) &
!$omp& num_threads(outer_threads) if(outer_threads>1)
      do first_order=1,orders,contract_tile
        columns=min(contract_tile,orders-first_order+1)
        call dgemm('T','N',orders,columns,2*n*width,trace_scale,left_ri,2*n*batch, &
            right_ri(1,first_order),2*n*batch,beta_factor,moments(1,first_order),orders)
        if(outer_threads>1 .and. first_probe+width-1==probes)then
          do j=first_order,first_order+columns-1
            do i=1,orders
              if(.not.ieee_is_finite(moments(i,j)))invalid=3
            end do
          end do
        end if
      end do
!$omp end parallel do
      if(outer_threads==1 .and. first_probe+width-1==probes)then
!$omp parallel do collapse(2) schedule(static) reduction(max:invalid)
        do j=1,orders
          do i=1,orders
            if(.not.ieee_is_finite(moments(i,j)))invalid=3
          end do
        end do
!$omp end parallel do
      end if
      call kpm_profile_add(kpm_t_opticalcontract,kpm_wall_seconds()-mark)
    end do
    batch_status=invalid
    nullify(left_ri,right_ri)
  end subroutine
  subroutine multiply(rows, columns, values, x, y)
    integer(c_int), intent(in) :: rows(*), columns(*)
    complex(c_double_complex), intent(in) :: values(*), x(n)
    complex(c_double_complex), intent(out) :: y(n)
    integer :: i, entry
    complex(c_double_complex) :: sum
!$omp parallel do default(none) shared(n,rows,columns,values,x,y) private(entry,sum) schedule(static) if(n >= 1024)
    do i = 1, n
      sum = zero
      do entry = rows(i), rows(i+1)-1
        sum = sum + values(entry)*x(columns(entry))
      end do
      y(i) = sum
    end do
!$omp end parallel do
  end subroutine
  subroutine apply_filter(x, coefficients, count, y)
    complex(c_double_complex), intent(in) :: x(n)
    real(c_double), intent(in) :: coefficients(*)
    integer(c_int), intent(in) :: count
    complex(c_double_complex), intent(out) :: y(n)
    call kpm_local_filter(n,hr,hc,hv,count,coefficients,x,y)
  end subroutine
  subroutine advance(x, previous, y, alpha, beta)
    complex(c_double_complex), intent(in) :: x(n), previous(n)
    complex(c_double_complex), intent(out) :: y(n)
    real(c_double), intent(in) :: alpha, beta
    if(beta==0)then
      call multiply(hr,hc,hv,x,y)
    else
      call apply_step(x,previous,y,alpha,0.0_c_double,x)
    end if
  end subroutine
  subroutine apply_step(x, previous, y, alpha, coefficient, source)
    complex(c_double_complex), intent(in) :: x(n), previous(n)
    complex(c_double_complex), intent(in) :: source(n)
    complex(c_double_complex), intent(out) :: y(n)
    real(c_double), intent(in) :: alpha, coefficient
    complex(c_double_complex) :: sum
    integer :: i,entry
!$omp parallel do default(none) shared(n,hr,hc,hv,x,previous,y,alpha,coefficient,source) &
!$omp& private(entry,sum) schedule(static) if(n>=1024)
    do i=1,n
      sum=zero
      do entry=hr(i),hr(i+1)-1
        sum=sum+hv(entry)*x(hc(entry))
      end do
      y(i)=alpha*sum-previous(i)
      if(coefficient/=0)y(i)=y(i)+coefficient*source(i)
    end do
!$omp end parallel do
  end subroutine
end function

! Accumulate the quadrature on the common scale in the optimized core.
subroutine kpm_optical_add(count,factor,moments,total) bind(C)
  use, intrinsic :: iso_c_binding
  implicit none
  integer(c_int),value :: count
  real(c_double),value :: factor
  real(c_double),intent(in) :: moments(count)
  real(c_double),intent(inout) :: total(count)
  integer :: i
  if(count<65536)then
    call daxpy(count,factor,moments,1,total,1)
  else
!$omp parallel do simd schedule(static)
    do i=1,count
      total(i)=total(i)+factor*moments(i)
    end do
!$omp end parallel do simd
  end if
end subroutine

! Vector-first FastCheb CPU projection onto exact Jackson bin integrals.
! Interleaved real/imaginary rows let existing real BLAS process complex vectors.
subroutine kpm_fastcheb_project(rows,orders,bins,coefficients,basis,result) bind(C)
  use, intrinsic :: iso_c_binding
  implicit none
  integer(c_int),value :: rows,orders,bins
  real(c_double),intent(in) :: coefficients(2*rows,orders),basis(orders,bins)
  real(c_double),intent(out) :: result(2*rows,bins)
  interface
    subroutine kpm_fastcheb_project_ld(rows,leading,orders,bins,coefficients,basis,result) bind(C)
      import c_int,c_double
      integer(c_int),value :: rows,leading,orders,bins
      real(c_double),intent(in) :: coefficients(2*leading,orders),basis(orders,bins)
      real(c_double),intent(out) :: result(2*rows,bins)
    end subroutine
  end interface
  call kpm_fastcheb_project_ld(rows,rows,orders,bins,coefficients,basis,result)
end subroutine

! A record view may have a larger leading dimension than its active rows.
subroutine kpm_fastcheb_project_ld(rows,leading,orders,bins,coefficients,basis,result) bind(C)
  use, intrinsic :: iso_c_binding
  implicit none
  integer(c_int),value :: rows,leading,orders,bins
  real(c_double),intent(in) :: coefficients(2*leading,orders),basis(orders,bins)
  real(c_double),intent(out) :: result(2*rows,bins)
  integer :: workers,tile,first,count
  interface
    function kpm_blas_outer_threads() result(threads) bind(C)
      import
      integer(c_int) :: threads
    end function
  end interface
  workers=min(kpm_blas_outer_threads(),max(1,(bins+31)/32))
  tile=bins
  if(workers>1)tile=32*((1+(bins-1)/workers+31)/32)
!$omp parallel do private(count) schedule(static) num_threads(workers) if(workers>1)
  do first=1,bins,tile
    count=min(tile,bins-first+1)
    call dgemm('N','N',2*rows,count,orders,1.0_c_double,coefficients,2*leading,basis(1,first),orders, &
        0.0_c_double,result(1,first),2*rows)
  end do
!$omp end parallel do
end subroutine

! Integrated Jackson basis functions (provided by C++) avoid endpoint
! singularities and produce bin MASSES, not pointwise samples of delta peaks.
function kpm_optical_reconstruct(orders, ni, nf, moments, ai, af, mass) result(status) bind(C)
  use, intrinsic :: iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer(c_int) :: status
  integer(c_int), value :: orders, ni, nf
  real(c_double), intent(in) :: moments(orders,orders), ai(orders,ni), af(orders,nf)
  real(c_double), intent(out) :: mass(ni,nf)
  real(c_double), allocatable :: work(:,:)
  integer :: allocation_status
  status = 2
  allocate(work(orders,nf),stat=allocation_status)
  if (allocation_status /= 0) return
  call dgemm('N','N',orders,nf,orders,1.0_c_double,moments,orders,af,orders,0.0_c_double,work,orders)
  call dgemm('T','N',ni,nf,orders,1.0_c_double,ai,orders,work,orders,0.0_c_double,mass,ni)
  status = 3
  if (all(ieee_is_finite(mass))) status = 0
end function

! Band-projected stochastic Lanczos quadrature for Tr[P_band f(H)].
! No DOS grid or Jackson-broadened density is reconstructed. The caller reuses
! each small Jacobi matrix for all chemical potentials in the neutrality solve.
function kpm_carrier_lanczos(n, hr, hc, hv, filter_orders, coefficients, steps, probes, seed, &
    gpu, history_ptr, diagonal, off_diagonal, mass, counts, error, error_size) result(status) bind(C)
  use, intrinsic :: iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer(c_int) :: status
  integer(c_int), value :: n, filter_orders, steps, probes, gpu, error_size
  integer(c_int64_t), value :: seed
  integer(c_int), intent(in) :: hr(*), hc(*)
  complex(c_double_complex), intent(in) :: hv(*)
  real(c_double), intent(in) :: coefficients(*)
  type(c_ptr), value :: history_ptr
  complex(c_double_complex), contiguous, pointer :: history(:,:)
  real(c_double), intent(out) :: diagonal(steps,2,probes), off_diagonal(steps,2,probes), mass(2,probes)
  integer(c_int), intent(out) :: counts(2,probes)
  character(c_char), intent(inout) :: error(*)
  complex(c_double_complex), allocatable, target :: work(:,:), projection(:)
  complex(c_double_complex), allocatable :: starts(:,:),projected(:,:)
  complex(c_double_complex), parameter :: one=(1.0_c_double,0.0_c_double), zero=(0.0_c_double,0.0_c_double)
  complex(c_double_complex), parameter :: phases(0:3)=[one,(0.0_c_double,1.0_c_double), &
      (-1.0_c_double,0.0_c_double),(0.0_c_double,-1.0_c_double)]
  integer :: allocation_status, probe, band, row, j, pass
  integer(c_int64_t) :: state
  real(c_double) :: norm, beta
#include "KpmTiming.fh"
#ifdef KPM_WITH_CUDA
  interface
    function kpm_carrier_cuda(n, hr, hc, hv, filter_orders, coefficients, steps, probes, seed, &
        history, diagonal, off_diagonal, mass, counts, error, error_size) result(status) bind(C)
      import
      integer(c_int) :: status
      integer(c_int), value :: n, filter_orders, steps, probes, error_size
      integer(c_int64_t), value :: seed
      integer(c_int), intent(in) :: hr(*), hc(*)
      complex(c_double_complex), intent(in) :: hv(*)
      real(c_double), intent(in) :: coefficients(*)
      type(c_ptr), value :: history
      real(c_double), intent(out) :: diagonal(*), off_diagonal(*), mass(*)
      integer(c_int), intent(out) :: counts(*)
      character(c_char), intent(inout) :: error(*)
    end function
  end interface
#endif
  status=1
  if (n<1 .or. steps<1 .or. steps>n .or. probes<1 .or. probes>n .or. filter_orders<1) return
  diagonal=0.0_c_double
  off_diagonal=0.0_c_double
  mass=0.0_c_double
  counts=0
  if (gpu/=0) then
#ifdef KPM_WITH_CUDA
    status=kpm_carrier_cuda(n,hr,hc,hv,filter_orders,coefficients,steps,probes,seed, &
        history_ptr,diagonal,off_diagonal,mass,counts,error,error_size)
#else
    status=4
#endif
    return
  end if
  kpm_mark = kpm_wall_seconds()
  status=5
  if(.not.c_associated(history_ptr))return
  status=2
  call c_f_pointer(history_ptr,history,[n,steps])
  allocate(work(n,5),projection(steps),stat=allocation_status)
  if (allocation_status/=0) return
  state=seed
  if (state==0) state=1
  if(n<=64)then
    allocate(starts(n,probes),projected(n,probes),stat=allocation_status)
    if(allocation_status/=0)return
    starts=zero
    do probe=1,probes
      if(probes==n)then
        starts(probe,probe)=one
      else
        do row=1,n
          state=ieor(state,ishft(state,13))
          state=ieor(state,ishft(state,-7))
          state=ieor(state,ishft(state,17))
          starts(row,probe)=phases(ibits(state,62,2))
        end do
      end if
    end do
!$omp parallel do schedule(static) if(probes>1)
    do probe=1,probes
      call kpm_local_filter(n,hr,hc,hv,filter_orders,coefficients,starts(:,probe),projected(:,probe))
    end do
!$omp end parallel do
  end if
  do probe=1,probes
    if(allocated(starts))then
      work(:,1)=starts(:,probe)
      work(:,2)=projected(:,probe)
    else
      if (probes==n) then
        work(:,1)=zero
        work(probe,1)=one
      else
        do row=1,n
          state=ieor(state,ishft(state,13))
          state=ieor(state,ishft(state,-7))
          state=ieor(state,ishft(state,17))
          work(row,1)=phases(ibits(state,62,2))
        end do
      end if
      call kpm_local_filter(n,hr,hc,hv,filter_orders,coefficients,work(:,1),work(:,2))
    end if
    ! S_C=I-S_V: one band-filter recurrence supplies both initial vectors.
    work(:,3)=work(:,1)-work(:,2)
    do band=1,2
      norm=sqrt(sum(real(work(:,band+1),c_double)**2+aimag(work(:,band+1))**2))
      mass(band,probe)=norm*norm
      if (norm<=tiny(norm)) cycle
      work(:,4)=work(:,band+1)/norm
      do j=1,steps
        history(:,j)=work(:,4)
        call multiply(work(:,4),work(:,5))
        diagonal(j,band,probe)=real(dot_product(work(:,4),work(:,5)),c_double)
        ! Two complete reorthogonalization passes prevent ghost Ritz values.
        do pass=1,2
          call zgemv('C',n,j,one,history,n,work(:,5),1,zero,projection,1)
          call zgemv('N',n,j,-one,history,n,projection,1,one,work(:,5),1)
        end do
        counts(band,probe)=j
        beta=sqrt(sum(real(work(:,5),c_double)**2+aimag(work(:,5))**2))
        if (j==steps .or. beta<=128.0_c_double*epsilon(beta)) exit
        off_diagonal(j,band,probe)=beta
        work(:,4)=work(:,5)/beta
      end do
    end do
  end do
  status=3
  if (all(ieee_is_finite(diagonal)) .and. all(ieee_is_finite(off_diagonal)) .and. &
      all(ieee_is_finite(mass))) status=0
  call kpm_profile_add(kpm_t_carriercpu, kpm_wall_seconds() - kpm_mark)
contains
  subroutine multiply(x,y)
    complex(c_double_complex), intent(in) :: x(n)
    complex(c_double_complex), intent(out) :: y(n)
    complex(c_double_complex) :: sum
    integer :: i,entry
!$omp parallel do default(none) shared(n,hr,hc,hv,x,y) private(sum,entry) schedule(static) if(n>=1024)
    do i=1,n
      sum=zero
      do entry=hr(i),hr(i+1)-1
        sum=sum+hv(entry)*x(hc(entry))
      end do
      y(i)=sum
    end do
!$omp end parallel do
  end subroutine
end function

! Only the small Lanczos tridiagonal is diagonalized, never the full H.
function kpm_carrier_quadrature(n, diagonal, off_diagonal, nodes, weights) result(status) bind(C)
  use, intrinsic :: iso_c_binding
  implicit none
  integer(c_int) :: status
  integer(c_int), value :: n
  real(c_double), intent(in) :: diagonal(*),off_diagonal(*)
  real(c_double), intent(out) :: nodes(n),weights(n)
  real(c_double), allocatable :: edge(:),vectors(:,:),work(:)
  integer :: allocation_status,i,info
  status=1
  if(n<1) return
  status=2
  allocate(edge(max(1,n-1)),vectors(n,n),work(max(1,2*n-2)),stat=allocation_status)
  if(allocation_status/=0) return
  nodes=diagonal(1:n)
  if(n>1) edge=off_diagonal(1:n-1)
  call dstev('V',n,nodes,edge,vectors,n,work,info)
  status=3
  if(info/=0) return
  do i=1,n
    weights(i)=vectors(1,i)**2
  end do
  status=0
end function
! Single-probe entry for the compute-only, cross-record OpenMP team.
recursive function kpm_optical_cpu_probe(n,hr,hc,hv,pr,pc,pv,orders,batch,r,ni,initial,nf,final, &
    start,left,right,mass) result(status) bind(C)
  use, intrinsic :: iso_c_binding
  implicit none
  integer(c_int) :: status
  integer(c_int),value :: n,orders,batch,r,ni,nf
  integer(c_int),intent(in) :: hr(*),hc(*),pr(*),pc(*)
  complex(c_double_complex),intent(in) :: hv(*),pv(*),start(n)
  real(c_double),intent(in) :: initial(*),final(*)
  complex(c_double_complex),intent(inout) :: left(n,batch,orders),right(n,batch,orders)
  real(c_double),intent(out) :: mass
  call kpm_probe_vectors(n,hr,hc,hv,pr,pc,pv,orders,batch,r,ni,initial,nf,final, &
      start,left,right,mass,status)
end function

! Row-parallel probe-block entry for larger matrices, with a record offset
! into a shared history whose leading probe count can exceed this record's R.
recursive function kpm_optical_cpu_block(n,hr,hc,hv,pr,pc,pv,orders,batch,probes,ni,initial,nf,final, &
    starts,left,right,masses) result(status) bind(C)
  use, intrinsic :: iso_c_binding
  implicit none
  integer(c_int) :: status
  integer(c_int),value :: n,orders,batch,probes,ni,nf
  integer(c_int),intent(in) :: hr(*),hc(*),pr(*),pc(*)
  complex(c_double_complex),intent(in) :: hv(*),pv(*),starts(n,probes)
  real(c_double),intent(in) :: initial(*),final(*)
  complex(c_double_complex),intent(inout) :: left(n,batch,orders),right(n,batch,orders)
  real(c_double),intent(out) :: masses(probes)
  call kpm_block_vectors(n,hr,hc,hv,pr,pc,pv,orders,batch,probes,ni,initial,nf,final, &
      starts,left,right,masses,status)
end function

! Groups occupy contiguous rows within each shared order column.
function kpm_optical_cpu_contract(rows,leading,orders,alpha,left,right,total) result(status) bind(C)
  use, intrinsic :: iso_c_binding
  implicit none
  integer(c_int) :: status
  integer(c_int),value :: rows,leading,orders
  real(c_double),value :: alpha
  real(c_double),intent(in) :: left(leading,*),right(leading,*)
  real(c_double),intent(inout) :: total(orders,orders)
  integer :: workers,tile,first,count
  interface
    function kpm_blas_outer_threads() result(threads) bind(C)
      import c_int
      integer(c_int) :: threads
    end function
  end interface
  workers=min(kpm_blas_outer_threads(),max(1,(orders+63)/64))
  tile=orders
  if(workers>1)tile=64*((1+(orders-1)/workers+63)/64)
!$omp parallel do schedule(static) private(count) num_threads(workers) if(workers>1)
  do first=1,orders,tile
    count=min(tile,orders-first+1)
    call dgemm('T','N',orders,count,rows,alpha,left,leading,right(1,first),leading, &
        1.0_c_double,total(1,first),orders)
  end do
!$omp end parallel do
  status=0
end function
! Allocation-free entry for persistent cross-record probe worker storage.
recursive function kpm_optical_cpu_probe_work(n,hr,hc,hv,pr,pc,pv,orders,batch,r,ni,initial,nf,final, &
    start,left,right,mass,work) result(status) bind(C)
  use, intrinsic :: iso_c_binding
  implicit none
  integer(c_int) :: status
  integer(c_int),value :: n,orders,batch,r,ni,nf
  integer(c_int),intent(in) :: hr(*),hc(*),pr(*),pc(*)
  complex(c_double_complex),intent(in) :: hv(*),pv(*),start(n)
  real(c_double),intent(in) :: initial(*),final(*)
  complex(c_double_complex),intent(inout) :: left(n,batch,orders),right(n,batch,orders),work(n,6)
  real(c_double),intent(out) :: mass
  interface
    recursive subroutine kpm_probe_vectors_work(n,hr,hc,hv,pr,pc,pv,orders,batch,r, &
        ni,initial,nf,final,start,left,right,mass,status,work)
      import c_int,c_double,c_double_complex
      integer(c_int),intent(in) :: n,hr(*),hc(*),pr(*),pc(*),orders,batch,r,ni,nf
      complex(c_double_complex),intent(in) :: hv(*),pv(*),start(n)
      real(c_double),intent(in) :: initial(*),final(*)
      complex(c_double_complex),intent(inout) :: left(n,batch,orders),right(n,batch,orders)
      real(c_double),intent(out) :: mass
      integer,intent(out) :: status
      complex(c_double_complex),intent(inout) :: work(n,6)
    end subroutine
  end interface
  call kpm_probe_vectors_work(n,hr,hc,hv,pr,pc,pv,orders,batch,r,ni,initial,nf,final, &
      start,left,right,mass,status,work)
end function

! Stream through contiguous real/imaginary values only once per history batch.
function kpm_optical_cpu_validate_vectors(count,left,right) result(status) bind(C)
  use, intrinsic :: iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer(c_int) :: status
  integer(c_size_t),value :: count
  real(c_double),intent(in) :: left(*),right(*)
  integer(c_size_t) :: i
  status=0
!$omp parallel do simd schedule(static) reduction(max:status) if(count>=32768)
  do i=1,2*count
    if(.not.ieee_is_finite(left(i)) .or. .not.ieee_is_finite(right(i)))status=3
  end do
!$omp end parallel do simd
end function

function kpm_optical_cpu_validate(count,values) result(status) bind(C)
  use, intrinsic :: iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer(c_int) :: status
  integer(c_size_t),value :: count
  real(c_double),intent(in) :: values(*)
  integer(c_size_t) :: i
  status=0
!$omp parallel do simd schedule(static) reduction(max:status) if(count>=32768)
  do i=1,count
    if(.not.ieee_is_finite(values(i)))status=3
  end do
!$omp end parallel do simd
end function

function kpm_optical_cpu_dot(rows,left,right) result(value) bind(C)
  use, intrinsic :: iso_c_binding
  implicit none
  integer(c_int),value :: rows
  real(c_double),intent(in) :: left(*),right(*)
  real(c_double) :: value
  integer :: i
  value=0
!$omp parallel do simd schedule(static) reduction(+:value) if(rows>=16384)
  do i=1,2*rows
    value=value+left(i)*right(i)
  end do
!$omp end parallel do simd
end function

! Exact reassociation of Ai^T Re(L^dagger R) Af, including the same positive
! mu(0,0) replacement as the moment-table path. Initial bins vary fastest.
function kpm_optical_cpu_bin_contract(rows,leading,ni,nf,orders,probes,mass,raw00, &
    left,right,ai,af,total) result(status) bind(C)
  use, intrinsic :: iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer(c_int) :: status
  integer(c_int),value :: rows,leading,ni,nf,orders,probes
  real(c_double),value :: mass,raw00
  real(c_double),intent(in) :: left(2*leading,*),right(2*leading,*),ai(orders,*),af(orders,*)
  real(c_double),intent(out) :: total(ni,nf)
  real(c_double) :: correction
  integer :: first,width,tile,workers,i,j
  interface
    function kpm_blas_outer_threads() result(threads) bind(C)
      import c_int
      integer(c_int) :: threads
    end function
  end interface
  status=3
  if(.not.ieee_is_finite(mass) .or. .not.ieee_is_finite(raw00))return
  correction=(mass-raw00)/probes
  workers=min(kpm_blas_outer_threads(),max(1,(nf+63)/64))
  tile=nf
  if(workers>1)tile=64*((1+(nf-1)/workers+63)/64)
!$omp parallel do schedule(static) private(width) num_threads(workers) if(workers>1)
  do first=1,nf,tile
    width=min(tile,nf-first+1)
    call dgemm('T','N',ni,width,2*rows,1.0_c_double/probes,left,2*leading, &
        right(1,first),2*leading,0.0_c_double,total(1,first),ni)
  end do
!$omp end parallel do
  status=0
!$omp parallel do collapse(2) schedule(static) reduction(max:status) if(int(ni,c_size_t)*nf>=32768)
  do j=1,nf
    do i=1,ni
      total(i,j)=total(i,j)+correction*ai(1,i)*af(1,j)
      if(.not.ieee_is_finite(total(i,j)))status=3
    end do
  end do
!$omp end parallel do
end function

! Generate one tile while keeping recurrence state between calls. This avoids
! N*M resident or disk-backed histories for the exact grid contraction.
recursive subroutine kpm_cpu_grid_tile(n,hr,hc,hv,pr,pc,pv,orders,first,count,leg,work,a,d,t,history)
  use, intrinsic :: iso_c_binding
#ifdef _OPENMP
  use omp_lib, only: omp_in_parallel
#endif
  implicit none
  integer,intent(in) :: n,hr(*),hc(*),pr(*),pc(*),orders,first,count,leg
  complex(c_double_complex),intent(in) :: hv(*),pv(*)
  complex(c_double_complex),intent(inout) :: work(n,7)
  complex(c_double_complex),intent(out) :: history(n,count)
  integer,intent(inout) :: a,d,t
  integer :: j,i,k,spare,order
  complex(c_double_complex) :: value
  real(c_double) :: alpha
  logical :: parallel_rows
  parallel_rows=.false.
#ifdef _OPENMP
  parallel_rows=n>=1024 .and. .not.omp_in_parallel()
#endif
  if(.not.parallel_rows)then
    do j=1,count
      order=first+j-1
      if(leg==1)then
        do i=1,n
          value=0
          do k=pr(i),pr(i+1)-1
            value=value+pv(k)*work(pc(k),a)
          end do
          history(i,j)=value
        end do
      else
        history(:,j)=work(:,a)
      end if
      if(order==orders)exit
      alpha=merge(1.0_c_double,2.0_c_double,order==1)
      do i=1,n
        value=0
        do k=hr(i),hr(i+1)-1
          value=value+hv(k)*work(hc(k),a)
        end do
        work(i,t)=alpha*value-work(i,d)
      end do
      spare=d;d=a;a=t;t=spare
    end do
    return
  end if
!$omp parallel private(j,order,i,k,value,alpha,spare)
  do j=1,count
    order=first+j-1
    if(leg==1)then
!$omp do schedule(static)
      do i=1,n
        value=0
        do k=pr(i),pr(i+1)-1
          value=value+pv(k)*work(pc(k),a)
        end do
        history(i,j)=value
      end do
!$omp end do
    else
!$omp do schedule(static)
      do i=1,n
        history(i,j)=work(i,a)
      end do
!$omp end do
    end if
    if(order<orders)then
      alpha=merge(1.0_c_double,2.0_c_double,order==1)
!$omp do schedule(static)
      do i=1,n
        value=0
        do k=hr(i),hr(i+1)-1
          value=value+hv(k)*work(hc(k),a)
        end do
        work(i,t)=alpha*value-work(i,d)
      end do
!$omp end do
!$omp single
      spare=d;d=a;a=t;t=spare
!$omp end single
    end if
  end do
!$omp end parallel
end subroutine

recursive function kpm_optical_cpu_stream_bins(n,hr,hc,hv,pr,pc,pv,orders,ni,initial,nf,final, &
    tile,ibins,fbins,ai,af,start,left,right,mass,raw00) result(status) bind(C)
  use, intrinsic :: iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer(c_int) :: status
  integer(c_int),value :: n,orders,ni,nf,tile,ibins,fbins
  integer(c_int),intent(in) :: hr(*),hc(*),pr(*),pc(*)
  complex(c_double_complex),intent(in) :: hv(*),pv(*),start(n)
  real(c_double),intent(in) :: initial(*),final(*),ai(orders,ibins),af(orders,fbins)
  complex(c_double_complex),intent(out),target :: left(n,ibins),right(n,fbins)
  real(c_double),intent(out) :: mass,raw00
  complex(c_double_complex),allocatable,target :: work(:,:),history(:,:)
  real(c_double),pointer :: real_history(:,:),real_left(:,:),real_right(:,:)
  integer :: first,count,a,d,t,leg,i,j
  real(c_double) :: beta,mark,vector_time,projection_time
  interface
    function kpm_wall_seconds() result(seconds) bind(C)
      import c_double
      real(c_double) :: seconds
    end function
    subroutine kpm_profile_cpu_grid_stream(vectors,projection) bind(C)
      import c_double
      real(c_double),value :: vectors,projection
    end subroutine
  end interface
  status=2
  allocate(work(n,7),history(n,tile),stat=i)
  if(i/=0)return
  call c_f_pointer(c_loc(history(1,1)),real_history,[2*n,tile])
  call c_f_pointer(c_loc(left(1,1)),real_left,[2*n,ibins])
  call c_f_pointer(c_loc(right(1,1)),real_right,[2*n,fbins])
  vector_time=0;projection_time=0
  mark=kpm_wall_seconds()
  a=1;d=2;t=3
  call kpm_local_filter_work(n,hr,hc,hv,ni,initial,start,work(:,a),work(:,4:6))
  vector_time=vector_time+kpm_wall_seconds()-mark
  do leg=1,2
    mark=kpm_wall_seconds()
    if(leg==2)then
      call kpm_local_filter_work(n,hr,hc,hv,nf,final,work(:,7),work(:,d),work(:,4:6))
      mass=sum(real(work(:,d),c_double)**2+aimag(work(:,d))**2)
      call kpm_local_filter_work(n,hr,hc,hv,nf,final,work(:,d),work(:,a),work(:,4:6))
      raw00=0
!$omp parallel do simd schedule(static) reduction(+:raw00) if(n>=16384)
      do i=1,n
        raw00=raw00+real(work(i,7),c_double)*real(work(i,a),c_double)+aimag(work(i,7))*aimag(work(i,a))
      end do
!$omp end parallel do simd
    end if
    work(:,d)=0
    vector_time=vector_time+kpm_wall_seconds()-mark
    do first=1,orders,tile
      count=min(tile,orders-first+1)
      mark=kpm_wall_seconds()
      call kpm_cpu_grid_tile(n,hr,hc,hv,pr,pc,pv,orders,first,count,leg,work,a,d,t,history)
      if(first==1 .and. leg==1)work(:,7)=history(:,1)
      status=0
!$omp parallel do simd collapse(2) schedule(static) reduction(max:status) if(int(n,c_size_t)*count>=16384)
      do j=1,count
        do i=1,n
          if(.not.ieee_is_finite(real(history(i,j),c_double)) .or. &
              .not.ieee_is_finite(aimag(history(i,j))))status=3
        end do
      end do
!$omp end parallel do simd
      if(status/=0)return
      vector_time=vector_time+kpm_wall_seconds()-mark
      beta=merge(0.0_c_double,1.0_c_double,first==1)
      mark=kpm_wall_seconds()
      if(leg==1)then
        call dgemm('N','N',2*n,ibins,count,1.0_c_double,real_history,2*n,ai(first,1),orders,beta,real_left,2*n)
      else
        call dgemm('N','N',2*n,fbins,count,1.0_c_double,real_history,2*n,af(first,1),orders,beta,real_right,2*n)
      end if
      projection_time=projection_time+kpm_wall_seconds()-mark
    end do
  end do
  call kpm_profile_cpu_grid_stream(vector_time,projection_time)
  status=3
  if(ieee_is_finite(mass) .and. ieee_is_finite(raw00))status=0
end function
