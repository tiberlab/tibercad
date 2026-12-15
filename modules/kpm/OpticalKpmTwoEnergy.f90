! This file is part of TiberCAD and is licensed under GPL-3.0-or-later.
! Two-energy CPU extensions. Keep OpticalKpm.f90 byte-identical to 14ab2172
! for the FastCheb CPU reference path. These routines retain the HEAD formulas.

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

function kpm_optical_cpu_two_energy_contract(rows,leading,orders,alpha,left,right,total) result(status) bind(C)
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
