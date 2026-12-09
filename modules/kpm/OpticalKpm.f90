! This file is part of TiberCAD and is licensed under GPL-3.0-or-later.
! Two-energy current matrix-element density, Weisse et al., RMP 78, Eq.155.
function kpm_optical_moments(n, hr, hc, hv, pr, pc, pv, orders, probes, seed, &
    tile, gpu, hole_orders, hole, electron_orders, electron, history, moments, error, error_size, workspace_mb, operator_tag) &
    result(status) bind(C)
  use, intrinsic :: iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer(c_int) :: status
  integer(c_int), value :: n, orders, probes, tile, gpu, hole_orders, electron_orders, error_size
  real(c_double), value :: workspace_mb
  integer(c_int64_t), value :: seed, operator_tag
  integer(c_int), intent(in) :: hr(*), hc(*), pr(*), pc(*)
  complex(c_double_complex), intent(in) :: hv(*), pv(*)
  real(c_double), intent(in) :: hole(*), electron(*)
  complex(c_double_complex), intent(out) :: history(n, orders)
  real(c_double), intent(out) :: moments(orders, orders)
  character(c_char), intent(inout) :: error(*)
  complex(c_double_complex), allocatable, target :: work(:,:), beta(:,:), product(:,:), filter_work(:,:)
  complex(c_double_complex), pointer :: prev(:), curr(:), next(:), spare(:)
  complex(c_double_complex), parameter :: one=(1.0_c_double,0.0_c_double), zero=(0.0_c_double,0.0_c_double)
  complex(c_double_complex), parameter :: phases(0:3)=[one,(0.0_c_double,1.0_c_double), &
      (-1.0_c_double,0.0_c_double),(0.0_c_double,-1.0_c_double)]
  integer :: allocation_status, probe, m, j, first, width, row
  integer(c_int64_t) :: state
  real(c_double) :: value, emission_mass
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
      complex(c_double_complex), intent(out) :: history(*)
      real(c_double), intent(inout) :: moments(*)
      character(c_char), intent(inout) :: error(*)
    end function
  end interface
#endif
  ! CUDA returns real, unnormalized trace sums in the same column-major layout.
  status = 1
  if (n < 1 .or. orders < 2 .or. probes < 1 .or. tile < 1) return
  if ((hole_orders > 0) .neqv. (electron_orders > 0)) return
  moments = 0.0_c_double
  emission_mass = 0.0_c_double
  if (gpu /= 0) then
#ifdef KPM_WITH_CUDA
    status = kpm_optical_cuda(n, hr, hc, hv, pr, pc, pv, orders, probes, seed, tile, &
        hole_orders, hole, electron_orders, electron, history, moments, error, error_size, workspace_mb, operator_tag)
    if (status /= 0) return
#else
    status = 4
    return
#endif
  else
    kpm_mark = kpm_wall_seconds()
    allocate(work(n,3), beta(n,tile), product(orders,tile), stat=allocation_status)
    status = 2
    if (allocation_status /= 0) return
    if (hole_orders > 0) then
      allocate(filter_work(n,3),stat=allocation_status)
      if (allocation_status /= 0) return
    end if
    state = seed
    if (state == 0) state = 1
    do probe = 1, probes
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
        ! mu_mn^em = Tr[h(H) T_m(H) O f_c(H) T_n(H) O].
        ! Apply sqrt(f_c(H)) twice. Squaring an amplitude filter avoids the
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
        ! BLAS contracts both recurrence legs; filters are already in their starts.
        call zgemm('C','N',orders,width,n,one,history,n,beta,n,zero,product,orders)
        do j = 1, width
          moments(:,first+j-1) = moments(:,first+j-1) + real(product(:,j),c_double)
        end do
        first = first+width
      end do
    end do
  end if
  if (hole_orders > 0) then
    ! Carrier populations distinguish initial VB holes from final CB electrons:
    ! the weighted table is NOT symmetric under exchanging its energy axes.
    if (gpu == 0) moments(1,1) = emission_mass
    moments = moments / probes
  else
    do j = 1, orders
      do m = 1, j
        value = (moments(m,j)/probes + moments(j,m)/probes)*0.5_c_double
        moments(m,j) = value
        moments(j,m) = value
      end do
    end do
  end if
  status = 3
  if (all(ieee_is_finite(moments))) status = 0
  if (gpu == 0) call kpm_profile_add(kpm_t_opticalcpu, kpm_wall_seconds() - kpm_mark)
contains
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
    complex(c_double_complex), pointer :: b1(:), b2(:), b0(:), swap(:)
    integer :: order
    if (count == 1) then
      y = coefficients(1)*x
      return
    end if
    b1 => filter_work(:,1)
    b2 => filter_work(:,2)
    b0 => filter_work(:,3)
    b1 = zero
    b2 = zero
    do order = count, 2, -1
      call multiply(hr,hc,hv,b1,b0)
      b0 = 2.0_c_double*b0 - b2 + coefficients(order)*x
      swap => b2
      b2 => b1
      b1 => b0
      b0 => swap
    end do
    call multiply(hr,hc,hv,b1,y)
    y = y - b2 + coefficients(1)*x
  end subroutine
  subroutine advance(x, previous, y, alpha, beta)
    complex(c_double_complex), intent(in) :: x(n), previous(n)
    complex(c_double_complex), intent(out) :: y(n)
    real(c_double), intent(in) :: alpha, beta
    call multiply(hr,hc,hv,x,y)
    y = alpha*y + beta*previous
  end subroutine
end function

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
    gpu, history, diagonal, off_diagonal, mass, counts, error, error_size) result(status) bind(C)
  use, intrinsic :: iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer(c_int) :: status
  integer(c_int), value :: n, filter_orders, steps, probes, gpu, error_size
  integer(c_int64_t), value :: seed
  integer(c_int), intent(in) :: hr(*), hc(*)
  complex(c_double_complex), intent(in) :: hv(*)
  real(c_double), intent(in) :: coefficients(*)
  complex(c_double_complex), intent(out) :: history(n,steps)
  real(c_double), intent(out) :: diagonal(steps,2,probes), off_diagonal(steps,2,probes), mass(2,probes)
  integer(c_int), intent(out) :: counts(2,probes)
  character(c_char), intent(inout) :: error(*)
  complex(c_double_complex), allocatable, target :: work(:,:), projection(:)
  complex(c_double_complex), pointer :: b1(:), b2(:), b0(:), swap(:)
  complex(c_double_complex), parameter :: one=(1.0_c_double,0.0_c_double), zero=(0.0_c_double,0.0_c_double)
  complex(c_double_complex), parameter :: phases(0:3)=[one,(0.0_c_double,1.0_c_double), &
      (-1.0_c_double,0.0_c_double),(0.0_c_double,-1.0_c_double)]
  integer :: allocation_status, probe, band, row, order, j, pass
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
      complex(c_double_complex), intent(out) :: history(*)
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
        history,diagonal,off_diagonal,mass,counts,error,error_size)
#else
    status=4
#endif
    return
  end if
  kpm_mark = kpm_wall_seconds()
  status=2
  allocate(work(n,8),projection(steps),stat=allocation_status)
  if (allocation_status/=0) return
  state=seed
  if (state==0) state=1
  do probe=1,probes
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
    b1=>work(:,6)
    b2=>work(:,7)
    b0=>work(:,8)
    b1=zero
    b2=zero
    do order=filter_orders,2,-1
      call multiply(b1,b0)
      b0=2.0_c_double*b0-b2+coefficients(order)*work(:,1)
      swap=>b2
      b2=>b1
      b1=>b0
      b0=>swap
    end do
    call multiply(b1,work(:,2))
    work(:,2)=work(:,2)-b2+coefficients(1)*work(:,1)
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
