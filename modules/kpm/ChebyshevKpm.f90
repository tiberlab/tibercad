! This file is part of TiberCAD and is licensed under GPL-3.0-or-later.

function kpm_compute_moments(n, nnz, row_ptr, column, values, &
    num_moments, num_probes, seed, center, half_width, moments) result(status) bind(C)
  use, intrinsic :: iso_c_binding, only: c_int, c_int64_t, c_double, c_double_complex
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  integer(c_int) :: status
  integer(c_int), value :: n, nnz, num_moments, num_probes
  integer(c_int), intent(in) :: row_ptr(n + 1), column(nnz)
  complex(c_double_complex), intent(in) :: values(nnz)
  integer(c_int64_t), intent(inout) :: seed
  real(c_double), intent(out) :: center, half_width, moments(0:num_moments - 1)

  integer :: i, j, entry, order, probe, alloc_status
  logical :: has_lower, has_upper, triangular
  real(c_double) :: lower, upper, span, padding, magnitude, first_moment
  real(c_double), allocatable :: diagonal(:), radius(:)
  complex(c_double_complex), allocatable, target :: work(:, :)
  complex(c_double_complex), pointer, contiguous :: previous(:), current(:), next(:), spare(:)

  status = 1
  has_lower = .false.
  has_upper = .false.
  do i = 1, n
    do entry = row_ptr(i), row_ptr(i + 1) - 1
      j = column(entry)
      has_lower = has_lower .or. j < i
      has_upper = has_upper .or. j > i
    end do
  end do
  triangular = has_lower .neqv. has_upper

  allocate(diagonal(n), radius(n), stat=alloc_status)
  if (alloc_status /= 0) then
    status = 2
    return
  end if
  diagonal = 0.0_c_double
  radius = 0.0_c_double
  do i = 1, n
    do entry = row_ptr(i), row_ptr(i + 1) - 1
      j = column(entry)
      magnitude = abs(values(entry))
      if (.not. ieee_is_finite(magnitude)) return
      if (i == j) then
        if (abs(aimag(values(entry))) > 64.0_c_double * epsilon(magnitude) * max(1.0_c_double, magnitude)) return
        diagonal(i) = diagonal(i) + real(values(entry), c_double)
      else
        radius(i) = radius(i) + magnitude
        if (triangular) radius(j) = radius(j) + magnitude
      end if
    end do
  end do

  lower = minval(diagonal - radius)
  upper = maxval(diagonal + radius)
  deallocate(diagonal, radius)
  if (.not. ieee_is_finite(lower) .or. .not. ieee_is_finite(upper)) return
  center = 0.5_c_double * lower + 0.5_c_double * upper
  span = 0.5_c_double * upper - 0.5_c_double * lower
  padding = max(0.01_c_double * span, &
      64.0_c_double * epsilon(center) * max(1.0_c_double, abs(lower), abs(upper)))
  if (span == 0.0_c_double) padding = max(padding, 1.0e-6_c_double)
  half_width = span + padding
  if (.not. ieee_is_finite(half_width) .or. .not. ieee_is_finite(abs(center) + half_width)) return

  allocate(work(n, 3), stat=alloc_status)
  if (alloc_status /= 0) then
    status = 2
    return
  end if
  moments = 0.0_c_double

  do probe = 1, num_probes
    previous => work(:, 1)
    current => work(:, 2)
    next => work(:, 3)
    do i = 1, n
      ! Xorshift64 uses only bit operations and yields four unit phases.
      seed = ieor(seed, ishft(seed, 13))
      seed = ieor(seed, ishft(seed, -7))
      seed = ieor(seed, ishft(seed, 17))
      select case (ibits(seed, 62, 2))
      case (0)
        previous(i) = cmplx(1.0_c_double, 0.0_c_double, kind=c_double)
      case (1)
        previous(i) = cmplx(0.0_c_double, 1.0_c_double, kind=c_double)
      case (2)
        previous(i) = cmplx(-1.0_c_double, 0.0_c_double, kind=c_double)
      case (3)
        previous(i) = cmplx(0.0_c_double, -1.0_c_double, kind=c_double)
      end select
    end do

    call apply_scaled(previous, current)
    first_moment = real(dot_product(previous, current), c_double)
    moments(1) = moments(1) + first_moment

    ! Chebyshev product identities give two trace moments per new vector.
    do order = 2, num_moments - 1, 2
      moments(order) = moments(order) + 2.0_c_double * real(dot_product(current, current), c_double) - n
      if (order == num_moments - 1) exit
      call apply_scaled(current, next)
      next = 2.0_c_double * next - previous
      moments(order + 1) = moments(order + 1) + 2.0_c_double * real(dot_product(current, next), c_double) - first_moment
      spare => previous
      previous => current
      current => next
      next => spare
    end do
  end do

  moments = moments / real(num_probes, c_double)
  moments(0) = real(n, c_double)
  status = 3
  if (all(ieee_is_finite(moments))) status = 0

contains

  subroutine apply_scaled(input, output)
    complex(c_double_complex), intent(in) :: input(n)
    complex(c_double_complex), intent(out) :: output(n)
    complex(c_double_complex) :: sum_row
    integer :: row, col, idx

    if (triangular) then
      output = -center * input
      do row = 1, n
        do idx = row_ptr(row), row_ptr(row + 1) - 1
          col = column(idx)
          if (col == row) then
            output(row) = output(row) + real(values(idx), c_double) * input(row)
          else
            output(row) = output(row) + values(idx) * input(col)
            output(col) = output(col) + conjg(values(idx)) * input(row)
          end if
        end do
      end do
    else
      do row = 1, n
        sum_row = -center * input(row)
        do idx = row_ptr(row), row_ptr(row + 1) - 1
          col = column(idx)
          if (col == row) then
            sum_row = sum_row + real(values(idx), c_double) * input(row)
          else
            sum_row = sum_row + values(idx) * input(col)
          end if
        end do
        output(row) = sum_row
      end do
    end if
    output = output / half_width
  end subroutine apply_scaled
end function kpm_compute_moments


function kpm_reconstruct_dos(num_moments, moments, center, half_width, &
    num_energies, energies, dos, idos) result(status) bind(C)
  use, intrinsic :: iso_c_binding, only: c_int, c_double
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  integer(c_int) :: status
  integer(c_int), value :: num_moments, num_energies
  real(c_double), value :: center, half_width
  real(c_double), intent(in) :: moments(0:num_moments - 1), energies(num_energies)
  real(c_double), intent(out) :: dos(num_energies), idos(num_energies)

  real(c_double), parameter :: pi = acos(-1.0_c_double)
  real(c_double) :: denom, angle, cot_angle, order_angle, damping, x, sin_theta
  real(c_double) :: dos_next, dos_after, idos_next, idos_after, term
  real(c_double), allocatable :: coefficients(:)
  integer :: order, i, alloc_status

  status = 2
  allocate(coefficients(1:num_moments - 1), stat=alloc_status)
  if (alloc_status /= 0) return

  denom = real(num_moments, c_double) + 1.0_c_double
  angle = pi / denom
  cot_angle = cos(angle) / sin(angle)
  do order = 1, num_moments - 1
    order_angle = real(order, c_double) * angle
    damping = ((denom - order) * cos(order_angle) + sin(order_angle) * cot_angle) / denom
    coefficients(order) = 2.0_c_double * damping * moments(order)
  end do

  do i = 1, num_energies
    dos(i) = 0.0_c_double
    idos(i) = 0.0_c_double
    if (energies(i) <= center - half_width) cycle
    if (energies(i) >= center + half_width) then
      idos(i) = moments(0)
      cycle
    end if

    x = (energies(i) - center) / half_width
    ! Rounding in the change of variables can land on a rescaled endpoint.
    if (x <= -1.0_c_double) cycle
    if (x >= 1.0_c_double) then
      idos(i) = moments(0)
      cycle
    end if
    sin_theta = sqrt((1.0_c_double - x) * (1.0_c_double + x))

    ! Clenshaw for the cosine series and its analytic energy integral.
    dos_next = 0.0_c_double
    dos_after = 0.0_c_double
    idos_next = 0.0_c_double
    idos_after = 0.0_c_double
    do order = num_moments - 1, 1, -1
      term = coefficients(order) + 2.0_c_double * x * dos_next - dos_after
      dos_after = dos_next
      dos_next = term
      term = coefficients(order) / order + 2.0_c_double * x * idos_next - idos_after
      idos_after = idos_next
      idos_next = term
    end do

    dos(i) = (moments(0) + x * dos_next - dos_after) / (pi * sin_theta) / half_width
    idos(i) = (moments(0) * acos(-x) - sin_theta * idos_next) / pi
  end do

  status = 3
  if (.not. all(ieee_is_finite(dos)) .or. .not. all(ieee_is_finite(idos))) return
  ! The Jackson kernel is positive. Bound roundoff near zero and full filling.
  dos = max(0.0_c_double, dos)
  idos = min(moments(0), max(0.0_c_double, idos))
  status = 0
end function kpm_reconstruct_dos


subroutine kpm_flush_fortran_output() bind(C)
  use, intrinsic :: iso_fortran_env, only: output_unit
  implicit none
  integer :: status

  flush(output_unit, iostat=status)
end subroutine kpm_flush_fortran_output
