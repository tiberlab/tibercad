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
  real(c_double) :: x, sin_theta
  real(c_double) :: dos_next, dos_after, idos_next, idos_after, term
  real(c_double), allocatable :: coefficients(:)
  integer :: order, i, alloc_status

  status = 2
  allocate(coefficients(1:num_moments - 1), stat=alloc_status)
  if (alloc_status /= 0) return

  call kpm_jackson_coefficients(num_moments, moments, coefficients)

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


subroutine kpm_jackson_coefficients(num_moments, moments, coefficients)
  use, intrinsic :: iso_c_binding, only: c_int, c_double
  implicit none

  integer(c_int), intent(in) :: num_moments
  real(c_double), intent(in) :: moments(0:num_moments - 1)
  real(c_double), intent(out) :: coefficients(1:num_moments - 1)
  real(c_double), parameter :: pi = acos(-1.0_c_double)
  real(c_double) :: denom, angle, cot_angle, order_angle, damping
  integer :: order

  denom = real(num_moments, c_double) + 1.0_c_double
  angle = pi / denom
  cot_angle = cos(angle) / sin(angle)
  do order = 1, num_moments - 1
    order_angle = real(order, c_double) * angle
    damping = ((denom - order) * cos(order_angle) + sin(order_angle) * cot_angle) / denom
    coefficients(order) = 2.0_c_double * damping * moments(order)
  end do
end subroutine kpm_jackson_coefficients


integer function kpm_idos_grid_half_size(num_moments) result(half)
  use, intrinsic :: iso_c_binding, only: c_int
  implicit none

  integer(c_int), intent(in) :: num_moments

  half = 0
  if (num_moments > huge(half) / 8) return
  half = 1
  do while (half < 2 * num_moments)
    half = 2 * half
  end do
end function kpm_idos_grid_half_size


subroutine kpm_build_idos_grid(num_moments, moments, half, idos, status)
  use, intrinsic :: iso_c_binding, only: c_int, c_double, c_double_complex
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  integer(c_int), intent(in) :: num_moments
  integer, intent(in) :: half
  real(c_double), intent(in) :: moments(0:num_moments - 1)
  real(c_double), intent(out) :: idos(0:half)
  integer(c_int), intent(out) :: status

  real(c_double), parameter :: pi = acos(-1.0_c_double)
  complex(c_double_complex), allocatable :: frequency(:)
  real(c_double), allocatable :: coefficients(:)
  real(c_double) :: count
  integer :: nfft, i, alloc_status

  status = 2
  nfft = 2 * half
  allocate(frequency(0:nfft - 1), coefficients(num_moments - 1), stat=alloc_status)
  if (alloc_status /= 0) return

  ! Evaluate N(E) on a cosine grid. The negative-exponent FFT supplies
  ! the negative sine series of the integrated Jackson expansion.
  call kpm_jackson_coefficients(num_moments, moments, coefficients)
  frequency = cmplx(0.0_c_double, 0.0_c_double, kind=c_double_complex)
  do i = 1, num_moments - 1
    frequency(i) = cmplx(coefficients(i) / i, 0.0_c_double, kind=c_double_complex)
  end do
  call fft_forward(frequency, nfft)

  status = 3
  idos(0) = 0.0_c_double
  do i = 1, half - 1
    count = moments(0) * (real(i, c_double) / half) + aimag(frequency(half - i)) / pi
    if (.not. ieee_is_finite(count)) return
    ! Suppress roundoff reversals when inverting the cumulative spectrum.
    idos(i) = max(idos(i - 1), min(moments(0), count))
  end do
  idos(half) = moments(0)
  status = 0

contains

  subroutine fft_forward(data, length)
    integer, intent(in) :: length
    complex(c_double_complex), intent(inout) :: data(0:length - 1)
    complex(c_double_complex) :: swap, rotation, factor
    real(c_double) :: phase
    integer :: index, reversed, bit, span, stride, offset, left, right

    reversed = 0
    do index = 1, length - 1
      bit = length / 2
      do while (iand(reversed, bit) /= 0)
        reversed = ieor(reversed, bit)
        bit = bit / 2
      end do
      reversed = ieor(reversed, bit)
      if (index >= reversed) cycle
      swap = data(index)
      data(index) = data(reversed)
      data(reversed) = swap
    end do

    span = 2
    do
      stride = span / 2
      phase = -2.0_c_double * pi / span
      rotation = cmplx(cos(phase), sin(phase), kind=c_double_complex)
      factor = cmplx(1.0_c_double, 0.0_c_double, kind=c_double_complex)
      do offset = 0, stride - 1
        do left = offset, length - 1, span
          right = left + stride
          swap = factor * data(right)
          data(right) = data(left) - swap
          data(left) = data(left) + swap
        end do
        factor = factor * rotation
      end do
      if (span == length) exit
      span = 2 * span
    end do
  end subroutine fft_forward
end subroutine kpm_build_idos_grid


function kpm_interpolate_idos(half, idos, center, half_width, energy) result(count)
  use, intrinsic :: iso_c_binding, only: c_double
  implicit none

  integer, intent(in) :: half
  real(c_double), intent(in) :: idos(0:half), center, half_width, energy
  real(c_double), parameter :: pi = acos(-1.0_c_double)
  real(c_double) :: count, x, position, fraction
  integer :: i

  if (energy <= center - half_width) then
    count = idos(0)
  else if (energy >= center + half_width) then
    count = idos(half)
  else
    x = min(1.0_c_double, max(-1.0_c_double, (energy - center) / half_width))
    position = half * (1.0_c_double - acos(x) / pi)
    i = max(0, min(half - 1, int(position)))
    fraction = min(1.0_c_double, max(0.0_c_double, position - i))
    count = idos(i) + fraction * (idos(i + 1) - idos(i))
  end if
end function kpm_interpolate_idos


function kpm_sample_idos(num_moments, moments, center, half_width, num_energies, &
    energies, idos) result(status) bind(C)
  use, intrinsic :: iso_c_binding, only: c_int, c_double
  implicit none

  integer(c_int) :: status
  integer(c_int), value :: num_moments, num_energies
  real(c_double), value :: center, half_width
  real(c_double), intent(in) :: moments(0:num_moments - 1), energies(num_energies)
  real(c_double), intent(out) :: idos(num_energies)

  integer, external :: kpm_idos_grid_half_size
  real(c_double), external :: kpm_interpolate_idos
  real(c_double), allocatable :: grid_idos(:)
  integer :: half, i, alloc_status

  status = 2
  half = kpm_idos_grid_half_size(num_moments)
  if (half == 0) return
  allocate(grid_idos(0:half), stat=alloc_status)
  if (alloc_status /= 0) return
  call kpm_build_idos_grid(num_moments, moments, half, grid_idos, status)
  if (status /= 0) return

  do i = 1, num_energies
    idos(i) = kpm_interpolate_idos(half, grid_idos, center, half_width, energies(i))
  end do
end function kpm_sample_idos


function kpm_spectral_quantiles(num_moments, moments, center, half_width, num_quantiles, &
    num_gaps, gap_energies, quantiles, masses) result(status) bind(C)
  use, intrinsic :: iso_c_binding, only: c_int, c_double
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  integer(c_int) :: status
  integer(c_int), value :: num_moments, num_quantiles, num_gaps
  real(c_double), value :: center, half_width
  real(c_double), intent(in) :: moments(0:num_moments - 1), gap_energies(num_gaps)
  real(c_double), intent(out) :: quantiles(num_quantiles, num_gaps + 1), masses(num_gaps + 1)

  real(c_double), parameter :: pi = acos(-1.0_c_double)
  integer, external :: kpm_idos_grid_half_size
  real(c_double), external :: kpm_interpolate_idos
  real(c_double), allocatable :: idos(:)
  real(c_double) :: step, fraction, target, lower_mass, upper_mass, angle
  integer :: half, j, q, interval, alloc_status

  status = 2
  half = kpm_idos_grid_half_size(num_moments)
  if (half == 0) return
  allocate(idos(0:half), stat=alloc_status)
  if (alloc_status /= 0) return
  call kpm_build_idos_grid(num_moments, moments, half, idos, status)
  if (status /= 0) return

  status = 3
  step = pi / half
  j = 1
  lower_mass = 0.0_c_double
  do interval = 1, num_gaps + 1
    upper_mass = moments(0)
    if (interval <= num_gaps) then
      upper_mass = kpm_interpolate_idos(half, idos, center, half_width, gap_energies(interval))
    end if
    masses(interval) = upper_mass - lower_mass
    if (masses(interval) <= 0.0_c_double) return
    do q = 1, num_quantiles
      target = lower_mass + masses(interval) * ((q - 0.5_c_double) / num_quantiles)
      do while (j < half)
        if (idos(j) >= target) exit
        j = j + 1
      end do
      fraction = 0.0_c_double
      if (idos(j) > idos(j - 1)) fraction = (target - idos(j - 1)) / (idos(j) - idos(j - 1))
      angle = (half - j + 1 - fraction) * step
      quantiles(q, interval) = center + half_width * cos(angle)
    end do
    lower_mass = upper_mass
  end do
  if (all(ieee_is_finite(quantiles))) status = 0
end function kpm_spectral_quantiles


subroutine kpm_add_tetrahedron_idos(knots, weight, num_energies, energies, idos) bind(C)
  use, intrinsic :: iso_c_binding, only: c_int, c_double
  implicit none

  integer(c_int), value :: num_energies
  real(c_double), value :: weight
  real(c_double), intent(in) :: knots(4), energies(num_energies)
  real(c_double), intent(inout) :: idos(num_energies)
  real(c_double) :: energy, left_fraction, cdf(4)
  integer :: i, order, j

  do i = 1, num_energies
    energy = energies(i)
    if (energy >= knots(4)) then
      idos(i:) = idos(i:) + weight
      exit
    end if
    if (energy < knots(1)) cycle

    ! Build the cumulative volume fraction for a linear energy on a
    ! simplex, starting with step functions at the four sorted knots.
    cdf = merge(1.0_c_double, 0.0_c_double, energy >= knots)
    do order = 1, 3
      do j = 1, 4 - order
        if (energy >= knots(j + order)) then
          cdf(j) = 1.0_c_double
        else if (energy <= knots(j)) then
          cdf(j) = 0.0_c_double
        else
          left_fraction = (energy - knots(j)) / (knots(j + order) - knots(j))
          cdf(j) = left_fraction * cdf(j) + (1.0_c_double - left_fraction) * cdf(j + 1)
        end if
      end do
    end do
    idos(i) = idos(i) + weight * cdf(1)
  end do
end subroutine kpm_add_tetrahedron_idos


subroutine kpm_flush_fortran_output() bind(C)
  use, intrinsic :: iso_fortran_env, only: output_unit
  implicit none
  integer :: status

  flush(output_unit, iostat=status)
end subroutine kpm_flush_fortran_output
