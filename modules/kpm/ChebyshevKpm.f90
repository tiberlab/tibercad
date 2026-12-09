! This file is part of TiberCAD and is licensed under GPL-3.0-or-later.

! Validate the module kernel image on the GPU selected by the shared runtime.
function kpm_check_cuda(error, error_size) result(status) bind(C)
  use, intrinsic :: iso_c_binding, only: c_char, c_int
  implicit none

  integer(c_int) :: status
  integer(c_int), value :: error_size
  character(kind=c_char), intent(inout) :: error(*)
#ifdef KPM_WITH_CUDA
  interface
    function kpm_cuda_device(error, error_size) result(status) bind(C)
      import c_char, c_int
      integer(c_int) :: status
      integer(c_int), value :: error_size
      character(kind=c_char), intent(inout) :: error(*)
    end function kpm_cuda_device
  end interface

  status = kpm_cuda_device(error, error_size)
#else
  status = 4
#endif
end function kpm_check_cuda


function kpm_compute_moments(n, nnz, row_ptr, column, values, &
    num_moments, num_probes, projections, seeds, bounds_seed, center, half_width, moments, &
    use_cuda, cpu_parallel, error, error_size, groups, group, phase, orbitals_per_atom, &
    trace_weight, lanczos_steps, color_period, color, block_size) result(status) bind(C)
  use, intrinsic :: iso_c_binding, only: c_char, c_int, c_int64_t, c_double, c_double_complex
#ifdef KPM_WITH_CUDA
  use, intrinsic :: iso_c_binding, only: c_ptr, c_loc, c_null_ptr
#endif
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
!$ use omp_lib, only: omp_get_max_threads
  implicit none

  integer(c_int) :: status
  integer(c_int), value :: n, nnz, num_moments, num_probes, use_cuda, error_size, groups, lanczos_steps
  integer(c_int), value :: projections, orbitals_per_atom, color_period, block_size, cpu_parallel
  integer(c_int), intent(in) :: group(*), color(*)
  complex(c_double_complex), intent(in) :: phase(n / orbitals_per_atom, projections)
  real(c_double), value :: trace_weight
  character(kind=c_char), intent(inout) :: error(*)
  integer(c_int), intent(inout) :: row_ptr(n + 1), column(nnz)
  complex(c_double_complex), intent(inout) :: values(nnz)
  integer(c_int64_t), intent(in) :: seeds(projections)
  integer(c_int64_t), value :: bounds_seed
  real(c_double), intent(out) :: center, half_width, moments(0:num_moments - 1, projections)

  ! Keep the probe lane contiguous for SIMD and cap the number of work vectors.
  integer, parameter :: max_block_width = 8, min_tile_rows = 512, max_tiles = 128
  integer, parameter :: min_entries_per_tile = 4096
  ! Match Kpm::CpuParallel at the C interface.
  integer(c_int), parameter :: cpu_parallel_auto = 0, cpu_parallel_block = 2
  integer(c_int64_t), parameter :: cpu_workspace_bytes = 256_c_int64_t * 1024 * 1024
  complex(c_double_complex), parameter :: phases(0:3) = [ &
      (1.0_c_double, 0.0_c_double), (0.0_c_double, 1.0_c_double), &
      (-1.0_c_double, 0.0_c_double), (0.0_c_double, -1.0_c_double)]
  integer :: i, j, entry, alloc_status, read_begin, read_end, write_entry, total_probes
  integer :: thread_limit, probe_workers, row_workers, block_width, tile_rows, num_tiles, work_tiles, workspace_lanes
  integer(c_int), allocatable, target :: mirror_rows(:), mirror_columns(:), mirror_entries(:)
  logical :: has_lower, has_upper, triangular
  real(c_double) :: lower, upper, span, padding, magnitude
  real(c_double) :: safe_center, safe_width, trial_center, trial_width
  real(c_double), allocatable :: diagonal(:), radius(:)
  integer(c_int64_t), allocatable :: rng_states(:), cycle_seeds(:)
#include "KpmTiming.fh"
#ifdef KPM_WITH_CUDA
  type(c_ptr) :: gpu_mirror_rows, gpu_mirror_columns, gpu_mirror_entries

  interface
    function kpm_cuda_moments(n, nnz, row_ptr, column, values, diagonal, &
        mirror_rows, mirror_columns, mirror_entries, num_moments, num_probes, projections, seeds, &
        moments, error, error_size, groups, group, phase, orbitals_per_atom, trace_weight, &
        color_period, color, block_size) result(status) bind(C)
      import c_int, c_double, c_double_complex, c_ptr, c_int64_t, c_char
      integer(c_int) :: status
      integer(c_int), value :: n, nnz, num_moments, num_probes, error_size, groups
      integer(c_int), value :: projections, orbitals_per_atom, color_period, block_size
      integer(c_int), intent(in) :: row_ptr(*), column(*), group(*), color(*)
      complex(c_double_complex), intent(in) :: values(*), phase(*)
      real(c_double), value :: trace_weight
      real(c_double), intent(in) :: diagonal(*)
      type(c_ptr), value :: mirror_rows, mirror_columns, mirror_entries
      integer(c_int64_t), intent(in) :: seeds(*)
      real(c_double), intent(out) :: moments(*)
      character(kind=c_char), intent(inout) :: error(*)
    end function kpm_cuda_moments
  end interface
#endif

  kpm_mark = kpm_wall_seconds()
  status = 1
  call kpm_profile_scalar(n, nnz, num_probes * projections, num_moments)
  total_probes = num_probes * projections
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
  deallocate(radius)
  if (.not. ieee_is_finite(lower) .or. .not. ieee_is_finite(upper)) return
  center = 0.5_c_double * lower + 0.5_c_double * upper
  span = 0.5_c_double * upper - 0.5_c_double * lower
  padding = max(0.01_c_double * span, &
      64.0_c_double * epsilon(center) * max(1.0_c_double, abs(lower), abs(upper)))
  if (span == 0.0_c_double) padding = max(padding, 1.0e-6_c_double)
  half_width = span + padding
  if (.not. ieee_is_finite(half_width) .or. .not. ieee_is_finite(abs(center) + half_width)) return

  ! Precompute the shifted diagonal to avoid subtracting the spectral
  ! centre in every multiply. Compact off-diagonals in the private CSR copy.
  diagonal = (diagonal - center) / half_width
  read_begin = 1
  write_entry = 1
  do i = 1, n
    read_end = row_ptr(i + 1)
    row_ptr(i) = write_entry
    do entry = read_begin, read_end - 1
      if (column(entry) == i) cycle
      column(write_entry) = column(entry)
      values(write_entry) = values(entry) / half_width
      write_entry = write_entry + 1
    end do
    read_begin = read_end
  end do
  row_ptr(n + 1) = write_entry

  call kpm_profile_add(kpm_t_prepare, kpm_wall_seconds() - kpm_mark)
  kpm_mark = kpm_wall_seconds()
  trial_width = 1.0_c_double
  if (lanczos_steps > 0) call lanczos_bounds(trial_center, trial_width)
  call kpm_profile_add(kpm_t_bounds, kpm_wall_seconds() - kpm_mark)
  if (trial_width >= 1.0_c_double .or. half_width * trial_width <= tiny(half_width)) then
    call run_expansion()
    return
  end if

  kpm_mark = kpm_wall_seconds()
  safe_center = center
  safe_width = half_width
  diagonal = (diagonal - trial_center) / trial_width
  values(1:write_entry - 1) = values(1:write_entry - 1) / trial_width
  center = safe_center + safe_width * trial_center
  half_width = safe_width * trial_width
  call kpm_profile_add(kpm_t_prepare, kpm_wall_seconds() - kpm_mark)
  call run_expansion()
  if (status == 0) then
    ! For a spectrum in [-1, 1], every trace moment has magnitude <= mu_0.
    if (all(abs(moments) <= 1.001_c_double * trace_weight)) return
  else if (status /= 3) then
    return
  end if

  ! Retry with the enclosing Gershgorin interval and the same probes.
  kpm_mark = kpm_wall_seconds()
  diagonal = diagonal * trial_width + trial_center
  values(1:write_entry - 1) = values(1:write_entry - 1) * trial_width
  center = safe_center
  half_width = safe_width
  call kpm_profile_add(kpm_t_prepare, kpm_wall_seconds() - kpm_mark)
  call run_expansion()

contains

  subroutine run_expansion()
    if (use_cuda /= 0) then
#ifdef KPM_WITH_CUDA
      kpm_mark = kpm_wall_seconds()
      gpu_mirror_rows = c_null_ptr
      gpu_mirror_columns = c_null_ptr
      gpu_mirror_entries = c_null_ptr
      if (triangular) then
        call index_mirror(alloc_status)
        if (alloc_status /= 0) then
          status = 2
          return
        end if
        gpu_mirror_rows = c_loc(mirror_rows(1))
        gpu_mirror_columns = c_loc(mirror_columns(1))
        gpu_mirror_entries = c_loc(mirror_entries(1))
      end if
      call kpm_profile_add(kpm_t_prepare, kpm_wall_seconds() - kpm_mark)
      status = kpm_cuda_moments(n, write_entry - 1, row_ptr, column, values, diagonal, &
          gpu_mirror_rows, gpu_mirror_columns, gpu_mirror_entries, num_moments, num_probes, projections, seeds, &
          moments, error, error_size, groups, group, phase, orbitals_per_atom, trace_weight, color_period, color, block_size)
      if (allocated(mirror_rows)) deallocate(mirror_rows, mirror_columns, mirror_entries)
      if (status == 0) then
        if (.not. all(ieee_is_finite(moments))) status = 3
      end if
#else
      status = 4
#endif
      return
    end if

    kpm_mark = kpm_wall_seconds()
    thread_limit = 1
!$ thread_limit = omp_get_max_threads()
    ! Reuse a bounded set of recurrence vectors even for many probes or threads.
    workspace_lanes = int(max(1_c_int64_t, cpu_workspace_bytes / (48_c_int64_t * n)))
    probe_workers = min(thread_limit, total_probes, workspace_lanes)
    tile_rows = max(min_tile_rows, 1 + (n - 1) / max_tiles)
    num_tiles = 1 + (n - 1) / tile_rows
    work_tiles = min(num_tiles, max(n, write_entry - 1) / min_entries_per_tile)
    row_workers = max(1, min(thread_limit, work_tiles))

    if (.not. allocated(rng_states)) then
      allocate(rng_states(projections), cycle_seeds(projections), stat=alloc_status)
      if (alloc_status /= 0) then
        status = 2
        return
      end if
    end if
    rng_states = seeds
    cycle_seeds = seeds
    moments = 0.0_c_double

    ! Folding groups probes by Hamiltonian. CPU scheduling is independent of that grouping.
    if (total_probes > 1 .and. workspace_lanes > 1 .and. &
        (cpu_parallel == cpu_parallel_block .or. &
         (cpu_parallel == cpu_parallel_auto .and. work_tiles > 1 .and. row_workers >= probe_workers))) then
      call compute_blocks(alloc_status)
      if (allocated(mirror_rows)) deallocate(mirror_rows)
      if (allocated(mirror_columns)) deallocate(mirror_columns)
      if (allocated(mirror_entries)) deallocate(mirror_entries)
      if (alloc_status /= 0) call compute_probes(alloc_status)
    else
      call compute_probes(alloc_status)
    end if
    if (alloc_status /= 0) then
      status = 2
      return
    end if

    moments = moments / real(num_probes, c_double)
    moments(0, :) = trace_weight
    status = 3
    if (all(ieee_is_finite(moments))) status = 0
    call kpm_profile_add(kpm_t_cpuexpansion, kpm_wall_seconds() - kpm_mark)
  end subroutine run_expansion

  subroutine prepare_batch(first_probe, width, probe_seeds)
    integer, intent(in) :: first_probe, width
    integer(c_int64_t), intent(out) :: probe_seeds(width)
    integer :: lane, probe, projection, orbital

    if (groups < 0) then
      probe_seeds = 0_c_int64_t
      return
    end if
    ! Interleave projections while retaining each k-point's original seed stream.
    do lane = 1, width
      probe = (first_probe - 1) + (lane - 1)
      projection = 1 + mod(probe, projections)
      if (mod(probe / projections, color_period) == 0) then
        cycle_seeds(projection) = rng_states(projection)
        do orbital = 1, merge(groups, n, groups > 0)
          rng_states(projection) = next_random_state(rng_states(projection))
        end do
      end if
      probe_seeds(lane) = cycle_seeds(projection)
    end do
  end subroutine prepare_batch

  subroutine accumulate_batch(first_probe, width, probe_moments)
    integer, intent(in) :: first_probe, width
    real(c_double), intent(in) :: probe_moments(0:num_moments - 1, width)
    integer :: lane, projection

    do lane = 1, width
      projection = 1 + mod((first_probe - 1) + (lane - 1), projections)
      moments(:, projection) = moments(:, projection) + probe_moments(:, lane)
    end do
  end subroutine accumulate_batch

  subroutine lanczos_bounds(shift, scale)
    real(c_double), intent(out) :: shift, scale
    complex(c_double_complex), allocatable, target :: work(:, :)
    complex(c_double_complex), pointer, contiguous :: prev(:), curr(:), next(:), spare(:)
    real(c_double), allocatable :: alpha(:), beta(:)
    real(c_double) :: lo, hi, old_lo, old_hi, margin, unused_norm, span
    integer :: m, step, row, allocation_status
    integer(c_int64_t) :: state

    shift = 0.0_c_double
    scale = 1.0_c_double
    m = min(n, lanczos_steps)
    if (m < 2) return
    allocate(work(n, 3), alpha(m), beta(0:m), stat=allocation_status)
    if (allocation_status /= 0) return
    prev => work(:, 1)
    curr => work(:, 2)
    next => work(:, 3)
    prev = 0.0_c_double
    ! Separate stream from the probes used to estimate the trace.
    state = not(bounds_seed)
    if (state == 0) state = 1
    do row = 1, n
      state = next_random_state(state)
      curr(row) = phases(ibits(state, 62, 2)) / sqrt(real(n, c_double))
    end do

    beta(0) = 0.0_c_double
    do step = 1, m
      call advance_probe(curr, prev, next, 1.0_c_double, -beta(step - 1), alpha(step), unused_norm)
      if (.not. ieee_is_finite(alpha(step))) return
      next = next - alpha(step) * curr
      beta(step) = norm2(real(next, c_double))
      beta(step) = hypot(beta(step), norm2(aimag(next)))
      if (.not. ieee_is_finite(beta(step))) return
      if (beta(step) <= 64.0_c_double * epsilon(scale) .or. step == m) exit
      next = next / beta(step)
      spare => prev
      prev => curr
      curr => next
      next => spare
    end do
    if (step < 2) return

    lo = tridiagonal_edge(alpha(1:step), beta(1:step - 1), 1)
    hi = tridiagonal_edge(alpha(1:step), beta(1:step - 1), step)
    old_lo = tridiagonal_edge(alpha(1:step - 1), beta(1:step - 2), 1)
    old_hi = tridiagonal_edge(alpha(1:step - 1), beta(1:step - 2), step - 1)
    span = 0.5_c_double * (hi - lo)
    margin = max(0.02_c_double * span, 4.0_c_double * max(old_lo - lo, hi - old_hi), 1.0e-8_c_double)
    ! Keep both edges inside the known interval, with the original padding.
    lo = max(-1.0_c_double, lo - margin)
    hi = min( 1.0_c_double, hi + margin)
    if (hi <= lo) return
    shift = 0.5_c_double * (hi + lo)
    scale = 0.5_c_double * (hi - lo)
  end subroutine lanczos_bounds

  ! Sturm bisection on the small real Lanczos tridiagonal.
  real(c_double) function tridiagonal_edge(alpha, beta, rank) result(edge)
    real(c_double), intent(in) :: alpha(:), beta(:)
    integer, intent(in) :: rank
    real(c_double), parameter :: pivot_min = sqrt(tiny(1.0_c_double))
    real(c_double) :: lo, hi, mid, pivot
    integer :: i, iter, count

    if (size(alpha) == 1) then
      edge = alpha(1)
      return
    end if
    lo = minval(alpha) - 2.0_c_double * maxval(abs(beta)) - epsilon(lo)
    hi = maxval(alpha) + 2.0_c_double * maxval(abs(beta)) + epsilon(hi)
    do iter = 1, 56
      mid = 0.5_c_double * (lo + hi)
      pivot = alpha(1) - mid
      if (abs(pivot) < pivot_min) pivot = -pivot_min
      count = merge(1, 0, pivot < 0.0_c_double)
      do i = 2, size(alpha)
        pivot = alpha(i) - mid - beta(i - 1)**2 / pivot
        if (abs(pivot) < pivot_min) pivot = -pivot_min
        if (pivot < 0.0_c_double) count = count + 1
      end do
      if (count < rank) then
        lo = mid
      else
        hi = mid
      end if
    end do
    edge = 0.5_c_double * (lo + hi)
  end function tridiagonal_edge


  pure function next_random_state(state) result(next_state)
    integer(c_int64_t), intent(in) :: state
    integer(c_int64_t) :: next_state

    next_state = ieor(state, ishft(state, 13))
    next_state = ieor(next_state, ishft(next_state, -7))
    next_state = ieor(next_state, ishft(next_state, 17))
  end function next_random_state

  subroutine compute_probes(allocation_status)
    integer, intent(out) :: allocation_status
    integer :: lane, first_probe, width
    complex(c_double_complex), allocatable :: work(:, :, :)
    real(c_double), allocatable :: probe_moments(:, :)
    integer(c_int64_t), allocatable :: probe_seeds(:)

    allocate(work(n, 3, probe_workers), probe_moments(0:num_moments - 1, probe_workers), &
        probe_seeds(probe_workers), stat=allocation_status)
    if (allocation_status /= 0) return

    first_probe = 1
    do
      width = min(probe_workers, total_probes - first_probe + 1)
      call prepare_batch(first_probe, width, probe_seeds(1:width))
!$omp parallel do default(none) shared(work, probe_seeds, probe_moments, first_probe, width) &
!$omp schedule(static) num_threads(width) if(width > 1)
      do lane = 1, width
        call compute_probe(first_probe + (lane - 1), probe_seeds(lane), work(:, :, lane), probe_moments(:, lane))
      end do
!$omp end parallel do
      call accumulate_batch(first_probe, width, probe_moments(:, 1:width))
      if (width == total_probes - first_probe + 1) exit
      first_probe = first_probe + width
    end do
  end subroutine compute_probes

  recursive subroutine compute_probe(probe, start_seed, vectors, result)
    integer, intent(in) :: probe
    integer(c_int64_t), intent(in) :: start_seed
    complex(c_double_complex), intent(inout), target :: vectors(n, 3)
    real(c_double), intent(out) :: result(0:num_moments - 1)
    complex(c_double_complex), pointer, contiguous :: previous(:), current(:), next(:), spare(:)
    integer(c_int64_t) :: state
    integer :: row, order, projection
    real(c_double) :: first_moment, inner_product, norm_squared

    previous => vectors(:, 1)
    current => vectors(:, 2)
    next => vectors(:, 3)
    state = start_seed
    if (groups < 0) then
      projection = 1 + mod(probe - 1, projections)
      row = group(projection) + (probe - 1) / projections
      previous = 0.0_c_double
      previous(row) = sqrt(trace_weight)
    else if (groups > 0) then
      ! Generate one random phase per Bloch orbital, then lift it to the supercell.
      do row = 1, groups
        state = next_random_state(state)
        current(row) = phases(ibits(state, 62, 2))
      end do
      projection = 1 + mod(probe - 1, projections)
      previous = 0.0_c_double
      do row = 1, n
        if (group(row) > 0) previous(row) = phase(1 + (row - 1) / orbitals_per_atom, projection) * current(group(row))
      end do
    else
      do row = 1, n
        state = next_random_state(state)
        previous(row) = phases(ibits(state, 62, 2))
      end do
    end if

    if (color_period > 1) then
      do row = 1, n
        if (poppar(iand(color(row), mod((probe - 1) / projections, color_period))) /= 0) previous(row) = -previous(row)
      end do
    end if

    call advance_probe(previous, previous, current, 1.0_c_double, 0.0_c_double, first_moment, norm_squared)
    result(0) = trace_weight
    result(1) = first_moment
    ! Chebyshev product identities give two trace moments per new vector.
    do order = 2, num_moments - 1, 2
      result(order) = 2.0_c_double * norm_squared - trace_weight
      if (order == num_moments - 1) exit
      call advance_probe(current, previous, next, 2.0_c_double, -1.0_c_double, inner_product, norm_squared)
      result(order + 1) = 2.0_c_double * inner_product - first_moment
      spare => previous
      previous => current
      current => next
      next => spare
    end do
  end subroutine compute_probe

  recursive subroutine advance_probe(input, previous, output, alpha, beta, inner_product, norm_squared)
    complex(c_double_complex), intent(in) :: input(n), previous(n)
    complex(c_double_complex), intent(out) :: output(n)
    real(c_double), intent(in) :: alpha, beta
    real(c_double), intent(out) :: inner_product, norm_squared
    complex(c_double_complex) :: sum_row, updated
    integer :: row, col, idx

    inner_product = 0.0_c_double
    norm_squared = 0.0_c_double
    if (triangular) then
      output = diagonal * input
      do row = 1, n
        sum_row = output(row)
        do idx = row_ptr(row), row_ptr(row + 1) - 1
          col = column(idx)
          sum_row = sum_row + values(idx) * input(col)
          output(col) = output(col) + conjg(values(idx)) * input(row)
        end do
        output(row) = sum_row
      end do
      do row = 1, n
        updated = alpha * output(row) + beta * previous(row)
        output(row) = updated
        inner_product = inner_product + real(conjg(input(row)) * updated, c_double)
        norm_squared = norm_squared + real(conjg(updated) * updated, c_double)
      end do
    else
      ! Merge SpMV, the recurrence, and both inner products in a row pass.
      do row = 1, n
        sum_row = diagonal(row) * input(row)
        do idx = row_ptr(row), row_ptr(row + 1) - 1
          sum_row = sum_row + values(idx) * input(column(idx))
        end do
        updated = alpha * sum_row + beta * previous(row)
        output(row) = updated
        inner_product = inner_product + real(conjg(input(row)) * updated, c_double)
        norm_squared = norm_squared + real(conjg(updated) * updated, c_double)
      end do
    end if
  end subroutine advance_probe

  subroutine compute_blocks(allocation_status)
    integer, intent(out) :: allocation_status
    integer :: block_workers, max_lanes, num_blocks, probes_per_block, extra_probes
    integer :: first_block, last_block, batch_start, batch_end, block, first_probe, last_probe, lane
    complex(c_double_complex), allocatable :: work(:, :, :, :)
    real(c_double), allocatable :: probe_moments(:, :)
    integer(c_int64_t), allocatable :: probe_seeds(:)

    if (triangular) then
      call index_mirror(allocation_status)
      if (allocation_status /= 0) return
    end if
    max_lanes = min(max_block_width, workspace_lanes)
    if (projections > 1 .and. row_workers < probe_workers) &
        max_lanes = min(max_lanes, max(2, 1 + (total_probes - 1) / thread_limit))
    num_blocks = 1 + (total_probes - 1) / max_lanes
    probes_per_block = total_probes / num_blocks
    extra_probes = mod(total_probes, num_blocks)
    block_width = 1 + (total_probes - 1) / num_blocks
    block_workers = 1
    if (projections > 1 .and. row_workers < probe_workers) &
        block_workers = min(thread_limit, num_blocks, workspace_lanes / block_width)
    allocate(work(block_width, n, 3, block_workers), &
        probe_moments(0:num_moments - 1, min(total_probes, block_width * block_workers)), &
        probe_seeds(min(total_probes, block_width * block_workers)), stat=allocation_status)
    if (allocation_status /= 0) return
    if (block_workers > 1) row_workers = 1

    first_block = 1
    do
      last_block = first_block + min(block_workers - 1, num_blocks - first_block)
      batch_start = (first_block - 1) * probes_per_block + min(first_block - 1, extra_probes)
      batch_end = last_block * probes_per_block + min(last_block, extra_probes)
      call prepare_batch(batch_start + 1, batch_end - batch_start, probe_seeds(1:batch_end - batch_start))
!$omp parallel do default(none) shared(first_block, last_block, probes_per_block, extra_probes, &
!$omp     batch_start, work, probe_moments, probe_seeds, block_workers) &
!$omp     private(first_probe, last_probe, lane) schedule(static) num_threads(block_workers) if(block_workers > 1)
      do block = first_block, last_block
        first_probe = (block - 1) * probes_per_block + min(block - 1, extra_probes) + 1
        last_probe = block * probes_per_block + min(block, extra_probes)
        lane = block - first_block + 1
        call compute_block(first_probe, last_probe - first_probe + 1, &
            probe_seeds(first_probe - batch_start:last_probe - batch_start), work(:, :, :, lane), &
            probe_moments(:, first_probe - batch_start:last_probe - batch_start))
      end do
!$omp end parallel do
      call accumulate_batch(batch_start + 1, batch_end - batch_start, probe_moments(:, 1:batch_end - batch_start))
      if (last_block == num_blocks) exit
      first_block = last_block + 1
    end do
  end subroutine compute_blocks

  ! Index the implicit Hermitian rows without copying complex values.
  subroutine index_mirror(allocation_status)
    integer, intent(out) :: allocation_status
    integer :: row, col, idx, slot, offdiagonal

    offdiagonal = row_ptr(n + 1) - 1
    allocate(mirror_rows(n + 1), mirror_columns(offdiagonal), mirror_entries(offdiagonal), stat=allocation_status)
    if (allocation_status /= 0) return

    mirror_rows = 0
    do idx = 1, offdiagonal
      col = column(idx)
      mirror_rows(col + 1) = mirror_rows(col + 1) + 1
    end do
    mirror_rows(1) = 1
    do row = 1, n
      mirror_rows(row + 1) = mirror_rows(row + 1) + mirror_rows(row)
    end do
    do row = 1, n
      do idx = row_ptr(row), row_ptr(row + 1) - 1
        col = column(idx)
        slot = mirror_rows(col)
        mirror_columns(slot) = row
        mirror_entries(slot) = idx
        mirror_rows(col) = slot + 1
      end do
    end do
    ! Insertion advanced each start offset to the end of its row.
    do row = n, 1, -1
      mirror_rows(row + 1) = mirror_rows(row)
    end do
    mirror_rows(1) = 1
  end subroutine index_mirror

  recursive subroutine compute_block(first_probe, width, start_seeds, vectors, result)
    integer, intent(in) :: first_probe, width
    integer(c_int64_t), intent(in) :: start_seeds(width)
    complex(c_double_complex), intent(inout) :: vectors(block_width, n, 3)
    real(c_double), intent(out) :: result(0:num_moments - 1, width)
    integer(c_int64_t) :: states(max_block_width)
    integer :: row, lane, step, tile, first_row, last_row, slot, previous, current, next, spare, atom
    integer :: projection(width)
    real(c_double) :: alpha, beta
    real(c_double) :: inner_product(width, num_tiles, 2), norm_squared(width, num_tiles, 2)

    states(1:width) = start_seeds
    if (groups < 0) then
      vectors(1:width, :, 1) = 0.0_c_double
      do lane = 1, width
        atom = (first_probe - 1) + (lane - 1)
        row = group(1 + mod(atom, projections)) + atom / projections
        vectors(lane, row, 1) = sqrt(trace_weight)
      end do
    else
      do row = 1, merge(groups, n, groups > 0)
        do lane = 1, width
          states(lane) = next_random_state(states(lane))
          vectors(lane, row, 1) = phases(ibits(states(lane), 62, 2))
        end do
      end do
      if (groups > 0) then
        vectors(1:width, 1:groups, 2) = vectors(1:width, 1:groups, 1)
        vectors(1:width, :, 1) = 0.0_c_double
        do lane = 1, width
          projection(lane) = 1 + mod((first_probe - 1) + (lane - 1), projections)
        end do
        do row = 1, n
          if (group(row) <= 0) cycle
          atom = 1 + (row - 1) / orbitals_per_atom
          do lane = 1, width
            vectors(lane, row, 1) = phase(atom, projection(lane)) * vectors(lane, group(row), 2)
          end do
        end do
      end if
    end if ! exact basis or stochastic initialization
    if (color_period > 1) then
      do row = 1, n
        do lane = 1, width
          if (poppar(iand(color(row), mod(((first_probe - 1) + (lane - 1)) / projections, color_period))) /= 0) &
              vectors(lane, row, 1) = -vectors(lane, row, 1)
        end do
      end do
    end if
    result(0, :) = trace_weight

    ! Use one team per block. Double-buffer the tile sums so the primary
    ! thread can reduce one order while its peers start the next multiply.
!$omp parallel default(none) shared(vectors, result, inner_product, norm_squared, &
!$omp     n, width, num_moments, num_tiles, tile_rows, row_workers, trace_weight) &
!$omp     private(step, tile, first_row, last_row, lane, slot, previous, current, next, spare, alpha, beta) &
!$omp     num_threads(row_workers) if(row_workers > 1)
    previous = 1
    current = 1
    next = 2
    slot = 1
    alpha = 1.0_c_double
    beta = 0.0_c_double
    do step = 1, num_moments / 2
!$omp do schedule(static)
      do tile = 1, num_tiles
        first_row = 1 + (tile - 1) * tile_rows
        last_row = first_row + min(tile_rows - 1, n - first_row)
        call advance_rows(width, first_row, last_row, vectors(:, :, current), vectors(:, :, previous), &
            vectors(:, :, next), alpha, beta, inner_product(:, tile, slot), norm_squared(:, tile, slot))
      end do
!$omp end do

      ! Chebyshev product identities give two trace moments per new block.
      ! The tile boundaries and the reduction order do not depend on the team.
!$omp master
      do lane = 1, width
        if (step == 1) then
          result(1, lane) = sum(inner_product(lane, :, slot))
        else
          result(2 * step - 1, lane) = 2.0_c_double * sum(inner_product(lane, :, slot)) - result(1, lane)
        end if
        if (step <= (num_moments - 1) / 2) &
            result(2 * step, lane) = 2.0_c_double * sum(norm_squared(lane, :, slot)) - trace_weight
      end do
!$omp end master

      spare = previous
      previous = current
      current = next
      next = spare
      ! The first multiply used the same buffer for input and previous.
      if (step == 1) next = 3
      slot = 3 - slot
      alpha = 2.0_c_double
      beta = -1.0_c_double
    end do
!$omp end parallel
  end subroutine compute_block

  recursive subroutine advance_rows(width, first_row, last_row, input, previous, output, &
      alpha, beta, inner_product, norm_squared)
    integer, intent(in) :: width, first_row, last_row
    complex(c_double_complex), intent(in) :: input(block_width, n), previous(block_width, n)
    complex(c_double_complex), intent(inout) :: output(block_width, n)
    real(c_double), intent(in) :: alpha, beta
    real(c_double), intent(out) :: inner_product(width), norm_squared(width)
    complex(c_double_complex) :: sum_row(max_block_width), value, updated
    integer :: row, col, idx, lane

    inner_product = 0.0_c_double
    norm_squared = 0.0_c_double
    do row = first_row, last_row
      sum_row(1:width) = diagonal(row) * input(1:width, row)
      do idx = row_ptr(row), row_ptr(row + 1) - 1
        col = column(idx)
        value = values(idx)
!$omp simd
        do lane = 1, width
          sum_row(lane) = sum_row(lane) + value * input(lane, col)
        end do
      end do
      if (triangular) then
        do idx = mirror_rows(row), mirror_rows(row + 1) - 1
          col = mirror_columns(idx)
          value = conjg(values(mirror_entries(idx)))
!$omp simd
          do lane = 1, width
            sum_row(lane) = sum_row(lane) + value * input(lane, col)
          end do
        end do
      end if

      ! Fuse the recurrence and both inner products while the updated row
      ! is in registers. Each lane reduces only its own random vector.
!$omp simd private(updated)
      do lane = 1, width
        updated = alpha * sum_row(lane) + beta * previous(lane, row)
        output(lane, row) = updated
        inner_product(lane) = inner_product(lane) + real(conjg(input(lane, row)) * updated, c_double)
        norm_squared(lane) = norm_squared(lane) + real(conjg(updated) * updated, c_double)
      end do
    end do
  end subroutine advance_rows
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
  real(c_double), allocatable :: coefficients(:), integrated_coefficients(:)
  integer :: order, i, alloc_status

  status = 2
  allocate(coefficients(1:num_moments - 1), integrated_coefficients(1:num_moments - 1), stat=alloc_status)
  if (alloc_status /= 0) return

  call kpm_jackson_coefficients(num_moments, moments, coefficients)
  do order = 1, num_moments - 1
    integrated_coefficients(order) = coefficients(order) / order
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
      term = integrated_coefficients(order) + 2.0_c_double * x * idos_next - idos_after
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
    num_gaps, gap_lower, gap_upper, quantiles, masses) result(status) bind(C)
  use, intrinsic :: iso_c_binding, only: c_int, c_double
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  integer(c_int) :: status
  integer(c_int), value :: num_moments, num_quantiles, num_gaps
  real(c_double), value :: center, half_width
  real(c_double), intent(in) :: moments(0:num_moments - 1), gap_lower(num_gaps), gap_upper(num_gaps)
  real(c_double), intent(out) :: quantiles(num_quantiles, num_gaps + 1), masses(num_gaps + 1)

  real(c_double), parameter :: pi = acos(-1.0_c_double)
  integer, external :: kpm_idos_grid_half_size
  real(c_double), external :: kpm_interpolate_idos
  real(c_double), allocatable :: idos(:)
  real(c_double) :: step, fraction, target, lower_mass, upper_mass, angle, split
  real(c_double) :: first_energy, last_energy, first_mass, last_mass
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
    ! Assign weight at the gap midpoint, but sample only outside resolved gaps.
    first_energy = center - half_width
    last_energy = center + half_width
    first_mass = 0.0_c_double
    last_mass = moments(0)
    upper_mass = moments(0)
    if (interval > 1) then
      first_energy = gap_upper(interval - 1)
      first_mass = kpm_interpolate_idos(half, idos, center, half_width, first_energy)
    end if
    if (interval <= num_gaps) then
      last_energy = gap_lower(interval)
      last_mass = kpm_interpolate_idos(half, idos, center, half_width, last_energy)
      split = 0.5_c_double * last_energy + 0.5_c_double * gap_upper(interval)
      upper_mass = kpm_interpolate_idos(half, idos, center, half_width, split)
    end if
    masses(interval) = upper_mass - lower_mass
    if (masses(interval) <= 0.0_c_double .or. last_mass <= first_mass) return
    do q = 1, num_quantiles
      target = first_mass + (last_mass - first_mass) * ((q - 0.5_c_double) / num_quantiles)
      do while (j < half)
        if (idos(j) >= target) exit
        j = j + 1
      end do
      fraction = 0.0_c_double
      if (idos(j) > idos(j - 1)) fraction = (target - idos(j - 1)) / (idos(j) - idos(j - 1))
      angle = (half - j + 1 - fraction) * step
      quantiles(q, interval) = max(first_energy, min(last_energy, center + half_width * cos(angle)))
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


function kpm_spectral_partition(num_moments, moments, center, half_width, num_quantiles, &
    num_gaps, gap_lower, gap_upper, edges) result(status) bind(C)
  use, intrinsic :: iso_c_binding, only: c_int, c_double
  implicit none
  integer(c_int) :: status
  integer(c_int), value :: num_moments, num_quantiles, num_gaps
  real(c_double), value :: center, half_width
  real(c_double), intent(in) :: moments(0:num_moments - 1), gap_lower(num_gaps), gap_upper(num_gaps)
  real(c_double), intent(out) :: edges(0:num_quantiles, num_gaps + 1)
  integer, external :: kpm_idos_grid_half_size
  real(c_double), external :: kpm_interpolate_idos
  real(c_double), allocatable :: idos(:)
  real(c_double) :: lo, hi, a, b, target, fraction, angle
  integer :: half, interval, q, j, allocation_status

  status = 2
  half = kpm_idos_grid_half_size(num_moments)
  if (half == 0) return
  allocate(idos(0:half), stat=allocation_status)
  if (allocation_status /= 0) return
  call kpm_build_idos_grid(num_moments, moments, half, idos, status)
  if (status /= 0) return
  do interval = 1, num_gaps + 1
    lo = center - half_width
    hi = center + half_width
    if (interval > 1) lo = gap_upper(interval - 1)
    if (interval <= num_gaps) hi = gap_lower(interval)
    a = kpm_interpolate_idos(half, idos, center, half_width, lo)
    b = kpm_interpolate_idos(half, idos, center, half_width, hi)
    edges(0, interval) = center - half_width
    edges(num_quantiles, interval) = center + half_width
    if (interval > 1) edges(0, interval) = &
        0.5_c_double * (gap_lower(interval - 1) + gap_upper(interval - 1))
    if (interval <= num_gaps) edges(num_quantiles, interval) = &
        0.5_c_double * (gap_lower(interval) + gap_upper(interval))
    j = 1
    do q = 1, num_quantiles - 1
      target = a + (b - a) * (real(q, c_double) / num_quantiles)
      do while (j < half)
        if (idos(j) >= target) exit
        j = j + 1
      end do
      fraction = 0.0_c_double
      if (idos(j) > idos(j - 1)) fraction = (target - idos(j - 1)) / (idos(j) - idos(j - 1))
      angle = (half - j + 1 - fraction) * (acos(-1.0_c_double) / half)
      edges(q, interval) = max(lo, min(hi, center + half_width * cos(angle)))
    end do
  end do
end function kpm_spectral_partition


subroutine kpm_add_projected_tetrahedron_idos(knots, weight, num_energies, energies, idos) bind(C)
  use, intrinsic :: iso_c_binding, only: c_int, c_double
  implicit none

  integer(c_int), value :: num_energies
  real(c_double), value :: weight
  real(c_double), intent(in) :: knots(5), energies(num_energies)
  real(c_double), intent(inout) :: idos(num_energies)
  real(c_double) :: energy, left_fraction, cdf(5)
  integer :: i, order, j

  do i = 1, num_energies
    energy = energies(i)
    if (energy >= knots(5)) then
      idos(i:) = idos(i:) + weight
      exit
    end if
    if (energy < knots(1)) cycle

    ! Build the cumulative volume fraction for a linear energy on a
    ! simplex, starting with step functions at the five sorted knots.
    cdf = merge(1.0_c_double, 0.0_c_double, energy >= knots)
    do order = 1, 4
      do j = 1, 5 - order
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
end subroutine kpm_add_projected_tetrahedron_idos
