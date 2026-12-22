! This file is part of the tiberCAD module kpm.
!
! tiberCAD modules are licensed under the GNU General Public License v3.
!
! tiberCAD is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published
! by the Free Software Foundation, either version 3 of the License,
! or (at your option) any later version.
!
! tiberCAD is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with tiberCAD. If not, see <https://www.gnu.org/licenses/>.

!> \file ChebyshevKpm.f90
!! \brief Prepared Hamiltonians and scalar Chebyshev moment recurrences.
!!
!! \note Internal to the kpm module; not part of the public tiberCAD API.

! One prepared operator is owned by a serial caller's explicit batch scope.
! MPI processes and CPU K workers own separate state. CPU queue workers use
! thread-local prepared/symbolic caches; CUDA K workers use exported snapshots.
! CSR work arrays stay with that caller and are compacted/scaled only once.
! No H or recurrence vectors are retained for the whole k grid.
module kpm_prepared_state
  use, intrinsic :: iso_c_binding, only: c_int, c_int64_t, c_double
  implicit none
  logical :: cached_valid = .false., cached_triangular = .false.
  integer :: cached_n = 0, cached_nnz = 0, cached_end = 0, cached_lanczos = 0
  integer(c_int64_t) :: cached_seed = 0
  real(c_double) :: cached_center, cached_width, cached_safe_center, cached_safe_width
  real(c_double) :: cached_trial_center, cached_trial_width
  real(c_double), allocatable :: cached_diagonal(:)
  integer(c_int), allocatable :: cached_rows(:), cached_columns(:), cached_entries(:)
  ! A separate, bounded symbolic cache survives numeric operator scopes.
  ! It contains no values, bounds, seeds or recurrence vectors.
  integer(c_int), allocatable :: pattern_rows(:), pattern_columns(:)
  integer(c_int), allocatable :: pattern_mr(:), pattern_mc(:), pattern_me(:)
! Each CPU K controller keeps its prepared state on one OS thread.
! Shared-pool row helpers touch only explicit C++ plans and vector slices.
! Keep both numeric AND symbolic state private, including allocation metadata.
!$omp threadprivate(cached_valid, cached_triangular, cached_n, cached_nnz, cached_end, &
!$omp& cached_lanczos, cached_seed, cached_center, cached_width, cached_safe_center, &
!$omp& cached_safe_width, cached_trial_center, cached_trial_width, cached_diagonal, &
!$omp& cached_rows, cached_columns, cached_entries, pattern_rows, pattern_columns, &
!$omp& pattern_mr, pattern_mc, pattern_me)
contains
  subroutine kpm_release_operator() bind(C)
#ifdef KPM_WITH_CUDA
    interface
      subroutine kpm_cuda_invalidate_operator() bind(C)
      end subroutine
    end interface
#endif
    cached_valid = .false.
    if (allocated(cached_diagonal)) deallocate(cached_diagonal)
    if (allocated(cached_rows)) deallocate(cached_rows)
    if (allocated(cached_columns)) deallocate(cached_columns)
    if (allocated(cached_entries)) deallocate(cached_entries)
#ifdef KPM_WITH_CUDA
    call kpm_cuda_invalidate_operator()
#endif
  end subroutine kpm_release_operator
  subroutine kpm_release_thread_state() bind(C)
    ! Explicitly free allocatable thread-local caches before a queue worker exits.
    call kpm_release_operator()
    if (allocated(pattern_rows)) deallocate(pattern_rows)
    if (allocated(pattern_columns)) deallocate(pattern_columns)
    if (allocated(pattern_mr)) deallocate(pattern_mr)
    if (allocated(pattern_mc)) deallocate(pattern_mc)
    if (allocated(pattern_me)) deallocate(pattern_me)
  end subroutine kpm_release_thread_state
end module kpm_prepared_state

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


recursive function kpm_compute_moments(n, nnz, row_ptr, column, values, &
    num_moments, num_probes, projections, seeds, bounds_seed, center, half_width, moments, &
    use_cuda, cpu_parallel, error, error_size, groups, group, phase, orbitals_per_atom, &
    trace_weight, lanczos_steps, color_period, color, block_size, prepared, gpu_devices, &
    fixed_center, fixed_width) result(status) bind(C)
  use, intrinsic :: iso_c_binding, only: c_char, c_int, c_int64_t, c_double, c_double_complex, c_sizeof
  use, intrinsic :: iso_c_binding, only: c_ptr, c_loc, c_null_ptr, c_associated
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use kpm_prepared_state
!$ use omp_lib, only: omp_get_max_threads, omp_get_num_threads
  implicit none

  integer(c_int) :: status
  integer(c_int), value :: n, nnz, num_moments, num_probes, use_cuda, error_size, groups, lanczos_steps
  ! prepared: 0 = transient, 1 = first batch, 2 = same compacted CSR,
  ! 3 = bounds only, 4 = export an independent CUDA snapshot (serial caller).
  ! fixed_width > 0: a shared MPI interval; never change it on one rank alone.
  integer(c_int), value :: projections, orbitals_per_atom, color_period, block_size, cpu_parallel, prepared, gpu_devices
  integer(c_int), intent(in) :: group(*), color(*)
  complex(c_double_complex), intent(in) :: phase(n / orbitals_per_atom, projections)
  real(c_double), value :: trace_weight, fixed_center, fixed_width
  character(kind=c_char), intent(inout) :: error(*)
  integer(c_int), intent(inout) :: row_ptr(n + 1), column(nnz)
  complex(c_double_complex), intent(inout) :: values(nnz)
  integer(c_int64_t), intent(in) :: seeds(projections)
  integer(c_int64_t), value :: bounds_seed
  real(c_double), intent(out) :: center, half_width, moments(0:num_moments - 1, projections)

  ! Keep the probe lane contiguous for SIMD and cap the number of work vectors.
  integer, parameter :: max_block_width = 16, min_tile_rows = 512, max_tiles = 128
  integer, parameter :: min_entries_per_tile = 4096
  ! Match Kpm::CpuParallel at the C interface.
  integer(c_int), parameter :: cpu_parallel_auto = 0, cpu_parallel_probe = 1, cpu_parallel_block = 2
  integer(c_int64_t), parameter :: cpu_workspace_bytes = 256_c_int64_t * 1024 * 1024
  complex(c_double_complex), parameter :: phases(0:3) = [ &
      (1.0_c_double, 0.0_c_double), (0.0_c_double, 1.0_c_double), &
      (-1.0_c_double, 0.0_c_double), (0.0_c_double, -1.0_c_double)]
  integer(c_int64_t) :: effective_cpu_workspace
  integer :: i, j, entry, alloc_status, read_begin, read_end, write_entry, total_probes
  integer :: pool_threads, thread_limit, probe_workers, row_workers, block_width
  integer :: tile_rows, num_tiles, work_tiles, workspace_lanes
  integer(c_int), allocatable, target :: mirror_rows(:), mirror_columns(:), mirror_entries(:)
  integer, allocatable :: tile_begin(:), tile_end(:)
  logical :: has_lower, has_upper, triangular, reuse_gpu, soa_done
  real(c_double) :: lower, upper, span, padding, magnitude
  real(c_double) :: safe_center, safe_width, trial_center, trial_width
  real(c_double), allocatable :: diagonal(:), radius(:)
  integer(c_int64_t), allocatable :: rng_states(:), cycle_seeds(:)
#include "KpmTiming.fh"
  interface
    function kpm_cpu_pool_threads() result(threads) bind(C)
      import c_int
      integer(c_int) :: threads
    end function
    function kpm_cpu_workspace_budget() result(bytes) bind(C)
      import c_int64_t
      integer(c_int64_t) :: bytes
    end function
  end interface
#ifdef KPM_WITH_CUDA
  type(c_ptr) :: gpu_mirror_rows, gpu_mirror_columns, gpu_mirror_entries

  interface
    function kpm_cuda_capture_operator(n, nnz, rows, cols, vals, diag, mr, mc, me, &
        center, width, safe_center, safe_width) result(code) bind(C)
      import c_int, c_double, c_double_complex, c_ptr
      integer(c_int) :: code
      integer(c_int), value :: n, nnz
      integer(c_int), intent(in) :: rows(*), cols(*)
      complex(c_double_complex), intent(in) :: vals(*)
      real(c_double), intent(in) :: diag(*)
      type(c_ptr), value :: mr, mc, me
      real(c_double), value :: center, width, safe_center, safe_width
    end function
    function kpm_cuda_moments(n, nnz, row_ptr, column, values, diagonal, &
        mirror_rows, mirror_columns, mirror_entries, num_moments, num_probes, projections, seeds, &
        moments, error, error_size, groups, group, phase, orbitals_per_atom, trace_weight, &
        color_period, color, block_size, reuse_operator, device_count) result(status) bind(C)
      import c_int, c_double, c_double_complex, c_ptr, c_int64_t, c_char
      integer(c_int) :: status
      integer(c_int), value :: n, nnz, num_moments, num_probes, error_size, groups
      integer(c_int), value :: projections, orbitals_per_atom, color_period, block_size, reuse_operator, device_count
      integer(c_int), intent(in) :: row_ptr(*), column(*), group(*), color(*)
      complex(c_double_complex), intent(in) :: values(*), phase(*)
      real(c_double), value :: trace_weight
      real(c_double), intent(in) :: diagonal(*)
      type(c_ptr), value :: mirror_rows, mirror_columns, mirror_entries
      integer(c_int64_t), intent(in) :: seeds(*)
      real(c_double), intent(out) :: moments(*)
      character(kind=c_char), intent(inout) :: error(*)
    end function kpm_cuda_moments
    function kpm_cuda_lanczos_bounds(n, nnz, row_ptr, column, values, diagonal, mr, mc, me, &
        initial, steps, alpha, beta, used, error, error_size) result(result) bind(C)
      import c_int, c_double, c_double_complex, c_ptr, c_char
      integer(c_int) :: result
      integer(c_int), value :: n, nnz, steps, error_size
      integer(c_int), intent(in) :: row_ptr(*), column(*)
      complex(c_double_complex), intent(in) :: values(*), initial(*)
      real(c_double), intent(in) :: diagonal(*)
      type(c_ptr), value :: mr, mc, me
      real(c_double), intent(out) :: alpha(*), beta(*)
      integer(c_int), intent(out) :: used
      character(kind=c_char), intent(inout) :: error(*)
    end function
  end interface
#endif

  kpm_mark = kpm_wall_seconds()
  status = 1
  if (prepared /= 3 .and. prepared /= 4) call kpm_profile_scalar(n, nnz, num_probes * projections, num_moments)
  total_probes = num_probes * projections
  reuse_gpu = .false.
  if (prepared == 2) then
    ! Reuse is explicit, never inferred from dimension or a k-dependent pattern.
    if (.not. cached_valid) return
    if (cached_n /= n .or. cached_nnz /= nnz .or. cached_seed /= bounds_seed .or. &
        cached_lanczos /= lanczos_steps .or. row_ptr(n + 1) /= cached_end) return
    center = cached_center
    half_width = cached_width
    safe_center = cached_safe_center
    safe_width = cached_safe_width
    trial_center = cached_trial_center
    trial_width = cached_trial_width
    write_entry = cached_end
    triangular = cached_triangular
    call move_alloc(cached_diagonal, diagonal)
    call move_alloc(cached_rows, mirror_rows)
    call move_alloc(cached_columns, mirror_columns)
    call move_alloc(cached_entries, mirror_entries)
    cached_valid = .false.
    reuse_gpu = .true.
    call kpm_profile_operator_reuse()
    call kpm_profile_add(kpm_t_prepare, kpm_wall_seconds() - kpm_mark)
    call run_expansion()
    if (status == 0) then
      if ((fixed_width <= 0.0_c_double .and. trial_width >= 1.0_c_double) .or. &
          all(abs(moments) <= 1.001_c_double * trace_weight)) then
        call save_operator()
        return
      end if
    else if (status /= 3) then
      return
    end if
    if (fixed_width > 0.0_c_double) then
      status = 3
      return
    end if
    ! Another local basis can expose an outlier missed by the first batch.
    ! Restore the enclosing scale and invalidate the GPU operator on retry.
    go to 200
  end if
  call kpm_release_operator()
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

  if (fixed_width > 0.0_c_double) then
    center = fixed_center
    half_width = fixed_width
    if (.not. ieee_is_finite(center) .or. .not. ieee_is_finite(half_width)) return
  end if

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
  trial_center = 0.0_c_double
  trial_width = 1.0_c_double
  safe_center = center
  safe_width = half_width
  if (lanczos_steps > 0 .and. fixed_width <= 0.0_c_double) call lanczos_bounds(trial_center, trial_width)
  if (status == 4) return
  call kpm_profile_add(kpm_t_bounds, kpm_wall_seconds() - kpm_mark)
  if (trial_width >= 1.0_c_double .or. half_width * trial_width <= tiny(half_width)) then
    trial_center = 0.0_c_double
    trial_width = 1.0_c_double
    if (prepared == 3) then
      status = 0
      return
    end if
    if (prepared == 4) then
      call export_operator()
      return
    end if
    call run_expansion()
    if (fixed_width > 0.0_c_double .and. status == 0) then
      if (any(abs(moments) > 1.001_c_double * trace_weight)) status = 3
    end if
    call save_operator()
    return
  end if

  kpm_mark = kpm_wall_seconds()
  safe_center = center
  safe_width = half_width
  reuse_gpu = .false.
  diagonal = (diagonal - trial_center) / trial_width
  values(1:write_entry - 1) = values(1:write_entry - 1) / trial_width
  center = safe_center + safe_width * trial_center
  half_width = safe_width * trial_width
  call kpm_profile_add(kpm_t_prepare, kpm_wall_seconds() - kpm_mark)
  if (prepared == 3) then
    status = 0
    return
  end if
  if (prepared == 4) then
    call export_operator()
    return
  end if
  call run_expansion()
  if (status == 0) then
    ! For a spectrum in [-1, 1], every trace moment has magnitude <= mu_0.
    if (all(abs(moments) <= 1.001_c_double * trace_weight)) then
      call save_operator()
      return
    end if
  else if (status /= 3) then
    return
  end if

  ! Retry with the enclosing Gershgorin interval and the same probes.
200 continue
  reuse_gpu = .false.
  kpm_mark = kpm_wall_seconds()
  diagonal = diagonal * trial_width + trial_center
  values(1:write_entry - 1) = values(1:write_entry - 1) * trial_width
  center = safe_center
  half_width = safe_width
  trial_center = 0.0_c_double
  trial_width = 1.0_c_double
  call kpm_profile_add(kpm_t_prepare, kpm_wall_seconds() - kpm_mark)
  call run_expansion()
  call save_operator()

contains

  recursive subroutine export_operator()
#ifdef KPM_WITH_CUDA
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
    status = kpm_cuda_capture_operator(n, write_entry - 1, row_ptr, column, values, diagonal, &
        gpu_mirror_rows, gpu_mirror_columns, gpu_mirror_entries, center, half_width, safe_center, safe_width)
#else
    status = 4
#endif
  end subroutine

  recursive subroutine save_operator()
    if (prepared == 0 .or. status /= 0) return
    cached_n = n
    cached_nnz = nnz
    cached_seed = bounds_seed
    cached_lanczos = lanczos_steps
    cached_center = center
    cached_width = half_width
    cached_safe_center = safe_center
    cached_safe_width = safe_width
    cached_trial_center = trial_center
    cached_trial_width = trial_width
    cached_end = write_entry
    cached_triangular = triangular
    call move_alloc(diagonal, cached_diagonal)
    call move_alloc(mirror_rows, cached_rows)
    call move_alloc(mirror_columns, cached_columns)
    call move_alloc(mirror_entries, cached_entries)
    cached_valid = .true.
  end subroutine save_operator

  recursive subroutine run_expansion()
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
          moments, error, error_size, groups, group, phase, orbitals_per_atom, trace_weight, &
          color_period, color, block_size, merge(1_c_int, 0_c_int, reuse_gpu), gpu_devices)
      if (status == 0) then
        if (.not. all(ieee_is_finite(moments))) status = 3
      end if
#else
      status = 4
#endif
      return
    end if

    kpm_mark = kpm_wall_seconds()
    pool_threads = kpm_cpu_pool_threads()
    thread_limit = 1
!$ thread_limit = omp_get_max_threads()
    ! Reuse a bounded set of recurrence vectors even for many probes or threads.
    effective_cpu_workspace = min(cpu_workspace_bytes, kpm_cpu_workspace_budget())
    workspace_lanes = int(max(1_c_int64_t, effective_cpu_workspace / (48_c_int64_t * n)))
    probe_workers = min(thread_limit, total_probes, workspace_lanes)
    tile_rows = max(min_tile_rows, 1 + (n - 1) / max_tiles)
    num_tiles = 1 + (n - 1) / tile_rows
    ! Pool tasks target sparse work, with no fixed thread-count/tile-count cap.
    ! Keep enough work per claim to amortize scheduling; probe pairs are a
    ! second independent task dimension. Balance uses the implicit neighbors.
    if (pool_threads > 0) num_tiles = int(min(int(n,c_int64_t), max(1_c_int64_t, &
        (int(n,c_int64_t) + 2_c_int64_t*(write_entry-1) + 16383_c_int64_t) / 16384_c_int64_t)))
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

    ! Explicit probe scheduling retains the reference path. Pool jobs also
    ! use SoA for small matrices/probe counts/orders to expose ready row work.
    soa_done = .false.
    if (cpu_parallel /= cpu_parallel_probe .and. (n >= 16384 .or. pool_threads > 0) .and. &
        (total_probes >= 4 .or. pool_threads > 0) .and. (num_moments >= 128 .or. pool_threads > 0)) then
      call compute_soa(alloc_status)
      soa_done = alloc_status == 0
    end if
    if (.not. soa_done) then
      ! Folding groups probes by Hamiltonian. CPU scheduling is independent of that grouping.
      ! A single probe/lane can still use the row team. The workspace cap limits
      ! concurrent probe vectors, not parallelism over rows of a large H.
      if (((total_probes > 1 .and. workspace_lanes > 1) .or. row_workers > 1) .and. &
          (cpu_parallel == cpu_parallel_block .or. &
           (cpu_parallel == cpu_parallel_auto .and. work_tiles > 1 .and. row_workers >= probe_workers))) then
        call compute_blocks(alloc_status)
        if (alloc_status /= 0) then
          ! Release the block-only index before the low-memory fallback.
          if (allocated(mirror_rows)) deallocate(mirror_rows)
          if (allocated(mirror_columns)) deallocate(mirror_columns)
          if (allocated(mirror_entries)) deallocate(mirror_entries)
          call compute_probes(alloc_status)
        end if
      else
        call compute_probes(alloc_status)
      end if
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

  recursive subroutine prepare_batch(first_probe, width, probe_seeds)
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

  recursive subroutine accumulate_batch(first_probe, width, probe_moments)
    integer, intent(in) :: first_probe, width
    real(c_double), intent(in) :: probe_moments(0:num_moments - 1, width)
    integer :: lane, projection

    do lane = 1, width
      projection = 1 + mod((first_probe - 1) + (lane - 1), projections)
      moments(:, projection) = moments(:, projection) + probe_moments(:, lane)
    end do
  end subroutine accumulate_batch

  recursive subroutine lanczos_bounds(shift, scale)
    real(c_double), intent(out) :: shift, scale
    complex(c_double_complex), allocatable, target :: work(:, :)
    complex(c_double_complex), pointer, contiguous :: prev(:), curr(:), next(:), spare(:)
    real(c_double), allocatable :: alpha(:), beta(:)
    real(c_double) :: lo, hi, old_lo, old_hi, margin, unused_norm, span
    integer :: m, step, row, allocation_status, bounds_workers, idx, col
    logical :: parallel_bounds, gpu_done
    real(c_double) :: squared_norm
    complex(c_double_complex) :: sum_row
    integer(c_int) :: gpu_status, used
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

    bounds_workers = 1
!$  bounds_workers = omp_get_max_threads()
    parallel_bounds = bounds_workers > 1 .and. n >= 8192 .and. write_entry > 65536
    if (triangular .and. (parallel_bounds .or. (use_cuda /= 0 .and. n >= 16384))) then
      call index_mirror(allocation_status)
      if (allocation_status /= 0) parallel_bounds = .false.
    end if
    gpu_done = .false.
    beta(0) = 0.0_c_double
#ifdef KPM_WITH_CUDA
    if (use_cuda /= 0 .and. n >= 16384 .and. (.not. triangular .or. allocated(mirror_rows))) then
      gpu_mirror_rows = c_null_ptr
      gpu_mirror_columns = c_null_ptr
      gpu_mirror_entries = c_null_ptr
      if (triangular) then
        gpu_mirror_rows = c_loc(mirror_rows(1))
        gpu_mirror_columns = c_loc(mirror_columns(1))
        gpu_mirror_entries = c_loc(mirror_entries(1))
      end if
      gpu_status = kpm_cuda_lanczos_bounds(n, write_entry - 1, row_ptr, column, values, diagonal, &
          gpu_mirror_rows, gpu_mirror_columns, gpu_mirror_entries, curr, m, alpha, beta(1:), used, error, error_size)
      if (gpu_status == 4) then
        status = 4
        return
      end if
      gpu_done = gpu_status == 0
      if (gpu_done) then
        step = used
        reuse_gpu = .true.
      else
        call kpm_profile_bounds(-1_c_int)
        error(1) = char(0, kind=c_char)
      end if
    end if
#endif
    if (.not. gpu_done) then
      call kpm_profile_bounds(0_c_int)
      do step = 1, m
        if (parallel_bounds) then
          unused_norm = 0.0_c_double
!$omp parallel do default(none) shared(curr,prev,next,n,diagonal,values,row_ptr,column, &
!$omp     triangular,mirror_rows,mirror_columns,mirror_entries,beta,step,bounds_workers) &
!$omp     private(row,idx,col,sum_row) reduction(+:unused_norm) num_threads(bounds_workers) schedule(static)
          do row = 1, n
            sum_row = diagonal(row) * curr(row) - beta(step - 1) * prev(row)
            do idx = row_ptr(row), row_ptr(row + 1) - 1
              sum_row = sum_row + values(idx) * curr(column(idx))
            end do
            if (triangular) then
              do idx = mirror_rows(row), mirror_rows(row + 1) - 1
                col = mirror_columns(idx)
                sum_row = sum_row + conjg(values(mirror_entries(idx))) * curr(col)
              end do
            end if
            next(row) = sum_row
            unused_norm = unused_norm + real(conjg(curr(row)) * sum_row, c_double)
          end do
!$omp end parallel do
          alpha(step) = unused_norm
          squared_norm = 0.0_c_double
!$omp parallel do default(none) shared(next,curr,n,alpha,step,bounds_workers) &
!$omp     private(row) reduction(+:squared_norm) num_threads(bounds_workers) schedule(static)
          do row = 1, n
            next(row) = next(row) - alpha(step) * curr(row)
            squared_norm = squared_norm + real(conjg(next(row)) * next(row), c_double)
          end do
!$omp end parallel do
          beta(step) = sqrt(max(0.0_c_double, squared_norm))
        else
          call advance_probe(curr, prev, next, 1.0_c_double, -beta(step - 1), alpha(step), unused_norm)
          next = next - alpha(step) * curr
          beta(step) = hypot(norm2(real(next, c_double)), norm2(aimag(next)))
        end if
        if (.not. ieee_is_finite(alpha(step)) .or. .not. ieee_is_finite(beta(step))) return
        if (beta(step) <= 64.0_c_double * epsilon(scale) .or. step == m) exit
        next = next / beta(step)
        spare => prev
        prev => curr
        curr => next
        next => spare
      end do
    end if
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
  recursive real(c_double) function tridiagonal_edge(alpha, beta, rank) result(edge)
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

  recursive subroutine compute_probes(allocation_status)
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

  recursive subroutine compute_blocks(allocation_status)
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
    call balance_row_tiles(allocation_status)
    if (allocation_status /= 0) return
    max_lanes = min(merge(max_block_width, 8, n >= 32768 .and. total_probes >= 16), workspace_lanes)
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


  ! One row team advances every resident probe tile at the same polynomial
  ! order. Real/imaginary planes and fixed 4/8-lane kernels avoid complex
  ! shuffles and runtime-width loops in the sparse inner product.
  recursive subroutine compute_soa(allocation_status)
    integer, intent(out) :: allocation_status
    integer :: lanes, max_blocks, blocks, capacity, width, first_probe, requested_width
    integer :: tile, block, step, current, previous, spare, slot, lane, probe, active, actual_workers, trial
    integer :: layout_reason, guard_status, mode, chosen_mode
    logical :: packed_mode, classified_mode, wide_mode
    integer :: mode_groups
    real(c_double) :: mode_time(15), mode_error(15)
    integer(c_int64_t) :: lane_bytes, reserved
    real(c_double) :: alpha, beta, packed_seconds, compute_start, pack_start, trial_start
    real(c_double) :: stage_start,init_seconds,tune_seconds,reduce_seconds,collect_seconds
    real(c_double) :: layout_error
    real(c_double), allocatable, target :: work(:, :, :, :, :), probe_moments(:, :)
    real(c_double), allocatable, target :: inner(:, :, :, :), squared(:, :, :, :)
    integer(c_int64_t), allocatable :: probe_seeds(:)
    integer(c_int), allocatable :: probe_owners(:)
    integer(c_int), allocatable, target :: packed_rows(:), packed_columns(:)
    real(c_double), allocatable, target :: packed_real(:), packed_imag(:)
    type(c_ptr) :: mr, mc, me, pr, pc, hr, hi, direct_plan, packed_plan, classified_plan, active_plan
    interface
      function kpm_cpu_plan_create(n,lanes,rows,cols,vals,diag,mr,mc,me,pr,pc,hr,hi) result(plan) bind(C)
        import c_int,c_double,c_double_complex,c_ptr
        integer(c_int),value :: n,lanes
        integer(c_int),intent(in) :: rows(*),cols(*)
        complex(c_double_complex),intent(in) :: vals(*)
        real(c_double),intent(in) :: diag(n)
        type(c_ptr),value :: mr,mc,me,pr,pc,hr,hi
        type(c_ptr) :: plan
      end function
      subroutine kpm_cpu_pool_zero(n,lanes,tiles,first,last,blocks,vectors) bind(C)
        import c_ptr,c_int
        integer(c_int),value :: n,lanes,tiles,blocks
        integer(c_int),intent(in) :: first(*),last(*)
        type(c_ptr),value :: vectors
      end subroutine
      subroutine kpm_cpu_pool_rows(plan,tiles,first,last,blocks,input,previous,alpha,beta,inner,squared) bind(C)
        import c_ptr,c_int,c_double
        type(c_ptr),value :: plan,input,previous,inner,squared
        integer(c_int),value :: tiles,blocks
        integer(c_int),intent(in) :: first(*),last(*)
        real(c_double),value :: alpha,beta
      end subroutine
      function kpm_cpu_plan_classified(plan,reserved) result(classified) bind(C)
        import c_ptr,c_int64_t
        type(c_ptr),value :: plan
        integer(c_int64_t),value :: reserved
        type(c_ptr) :: classified
      end function
      function kpm_cpu_unique_probes(n,lanes,width,orders,vectors,owners) result(unique) bind(C)
        import c_ptr,c_int
        integer(c_int),value :: n,lanes,width,orders
        type(c_ptr),value :: vectors
        integer(c_int),intent(out) :: owners(*)
        integer(c_int) :: unique
      end function
      subroutine kpm_cpu_expand_probes(orders,width,owners,moments) bind(C)
        import c_int,c_double
        integer(c_int),value :: orders,width
        integer(c_int),intent(in) :: owners(*)
        real(c_double),intent(inout) :: moments(*)
      end subroutine
      subroutine kpm_cpu_plan_width(plan,width) bind(C)
        import c_ptr,c_int
        type(c_ptr),value :: plan
        integer(c_int),value :: width
      end subroutine
      subroutine kpm_cpu_plan_optimize(plan,tiles,first,last,blocks,allocated,orders,reserved, &
          input,previous,inner,squared) bind(C)
        import c_ptr,c_int,c_int64_t
        type(c_ptr),value :: plan,input,previous,inner,squared
        integer(c_int),value :: tiles,blocks,allocated,orders
        integer(c_int),intent(in) :: first(*),last(*)
        integer(c_int64_t),value :: reserved
      end subroutine
      subroutine kpm_cpu_plan_destroy(plan) bind(C)
        import c_ptr
        type(c_ptr),value :: plan
      end subroutine
      subroutine kpm_cpu_plan_rows(plan,first,last,blocks,stride,input,previous,alpha,beta,inner,squared) bind(C)
        import c_ptr,c_int,c_double
        type(c_ptr),value :: plan,input,previous,inner,squared
        integer(c_int),value :: first,last,blocks,stride
        real(c_double),value :: alpha,beta
      end subroutine
      function kpm_cpu_plan_validate(plan,blocks,input,previous) result(ok) bind(C)
        import c_ptr,c_int
        type(c_ptr),value :: plan,input,previous
        integer(c_int),value :: blocks
        integer(c_int) :: ok
      end function
      function kpm_cpu_plan_wide_available(plan) result(available) bind(C)
        import c_ptr,c_int
        type(c_ptr),value :: plan
        integer(c_int) :: available
      end function
      subroutine kpm_cpu_plan_isa(plan,wide) bind(C)
        import c_ptr,c_int
        type(c_ptr),value :: plan
        integer(c_int),value :: wide
      end subroutine
      function kpm_cpu_pool_last_work() result(seconds) bind(C)
        import c_double
        real(c_double) :: seconds
      end function
      subroutine kpm_cpu_plan_groups(plan,groups) bind(C)
        import c_ptr,c_int
        type(c_ptr),value :: plan
        integer(c_int),value :: groups
      end subroutine
      subroutine kpm_cpu_plan_pair(plan,enabled) bind(C)
        import c_ptr,c_int
        type(c_ptr),value :: plan
        integer(c_int),value :: enabled
      end subroutine
      function kpm_cpu_plan_flags(plan) result(flags) bind(C)
        import c_ptr,c_int
        type(c_ptr),value :: plan
        integer(c_int) :: flags
      end function
      subroutine kpm_profile_cpu_layout(reason,flags) bind(C)
        import c_int
        integer(c_int),value :: reason,flags
      end subroutine
      subroutine kpm_profile_cpu_stages(initialize,tuning,reduce,collect) bind(C)
        import c_double
        real(c_double),value :: initialize,tuning,reduce,collect
      end subroutine
      subroutine kpm_profile_cpu_scalar(lanes, rhs, threads, packed, packing, recurrence) bind(C)
        import c_int, c_double
        integer(c_int), value :: lanes, rhs, threads, packed
        real(c_double), value :: packing, recurrence
      end subroutine
    end interface

    allocation_status = 0
    if (triangular) then
      call index_mirror(allocation_status)
      if (allocation_status /= 0) return
    end if
    call balance_row_tiles(allocation_status)
    if (allocation_status /= 0) return
    ! Two complex vectors, moments, double-buffered reductions, seeds,
    ! owners and bounded per-lane probe-equivalence metadata.
    lane_bytes = 32_c_int64_t * n + 8_c_int64_t * num_moments + 32_c_int64_t * num_tiles + 40
    lanes = merge(8, 4, total_probes >= 16)
    if (lane_bytes * lanes > effective_cpu_workspace) lanes = 4
    max_blocks = int(min(int(1 + (total_probes - 1) / lanes, c_int64_t), &
        effective_cpu_workspace / (lane_bytes * lanes)))
    if (max_blocks < 1) then
      allocation_status = 1
      return
    end if
    capacity = lanes * max_blocks
    reserved = lane_bytes * capacity
    allocate(work(lanes, n, 2, 2, max_blocks), probe_moments(0:num_moments-1, capacity), &
        inner(lanes, num_tiles, max_blocks, 2), squared(lanes, num_tiles, max_blocks, 2), &
        probe_seeds(capacity), probe_owners(capacity), stat=allocation_status)
    if (allocation_status /= 0) return
    pack_start = kpm_wall_seconds()
    call pack_cpu_rows(reserved, packed_rows, packed_columns, packed_real, packed_imag)
    packed_seconds = kpm_wall_seconds() - pack_start
    mr = c_null_ptr; mc = c_null_ptr; me = c_null_ptr
    if (triangular) then
      mr = c_loc(mirror_rows(1)); mc = c_loc(mirror_columns(1)); me = c_loc(mirror_entries(1))
    end if
    pr = c_null_ptr; pc = c_null_ptr; hr = c_null_ptr; hi = c_null_ptr
    if (allocated(packed_rows)) then
      pr = c_loc(packed_rows(1)); pc = c_loc(packed_columns(1))
      hr = c_loc(packed_real(1)); hi = c_loc(packed_imag(1))
    end if

    direct_plan = kpm_cpu_plan_create(n,lanes,row_ptr,column,values,diagonal, &
        mr,mc,me,c_null_ptr,c_null_ptr,c_null_ptr,c_null_ptr)
    if (.not. c_associated(direct_plan)) then
      allocation_status = 2
      return
    end if
    packed_plan = c_null_ptr
    if (allocated(packed_rows)) then
      packed_plan = kpm_cpu_plan_create(n,lanes,row_ptr,column,values,diagonal,mr,mc,me,pr,pc,hr,hi)
      if (.not. c_associated(packed_plan)) then
        deallocate(packed_rows,packed_columns,packed_real,packed_imag)
        pr = c_null_ptr; pc = c_null_ptr; hr = c_null_ptr; hi = c_null_ptr
      end if
    end if
    pack_start = kpm_wall_seconds()
    classified_plan = c_null_ptr
    if (num_moments >= 512) classified_plan = kpm_cpu_plan_classified(packed_plan,reserved)
    packed_seconds = packed_seconds + kpm_wall_seconds() - pack_start
    active_plan = direct_plan
    actual_workers = 1; layout_reason = 0
    compute_start = kpm_wall_seconds()
    init_seconds = 0; tune_seconds = 0; reduce_seconds = 0; collect_seconds = 0
    first_probe = 1
    do
      width = min(capacity, total_probes - first_probe + 1)
      requested_width = width
      blocks = 1 + (width - 1) / lanes
      stage_start = kpm_wall_seconds()
      call prepare_batch(first_probe, width, probe_seeds(1:width))
      probe_moments(0, 1:width) = trace_weight
      mode_time = huge(1.0_c_double); mode_error = 0.0_c_double; layout_error = 0.0_c_double
!$omp parallel default(none) shared(work,probe_moments,probe_seeds,inner,squared, &
!$omp     lanes,blocks,width,first_probe,num_tiles,tile_begin,tile_end,row_workers,n, &
!$omp     num_moments,trace_weight,mr,mc,me,pr,pc,hr,hi,row_ptr,column,values,diagonal,actual_workers, &
!$omp     packed_rows,packed_columns,packed_real,packed_imag,trial_start,layout_error,layout_reason,nnz, &
!$omp     direct_plan,packed_plan,classified_plan,active_plan,max_blocks,chosen_mode, &
!$omp     mode_time,mode_error,pool_threads,reserved, &
!$omp     requested_width,probe_owners, &
!$omp     stage_start,init_seconds,tune_seconds,reduce_seconds) &
!$omp     private(tile,block,step,current,previous,spare,slot,lane,probe,active,alpha,beta, &
!$omp     trial,guard_status,mode,packed_mode,classified_mode,wide_mode,mode_groups) &
!$omp     num_threads(row_workers) if(row_workers > 1)
!$omp single
!$    actual_workers = omp_get_num_threads()
      if (pool_threads > 0) actual_workers = pool_threads
!$omp end single
      ! First touch uses the same shared workers as numeric row tasks.
      if (pool_threads > 0) call kpm_cpu_pool_zero(n,lanes,num_tiles,tile_begin,tile_end,blocks, &
          c_loc(work(1,1,1,1,1)))
!$omp do schedule(static)
      do tile = 1, num_tiles
        if (pool_threads == 0) then
          do block = 1, blocks
            work(:, tile_begin(tile):tile_end(tile), :, :, block) = 0.0_c_double
          end do
        end if
      end do
!$omp end do
!$omp do schedule(static)
      do block = 1, blocks
        active = min(lanes, width - (block - 1) * lanes)
        probe = (block - 1) * lanes
        call initialize_soa(first_probe + probe, active, lanes, probe_seeds(probe+1:probe+active), &
            work(:, :, :, :, block))
      end do
!$omp end do
!$omp master
      width = kpm_cpu_unique_probes(n,lanes,requested_width,num_moments,c_loc(work(1,1,1,1,1)),probe_owners)
      blocks = 1 + (width - 1) / lanes
      call kpm_cpu_plan_width(direct_plan,width)
      call kpm_cpu_plan_width(packed_plan,width)
      call kpm_cpu_plan_width(classified_plan,width)
!$omp end master
!$omp barrier
!$omp master
      init_seconds = init_seconds + kpm_wall_seconds() - stage_start
      stage_start = kpm_wall_seconds()
!$omp end master
      if (first_probe == 1) then
!$omp master
        guard_status = kpm_cpu_plan_validate(direct_plan,blocks,c_loc(work(1,1,1,1,1)),c_loc(work(1,1,1,2,1)))
        if (c_associated(packed_plan)) &
            guard_status = kpm_cpu_plan_validate(packed_plan,blocks,c_loc(work(1,1,1,1,1)),c_loc(work(1,1,1,2,1)))
!$omp end master
!$omp barrier
      end if
      ! Joint operator-plan comparison, with no row-team resizing.
      if (first_probe == 1 .and. num_moments >= 512) then
        ! Modes 1..10 retain original layouts/ISAs/groups; 11..15 add
        ! coefficient-classified packed kernels. Unsupported modes are skipped.
        do trial = 1, 30
          mode = trial
          if (trial > 15) mode = 31 - trial
          call decode_cpu_mode(mode,packed_mode,classified_mode,wide_mode,mode_groups)
          if (packed_mode .and. .not. c_associated(packed_plan)) cycle
          if (classified_mode .and. .not. c_associated(classified_plan)) cycle
          if (blocks < mode_groups) cycle
          if (wide_mode) then
            if (classified_mode) then
              if (kpm_cpu_plan_wide_available(classified_plan) == 0) cycle
            else if (packed_mode) then
              if (kpm_cpu_plan_wide_available(packed_plan) == 0) cycle
            else
              if (kpm_cpu_plan_wide_available(direct_plan) == 0) cycle
            end if
          end if
!$omp master
          active_plan = direct_plan
          if (packed_mode) active_plan = packed_plan
          if (classified_mode) active_plan = classified_plan
          call kpm_cpu_plan_isa(active_plan,merge(1,0,wide_mode))
          call kpm_cpu_plan_groups(active_plan,mode_groups)
          layout_error = 0.0_c_double
          trial_start = kpm_wall_seconds()
!$omp end master
!$omp barrier
          if (pool_threads > 0) call kpm_cpu_pool_rows(active_plan,num_tiles,tile_begin,tile_end,blocks, &
              c_loc(work(1,1,1,1,1)),c_loc(work(1,1,1,2,1)),1.0_c_double,0.0_c_double, &
              c_loc(inner(1,1,1,1)),c_loc(squared(1,1,1,1)))
!$omp do schedule(static) reduction(max:layout_error)
          do tile = 1, num_tiles
            if (pool_threads == 0) call kpm_cpu_plan_rows( &
                active_plan,tile_begin(tile),tile_end(tile),blocks,lanes*num_tiles, &
                c_loc(work(1,1,1,1,1)),c_loc(work(1,1,1,2,1)),1.0_c_double,0.0_c_double, &
                c_loc(inner(1,tile,1,1)),c_loc(squared(1,tile,1,1)))
            do block = 1, blocks
              if (mode == 1) then
                inner(:,tile,block,2) = inner(:,tile,block,1)
                squared(:,tile,block,2) = squared(:,tile,block,1)
              else
                do lane = 1, lanes
                  if (.not. all(ieee_is_finite(inner(lane,tile,block,:))) .or. &
                      .not. all(ieee_is_finite(squared(lane,tile,block,:)))) then
                    layout_error = huge(1.0_c_double)
                  else
                    layout_error = max(layout_error, abs(inner(lane,tile,block,1)-inner(lane,tile,block,2)) / &
                        max(1.0_c_double,abs(inner(lane,tile,block,2))))
                    layout_error = max(layout_error, abs(squared(lane,tile,block,1)-squared(lane,tile,block,2)) / &
                        max(1.0_c_double,abs(squared(lane,tile,block,2))))
                  end if
                end do
              end if
            end do
          end do
!$omp end do
!$omp master
          if (pool_threads > 0) then
            ! Own-batch numeric worker time excludes helping/waiting for other K.
            mode_time(mode) = min(mode_time(mode),kpm_cpu_pool_last_work())
          else
            mode_time(mode) = min(mode_time(mode),kpm_wall_seconds()-trial_start)
          end if
          mode_error(mode) = max(mode_error(mode),layout_error)
!$omp end master
!$omp barrier
        end do
!$omp master
        chosen_mode = 1
        do mode = 2, 15
          if (mode_error(mode) <= 1.0e-10_c_double .and. &
              mode_time(mode) < 0.97_c_double*mode_time(chosen_mode)) chosen_mode = mode
        end do
        call decode_cpu_mode(chosen_mode,packed_mode,classified_mode,wide_mode,mode_groups)
        active_plan = direct_plan
        if (packed_mode) active_plan = packed_plan
        if (classified_mode) active_plan = classified_plan
        call kpm_cpu_plan_isa(active_plan,merge(1,0,wide_mode))
        call kpm_cpu_plan_groups(active_plan,mode_groups)
        ! Independently recheck the selected ISA/pair against the complex
        ! reference before recurrence. q0 is unchanged; previous is disposable.
        guard_status = kpm_cpu_plan_validate(active_plan,blocks,c_loc(work(1,1,1,1,1)),c_loc(work(1,1,1,2,1)))
        if (c_associated(packed_plan)) then
          layout_reason = 1
          if (.not. packed_mode) then
            layout_reason = 2
            if (min(mode_error(3),mode_error(4),mode_error(7),mode_error(8),mode_error(10)) > &
                1.0e-10_c_double) layout_reason = 3
            call kpm_cpu_plan_destroy(classified_plan); classified_plan = c_null_ptr
            call kpm_cpu_plan_destroy(packed_plan); packed_plan = c_null_ptr
            deallocate(packed_rows,packed_columns,packed_real,packed_imag)
          end if
        end if
        if (.not. classified_mode) then
          call kpm_cpu_plan_destroy(classified_plan); classified_plan = c_null_ptr
        end if
        if (classified_mode .and. c_associated(packed_plan)) then
          ! The classified plan owns its row offsets and numeric arrays.
          ! Release the unused ordinary pack before optional factor metadata.
          call kpm_cpu_plan_destroy(packed_plan); packed_plan = c_null_ptr
          deallocate(packed_rows,packed_columns,packed_real,packed_imag)
          pr = c_null_ptr; pc = c_null_ptr; hr = c_null_ptr; hi = c_null_ptr
        end if
!$omp end master
!$omp barrier
      else if (first_probe == 1) then
!$omp master
        call kpm_cpu_plan_pair(active_plan,0)
!$omp end master
!$omp barrier
      end if

!$omp master
      call kpm_cpu_plan_optimize(active_plan,num_tiles,tile_begin,tile_end,blocks,max_blocks, &
          num_moments,reserved,c_loc(work(1,1,1,1,1)),c_loc(work(1,1,1,2,1)), &
          c_loc(inner(1,1,1,1)),c_loc(squared(1,1,1,1)))
      tune_seconds = tune_seconds + kpm_wall_seconds() - stage_start
!$omp end master
!$omp barrier
      current = 1; previous = 2; slot = 1
      alpha = 1.0_c_double; beta = 0.0_c_double
      do step = 1, num_moments / 2
        ! A synchronous pool batch joins this K only; waiting controllers help
        ! ready row/probe tasks of other K jobs instead of holding a row team.
        if (pool_threads > 0) call kpm_cpu_pool_rows(active_plan,num_tiles,tile_begin,tile_end,blocks, &
            c_loc(work(1,1,1,current,1)),c_loc(work(1,1,1,previous,1)),alpha,beta, &
            c_loc(inner(1,1,1,slot)),c_loc(squared(1,1,1,slot)))
!$omp do schedule(static)
        do tile = 1, num_tiles
          ! Resolve ISA/layout once; process probe pairs with shared H loads.
          if (pool_threads == 0) call kpm_cpu_plan_rows( &
                active_plan,tile_begin(tile),tile_end(tile),blocks,lanes*num_tiles, &
              c_loc(work(1,1,1,current,1)),c_loc(work(1,1,1,previous,1)),alpha,beta, &
              c_loc(inner(1,tile,1,slot)),c_loc(squared(1,tile,1,slot)))
        end do
!$omp end do
!$omp master
        stage_start = kpm_wall_seconds()
        call reduce_soa(lanes,width,blocks,max_blocks,slot,step,inner,squared,probe_moments)
        reduce_seconds = reduce_seconds + kpm_wall_seconds() - stage_start
!$omp end master
        spare = previous; previous = current; current = spare
        slot = 3 - slot
        alpha = 2.0_c_double; beta = -1.0_c_double
      end do
!$omp end parallel
      stage_start = kpm_wall_seconds()
      call kpm_cpu_expand_probes(num_moments,requested_width,probe_owners,probe_moments)
      width = requested_width
      call accumulate_batch(first_probe, width, probe_moments(:, 1:width))
      collect_seconds = collect_seconds + kpm_wall_seconds() - stage_start
      if (width == total_probes - first_probe + 1) exit
      first_probe = first_probe + width
    end do
    call kpm_profile_cpu_scalar(lanes, min(capacity,total_probes), actual_workers, &
        merge(1,0,iand(kpm_cpu_plan_flags(active_plan),512)/=0), packed_seconds, kpm_wall_seconds() - compute_start)
    call kpm_profile_cpu_stages(init_seconds,tune_seconds,reduce_seconds,collect_seconds)
    guard_status = kpm_cpu_plan_flags(active_plan)
    if (max_blocks < 2) guard_status = iand(guard_status,not(2))
    if (max_blocks < 4) guard_status = iand(guard_status,not(16))
    call kpm_profile_cpu_layout(layout_reason,guard_status)
    call kpm_cpu_plan_destroy(classified_plan)
    call kpm_cpu_plan_destroy(packed_plan)
    call kpm_cpu_plan_destroy(direct_plan)
  end subroutine compute_soa


  pure subroutine decode_cpu_mode(mode,packed,classified,wide,groups)
    integer, intent(in) :: mode
    logical, intent(out) :: packed,classified,wide
    integer, intent(out) :: groups
    classified = mode > 10
    if (classified) then
      packed = .true.
      wide = mode >= 13
      groups = 1 + mod(mode-11,2)
      if (mode == 15) groups = 4
    else
      packed = mod(mode-1,4) >= 2
      if (mode > 8) packed = mode == 10
      wide = mode > 4
      groups = 1 + mod(mode-1,2)
      if (mode > 8) groups = 4
    end if
  end subroutine decode_cpu_mode

  recursive subroutine reduce_soa(lanes,width,blocks,allocated_blocks,slot,step,inner,squared,result)
    integer, intent(in) :: lanes,width,blocks,allocated_blocks,slot,step
    real(c_double), intent(in) :: inner(lanes,num_tiles,allocated_blocks,2)
    real(c_double), intent(in) :: squared(lanes,num_tiles,allocated_blocks,2)
    real(c_double), intent(inout) :: result(0:num_moments-1,width)
    real(c_double) :: dots(8),norms(8)
    integer :: block,tile,lane,probe
    do block = 1, blocks
      dots = 0.0_c_double; norms = 0.0_c_double
      ! Tile order per probe stays fixed, but SIMD lanes load contiguous
      ! partial sums instead of walking each lane with a 4/8-double stride.
      do tile = 1, num_tiles
!$omp simd
        do lane = 1, lanes
          dots(lane) = dots(lane) + inner(lane,tile,block,slot)
          norms(lane) = norms(lane) + squared(lane,tile,block,slot)
        end do
      end do
      do lane = 1, min(lanes,width-(block-1)*lanes)
        probe = (block-1)*lanes+lane
        if(step == 1) then
          result(1,probe) = dots(lane)
        else
          result(2*step-1,probe) = 2.0_c_double*dots(lane)-result(1,probe)
        end if
        if(step <= (num_moments-1)/2)result(2*step,probe) = 2.0_c_double*norms(lane)-trace_weight
      end do
    end do
  end subroutine reduce_soa

  recursive subroutine initialize_soa(first_probe, width, lanes, seeds, vectors)
    integer, intent(in) :: first_probe, width, lanes
    integer(c_int64_t), intent(in) :: seeds(width)
    real(c_double), intent(inout) :: vectors(lanes, n, 2, 2)
    integer(c_int64_t) :: states(8)
    integer :: row, lane, atom, projection(8), probe
    complex(c_double_complex) :: value
    states(1:width) = seeds
    if (groups < 0) then
      do lane = 1, width
        probe = (first_probe - 1) + (lane - 1)
        row = group(1 + mod(probe, projections)) + probe / projections
        vectors(lane,row,1,1) = sqrt(trace_weight)
      end do
    else
      do row = 1, merge(groups, n, groups > 0)
        do lane = 1, width
          states(lane) = next_random_state(states(lane))
          value = phases(ibits(states(lane), 62, 2))
          ! The second buffer is temporary orbital noise for unfolding.
          if (groups > 0) then
            vectors(lane,row,1,2) = real(value,c_double)
            vectors(lane,row,2,2) = aimag(value)
          else
            vectors(lane,row,1,1) = real(value,c_double)
            vectors(lane,row,2,1) = aimag(value)
          end if
        end do
      end do
      if (groups > 0) then
        do lane = 1, width
          projection(lane) = 1 + mod((first_probe - 1) + (lane - 1), projections)
        end do
        do row = 1, n
          if (group(row) <= 0) cycle
          atom = 1 + (row - 1) / orbitals_per_atom
          do lane = 1, width
            value = phase(atom,projection(lane)) * &
                cmplx(vectors(lane,group(row),1,2),vectors(lane,group(row),2,2),kind=c_double_complex)
            vectors(lane,row,1,1) = real(value,c_double)
            vectors(lane,row,2,1) = aimag(value)
          end do
        end do
      end if
    end if
    if (color_period > 1) then
      do lane = 1, width
        probe = ((first_probe - 1) + (lane - 1)) / projections
        do row = 1, n
          if (poppar(iand(color(row),mod(probe,color_period))) /= 0) &
              vectors(lane,row,:,1) = -vectors(lane,row,:,1)
        end do
      end do
    end if
  end subroutine initialize_soa

  recursive subroutine pack_cpu_rows(reserved, packed_rows, packed_columns, packed_real, packed_imag)
    integer(c_int64_t), intent(in) :: reserved
    integer(c_int), allocatable, target, intent(out) :: packed_rows(:), packed_columns(:)
    real(c_double), allocatable, target, intent(out) :: packed_real(:), packed_imag(:)
    integer(c_int64_t) :: entries, bytes
    integer :: allocation_status, row, idx, entry, slot
    interface
      function kpm_cpu_pack_budget(reserved) result(bytes) bind(C)
        import c_int64_t
        integer(c_int64_t), value :: reserved
        integer(c_int64_t) :: bytes
      end function
    end interface
    if (num_moments < 512) return
    entries = int(write_entry - 1,c_int64_t)
    if (triangular) entries = 2 * entries
    bytes = entries * 20 + (int(n,c_int64_t) + 1) * 4
    if (entries <= 0 .or. entries >= huge(0_c_int)) return
    if (bytes > kpm_cpu_pack_budget(reserved)) return
    allocate(packed_rows(n+1), packed_columns(entries), packed_real(entries), packed_imag(entries), stat=allocation_status)
    if (allocation_status /= 0) then
      if (allocated(packed_rows)) deallocate(packed_rows)
      if (allocated(packed_columns)) deallocate(packed_columns)
      if (allocated(packed_real)) deallocate(packed_real)
      if (allocated(packed_imag)) deallocate(packed_imag)
      return
    end if
    packed_rows(1) = 1
    do row = 1, n
      packed_rows(row+1) = packed_rows(row) + row_ptr(row+1) - row_ptr(row)
      if (triangular) packed_rows(row+1) = packed_rows(row+1) + mirror_rows(row+1) - mirror_rows(row)
    end do
!$omp parallel do default(none) shared(n,row_workers,row_ptr,column,values,triangular, &
!$omp     mirror_rows,mirror_columns,mirror_entries,packed_rows,packed_columns,packed_real,packed_imag) &
!$omp     private(row,idx,entry,slot) num_threads(row_workers) if(row_workers > 1) schedule(static)
    do row = 1, n
      slot = packed_rows(row)
      do idx = row_ptr(row), row_ptr(row+1) - 1
        packed_columns(slot) = column(idx)
        packed_real(slot) = real(values(idx),c_double)
        packed_imag(slot) = aimag(values(idx))
        slot = slot + 1
      end do
      if (triangular) then
        do idx = mirror_rows(row), mirror_rows(row+1) - 1
          entry = mirror_entries(idx)
          packed_columns(slot) = mirror_columns(idx)
          packed_real(slot) = real(values(entry),c_double)
          packed_imag(slot) = -aimag(values(entry))
          slot = slot + 1
        end do
      end if
    end do
!$omp end parallel do
  end subroutine pack_cpu_rows


  ! Balance entries (including implicit Hermitian neighbors), not just rows.
  ! Tiles remain contiguous for locality and have deterministic boundaries.
  recursive subroutine balance_row_tiles(allocation_status)
    integer, intent(out) :: allocation_status
    integer :: tile, row, last_allowed
    integer(c_int64_t) :: total, consumed, weight, target
    if (allocated(tile_begin)) deallocate(tile_begin)
    if (allocated(tile_end)) deallocate(tile_end)
    allocate(tile_begin(num_tiles), tile_end(num_tiles), stat=allocation_status)
    if (allocation_status /= 0) return
    total = int(n, c_int64_t) + int(write_entry - 1, c_int64_t)
    if (triangular) total = total + int(write_entry - 1, c_int64_t)
    row = 1
    consumed = 0
    do tile = 1, num_tiles
      tile_begin(tile) = row
      target = (total / num_tiles) * tile + (mod(total, int(num_tiles, c_int64_t)) * tile) / num_tiles
      last_allowed = n - (num_tiles - tile)
      do
        weight = 1_c_int64_t + int(row_ptr(row + 1) - row_ptr(row), c_int64_t)
        if (triangular) weight = weight + int(mirror_rows(row + 1) - mirror_rows(row), c_int64_t)
        consumed = consumed + weight
        tile_end(tile) = row
        row = row + 1
        if (row > last_allowed) exit
        if (consumed >= target .and. tile < num_tiles) exit
      end do
    end do
  end subroutine balance_row_tiles

  ! Index the implicit Hermitian rows without copying complex values.
  recursive subroutine index_mirror(allocation_status)
    integer, intent(out) :: allocation_status
    integer :: row, col, idx, slot, offdiagonal, cache_status

    allocation_status = 0
    if (allocated(mirror_rows) .and. allocated(mirror_columns) .and. allocated(mirror_entries)) return
    if (allocated(mirror_rows)) deallocate(mirror_rows)
    if (allocated(mirror_columns)) deallocate(mirror_columns)
    if (allocated(mirror_entries)) deallocate(mirror_entries)
    offdiagonal = row_ptr(n + 1) - 1
    allocate(mirror_rows(n + 1), mirror_columns(offdiagonal), mirror_entries(offdiagonal), stat=allocation_status)
    if (allocation_status /= 0) then
      if (allocated(mirror_rows)) deallocate(mirror_rows)
      if (allocated(mirror_columns)) deallocate(mirror_columns)
      if (allocated(mirror_entries)) deallocate(mirror_entries)
      return
    end if

    if (allocated(pattern_rows) .and. allocated(pattern_columns) .and. &
        allocated(pattern_mr) .and. allocated(pattern_mc) .and. allocated(pattern_me)) then
      if (size(pattern_rows) == n + 1 .and. size(pattern_columns) == offdiagonal) then
        ! Check the full compacted pattern; equal dimensions are insufficient.
        if (all(pattern_rows == row_ptr(1:n+1)) .and. &
            all(pattern_columns == column(1:offdiagonal))) then
          mirror_rows = pattern_mr
          mirror_columns = pattern_mc
          mirror_entries = pattern_me
          return
        end if
      end if
    end if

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
    if (allocated(pattern_rows)) deallocate(pattern_rows)
    if (allocated(pattern_columns)) deallocate(pattern_columns)
    if (allocated(pattern_mr)) deallocate(pattern_mr)
    if (allocated(pattern_mc)) deallocate(pattern_mc)
    if (allocated(pattern_me)) deallocate(pattern_me)
    ! Two row arrays and three entry arrays, at most 64 MiB/process.
    if (2_c_int64_t * (int(n,c_int64_t) + 1) + 3_c_int64_t * offdiagonal <= &
        64_c_int64_t * 1024 * 1024 / c_sizeof(0_c_int)) then
      allocate(pattern_rows(n+1), pattern_columns(offdiagonal), pattern_mr(n+1), &
          pattern_mc(offdiagonal), pattern_me(offdiagonal), stat=cache_status)
      if (cache_status == 0) then
        pattern_rows = row_ptr(1:n+1)
        pattern_columns = column(1:offdiagonal)
        pattern_mr = mirror_rows
        pattern_mc = mirror_columns
        pattern_me = mirror_entries
      else
        ! Optional metadata caching must not turn a successful index into OOM.
        if (allocated(pattern_rows)) deallocate(pattern_rows)
        if (allocated(pattern_columns)) deallocate(pattern_columns)
        if (allocated(pattern_mr)) deallocate(pattern_mr)
        if (allocated(pattern_mc)) deallocate(pattern_mc)
        if (allocated(pattern_me)) deallocate(pattern_me)
      end if
    end if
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

    ! First-touch all recurrence pages on the same row workers that update
    ! them; serial RNG initialization must not place every page on one socket.
!$omp parallel do default(none) shared(vectors,num_tiles,tile_begin,tile_end,row_workers) &
!$omp     num_threads(row_workers) if(row_workers > 1) schedule(static)
    do tile = 1, num_tiles
      vectors(:, tile_begin(tile):tile_end(tile), :) = 0.0_c_double
    end do
!$omp end parallel do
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
!$omp     n, width, num_moments, num_tiles, tile_begin, tile_end, row_workers, trace_weight) &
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
        first_row = tile_begin(tile)
        last_row = tile_end(tile)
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
    real(c_double) :: sum_real(max_block_width), sum_imag(max_block_width)
    real(c_double) :: value_real, value_imag, input_real, input_imag, updated_real, updated_imag
    integer :: row, col, idx, lane

    inner_product = 0.0_c_double
    norm_squared = 0.0_c_double
    do row = first_row, last_row
      sum_real(1:width) = diagonal(row) * real(input(1:width, row), c_double)
      sum_imag(1:width) = diagonal(row) * aimag(input(1:width, row))
      do idx = row_ptr(row), row_ptr(row + 1) - 1
        col = column(idx)
        value_real = real(values(idx), c_double)
        value_imag = aimag(values(idx))
!$omp simd private(input_real,input_imag)
        do lane = 1, width
          input_real = real(input(lane, col), c_double)
          input_imag = aimag(input(lane, col))
          sum_real(lane) = sum_real(lane) + value_real * input_real - value_imag * input_imag
          sum_imag(lane) = sum_imag(lane) + value_real * input_imag + value_imag * input_real
        end do
      end do
      if (triangular) then
        do idx = mirror_rows(row), mirror_rows(row + 1) - 1
          col = mirror_columns(idx)
          value_real = real(values(mirror_entries(idx)), c_double)
          value_imag = -aimag(values(mirror_entries(idx)))
!$omp simd private(input_real,input_imag)
          do lane = 1, width
            input_real = real(input(lane, col), c_double)
            input_imag = aimag(input(lane, col))
            sum_real(lane) = sum_real(lane) + value_real * input_real - value_imag * input_imag
            sum_imag(lane) = sum_imag(lane) + value_real * input_imag + value_imag * input_real
          end do
        end do
      end if

      ! Fuse the recurrence and both inner products while the updated row
      ! is in registers. Each lane reduces only its own random vector.
!$omp simd private(updated_real,updated_imag,input_real,input_imag)
      do lane = 1, width
        updated_real = alpha * sum_real(lane) + beta * real(previous(lane, row), c_double)
        updated_imag = alpha * sum_imag(lane) + beta * aimag(previous(lane, row))
        output(lane, row) = cmplx(updated_real, updated_imag, kind=c_double_complex)
        input_real = real(input(lane, row), c_double)
        input_imag = aimag(input(lane, row))
        inner_product(lane) = inner_product(lane) + input_real * updated_real + input_imag * updated_imag
        norm_squared(lane) = norm_squared(lane) + updated_real * updated_real + updated_imag * updated_imag
      end do
    end do
  end subroutine advance_rows
end function kpm_compute_moments


! mode: 1 = density only, 2 = integral only, 3 = both.
function kpm_reconstruct_jackson(num_moments, moments, center, half_width, &
    num_energies, energies, dos, idos, mode) result(status) bind(C)
  use, intrinsic :: iso_c_binding, only: c_int, c_double
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  integer(c_int) :: status
  integer(c_int), value :: num_moments, num_energies, mode
  real(c_double), value :: center, half_width
  real(c_double), intent(in) :: moments(0:num_moments - 1), energies(num_energies)
  real(c_double), intent(out) :: dos(num_energies), idos(num_energies)

  real(c_double), parameter :: pi = acos(-1.0_c_double)
  real(c_double) :: x, sin_theta
  real(c_double) :: dos_next, dos_after, idos_next, idos_after, term
  real(c_double), allocatable :: coefficients(:), integrated_coefficients(:)
  integer :: order, i, alloc_status

  status = 1
  if (mode < 1 .or. mode > 3) return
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
    select case (mode)
    case (1)
      do order = num_moments - 1, 1, -1
        term = coefficients(order) + 2.0_c_double * x * dos_next - dos_after
        dos_after = dos_next
        dos_next = term
      end do
      dos(i) = (moments(0) + x * dos_next - dos_after) / (pi * sin_theta) / half_width
    case (2)
      do order = num_moments - 1, 1, -1
        term = integrated_coefficients(order) + 2.0_c_double * x * idos_next - idos_after
        idos_after = idos_next
        idos_next = term
      end do
      idos(i) = (moments(0) * acos(-x) - sin_theta * idos_next) / pi
    case (3)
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
    end select
  end do

  status = 3
  if (.not. all(ieee_is_finite(dos)) .or. .not. all(ieee_is_finite(idos))) return
  ! The Jackson kernel is positive. Bound roundoff near zero and full filling.
  dos = max(0.0_c_double, dos)
  idos = min(moments(0), max(0.0_c_double, idos))
  status = 0
end function kpm_reconstruct_jackson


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
    ! Assign weight at the partition midpoint; equal bounds split without deleting weight.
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
    if (masses(interval) < 0.0_c_double) return
    if (masses(interval) == 0.0_c_double) then
      ! A fixed VB/CB split may leave one side empty at a particular K.
      ! Its knots carry zero weight, but still must be finite and initialized.
      quantiles(:, interval) = first_energy
      lower_mass = upper_mass
      cycle
    end if
    if (last_mass <= first_mass) return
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
