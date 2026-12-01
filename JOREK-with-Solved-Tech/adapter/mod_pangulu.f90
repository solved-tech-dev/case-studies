! SPDX-License-Identifier: AGPL-3.0-only
! Copyright (C) 2026 解得科技
! JOREK solver module for PanguLU: one handle per harmonic family, called from solvers/mod_mumps.f90.
#ifdef USE_PANGULU
module mod_pangulu
  use iso_c_binding
  use mod_integer_types, only: int_all
  use data_structure, only: type_SP_MATRIX, type_RHS
  use mpi
  use omp_lib, only: omp_get_max_threads, omp_set_num_threads
  implicit none

  private
  public :: type_PANGULU_SOLVER, pangu_initialize, pangu_analyze
  public :: pangu_factorize, pangu_solve, pangu_solve_multiple, pangu_finalize

  type type_PANGULU_SOLVER
    type(c_ptr) :: handle = c_null_ptr
    integer     :: n = 0
    integer     :: comm = MPI_COMM_NULL
    logical     :: initialized = .false.
    logical     :: analyzed = .false.
    logical     :: projection = .false.
    integer     :: openmp_threads = 1
    ! Buffers kept across time steps for multi-rank families; single-rank families pass a_mat directly
    integer(c_int32_t), allocatable :: row_l(:), col_l(:), row_g(:), col_g(:)
    real(c_double), allocatable     :: val_g(:)
    integer, allocatable            :: counts(:), displs(:)
    logical                         :: have_idx = .false.
  end type type_PANGULU_SOLVER

  interface
    function bridge_create(gpu_index) bind(C, name="jorek_pangulu_create") result(handle)
      import :: c_ptr, c_int32_t
      integer(c_int32_t), value :: gpu_index
      type(c_ptr)             :: handle
    end function bridge_create

    function bridge_solve(handle, n, nrhs, b, x) &
        bind(C, name="jorek_pangulu_solve") result(status)
      import :: c_ptr, c_int32_t, c_int64_t, c_double
      type(c_ptr), value       :: handle
      integer(c_int64_t), value :: n
      integer(c_int32_t), value :: nrhs
      real(c_double)           :: b(*), x(*)
      integer(c_int32_t)        :: status
    end function bridge_solve

    function bridge_factor_coo(handle, n, nnz, row, col, values, indexing, idx_bytes) &
        bind(C, name="jorek_pangulu_factor_coo") result(status)
      import :: c_ptr, c_int32_t, c_int64_t
      type(c_ptr), value        :: handle
      integer(c_int64_t), value :: n, nnz
      type(c_ptr), value        :: row, col, values
      integer(c_int32_t), value :: indexing, idx_bytes
      integer(c_int32_t)        :: status
    end function bridge_factor_coo

    subroutine bridge_destroy(handle) bind(C, name="jorek_pangulu_destroy")
      import :: c_ptr
      type(c_ptr), value :: handle
    end subroutine bridge_destroy
  end interface

contains

  subroutine pangu_initialize(solver, comm)
    type(type_PANGULU_SOLVER), intent(inout) :: solver
    integer, intent(in)                      :: comm
    integer                                  :: my_id, ierr, ok

    call MPI_Comm_rank(comm, my_id, ierr)
    solver%comm = comm
    solver%openmp_threads = max(1, omp_get_max_threads())
    ok = 1

    if (my_id == 0) then
      solver%handle = bridge_create(0_c_int32_t)
      if (.not. c_associated(solver%handle)) ok = 0
    endif
    call omp_set_num_threads(solver%openmp_threads)

    call MPI_Bcast(ok, 1, MPI_INTEGER, 0, comm, ierr)
    if (ok == 0) then
      write(*,*) "PANGULU: failed to create handle"
      call MPI_Abort(comm, 1, ierr)
    endif
    solver%initialized = .true.
  end subroutine pangu_initialize

  subroutine pangu_analyze(solver, a_mat)
    type(type_PANGULU_SOLVER), intent(inout) :: solver
    type(type_SP_MATRIX), intent(in)          :: a_mat
    solver%analyzed = .true.
  end subroutine pangu_analyze

  subroutine pangu_factorize(solver, a_mat)
    type(type_PANGULU_SOLVER), intent(inout) :: solver
    type(type_SP_MATRIX), intent(in)          :: a_mat
    integer                                   :: my_id, n_mpi, ierr
    real(8)                                   :: t0, t1, t2, t3, t4
    integer(c_int32_t)                        :: status
    character(len=16)                         :: path

    call MPI_Comm_rank(solver%comm, my_id, ierr)
    call MPI_Comm_size(solver%comm, n_mpi, ierr)
    t0 = MPI_Wtime()
    t1 = t0; t2 = t0
    status = 0_c_int32_t

    if (n_mpi == 1) then
      ! Single-rank family: pass JOREK's COO arrays to the adapter without copying or gathering
      path = "direct"
      if (a_mat%nnz > 0) then
        status = bridge_factor_coo(solver%handle, int(a_mat%ng, c_int64_t), int(a_mat%nnz, c_int64_t), &
          c_loc(a_mat%irn(1)), c_loc(a_mat%jcn(1)), c_loc(a_mat%val(1)), &
          int(a_mat%indexing, c_int32_t), int(storage_size(a_mat%irn(1))/8, c_int32_t))
      else
        status = -1_c_int32_t
      endif
      t1 = t0; t2 = t0
    else
      path = "gather"
      call factorize_gather(solver, a_mat, my_id, n_mpi, status, t1, t2)
    endif
    t3 = MPI_Wtime()
    call omp_set_num_threads(solver%openmp_threads)
    call MPI_Bcast(status, 1, MPI_INTEGER, 0, solver%comm, ierr)
    t4 = MPI_Wtime()
    if (my_id == 0) then
      write(*,'(A,A,A,F8.3,A,F8.3,A,F8.3,A,F8.3,A,F8.3)') ' PANGULU fortran: path=', trim(path), &
        ' prep=', t1-t0, ' gather=', t2-t1, ' bridge=', t3-t2, ' bcast=', t4-t3, ' total=', t4-t0
    endif
    if (status /= 0) then
      write(*,*) "PANGULU: factorization failed, status=", status
      call MPI_Abort(solver%comm, 11, ierr)
    endif

    solver%n = int(a_mat%ng)
    solver%analyzed = .true.
  end subroutine pangu_factorize

  ! Multi-rank family: buffers persist across steps; only values are gathered when the indices are unchanged
  subroutine factorize_gather(solver, a_mat, my_id, n_mpi, status, t1, t2)
    type(type_PANGULU_SOLVER), intent(inout), target :: solver
    type(type_SP_MATRIX), intent(in)          :: a_mat
    integer, intent(in)                       :: my_id, n_mpi
    integer(c_int32_t), intent(out)           :: status
    real(8), intent(out)                      :: t1, t2
    integer(kind=int_all)                     :: k
    integer                                   :: ierr, local_nnz, total_nnz
    logical                                   :: same_local, same_all

    local_nnz = int(a_mat%nnz)
    if (.not. allocated(solver%counts)) allocate(solver%counts(n_mpi), solver%displs(n_mpi))
    call MPI_Allgather(local_nnz, 1, MPI_INTEGER, solver%counts, 1, MPI_INTEGER, solver%comm, ierr)
    solver%displs(1) = 0
    do k = 2, n_mpi
      solver%displs(k) = solver%displs(k-1) + solver%counts(k-1)
    enddo
    total_nnz = sum(solver%counts)

    same_local = solver%have_idx
    if (same_local) same_local = (size(solver%row_l) == max(1,local_nnz))
    if (same_local) then
      !$omp parallel do reduction(.and.:same_local)
      do k = 1, a_mat%nnz
        same_local = same_local .and. (solver%row_l(k) == a_mat%irn(k)) .and. (solver%col_l(k) == a_mat%jcn(k))
      enddo
      !$omp end parallel do
    endif
    call MPI_Allreduce(same_local, same_all, 1, MPI_LOGICAL, MPI_LAND, solver%comm, ierr)
    if (.not. same_all) then
      if (allocated(solver%row_l)) deallocate(solver%row_l, solver%col_l)
      allocate(solver%row_l(max(1,local_nnz)), solver%col_l(max(1,local_nnz)))
      !$omp parallel do
      do k = 1, a_mat%nnz
        solver%row_l(k) = int(a_mat%irn(k), c_int32_t)
        solver%col_l(k) = int(a_mat%jcn(k), c_int32_t)
      enddo
      !$omp end parallel do
    endif
    if (my_id == 0) then
      if (allocated(solver%val_g)) then
        if (size(solver%val_g) /= max(1,total_nnz)) deallocate(solver%val_g, solver%row_g, solver%col_g)
      endif
      if (.not. allocated(solver%val_g)) &
        allocate(solver%row_g(max(1,total_nnz)), solver%col_g(max(1,total_nnz)), solver%val_g(max(1,total_nnz)))
    else if (.not. allocated(solver%val_g)) then
      allocate(solver%row_g(1), solver%col_g(1), solver%val_g(1))
    endif
    t1 = MPI_Wtime()
    if (.not. same_all) then
      call MPI_Gatherv(solver%row_l, local_nnz, MPI_INTEGER, solver%row_g, solver%counts, solver%displs, &
                       MPI_INTEGER, 0, solver%comm, ierr)
      call MPI_Gatherv(solver%col_l, local_nnz, MPI_INTEGER, solver%col_g, solver%counts, solver%displs, &
                       MPI_INTEGER, 0, solver%comm, ierr)
    endif
    call MPI_Gatherv(a_mat%val, local_nnz, MPI_DOUBLE_PRECISION, solver%val_g, solver%counts, solver%displs, &
                     MPI_DOUBLE_PRECISION, 0, solver%comm, ierr)
    solver%have_idx = .true.
    t2 = MPI_Wtime()
    status = 0_c_int32_t
    if (my_id == 0) then
      status = bridge_factor_coo(solver%handle, int(a_mat%ng, c_int64_t), int(total_nnz, c_int64_t), &
        c_loc(solver%row_g(1)), c_loc(solver%col_g(1)), c_loc(solver%val_g(1)), &
        int(a_mat%indexing, c_int32_t), 4_c_int32_t)
    endif
  end subroutine factorize_gather

  subroutine pangu_solve(solver, rhs_vec)
    type(type_PANGULU_SOLVER), intent(inout) :: solver
    type(type_RHS), intent(inout)             :: rhs_vec
    real(c_double), allocatable               :: solution(:)
    integer                                   :: my_id, ierr
    integer                                   :: nrhs, count
    integer(c_int32_t)                        :: status

    call MPI_Comm_rank(solver%comm, my_id, ierr)
    nrhs = max(1, rhs_vec%nrhs)
    count = solver%n*nrhs
    if (.not. associated(rhs_vec%val)) allocate(rhs_vec%val(count))

    status = 0_c_int32_t
    if (my_id == 0) then
      allocate(solution(count))
      solution = 0.d0
      status = bridge_solve( &
        solver%handle, int(solver%n,c_int64_t), &
        int(nrhs,c_int32_t), rhs_vec%val, solution)
      if (status == 0) rhs_vec%val(1:count) = solution(1:count)
      deallocate(solution)
    endif
    call omp_set_num_threads(solver%openmp_threads)

    call MPI_Bcast(status, 1, MPI_INTEGER, 0, solver%comm, ierr)
    if (status /= 0) then
      write(*,*) "PANGULU: solve failed, status=", status
      call MPI_Abort(solver%comm, 12, ierr)
    endif
    call MPI_Bcast(rhs_vec%val, count, MPI_DOUBLE_PRECISION, &
                   0, solver%comm, ierr)
  end subroutine pangu_solve

  subroutine pangu_solve_multiple(solver, rhs_vec)
    type(type_PANGULU_SOLVER), intent(inout) :: solver
    type(type_RHS), intent(inout)             :: rhs_vec
    call pangu_solve(solver, rhs_vec)
  end subroutine pangu_solve_multiple

  subroutine pangu_finalize(solver)
    type(type_PANGULU_SOLVER), intent(inout) :: solver
    integer                                  :: my_id, ierr

    call MPI_Comm_rank(solver%comm, my_id, ierr)
    if (my_id == 0 .and. c_associated(solver%handle)) then
      call bridge_destroy(solver%handle)
    endif
    call omp_set_num_threads(solver%openmp_threads)
    solver%handle = c_null_ptr
    solver%initialized = .false.
    solver%analyzed = .false.
    solver%n = 0
    solver%openmp_threads = max(1, omp_get_max_threads())
  end subroutine pangu_finalize

end module mod_pangulu
#endif
