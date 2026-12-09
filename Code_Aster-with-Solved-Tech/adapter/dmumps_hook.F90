! SPDX-License-Identifier: GPL-3.0-or-later
subroutine dmumps(id)
  use iso_c_binding, only: c_int, c_int64_t, c_intptr_t
  implicit none
  include 'dmumps_struc.h'
  type(DMUMPS_STRUC), target :: id
  integer(c_int) :: rc
  interface
    subroutine call_real_dmumps(address) bind(C, name='ca_call_real_dmumps')
      import :: c_intptr_t
      integer(c_intptr_t), value :: address
    end subroutine call_real_dmumps
    function gpu_capture(n, nnz, irn, jcn, values, sym) bind(C, name='ca_gpu_capture') result(status)
      import :: c_int, c_int64_t, c_intptr_t
      integer(c_int), value :: n, sym
      integer(c_int64_t), value :: nnz
      integer(c_intptr_t), value :: irn, jcn, values
      integer(c_int) :: status
    end function gpu_capture
    function gpu_solve(n, nrhs, rhs) bind(C, name='ca_gpu_solve') result(status)
      import :: c_int, c_intptr_t
      integer(c_int), value :: n, nrhs
      integer(c_intptr_t), value :: rhs
      integer(c_int) :: status
    end function gpu_solve
    subroutine gpu_cleanup() bind(C, name='ca_gpu_cleanup')
    end subroutine gpu_cleanup
  end interface

  select case (id%JOB)
  case (-1)
    call call_real_dmumps(loc(id))
  case (1)
    id%INFO = 0
    id%INFOG = 0
    id%RINFO = 0.0d0
    id%RINFOG = 0.0d0
    if (.not. associated(id%IRN) .or. .not. associated(id%JCN) .or. &
        .not. associated(id%A)) then
      write(*,'(A)') '[CA_GPU_ERROR] centralized MUMPS matrix pointers are absent'
      id%INFOG(1) = -999
    else
      rc = gpu_capture(id%N, id%NNZ, loc(id%IRN(1)), loc(id%JCN(1)), &
                       loc(id%A(1)), id%SYM)
      if (rc /= 0) id%INFOG(1) = -999
    end if
    flush(6)
  case (2)
    id%INFO = 0
    id%INFOG = 0
    id%RINFO = 0.0d0
    id%RINFOG = 0.0d0
  case (3)
    id%INFO = 0
    id%INFOG = 0
    id%RINFO = 0.0d0
    id%RINFOG = 0.0d0
    if (id%NRHS /= 1 .or. .not. associated(id%RHS)) then
      write(*,'(A)') '[CA_GPU_ERROR] centralized MUMPS RHS pointer is absent'
      id%INFOG(1) = -999
    else
      rc = gpu_solve(id%N, id%NRHS, loc(id%RHS(1)))
      if (rc /= 0) id%INFOG(1) = -999
    end if
    flush(6)
  case (-2)
    call gpu_cleanup()
    call call_real_dmumps(loc(id))
  case default
    write(*,'(A,I0)') '[CA_GPU_ERROR] unsupported MUMPS job=', id%JOB
    id%INFOG(1) = -999
    flush(6)
  end select
end subroutine dmumps
