#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 解得科技
"""Add a matrix export hook to JOREK solvers/mod_mumps.f90 and change nothing else.

When JOREK_EXPORT_DIR is set, every rank writes the distributed COO it passes
to MUMPS (irn_loc/jcn_loc/A_loc) to $JOREK_EXPORT_DIR/A_n<order>_r<rank>.coo
just before the analysis; existing files are kept, so only the first analysis
of each block is written. Without JOREK_EXPORT_DIR the code path is skipped.

The export build is used only to write the matrices for the standalone
comparison. The in-JOREK MUMPS baseline uses unmodified JOREK.

Usage: patch_export.py solvers/mod_mumps.f90"""
import re
import sys

path = sys.argv[1]
src = open(path).read()
hook = '''
  subroutine jorek_export_coo(comm, a_mat)
    use mpi_mod
    use data_structure, only: type_SP_MATRIX
    implicit none
    integer              :: comm
    type(type_SP_MATRIX) :: a_mat
    character(len=1024)  :: edir, fname
    integer              :: elen, est, myr, ierr, u
    logical              :: ex
    call get_environment_variable('JOREK_EXPORT_DIR', edir, elen, est)
    if (est /= 0 .or. elen == 0) return
    call MPI_Comm_rank(comm, myr, ierr)
    write(fname,'(a,a,i0,a,i0,a)') trim(edir), '/A_n', a_mat%ng, '_r', myr, '.coo'
    inquire(file=trim(fname), exist=ex)
    if (ex) return
    open(newunit=u, file=trim(fname), access='stream', form='unformatted', status='new', action='write')
    write(u) int(a_mat%ng, 8), int(a_mat%nnz, 8)
    write(u) int(a_mat%irn(1:a_mat%nnz), 4)
    write(u) int(a_mat%jcn(1:a_mat%nnz), 4)
    write(u) a_mat%val(1:a_mat%nnz)
    close(u)
    write(*,'(a,a)') ' JOREK_EXPORT wrote ', trim(fname)
  end subroutine jorek_export_coo
'''
src, k = re.subn(r'^(\s*contains\s*)$', lambda m: m.group(1) + hook, src, count=1, flags=re.M)
if k != 1:
    sys.exit(f'{path}: "contains" not found; is this JOREK eaf299a6?')
i = src.index('subroutine mumps_analyze')
j = src.index('call DMUMPS(mmss%mumps_par)', i)
src = src[:j] + 'if (.not. mmss%projection) call jorek_export_coo(mmss%mumps_par%comm, a_mat)\n    ' + src[j:]
open(path, 'w').write(src)
print('patched', path)
