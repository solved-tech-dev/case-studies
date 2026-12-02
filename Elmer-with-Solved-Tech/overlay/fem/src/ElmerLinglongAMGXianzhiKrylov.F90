MODULE ElmerLinglongAMGXianzhiKrylov
  USE ISO_C_BINDING
  USE Types
  USE Lists
  USE Messages
  USE SParIterGlobals, ONLY: ParEnv
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: ElmerLinglongAMGSolve, ElmerXianzhiKrylovSolve, ElmerLinglongAMGXianzhiKrylovFinalize
  INTERFACE
    INTEGER(C_INT) FUNCTION ElmerLinglongAMGXianzhiKrylovCSolve(key,backend,device,n,nonzeros, &
        rows,columns,values,rhs,solution,configuration,relative_tolerance,absolute_tolerance) &
        BIND(C,NAME='ElmerLinglongAMGXianzhiKrylovSolve')
      IMPORT
      INTEGER(C_INTPTR_T),VALUE :: key
      INTEGER(C_INT),VALUE :: backend,device,n,nonzeros
      INTEGER(C_INT),INTENT(IN) :: rows(*),columns(*)
      REAL(C_DOUBLE),INTENT(IN) :: values(*),rhs(*)
      REAL(C_DOUBLE),INTENT(INOUT) :: solution(*)
      CHARACTER(C_CHAR),INTENT(IN) :: configuration(*)
      REAL(C_DOUBLE),VALUE :: relative_tolerance,absolute_tolerance
    END FUNCTION
    SUBROUTINE ElmerLinglongAMGXianzhiKrylovFinalize() BIND(C,NAME='ElmerLinglongAMGXianzhiKrylovFinalize')
    END SUBROUTINE
  END INTERFACE
CONTAINS
  SUBROUTINE ElmerLinglongAMGSolve(matrix,solution,rhs,solver)
    TYPE(Matrix_t),INTENT(INOUT) :: matrix
    TYPE(Solver_t),TARGET,INTENT(INOUT) :: solver
    REAL(KIND=dp),INTENT(INOUT) :: solution(:)
    REAL(KIND=dp),INTENT(IN) :: rhs(:)
    CALL ElmerLinglongAMGXianzhiKrylovDispatch(matrix,solution,rhs,solver,1_C_INT,'LinglongAMG')
  END SUBROUTINE

  SUBROUTINE ElmerXianzhiKrylovSolve(matrix,solution,rhs,solver)
    TYPE(Matrix_t),INTENT(INOUT) :: matrix
    TYPE(Solver_t),TARGET,INTENT(INOUT) :: solver
    REAL(KIND=dp),INTENT(INOUT) :: solution(:)
    REAL(KIND=dp),INTENT(IN) :: rhs(:)
    CALL ElmerLinglongAMGXianzhiKrylovDispatch(matrix,solution,rhs,solver,2_C_INT,'XianzhiKrylov')
  END SUBROUTINE

  SUBROUTINE ElmerLinglongAMGXianzhiKrylovDispatch(matrix,solution,rhs,solver,backend,backend_name)
    TYPE(Matrix_t),INTENT(INOUT) :: matrix
    TYPE(Solver_t),TARGET,INTENT(INOUT) :: solver
    REAL(KIND=dp),INTENT(INOUT) :: solution(:)
    REAL(KIND=dp),INTENT(IN) :: rhs(:)
    INTEGER(C_INT),INTENT(IN) :: backend
    CHARACTER(*),INTENT(IN) :: backend_name
    CHARACTER(:),ALLOCATABLE :: configuration
    LOGICAL :: found
    INTEGER(C_INT) :: status,device,nonzeros
    REAL(C_DOUBLE) :: relative_tolerance,absolute_tolerance
    IF(ParEnv%PEs/=1) CALL Fatal(backend_name,'This adapter requires one MPI process')
    IF(matrix%FORMAT/=MATRIX_CRS) CALL Fatal(backend_name,'This adapter requires scalar CSR storage')
    IF(matrix%COMPLEX) CALL Fatal(backend_name,'This adapter requires real FP64 coefficients')
    IF(matrix%NumberOfRows<=0) CALL Fatal(backend_name,'The matrix has no rows')
    IF(STORAGE_SIZE(0)/=32 .OR. STORAGE_SIZE(0.0_dp)/=64) &
        CALL Fatal(backend_name,'This adapter requires int32 indices and FP64 values')
    configuration=ListGetString(solver%Values,'Linear System '//backend_name//' Config File',found)
    IF(.NOT.found) CALL Fatal(backend_name,'Missing Linear System '//backend_name//' Config File')
    device=ListGetInteger(solver%Values,'Linear System '//backend_name//' Device',found)
    IF(.NOT.found) device=0
    relative_tolerance=ListGetConstReal(solver%Values,'Linear System Convergence Tolerance',found)
    IF(.NOT.found) relative_tolerance=1.0e-6_C_DOUBLE
    absolute_tolerance=ListGetConstReal(solver%Values,'Linear System '//backend_name//' Absolute Tolerance',found)
    IF(.NOT.found) absolute_tolerance=0.0_C_DOUBLE
    ! Native IterSolver applies this guard to ordinary BiCGStab too.
    ! Match its scaled initial guess without changing A, b or nonzero guesses.
    IF(backend==2_C_INT) THEN
      IF(ListGetString(solver%Values,'Linear System Iterative Method',found)=='bicgstab') THEN
        IF(ALL(solution==0.0_dp)) solution=1.0d-8
      END IF
    END IF
    nonzeros=matrix%Rows(matrix%NumberOfRows+1)-1
    status=ElmerLinglongAMGXianzhiKrylovCSolve(INT(LOC(solver),C_INTPTR_T),backend,device, &
        matrix%NumberOfRows,nonzeros,matrix%Rows,matrix%Cols,matrix%Values,rhs,solution, &
        configuration//C_NULL_CHAR,relative_tolerance,absolute_tolerance)
    IF(status/=0) CALL Fatal(backend_name,'GPU solve failed; see the preceding backend diagnostic')
    IF(ASSOCIATED(solver%Variable)) solver%Variable%LinConverged=1
    matrix%SolveCount=matrix%SolveCount+1
  END SUBROUTINE
END MODULE ElmerLinglongAMGXianzhiKrylov
