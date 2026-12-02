MODULE ElmerCampaignObserve
  USE ISO_C_BINDING
  USE Types
  USE Lists
  USE GeneralUtils, ONLY: GetVarName
  USE Messages, ONLY: Fatal
  IMPLICIT NONE
  INTERFACE
    SUBROUTINE ElmerCampaignNativePrepared() BIND(C,NAME="ElmerCampaignNativePrepared")
    END SUBROUTINE
    SUBROUTINE ElmerCampaignStartClock() BIND(C,NAME='ElmerCampaignStartClock')
    END SUBROUTINE
    SUBROUTINE ElmerCampaignGlobalPhase(phase,begin) BIND(C,NAME='ElmerCampaignGlobalPhase')
      IMPORT
      INTEGER(C_INT),VALUE :: phase,begin
    END SUBROUTINE
    SUBROUTINE ElmerCampaignCBegin(key,n,nnz,rows,cols,values,rhs,x0,var,method,prec,step,time,tol,limit,restart) &
        BIND(C,NAME='ElmerCampaignLinearBegin')
      IMPORT
      INTEGER(C_INTPTR_T),VALUE :: key
      INTEGER(C_INT),VALUE :: n,nnz,step,limit,restart
      INTEGER(C_INT),INTENT(IN) :: rows(*),cols(*)
      REAL(C_DOUBLE),INTENT(IN) :: values(*),rhs(*),x0(*)
      CHARACTER(C_CHAR),INTENT(IN) :: var(*),method(*),prec(*)
      REAL(C_DOUBLE),VALUE :: time,tol
    END SUBROUTINE
    SUBROUTINE ElmerCampaignLinearEnd(x) BIND(C,NAME='ElmerCampaignLinearEnd')
      IMPORT
      REAL(C_DOUBLE),INTENT(IN) :: x(*)
    END SUBROUTINE
    SUBROUTINE ElmerCampaignLinearFailure() BIND(C,NAME='ElmerCampaignLinearFailure')
    END SUBROUTINE
    SUBROUTINE ElmerCampaignAbortActive(message) BIND(C,NAME='ElmerCampaignAbortActive')
      IMPORT
      CHARACTER(C_CHAR),INTENT(IN) :: message(*)
    END SUBROUTINE
    SUBROUTINE ElmerCampaignLayoutInt(name,n,values) BIND(C,NAME='ElmerCampaignLayoutInt')
      IMPORT
      CHARACTER(C_CHAR),INTENT(IN) :: name(*)
      INTEGER(C_INT),VALUE :: n
      INTEGER(C_INT),INTENT(IN) :: values(*)
    END SUBROUTINE
    SUBROUTINE ElmerCampaignLayoutText(text) BIND(C,NAME='ElmerCampaignLayoutText')
      IMPORT
      CHARACTER(C_CHAR),INTENT(IN) :: text(*)
    END SUBROUTINE
    SUBROUTINE ElmerCampaignStatus(status,converged,iterations) BIND(C,NAME='ElmerCampaignStatus')
      IMPORT
      INTEGER(C_INT),VALUE :: status,converged,iterations
    END SUBROUTINE
    SUBROUTINE ElmerCampaignPhase(phase,begin) BIND(C,NAME='ElmerCampaignPhase')
      IMPORT
      INTEGER(C_INT),VALUE :: phase,begin
    END SUBROUTINE
    SUBROUTINE ElmerCampaignPermutation(kind,size,permutation) BIND(C,NAME='ElmerCampaignPermutation')
      IMPORT
      INTEGER(C_INT),VALUE :: kind,size
      INTEGER(C_INT),INTENT(IN) :: permutation(*)
    END SUBROUTINE
    SUBROUTINE ElmerCampaignScaling(method,rhs_scale,average_scale,n,diag) BIND(C,NAME='ElmerCampaignScaling')
      IMPORT
      INTEGER(C_INT),VALUE :: method,n
      REAL(C_DOUBLE),VALUE :: rhs_scale,average_scale
      REAL(C_DOUBLE),INTENT(IN) :: diag(*)
    END SUBROUTINE
    SUBROUTINE ElmerCampaignAssemblyBegin(key) BIND(C,NAME='ElmerCampaignAssemblyBegin')
      IMPORT
      INTEGER(C_INTPTR_T),VALUE :: key
    END SUBROUTINE
    SUBROUTINE ElmerCampaignBackendX0(n,x) BIND(C,NAME='ElmerCampaignBackendX0')
      IMPORT
      INTEGER(C_INT),VALUE :: n
      REAL(C_DOUBLE),INTENT(IN) :: x(*)
    END SUBROUTINE
  END INTERFACE
CONTAINS
  SUBROUTINE ElmerCampaignBegin(A,b,x,Solver)
    TYPE(Matrix_t) :: A
    TYPE(Solver_t),TARGET :: Solver
    REAL(KIND=dp) :: b(:),x(:)
    TYPE(Variable_t),POINTER :: variable
    CHARACTER(:),ALLOCATABLE :: name,method,prec
    REAL(C_DOUBLE) :: time,tol
    INTEGER(C_INT) :: step,limit,restart
    INTEGER :: i,j
    INTEGER(C_INT),ALLOCATABLE :: edge_nodes(:,:)
    CHARACTER(8) :: capture_mode
    CHARACTER(1024) :: line
    LOGICAL :: found
    CALL ElmerCampaignStartClock()
    name=''
    IF(ASSOCIATED(Solver%Variable)) name=GetVarName(Solver%Variable)
    method=ListGetString(Solver%Values,'Linear System Iterative Method',found)
    IF(.NOT.found) method=ListGetString(Solver%Values,'Linear System Solver',found)
    prec=ListGetString(Solver%Values,'Linear System Preconditioning',found)
    tol=ListGetConstReal(Solver%Values,'Linear System Convergence Tolerance',found)
    IF(.NOT.found) tol=-1
    limit=ListGetInteger(Solver%Values,'Linear System Max Iterations',found)
    IF(.NOT.found) limit=-1
    IF(ListGetLogical(Solver%Values,'Linear System Use Hypre',found)) THEN
      restart=ListGetInteger(Solver%Values,'HYPRE GmRes Dimension',found,DefValue=100)
    ELSE
      restart=ListGetInteger(Solver%Values,'Linear System GMRES Restart',found)
      IF(.NOT.found) restart=ListGetInteger(Solver%Values,'Linear System GCR Restart',found)
      IF(.NOT.found) restart=-1
    END IF
    step=0
    time=0
    IF(ASSOCIATED(Solver%Mesh)) THEN
      variable=>VariableGet(Solver%Mesh%Variables,'timestep')
      IF(ASSOCIATED(variable)) step=NINT(variable%Values(1))
      variable=>VariableGet(Solver%Mesh%Variables,'time')
      IF(ASSOCIATED(variable)) time=variable%Values(1)
    END IF
    CALL ElmerCampaignCBegin(INT(LOC(Solver),C_INTPTR_T),A%NumberOfRows,A%Rows(A%NumberOfRows+1)-1, &
        A%Rows,A%Cols,A%Values,b,x,name//C_NULL_CHAR,method//C_NULL_CHAR,prec//C_NULL_CHAR, &
        step,time,tol,limit,restart)
    IF(ASSOCIATED(Solver%Variable)) THEN
      IF(ASSOCIATED(Solver%Variable%Perm)) &
          CALL ElmerCampaignPermutation(1_C_INT,SIZE(Solver%Variable%Perm),Solver%Variable%Perm)
    END IF
    IF(ASSOCIATED(A%Perm)) CALL ElmerCampaignPermutation(2_C_INT,SIZE(A%Perm),A%Perm)
    CALL GET_ENVIRONMENT_VARIABLE('ELMER_CAMPAIGN_CAPTURE_SYSTEMS',capture_mode)
    IF(TRIM(capture_mode)=='1') THEN
      IF(ASSOCIATED(Solver%Mesh)) THEN
        CALL ElmerCampaignLayoutInt('mesh-counts'//C_NULL_CHAR,5_C_INT, &
            [Solver%Mesh%NumberOfNodes,Solver%Mesh%NumberOfEdges,Solver%Mesh%NumberOfFaces, &
             Solver%Mesh%NumberOfBulkElements,Solver%Mesh%NumberOfBoundaryElements])
        IF(ASSOCIATED(Solver%Mesh%Edges)) THEN
          ALLOCATE(edge_nodes(2,Solver%Mesh%NumberOfEdges))
          DO i=1,Solver%Mesh%NumberOfEdges
            edge_nodes(:,i)=Solver%Mesh%Edges(i)%NodeIndexes(1:2)
          END DO
          CALL ElmerCampaignLayoutInt('edge-node-pairs'//C_NULL_CHAR,INT(SIZE(edge_nodes),C_INT),edge_nodes)
          DEALLOCATE(edge_nodes)
        END IF
      END IF
      IF(ASSOCIATED(CurrentModel)) THEN
        IF(ASSOCIATED(CurrentModel%CircuitModel)) THEN
          IF(ASSOCIATED(CurrentModel%CircuitModel%Circuits)) THEN
            DO i=1,SIZE(CurrentModel%CircuitModel%Circuits)
              IF(ALLOCATED(CurrentModel%CircuitModel%Circuits(i)%names)) THEN
                DO j=1,SIZE(CurrentModel%CircuitModel%Circuits(i)%names)
                  WRITE(line,'(A,I0,A,I0,2A)') 'circuit=',i,' name_index=',j,' name=', &
                      TRIM(CurrentModel%CircuitModel%Circuits(i)%names(j))
                  CALL ElmerCampaignLayoutText(TRIM(line)//C_NULL_CHAR)
                END DO
              END IF
              IF(ALLOCATED(CurrentModel%CircuitModel%Circuits(i)%Perm)) THEN
                WRITE(line,'(A,I0)') 'circuit-permutation-',i
                CALL ElmerCampaignLayoutInt(TRIM(line)//C_NULL_CHAR, &
                    INT(SIZE(CurrentModel%CircuitModel%Circuits(i)%Perm),C_INT),CurrentModel%CircuitModel%Circuits(i)%Perm)
              END IF
            END DO
          END IF
        END IF
      END IF
    END IF
  END SUBROUTINE
  SUBROUTINE ElmerCampaignBeginAssembly(Solver)
    TYPE(Solver_t),TARGET,INTENT(IN) :: Solver
    CALL ElmerCampaignAssemblyBegin(INT(LOC(Solver),C_INTPTR_T))
  END SUBROUTINE
  SUBROUTINE ElmerCampaignSetScaling(A,scaled)
    TYPE(Matrix_t) :: A
    LOGICAL :: scaled
    REAL(C_DOUBLE) :: dummy(1)
    dummy=1
    IF(.NOT.scaled) THEN
      CALL ElmerCampaignScaling(0_C_INT,1.0_C_DOUBLE,1.0_C_DOUBLE,0_C_INT,dummy)
    ELSE IF(A%ScalingMethod==1) THEN
      IF(.NOT.ASSOCIATED(A%DiagScaling)) CALL Fatal('ElmerCampaign','Missing active diagonal scaling vector')
      CALL ElmerCampaignScaling(INT(A%ScalingMethod,C_INT),A%RhsScaling,A%AveScaling, &
          INT(A%NumberOfRows,C_INT),A%DiagScaling)
    ELSE
      CALL ElmerCampaignScaling(INT(A%ScalingMethod,C_INT),A%RhsScaling,A%AveScaling,0_C_INT,dummy)
    END IF
  END SUBROUTINE
END MODULE ElmerCampaignObserve
