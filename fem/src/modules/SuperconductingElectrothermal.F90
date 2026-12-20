!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
! *
! *  This program is free software; you can redistribute it and/or
! *  modify it under the terms of the GNU General Public License
! *  as published by the Free Software Foundation; either version 2
! *  of the License, or (at your option) any later version.
! *
! *  This program is distributed in the hope that it will be useful,
! *  but WITHOUT ANY WARRANTY; without even the implied warranty of
! *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! *  GNU General Public License for more details.
! *
! *  You should have received a copy of the GNU General Public License
! *  along with this program; if not, write to the Free Software
! *  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
! *
! *****************************************************************************/
!/******************************************************************************
! *
! *  Coupled superconducting electrothermal thin-film model.
! *
! *  Solves
! *    div(sigma(T) grad V) = 0
! *    rho c_p dT/dt - div(k grad T) = sigma(T) |grad V|^2 + Q - h_v (T - T_bath)
! *  with a smooth normal fraction
! *    f_n(T) = 1/2 (1 + tanh((T - T_c) / w)).
! *  The normal and superconducting conductivities are combined as
! *    sigma(T) = sigma_n f_n + sigma_s (1 - f_n).
! *
! *  The system is solved as a strongly coupled two-field problem
! *  (Temperature, Potential) with a Newton tangent including the Joule
! *  coupling; the outer Elmer nonlinear iteration controls convergence.
! *
! *  The diffuse normal-fraction transition follows the regularized hotspot
! *  model used for superconducting nanowires, for example Kerman et al.,
! *  Phys. Rev. B 79, 100509 (2009), arXiv:0812.0290, and Nguyen et al.,
! *  IEEE Trans. Appl. Supercond. 35(9), 1 (2025), arXiv:2508.02791.
! *
! *  Material properties are evaluated at the current nodal solution, but
! *  their temperature derivatives are not included in the Newton tangent.
! *  Constant scalar material properties give the full Newton convergence
! *  of this version.
! *
! *****************************************************************************/

!------------------------------------------------------------------------------
SUBROUTINE SuperconductingElectrothermalSolver_Init( Model, Solver, dt, TransientSimulation )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: Params
!------------------------------------------------------------------------------
  Params => GetSolverParams()
  CALL ListAddNewInteger( Params, 'Time derivative order', 1 )
  CALL ListAddNewString( Params, 'Nonlinear System Convergence Measure', 'solution' )
!------------------------------------------------------------------------------
END SUBROUTINE SuperconductingElectrothermalSolver_Init
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
SUBROUTINE SuperconductingElectrothermalSolver( Model, Solver, dt, TransientSimulation )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
  TYPE(Element_t), POINTER :: Element
  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(ValueList_t), POINTER :: Params
  LOGICAL :: Found, Converged, Diverged, NonCartesian, VecAsm, InitHandles
  INTEGER :: iter, NonlinIter, n, nd, t, active, col, nColours, nthr, allocstat
  REAL(KIND=dp) :: Norm, NonlinTol, RelativeChange
  CHARACTER(*), PARAMETER :: Caller = 'SuperconductingElectrothermal'

  TYPE :: ElectrothermalWork_t
    REAL(KIND=dp), ALLOCATABLE :: Basis(:,:), dBasisdx(:,:,:), DetJVec(:), Sol(:,:)
    REAL(KIND=dp), ALLOCATABLE :: B(:), dB(:,:), gB(:)
    REAL(KIND=dp), ALLOCATABLE :: MASS(:,:), STIFF(:,:), FORCE(:), Zero(:)
  END TYPE ElectrothermalWork_t
  TYPE :: ElectrothermalBoundaryWork_t
    REAL(KIND=dp), ALLOCATABLE :: Basis(:,:), dBasisdx(:,:,:), DetJVec(:)
    REAL(KIND=dp), ALLOCATABLE :: B(:), STIFF(:,:), FORCE(:), Zero(:)
  END TYPE ElectrothermalBoundaryWork_t
  TYPE(ElectrothermalWork_t), ALLOCATABLE, TARGET, SAVE :: Work(:)
  TYPE(ElectrothermalBoundaryWork_t), ALLOCATABLE, TARGET, SAVE :: BWork(:)

  TYPE(ValueHandle_t), ALLOCATABLE, SAVE :: &
      TK_h(:), TK_ALT_h(:), CP_h(:), RHO_h(:), SIG_N_h(:), SIG_ALT_h(:), &
      SIG_S_h(:), TC_h(:), W_h(:), HV_h(:), TB_h(:), HS_h(:), VOLHS_h(:), &
      HF_h(:), HT_h(:), ET_h(:), EF_h(:)
!------------------------------------------------------------------------------

  Mesh => Solver % Mesh
  Params => GetSolverParams()
  NonCartesian = ( CurrentCoordinateSystem() /= Cartesian )
  IF ( Solver % Variable % DOFs /= 2 ) CALL Fatal(Caller, &
      'Variable must have two degrees of freedom: Temperature and Potential')
  IF ( Solver % DG ) CALL Fatal(Caller, &
      'Discontinuous Galerkin elements are not supported')
  IF ( Mesh % MaxBDOFs > 0 ) CALL Fatal(Caller, &
      'Bubble elements are not supported; use nodal Lagrange elements')

  nthr = 1
  !$ nthr = omp_get_max_threads()
  IF (.NOT. ALLOCATED(TK_h)) THEN
    ALLOCATE(TK_h(nthr), TK_ALT_h(nthr), CP_h(nthr), RHO_h(nthr), &
        SIG_N_h(nthr), SIG_ALT_h(nthr), SIG_S_h(nthr), TC_h(nthr), W_h(nthr), &
        HV_h(nthr), TB_h(nthr), HS_h(nthr), VOLHS_h(nthr), &
        HF_h(nthr), HT_h(nthr), ET_h(nthr), EF_h(nthr), Work(nthr), BWork(nthr), &
        STAT=allocstat)
    IF (allocstat /= 0) CALL Fatal(Caller, 'Handler allocation failed')
  ELSE IF (SIZE(TK_h) < nthr) THEN
    CALL Fatal(Caller, 'OpenMP thread count increased between solver calls')
  END IF

  NonlinIter = GetInteger( Params, 'Nonlinear System Max Iterations', Found )
  IF (.NOT. Found) NonlinIter = 20
  NonlinTol = GetConstReal( Params, 'Nonlinear System Convergence Tolerance', Found )
  IF (.NOT. Found) NonlinTol = 1.0e-6_dp
  VecAsm = ListGetLogical( Params, 'Vector Assembly', Found )
  IF (.NOT. Found) VecAsm = (nthr > 1)
  Converged = .FALSE.
  Diverged = .FALSE.
  CALL DefaultStart()

  DO iter = 1, NonlinIter
    CALL DefaultInitialize()

    nColours = GetNOFColours(Solver)
    !$OMP PARALLEL SHARED(Solver, active, nColours, VecAsm, TransientSimulation) &
    !$OMP PRIVATE(t, Element, n, nd, col, InitHandles) DEFAULT(NONE)
    DO col = 1, nColours
      !$OMP SINGLE
      active = GetNOFActive(Solver)
      !$OMP END SINGLE
      InitHandles = .TRUE.
      !$OMP DO
      DO t = 1, active
        Element => GetActiveElement(t)
        n = GetElementNOFNodes(Element)
        nd = GetElementNOFDOFs(Element)
        CALL LocalMatrix( Element, n, nd, VecAsm, InitHandles )
      END DO
      !$OMP END DO
    END DO
    !$OMP END PARALLEL
    CALL DefaultFinishBulkAssembly()

    nColours = GetNOFBoundaryColours(Solver)
    !$OMP PARALLEL SHARED(Solver, active, nColours, VecAsm) &
    !$OMP PRIVATE(t, Element, n, nd, col, InitHandles) DEFAULT(NONE)
    DO col = 1, nColours
      !$OMP SINGLE
      active = GetNOFBoundaryActive(Solver)
      !$OMP END SINGLE
      InitHandles = .TRUE.
      !$OMP DO
      DO t = 1, active
        Element => GetBoundaryElement(t)
        IF (ActiveBoundaryElement(Element)) THEN
          n = GetElementNOFNodes(Element)
          nd = GetElementNOFDOFs(Element)
          CALL BoundaryLocalMatrix( Element, n, nd, VecAsm, InitHandles )
        END IF
      END DO
      !$OMP END DO
    END DO
    !$OMP END PARALLEL
    CALL DefaultFinishBoundaryAssembly()
    CALL DefaultFinishAssembly()
    CALL DefaultDirichletBCs()

    Norm = DefaultSolve()
    RelativeChange = Solver % Variable % NonlinChange
    IF (RelativeChange /= RelativeChange) CALL Fatal(Caller, &
        'Nonlinear convergence measure is NaN')
    IF (Solver % Variable % NonlinConverged == 2) THEN
      Diverged = .TRUE.
      EXIT
    END IF
    IF (DefaultConverged(Solver) .OR. RelativeChange < NonlinTol) THEN
      Converged = .TRUE.
      EXIT
    END IF
  END DO

  IF (.NOT. Converged) THEN
    IF (Diverged) THEN
      CALL Warn(Caller, 'Nonlinear iteration diverged')
    ELSE
      CALL Warn(Caller, 'Nonlinear iteration did not converge')
    END IF
  END IF
  CALL DefaultFinish(Solver)

CONTAINS

!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrix( Element, n, nd, VecAsm, InitHandles )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: n, nd
    LOGICAL, INTENT(IN) :: VecAsm
    LOGICAL, INTENT(INOUT) :: InitHandles
!------------------------------------------------------------------------------
    TYPE(ElectrothermalWork_t), POINTER :: WS
    TYPE(Nodes_t) :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp), POINTER :: TkPtr(:), CpPtr(:), RhoPtr(:), SigNPtr(:), SigSPtr(:), &
         TcPtr(:), WidthPtr(:), HVPtr(:), TBPtr(:), SrcPtr(:)
    REAL(KIND=dp) :: weight, x, y, zcoord, temp, gradV(3), gradv_dot, &
         k, rho_cp, h, htb, qsrc, sig_n, sig_s, sigma, sigma_prime, fn, z, wv, &
         bp, bq, gp, gpq
    LOGICAL :: Stat, Found, FoundTk, FoundCp, FoundRho, FoundSigN, FoundSigS, &
         FoundTc, FoundW, FoundHv, FoundTb, FoundHs, MassSource
    INTEGER :: tid, t, p, q, i, j, ngp, allocstat
!------------------------------------------------------------------------------

    IF (nd /= n) CALL Fatal(Caller, 'Only nodal Lagrange elements are supported')
    tid = 1
    !$ tid = omp_get_thread_num() + 1

    ASSOCIATE( &
        TK_h => TK_h(tid), TK_ALT_h => TK_ALT_h(tid), CP_h => CP_h(tid), &
        RHO_h => RHO_h(tid), SIG_N_h => SIG_N_h(tid), SIG_ALT_h => SIG_ALT_h(tid), &
        SIG_S_h => SIG_S_h(tid), TC_h => TC_h(tid), W_h => W_h(tid), &
        HV_h => HV_h(tid), TB_h => TB_h(tid), HS_h => HS_h(tid), VOLHS_h => VOLHS_h(tid) )

    IF (InitHandles) THEN
      CALL ListInitElementKeyword( TK_h, 'Material', 'Thermal Conductivity' )
      CALL ListInitElementKeyword( TK_ALT_h, 'Material', 'Heat Conductivity' )
      CALL ListInitElementKeyword( CP_h, 'Material', 'Heat Capacity' )
      CALL ListInitElementKeyword( RHO_h, 'Material', 'Density' )
      CALL ListInitElementKeyword( SIG_N_h, 'Material', 'Normal Electric Conductivity' )
      CALL ListInitElementKeyword( SIG_ALT_h, 'Material', 'Electric Conductivity' )
      CALL ListInitElementKeyword( SIG_S_h, 'Material', 'Superconducting Electric Conductivity' )
      CALL ListInitElementKeyword( TC_h, 'Material', 'Critical Temperature' )
      CALL ListInitElementKeyword( W_h, 'Material', 'Transition Width' )
      CALL ListInitElementKeyword( HV_h, 'Material', 'Substrate Thermal Conductance' )
      CALL ListInitElementKeyword( TB_h, 'Material', 'Bath Temperature' )
      CALL ListInitElementKeyword( HS_h, 'Body Force', 'Heat Source' )
      CALL ListInitElementKeyword( VOLHS_h, 'Body Force', 'Volumetric Heat Source' )
      InitHandles = .FALSE.
    END IF

    CALL GetElementNodesVec( Nodes, UElement=Element )
    IP = GaussPoints( Element )
    ngp = IP % n
    WS => Work(tid)

    IF (.NOT. ALLOCATED(WS % MASS)) THEN
      ALLOCATE(WS % Basis(ngp,nd), WS % dBasisdx(ngp,nd,3), WS % DetJVec(ngp), &
          WS % Sol(2,nd), WS % B(nd), WS % dB(nd,3), WS % gB(nd), &
          WS % MASS(2*nd,2*nd), WS % STIFF(2*nd,2*nd), &
          WS % FORCE(2*nd), WS % Zero(ngp), STAT=allocstat)
    ELSE IF (SIZE(WS % Basis,1) /= ngp .OR. SIZE(WS % Basis,2) /= nd .OR. &
             SIZE(WS % MASS,1) /= 2*nd .OR. SIZE(WS % ZERO) /= ngp .OR. &
             SIZE(WS % B) /= nd) THEN
      DEALLOCATE(WS % Basis, WS % dBasisdx, WS % DetJVec, WS % Sol, &
          WS % B, WS % dB, WS % gB, WS % MASS, WS % STIFF, WS % FORCE, WS % Zero)
      ALLOCATE(WS % Basis(ngp,nd), WS % dBasisdx(ngp,nd,3), WS % DetJVec(ngp), &
          WS % Sol(2,nd), WS % B(nd), WS % dB(nd,3), WS % gB(nd), &
          WS % MASS(2*nd,2*nd), WS % STIFF(2*nd,2*nd), &
          WS % FORCE(2*nd), WS % Zero(ngp), STAT=allocstat)
    ELSE
      allocstat = 0
    END IF
    IF (allocstat /= 0) CALL Fatal(Caller, 'Local storage allocation failed')
    WS % Zero = 0.0_dp

    stat = ElementInfoVec( Element, Nodes, ngp, IP % U, IP % V, IP % W, &
        WS % DetJVec, nd, WS % Basis, WS % dBasisdx )
    IF (.NOT. stat) RETURN
    CALL GetVectorLocalSolution( WS % Sol, UElement=Element )

    TkPtr => ListGetElementRealVec( TK_h, ngp, WS % Basis, Element, FoundTk )
    IF (.NOT. FoundTk) THEN
      TkPtr => ListGetElementRealVec( TK_ALT_h, ngp, WS % Basis, Element, FoundTk )
    END IF
    IF (.NOT. FoundTk) CALL Fatal(Caller, &
        'Thermal Conductivity or Heat Conductivity missing in material')

    CpPtr => ListGetElementRealVec( CP_h, ngp, WS % Basis, Element, FoundCp )
    IF (.NOT. FoundCp) CALL Fatal(Caller, 'Heat Capacity missing in material')
    RhoPtr => ListGetElementRealVec( RHO_h, ngp, WS % Basis, Element, FoundRho )
    IF (.NOT. FoundRho) CALL Fatal(Caller, 'Density missing in material')

    SigNPtr => ListGetElementRealVec( SIG_N_h, ngp, WS % Basis, Element, FoundSigN )
    IF (.NOT. FoundSigN) THEN
      SigNPtr => ListGetElementRealVec( SIG_ALT_h, ngp, WS % Basis, Element, FoundSigN )
    END IF
    IF (.NOT. FoundSigN) CALL Fatal(Caller, &
        'Normal Electric Conductivity or Electric Conductivity missing in material')

    SigSPtr => ListGetElementRealVec( SIG_S_h, ngp, WS % Basis, Element, FoundSigS )
    TcPtr => ListGetElementRealVec( TC_h, ngp, WS % Basis, Element, FoundTc )
    WidthPtr => ListGetElementRealVec( W_h, ngp, WS % Basis, Element, FoundW )
    IF (FoundTc .AND. .NOT. FoundSigS) CALL Fatal(Caller, &
        'Superconducting Electric Conductivity required with Critical Temperature')
    IF (FoundSigS .AND. .NOT. FoundTc) CALL Fatal(Caller, &
        'Superconducting Electric Conductivity requires Critical Temperature')
    IF (FoundTc .AND. .NOT. FoundW) CALL Fatal(Caller, &
        'Transition Width required with Critical Temperature')

    HVPtr => ListGetElementRealVec( HV_h, ngp, WS % Basis, Element, FoundHv )
    IF (.NOT. FoundHv) HVPtr => WS % Zero
    TBPtr => ListGetElementRealVec( TB_h, ngp, WS % Basis, Element, FoundTb )
    IF (.NOT. FoundTb) TBPtr => WS % Zero
    IF (ANY(HVPtr(1:ngp) > 0.0_dp) .AND. .NOT. FoundTb) CALL Fatal(Caller, &
        'Bath Temperature required with positive Substrate Thermal Conductance')

    MassSource = .FALSE.
    SrcPtr => ListGetElementRealVec( HS_h, ngp, WS % Basis, Element, FoundHs )
    IF (FoundHs) THEN
      MassSource = .TRUE.
    ELSE
      SrcPtr => ListGetElementRealVec( VOLHS_h, ngp, WS % Basis, Element, FoundHs )
      IF (.NOT. FoundHs) SrcPtr => WS % Zero
    END IF

    IF (ANY(TkPtr(1:ngp) <= 0.0_dp)) CALL Fatal(Caller, 'Thermal Conductivity must be positive')
    IF (ANY(HVPtr(1:ngp) < 0.0_dp)) CALL Fatal(Caller, &
        'Substrate Thermal Conductance must be non-negative')
    IF (ANY(CpPtr(1:ngp) <= 0.0_dp)) CALL Fatal(Caller, 'Heat Capacity must be positive')
    IF (ANY(RhoPtr(1:ngp) <= 0.0_dp)) CALL Fatal(Caller, 'Density must be positive')
    IF (ANY(SigNPtr(1:ngp) <= 0.0_dp)) CALL Fatal(Caller, &
        'Normal Electric Conductivity must be positive')
    IF (FoundTc) THEN
      IF (ANY(SigSPtr(1:ngp) <= 0.0_dp)) CALL Fatal(Caller, &
          'Superconducting Electric Conductivity must be positive')
      IF (ANY(WidthPtr(1:ngp) <= 0.0_dp)) CALL Fatal(Caller, &
          'Transition Width must be positive')
    END IF

    WS % MASS = 0.0_dp
    WS % STIFF = 0.0_dp
    WS % FORCE = 0.0_dp

    DO t = 1, ngp
      !$OMP SIMD
      DO q = 1, nd
        WS % B(q) = WS % Basis(t,q)
        WS % dB(q,1) = WS % dBasisdx(t,q,1)
        WS % dB(q,2) = WS % dBasisdx(t,q,2)
        WS % dB(q,3) = WS % dBasisdx(t,q,3)
      END DO

      weight = IP % s(t) * WS % DetJVec(t)
      IF (NonCartesian) THEN
        x = SUM(WS % B(1:n) * Nodes % x(1:n))
        y = SUM(WS % B(1:n) * Nodes % y(1:n))
        zcoord = SUM(WS % B(1:n) * Nodes % z(1:n))
        weight = weight * CoordinateSqrtMetric(x, y, zcoord)
      END IF

      temp = SUM(WS % B(1:nd) * WS % Sol(1,1:nd))
      gradV(1) = SUM(WS % Sol(2,1:nd) * WS % dB(1:nd,1))
      gradV(2) = SUM(WS % Sol(2,1:nd) * WS % dB(1:nd,2))
      gradV(3) = SUM(WS % Sol(2,1:nd) * WS % dB(1:nd,3))
      gradv_dot = SUM(gradV * gradV)
      !$OMP SIMD
      DO q = 1, nd
        WS % gB(q) = gradV(1) * WS % dB(q,1) + gradV(2) * WS % dB(q,2) + &
            gradV(3) * WS % dB(q,3)
      END DO
      k = TkPtr(t)
      rho_cp = RhoPtr(t) * CpPtr(t)
      h = HVPtr(t)
      htb = h * TBPtr(t)
      qsrc = SrcPtr(t)
      IF (MassSource) qsrc = qsrc * RhoPtr(t)

      sig_n = SigNPtr(t)
      sigma = sig_n
      sigma_prime = 0.0_dp
      IF (FoundTc) THEN
        sig_s = SigSPtr(t)
        wv = WidthPtr(t)
        z = (temp - TcPtr(t)) / wv
        fn = 0.5_dp * (1.0_dp + TANH(z))
        sigma = sig_n * fn + sig_s * (1.0_dp - fn)
        IF (ABS(z) < 40.0_dp) THEN
          sigma_prime = (sig_n - sig_s) * 0.5_dp / wv * (1.0_dp - TANH(z)**2)
        END IF
      END IF

      DO p = 1, nd
        i = 2*(p-1)
        bp = WS % B(p)
        gp = WS % gB(p)
        !$OMP SIMD PRIVATE(j,bq,gpq)
        DO q = 1, nd
          j = 2*(q-1)
          bq = WS % B(q)
          gpq = WS % dB(q,1) * WS % dB(p,1) + WS % dB(q,2) * WS % dB(p,2) + &
              WS % dB(q,3) * WS % dB(p,3)
          WS % STIFF(i+1,j+1) = WS % STIFF(i+1,j+1) + weight * ( &
              k * gpq + h * bq * bp - sigma_prime * gradv_dot * bq * bp )
          WS % MASS(i+1,j+1) = WS % MASS(i+1,j+1) + weight * rho_cp * bq * bp
          WS % STIFF(i+1,j+2) = WS % STIFF(i+1,j+2) - weight * 2.0_dp * sigma * &
              WS % gB(q) * bp
          WS % STIFF(i+2,j+1) = WS % STIFF(i+2,j+1) + weight * sigma_prime * gp * bq
          WS % STIFF(i+2,j+2) = WS % STIFF(i+2,j+2) + weight * sigma * gpq
        END DO

        WS % FORCE(i+1) = WS % FORCE(i+1) + weight * ( &
            -sigma_prime * temp * gradv_dot - sigma * gradv_dot + htb + qsrc) * bp
        WS % FORCE(i+2) = WS % FORCE(i+2) + weight * sigma_prime * temp * gp
      END DO
    END DO

    IF (TransientSimulation) CALL Default1stOrderTime( WS % MASS, WS % STIFF, WS % FORCE, &
        UElement=Element )
    CALL DefaultUpdateEquations( WS % STIFF, WS % FORCE, UElement=Element, &
        VecAssembly=VecAsm )
    END ASSOCIATE
!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrix

!------------------------------------------------------------------------------
  SUBROUTINE BoundaryLocalMatrix( Element, n, nd, VecAsm, InitHandles )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: n, nd
    LOGICAL, INTENT(IN) :: VecAsm
    LOGICAL, INTENT(INOUT) :: InitHandles
!------------------------------------------------------------------------------
    TYPE(ElectrothermalBoundaryWork_t), POINTER :: BWS
    TYPE(Nodes_t) :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp), POINTER :: HFPtr(:), HTPtr(:), ETPtr(:), EFPtr(:)
    REAL(KIND=dp) :: weight, x, y, zcoord, hf, ht, et, ef, bp
    LOGICAL :: Stat, Found, FoundHf, FoundHt, FoundEt, FoundEf
    INTEGER :: tid, t, p, q, i, j, ngp, allocstat
    TYPE(ValueList_t), POINTER :: BC
!------------------------------------------------------------------------------

    IF (nd /= n) CALL Fatal(Caller, 'Only nodal Lagrange elements are supported')
    BC => GetBC( Element )
    IF (.NOT. ASSOCIATED(BC)) RETURN

    tid = 1
    !$ tid = omp_get_thread_num() + 1

    ASSOCIATE( HF_h => HF_h(tid), HT_h => HT_h(tid), ET_h => ET_h(tid), EF_h => EF_h(tid) )
    IF (InitHandles) THEN
      CALL ListInitElementKeyword( HF_h, 'Boundary Condition', 'Heat Flux' )
      CALL ListInitElementKeyword( HT_h, 'Boundary Condition', 'Heat Transfer Coefficient' )
      CALL ListInitElementKeyword( ET_h, 'Boundary Condition', 'External Temperature' )
      CALL ListInitElementKeyword( EF_h, 'Boundary Condition', 'Electric Flux' )
      InitHandles = .FALSE.
    END IF

    CALL GetElementNodesVec( Nodes, UElement=Element )
    IP = GaussPoints( Element )
    ngp = IP % n
    BWS => BWork(tid)

    IF (.NOT. ALLOCATED(BWS % STIFF)) THEN
      ALLOCATE(BWS % Basis(ngp,nd), BWS % dBasisdx(ngp,nd,3), BWS % DetJVec(ngp), &
          BWS % B(nd), BWS % STIFF(2*nd,2*nd), BWS % FORCE(2*nd), &
          BWS % Zero(ngp), STAT=allocstat)
    ELSE IF (SIZE(BWS % Basis,1) /= ngp .OR. SIZE(BWS % Basis,2) /= nd .OR. &
             SIZE(BWS % STIFF,1) /= 2*nd .OR. SIZE(BWS % B) /= nd .OR. &
             SIZE(BWS % Zero) /= ngp) THEN
      DEALLOCATE(BWS % Basis, BWS % dBasisdx, BWS % DetJVec, BWS % B, &
          BWS % STIFF, BWS % FORCE, BWS % Zero)
      ALLOCATE(BWS % Basis(ngp,nd), BWS % dBasisdx(ngp,nd,3), BWS % DetJVec(ngp), &
          BWS % B(nd), BWS % STIFF(2*nd,2*nd), BWS % FORCE(2*nd), &
          BWS % Zero(ngp), STAT=allocstat)
    ELSE
      allocstat = 0
    END IF
    IF (allocstat /= 0) CALL Fatal(Caller, 'Local storage allocation failed')
    BWS % Zero = 0.0_dp

    stat = ElementInfoVec( Element, Nodes, ngp, IP % U, IP % V, IP % W, &
        BWS % DetJVec, nd, BWS % Basis, BWS % dBasisdx )
    IF (.NOT. stat) RETURN

    HFPtr => ListGetElementRealVec( HF_h, ngp, BWS % Basis, Element, FoundHf )
    IF (.NOT. FoundHf) HFPtr => BWS % Zero
    HTPtr => ListGetElementRealVec( HT_h, ngp, BWS % Basis, Element, FoundHt )
    IF (.NOT. FoundHt) HTPtr => BWS % Zero
    ETPtr => ListGetElementRealVec( ET_h, ngp, BWS % Basis, Element, FoundEt )
    IF (.NOT. FoundEt) ETPtr => BWS % Zero
    EFPtr => ListGetElementRealVec( EF_h, ngp, BWS % Basis, Element, FoundEf )
    IF (.NOT. FoundEf) EFPtr => BWS % Zero

    BWS % STIFF = 0.0_dp
    BWS % FORCE = 0.0_dp

    DO t = 1, ngp
      !$OMP SIMD
      DO q = 1, nd
        BWS % B(q) = BWS % Basis(t,q)
      END DO
      weight = IP % s(t) * BWS % DetJVec(t)
      IF (NonCartesian) THEN
        x = SUM(BWS % B(1:n) * Nodes % x(1:n))
        y = SUM(BWS % B(1:n) * Nodes % y(1:n))
        zcoord = SUM(BWS % B(1:n) * Nodes % z(1:n))
        weight = weight * CoordinateSqrtMetric(x, y, zcoord)
      END IF

      hf = HFPtr(t)
      ht = HTPtr(t)
      et = ETPtr(t)
      ef = EFPtr(t)

      DO p = 1, nd
        i = 2*(p-1)
        bp = BWS % B(p)
        !$OMP SIMD PRIVATE(j)
        DO q = 1, nd
          j = 2*(q-1)
          BWS % STIFF(i+1,j+1) = BWS % STIFF(i+1,j+1) + weight * ht * BWS % B(q) * bp
        END DO
        BWS % FORCE(i+1) = BWS % FORCE(i+1) + weight * (hf + ht * et) * bp
        BWS % FORCE(i+2) = BWS % FORCE(i+2) + weight * ef * bp
      END DO
    END DO

    CALL DefaultUpdateEquations( BWS % STIFF, BWS % FORCE, UElement=Element, &
        VecAssembly=VecAsm )
    END ASSOCIATE
!------------------------------------------------------------------------------
  END SUBROUTINE BoundaryLocalMatrix

!------------------------------------------------------------------------------
END SUBROUTINE SuperconductingElectrothermalSolver
!------------------------------------------------------------------------------
