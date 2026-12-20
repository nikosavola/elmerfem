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
! *    rho c_p dT/dt - div(k grad T) = sigma(T) |grad V|^2 - h_v (T - T_bath)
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
! *  Constant properties give the full Newton convergence of this version.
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
  LOGICAL :: Found, Converged, Diverged, NonCartesian
  INTEGER :: iter, NonlinIter, n, nd
  REAL(KIND=dp) :: Norm, NonlinTol, RelativeChange
!------------------------------------------------------------------------------

  Mesh => Solver % Mesh
  Params => GetSolverParams()
  NonCartesian = ( CurrentCoordinateSystem() /= Cartesian )
  IF ( Mesh % MaxBDOFs > 0 ) CALL Fatal('SuperconductingElectrothermal', &
      'Bubble elements are not supported; use nodal Lagrange elements')

  NonlinIter = GetInteger( Params, 'Nonlinear System Max Iterations', Found )
  IF (.NOT. Found) NonlinIter = 20
  NonlinTol = GetConstReal( Params, 'Nonlinear System Convergence Tolerance', Found )
  IF (.NOT. Found) NonlinTol = 1.0e-6_dp
  Converged = .FALSE.
  Diverged = .FALSE.
  DO iter = 1, NonlinIter
    CALL DefaultInitialize()
    HelperLoop: BLOCK
      INTEGER :: tt
      DO tt = 1, GetNOFActive()
        Element => GetActiveElement(tt)
        n  = GetElementNOFNodes(Element)
        nd = GetElementNOFDOFs(Element)
        CALL LocalMatrix( Element, n, nd )
      END DO
    END BLOCK HelperLoop
    CALL DefaultFinishBulkAssembly()

    HelperLoop2: BLOCK
      INTEGER :: tt
      DO tt = 1, GetNOFBoundaryElements()
        Element => GetBoundaryElement(tt)
        IF (.NOT. ActiveBoundaryElement(Element)) CYCLE
        n  = GetElementNOFNodes(Element)
        nd = GetElementNOFDOFs(Element)
        CALL BoundaryLocalMatrix( Element, n, nd )
      END DO
    END BLOCK HelperLoop2

    CALL DefaultFinishBoundaryAssembly()
    CALL DefaultFinishAssembly()
    CALL DefaultDirichletBCs()

    Norm = DefaultSolve()
    RelativeChange = Solver % Variable % NonlinChange
    IF (RelativeChange /= RelativeChange) CALL Fatal('SuperconductingElectrothermal', &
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
      CALL Warn('SuperconductingElectrothermal', 'Nonlinear iteration diverged')
    ELSE
      CALL Warn('SuperconductingElectrothermal', 'Nonlinear iteration did not converge')
    END IF
  END IF
  CALL DefaultFinish(Solver)

CONTAINS

!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrix( Element, n, nd )
!------------------------------------------------------------------------------
    TYPE(Element_t) :: Element
    INTEGER :: n, nd
!------------------------------------------------------------------------------
    REAL(KIND=dp), TARGET :: MASS(2*nd,2*nd), STIFF(2*nd,2*nd), FORCE(2*nd)
    REAL(KIND=dp), POINTER :: A(:,:), M(:,:)
    REAL(KIND=dp) :: Basis(nd), dBasisdx(nd,3), DetJ
    REAL(KIND=dp) :: SOL(2,nd)
    REAL(KIND=dp) :: TK(n), CP(n), RHO(n), SIG_N(n), SIG_S(n), TC(n), W(n), &
         HV(n), TB(n), HS(n)
    REAL(KIND=dp) :: s, Temp, sigma, sigma_prime, fn, z, wv, gradV(3), &
         hs_val, hvv, tbv, gradv_dot, x, y, zcoord
    LOGICAL :: Stat, FoundTk, FoundCp, FoundRho, FoundSigN, FoundSigS, &
         FoundTc, FoundW, FoundHv, FoundTb, FoundHs, Found
    INTEGER :: i, j, p, q, t
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t) :: Nodes
    TYPE(ValueList_t), POINTER :: Mat, BF
!------------------------------------------------------------------------------

    CALL GetElementNodes( Nodes, Element )
    Mat => GetMaterial( Element )
    BF => GetBodyForce( Element )

    IF (.NOT. ASSOCIATED(Mat)) CALL Fatal('SuperconductingElectrothermal', 'No material')
    CALL GetVectorLocalSolution( SOL, UElement=Element )

    TK(1:n) = GetReal( Mat, 'Thermal Conductivity', FoundTk, Element )
    IF (.NOT. FoundTk) TK(1:n) = GetReal( Mat, 'Heat Conductivity', FoundTk, Element )
    IF (.NOT. FoundTk) CALL Fatal('SuperconductingElectrothermal', &
        'Thermal Conductivity or Heat Conductivity missing in material')

    CP(1:n) = GetReal( Mat, 'Heat Capacity', FoundCp, Element )
    IF (.NOT. FoundCp) CALL Fatal('SuperconductingElectrothermal', &
        'Heat Capacity missing in material')
    RHO(1:n) = GetReal( Mat, 'Density', FoundRho, Element )
    IF (.NOT. FoundRho) CALL Fatal('SuperconductingElectrothermal', &
        'Density missing in material')

    SIG_N(1:n) = GetReal( Mat, 'Normal Electric Conductivity', FoundSigN, Element )
    IF (.NOT. FoundSigN) SIG_N(1:n) = GetReal( Mat, 'Electric Conductivity', FoundSigN, Element )
    IF (.NOT. FoundSigN) CALL Fatal('SuperconductingElectrothermal', &
        'Normal Electric Conductivity or Electric Conductivity missing in material')

    SIG_S(1:n) = GetReal( Mat, 'Superconducting Electric Conductivity', FoundSigS, Element )
    TC(1:n) = GetReal( Mat, 'Critical Temperature', FoundTc, Element )
    IF (FoundTc .AND. .NOT. FoundSigS) CALL Fatal('SuperconductingElectrothermal', &
        'Superconducting Electric Conductivity required with Critical Temperature')
    IF (FoundSigS .AND. .NOT. FoundTc) CALL Fatal('SuperconductingElectrothermal', &
        'Superconducting Electric Conductivity requires Critical Temperature')

    W(1:n) = GetReal( Mat, 'Transition Width', FoundW, Element )
    IF (FoundTc .AND. .NOT. FoundW) CALL Fatal('SuperconductingElectrothermal', &
        'Transition Width required with Critical Temperature')

    HV(1:n) = GetReal( Mat, 'Substrate Thermal Conductance', FoundHv, Element )
    IF (.NOT. FoundHv) HV(1:n) = 0.0_dp
    TB(1:n) = GetReal( Mat, 'Bath Temperature', FoundTb, Element )
    IF (.NOT. FoundTb) TB(1:n) = 0.0_dp
    IF (ANY(HV(1:n) > 0.0_dp) .AND. .NOT. FoundTb) CALL Fatal('SuperconductingElectrothermal', &
        'Bath Temperature required with positive Substrate Thermal Conductance')

    IF (ANY(TK(1:n) <= 0.0_dp)) CALL Fatal('SuperconductingElectrothermal', &
        'Thermal Conductivity must be positive')
    IF (ANY(HV(1:n) < 0.0_dp)) CALL Fatal('SuperconductingElectrothermal', &
        'Substrate Thermal Conductance must be non-negative')
    IF (ANY(CP(1:n) <= 0.0_dp)) CALL Fatal('SuperconductingElectrothermal', &
        'Heat Capacity must be positive')
    IF (ANY(RHO(1:n) <= 0.0_dp)) CALL Fatal('SuperconductingElectrothermal', &
        'Density must be positive')
    IF (ANY(SIG_N(1:n) <= 0.0_dp)) CALL Fatal('SuperconductingElectrothermal', &
        'Normal Electric Conductivity must be positive')
    IF (FoundTc .AND. ANY(SIG_S(1:n) <= 0.0_dp)) CALL Fatal('SuperconductingElectrothermal', &
        'Superconducting Electric Conductivity must be positive')
    IF (FoundTc .AND. ANY(W(1:n) <= 0.0_dp)) CALL Fatal('SuperconductingElectrothermal', &
        'Transition Width must be positive')

    HS(1:n) = 0.0_dp
    IF (ASSOCIATED(BF)) THEN
      HS(1:n) = GetReal( BF, 'Heat Source', FoundHs, Element )
      IF (FoundHs) THEN
        HS(1:n) = HS(1:n) * RHO(1:n)
      ELSE
        HS(1:n) = GetReal( BF, 'Volumetric Heat Source', FoundHs, Element )
        IF (.NOT. FoundHs) HS(1:n) = 0.0_dp
      END IF
    END IF

    MASS = 0.0_dp
    STIFF = 0.0_dp
    FORCE = 0.0_dp

    IP = GaussPoints( Element )
    DO t = 1, IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), &
                          detJ, Basis, dBasisdx )
      IF (.NOT. stat) CYCLE
      s = IP % s(t) * detJ
      IF (NonCartesian) THEN
        x = SUM(Nodes % x(1:n) * Basis(1:n))
        y = SUM(Nodes % y(1:n) * Basis(1:n))
        zcoord = SUM(Nodes % z(1:n) * Basis(1:n))
        s = s * CoordinateSqrtMetric(x, y, zcoord)
      END IF

      Temp = SUM(Basis(1:nd) * SOL(1,1:nd))
      gradV = MATMUL(SOL(2,1:nd), dBasisdx(1:nd,:))

      sigma = SUM(Basis(1:n) * SIG_N(1:n))
      sigma_prime = 0.0_dp
      IF (FoundTc) THEN
        wv = SUM(Basis(1:n) * W(1:n))
        z = (Temp - SUM(Basis(1:n) * TC(1:n))) / wv
        fn = 0.5_dp * (1.0_dp + TANH(z))
        sigma = SUM(Basis(1:n) * SIG_N(1:n)) * fn + &
                SUM(Basis(1:n) * SIG_S(1:n)) * (1.0_dp - fn)
        IF (ABS(z) < 40.0_dp) THEN
          sigma_prime = (SUM(Basis(1:n) * SIG_N(1:n)) - &
                         SUM(Basis(1:n) * SIG_S(1:n))) * 0.5_dp / wv * &
                         (1.0_dp - TANH(z)**2)
        END IF
      END IF

      hs_val = SUM(Basis(1:n) * HS(1:n))
      hvv = SUM(Basis(1:n) * HV(1:n))
      tbv = SUM(Basis(1:n) * TB(1:n))
      gradv_dot = SUM(gradV * gradV)

      DO p = 1, nd
        i = 2*(p-1)
        DO q = 1, nd
          j = 2*(q-1)
          A => STIFF(i+1:i+2,j+1:j+2)
          M => MASS(i+1:i+2,j+1:j+2)

          ! Newton tangent of the thermal equation.
          A(1,1) = A(1,1) + s * ( &
              SUM(Basis(1:n) * TK(1:n)) * SUM(dBasisdx(q,1:3) * dBasisdx(p,1:3)) + &
              hvv * Basis(q) * Basis(p) - &
              sigma_prime * gradv_dot * Basis(q) * Basis(p) )
          M(1,1) = M(1,1) + s * SUM(Basis(1:n) * RHO(1:n)) * &
              SUM(Basis(1:n) * CP(1:n)) * Basis(q) * Basis(p)

          ! Coupling between Joule heating and both fields.
          A(1,2) = A(1,2) - s * 2.0_dp * sigma * &
              SUM(gradV * dBasisdx(q,1:3)) * Basis(p)
          A(2,1) = A(2,1) + s * sigma_prime * &
              SUM(gradV * dBasisdx(p,1:3)) * Basis(q)

          ! Electrical block.
          A(2,2) = A(2,2) + s * sigma * SUM(dBasisdx(q,1:3) * dBasisdx(p,1:3))
        END DO

        ! J(u_old) u_old - R(u_old) for the Newton right-hand side.
        FORCE(i+1) = FORCE(i+1) + s * ( &
            -sigma_prime * Temp * gradv_dot - sigma * gradv_dot + &
            hvv * tbv + hs_val) * Basis(p)
        FORCE(i+2) = FORCE(i+2) + s * sigma_prime * Temp * &
            SUM(gradV * dBasisdx(p,1:3))
      END DO
    END DO

    IF (TransientSimulation) CALL Default1stOrderTime( MASS, STIFF, FORCE, UElement=Element )
    CALL DefaultUpdateEquations( STIFF, FORCE, UElement=Element )
!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrix

!------------------------------------------------------------------------------
  SUBROUTINE BoundaryLocalMatrix( Element, n, nd )
!------------------------------------------------------------------------------
    TYPE(Element_t) :: Element
    INTEGER :: n, nd
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: MASS(2*nd,2*nd), STIFF(2*nd,2*nd), FORCE(2*nd)
    REAL(KIND=dp) :: Basis(nd), dBasisdx(nd,3), DetJ, s, x, y, zcoord
    REAL(KIND=dp) :: HF(n), HT(n), ET(n), EF(n)
    LOGICAL :: Stat, Found, FoundHf, FoundHt, FoundEt, FoundEf
    INTEGER :: i, j, p, q, t
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t) :: Nodes
    TYPE(ValueList_t), POINTER :: BC
!------------------------------------------------------------------------------

    BC => GetBC( Element )
    IF (.NOT. ASSOCIATED(BC)) RETURN

    CALL GetElementNodes( Nodes, Element )

    HF(1:n) = GetReal( BC, 'Heat Flux', FoundHf, Element )
    IF (.NOT. FoundHf) HF(1:n) = 0.0_dp
    HT(1:n) = GetReal( BC, 'Heat Transfer Coefficient', FoundHt, Element )
    IF (.NOT. FoundHt) HT(1:n) = 0.0_dp
    ET(1:n) = GetReal( BC, 'External Temperature', FoundEt, Element )
    IF (.NOT. FoundEt) ET(1:n) = 0.0_dp
    EF(1:n) = GetReal( BC, 'Electric Flux', FoundEf, Element )
    IF (.NOT. FoundEf) EF(1:n) = 0.0_dp

    MASS = 0.0_dp
    STIFF = 0.0_dp
    FORCE = 0.0_dp

    IP = GaussPoints( Element )
    DO t = 1, IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), &
                          detJ, Basis, dBasisdx )
      IF (.NOT. stat) CYCLE
      s = IP % s(t) * detJ
      IF (NonCartesian) THEN
        x = SUM(Nodes % x(1:n) * Basis(1:n))
        y = SUM(Nodes % y(1:n) * Basis(1:n))
        zcoord = SUM(Nodes % z(1:n) * Basis(1:n))
        s = s * CoordinateSqrtMetric(x, y, zcoord)
      END IF

      DO p = 1, nd
        i = 2*(p-1)
        DO q = 1, nd
          j = 2*(q-1)
          STIFF(i+1,j+1) = STIFF(i+1,j+1) + &
              s * SUM(Basis(1:n) * HT(1:n)) * Basis(q) * Basis(p)
        END DO
        FORCE(i+1) = FORCE(i+1) + s * (&
            SUM(Basis(1:n) * HF(1:n)) + &
            SUM(Basis(1:n) * HT(1:n)) * SUM(Basis(1:n) * ET(1:n)) ) * Basis(p)
        FORCE(i+2) = FORCE(i+2) + s * SUM(Basis(1:n) * EF(1:n)) * Basis(p)
      END DO
    END DO

    CALL DefaultUpdateEquations( STIFF, FORCE, UElement=Element )
!------------------------------------------------------------------------------
  END SUBROUTINE BoundaryLocalMatrix

!------------------------------------------------------------------------------
END SUBROUTINE SuperconductingElectrothermalSolver
!------------------------------------------------------------------------------
