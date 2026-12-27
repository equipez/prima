module constraint
!--------------------------------------------------------------------------------------------------!
! This module provides the EVALCONSTR function of LINCOA.
!--------------------------------------------------------------------------------------------------!

implicit none
private
public :: evalconstr


contains


function evalconstr(Aeq, Aineq, beq, bineq, x, xl, xu) result(constr)
!--------------------------------------------------------------------------------------------------!
! This function evaluates the bound and linear constraints at X, and returns the result in CONSTR.
! The original constraints are
!   XL <= X <= XU, Aeq * X = Beq, and Aineq * X <= Bineq,
! and the output CONSTR is defined as
!   [XL(IXL) - X(IXL), X(IXU) - XU(IXU), -(Aeq * X - Beq), Aeq * X - Beq, Aineq * X - Bineq],
! so that the original constraints are equivalent to CONSTR <= 0.
!
! N.B.: The LINCOA algorithm does not use the output CONSTR in the computation. Instead, it wraps
! all the constraints into linear inequality constraints AMAT * X <= BVEC, with each row of AMAT
! normalized to have unit length, and do the calculations based on these normalized constraints.
! As of 20261222, CONSTR is used only for printing/recording the progress of the algorithm and for
! selecting the iterate X to return up termination. See lincoa.f90 and lincob.f90 for details.
!--------------------------------------------------------------------------------------------------!

! Common modules
use, non_intrinsic :: consts_mod, only : RP, IK, BOUNDMAX, DEBUGGING
use, non_intrinsic :: debug_mod, only : assert
use, non_intrinsic :: linalg_mod, only : matprod, trueloc

implicit none

! Inputs
real(RP), intent(in) :: Aeq(:, :)  ! Aeq(Meq, N)
real(RP), intent(in) :: Aineq(:, :)  ! Aineq(Mineq, N)
real(RP), intent(in) :: beq(:)  ! Beq(Meq)
real(RP), intent(in) :: bineq(:)  ! Bineq(Mineq)
real(RP), intent(in) :: x(:)  ! X(N)
real(RP), intent(in) :: xl(:)  ! XL(N)
real(RP), intent(in) :: xu(:)  ! XU(N)

! Outputs
real(RP) :: constr(count(xl > -BOUNDMAX) + count(xu < BOUNDMAX) + 2 * size(beq) + size(bineq))

! Local variables
character(len=*), parameter :: srname = 'EVALCONSTR'
integer(IK) :: ixl(count(xl > -BOUNDMAX))
integer(IK) :: ixu(count(xu < BOUNDMAX))
integer(IK) :: n
real(RP) :: constr_eq(size(beq))

! Sizes
n = int(size(x), kind(n))

! Preconditions
if (DEBUGGING) then
    call assert(size(xl) == n .and. size(xu) == n, 'SIZE(XL) == N == SIZE(XU)', srname)
    call assert(size(Aeq, 1) == size(beq) .and. size(Aeq, 2) == n, &
        & 'SIZE(Aeq) == [SIZE(Beq), N]', srname)
    call assert(size(Aineq, 1) == size(bineq) .and. size(Aineq, 2) == n, &
        & 'SIZE(Aineq) == [SIZE(Bineq), N]', srname)
end if

!====================!
! Calculation starts !
!====================!

! IXL and IXU are the indices of the nontrivial lower and upper bounds, respectively.
ixl = trueloc(xl > -BOUNDMAX)
ixu = trueloc(xu < BOUNDMAX)

constr_eq = matprod(Aeq, x) - beq
constr = [xl(ixl) - x(ixl), x(ixu) - xu(ixu), -constr_eq, constr_eq, matprod(Aineq, x) - bineq]

!====================!
!  Calculation ends  !
!====================!

! Postconditions
if (DEBUGGING) then
    call assert(size(constr) == size(ixl) + size(ixu) + 2 * size(beq) + size(bineq), &
        & 'SIZE(CONSTR) == SIZE(IXL) + SIZE(IXU) + 2 * SIZE(BEQ) + SIZE(BINEQ)', srname)
end if

end function evalconstr


end module constraint
