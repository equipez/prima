program test
!--------------------------------------------------------------------------------------------------!
! This program tests the modernized version of Powell's solvers.
!
! Coded by Zaikun ZHANG (www.zhangzk.net).
!
! Started: September 2021
!
! Last Modified: Sun 17 Aug 2025 07:48:05 AM CST
!--------------------------------------------------------------------------------------------------!

#if !defined PRIMA_TESTDIM
#define PRIMA_TESTDIM 'small'
#endif

use, non_intrinsic :: consts_mod, only : IK
use, non_intrinsic :: datetime_mod, only : year, week
use, non_intrinsic :: debug_mod, only : validate
use, non_intrinsic :: linalg_mod, only : falseloc, linspace, trueloc
use, non_intrinsic :: test_solver_mod, only : test_solver
implicit none

integer :: seed
integer(IK), parameter :: nindex = 4097_IK
integer(IK) :: i
logical :: mask(nindex)

mask = modulo([(i, i=1_IK, nindex)], 2_IK) == 0
call validate(all(linspace(1_IK, nindex, nindex) == [(i, i=1_IK, nindex)]), 'integer linspace', 'TEST')
call validate(all(linspace(2_IK, 2_IK * nindex, nindex) == [(2_IK * i, i=1_IK, nindex)]), &
    'integer linspace with stride 2', 'TEST')
call validate(all(linspace(nindex, 1_IK, nindex) == [(i, i=nindex, 1_IK, -1_IK)]), &
    'descending integer linspace', 'TEST')
call validate(all(linspace(huge(0_IK) - 2_IK, huge(0_IK), 3_IK) == &
    [huge(0_IK) - 2_IK, huge(0_IK) - 1_IK, huge(0_IK)]), 'large integer linspace', 'TEST')
call validate(all(linspace(1_IK, 2_IK, 4_IK) == [1_IK, 1_IK, 2_IK, 2_IK]), 'rounded linspace', 'TEST')
call validate(all(linspace(1_IK, 2_IK, 1_IK) == [2_IK]), 'singleton linspace', 'TEST')
call validate(size(linspace(1_IK, 2_IK, 0_IK)) == 0, 'empty linspace', 'TEST')
call validate(all(trueloc(mask) == [(i, i=2_IK, nindex, 2_IK)]), 'trueloc', 'TEST')
call validate(all(falseloc(mask) == [(i, i=1_IK, nindex, 2_IK)]), 'falseloc', 'TEST')
call validate(size(trueloc(.false. .and. mask)) == 0, 'empty trueloc', 'TEST')

! SEED is the random seed for the tests.
! The default value of SEED below is altered weekly to test the solvers as much as possible.
seed = 100 * modulo(year(), 100) + week()
#if defined PRIMA_TESTSEED
seed = PRIMA_TESTSEED
#endif

print *, 'The random seed is', seed

! PRIMA_TESTDIM is the dimension of the test problem. It can be 'small', 'big', or 'large'.
! When it is 'small', then `test_solver` also accepts `mindim`, `maxdim`, and `dimstride`
! to specify the dimensions of the test problems; when it is 'big' or 'large', then dimension of
! the test is hard coded in `test_*.f90` for each solver.
print *, 'The test dimension is ', PRIMA_TESTDIM

call test_solver(randseed=seed, testdim=PRIMA_TESTDIM)

end program test
