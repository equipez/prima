module recursive_mod
implicit none
private
public :: recursive_fun2

contains

subroutine chrosen(x, f)
use, non_intrinsic :: consts_mod, only : RP
implicit none
real(RP), intent(in) :: x(:)
real(RP), intent(out) :: f
integer :: n
real(RP), parameter :: alpha = 4.0_RP
n = size(x)
f = sum((x(1:n - 1) - 1.0_RP)**2 + alpha * (x(2:n) - x(1:n - 1)**2)**2);
end subroutine chrosen

subroutine recursive_fun1(x, f)
use, non_intrinsic :: consts_mod, only : RP
use, non_intrinsic :: bobyqa_mod, only : bobyqa
implicit none
real(RP), intent(in) :: x(:)
real(RP), intent(out) :: f
real(RP) :: xl(size(x))
real(RP) :: xu(size(x))
real(RP) :: x_loc(size(x))
xl = -2.0_RP
xu = 2.0_RP
x_loc = x
call bobyqa(chrosen, x_loc, f, xl=xl, xu=xu)
end subroutine recursive_fun1

subroutine recursive_fun2(x, f)
use, non_intrinsic :: consts_mod, only : RP
use, non_intrinsic :: bobyqa_mod, only : bobyqa
implicit none
real(RP), intent(in) :: x(:)
real(RP), intent(out) :: f
real(RP) :: xl(size(x))
real(RP) :: xu(size(x))
real(RP) :: x_loc(size(x))
xl = -2.0_RP
xu = 2.0_RP
x_loc = x
call bobyqa(recursive_fun1, x_loc, f, xl=xl, xu=xu)
end subroutine recursive_fun2

end module recursive_mod


module test_solver_mod
!--------------------------------------------------------------------------------------------------!
! This module tests BOBYQA on a few simple problems.
!
! Coded by Zaikun ZHANG (www.zhangzk.net).
!
! Started: September 2021
!
! Last Modified: Sat 14 Feb 2026 10:14:52 AM CET
!--------------------------------------------------------------------------------------------------!

implicit none
private
public :: test_solver


contains


subroutine test_solver(probs, mindim, maxdim, nrand, randseed, testdim)

use, non_intrinsic :: bobyqa_mod, only : bobyqa
use, non_intrinsic :: consts_mod, only : RP, IK, TWO, TEN, ZERO, REALMAX
use, non_intrinsic :: debug_mod, only : validate
use, non_intrinsic :: infnan_mod, only : is_neginf
use, non_intrinsic :: memory_mod, only : safealloc
use, non_intrinsic :: noise_mod, only : noisy, noisy_calfun, orig_calfun
use, non_intrinsic :: param_mod, only : MINDIM_DFT, MAXDIM_DFT, NRAND_DFT, RANDSEED_DFT
use, non_intrinsic :: prob_mod, only : PNLEN, PROB_T, construct, destruct
use, non_intrinsic :: rand_mod, only : setseed, rand, randn
use, non_intrinsic :: recursive_mod, only : recursive_fun2
use, non_intrinsic :: string_mod, only : strip, istr

implicit none

character(len=PNLEN), intent(in), optional :: probs(:)
integer(IK), intent(in), optional :: mindim
integer(IK), intent(in), optional :: maxdim
integer(IK), intent(in), optional :: nrand
integer, intent(in), optional :: randseed
character(len=*), intent(in), optional :: testdim

character(len=*), parameter :: bigprob = 'bigprob'
character(len=*), parameter :: solname = 'bobyqa'
character(len=*), parameter :: srname = 'TEST_BOBYQA'
character(len=:), allocatable :: testdim_loc
character(len=PNLEN) :: probname
character(len=PNLEN) :: probs_loc(100)  ! Maximal number of problems to test: 100
integer :: randseed_loc
integer :: seed
integer(IK) :: iprint
integer(IK) :: iprob
integer(IK) :: irand
integer(IK) :: maxdim_loc
integer(IK) :: maxfun
integer(IK) :: maxhist
integer(IK) :: mindim_loc
integer(IK) :: n
integer(IK) :: nnpt
integer(IK) :: nprobs
integer(IK) :: npt
integer(IK) :: npt_list(100)  ! Maximal number of prescribed NPT to test: 100
integer(IK) :: nrand_loc
integer(IK), parameter :: bign = 300_IK  ! Dimension of the big problems
integer(IK), parameter :: largen = 1600_IK  ! Dimension of the large problems
real(RP) :: f
real(RP) :: f_unc
real(RP) :: ftarget
real(RP) :: rhobeg
real(RP) :: rhoend
real(RP), allocatable :: fhist(:)
real(RP), allocatable :: fhist_unc(:)
real(RP), allocatable :: x(:)
real(RP), allocatable :: x0(:)
real(RP), allocatable :: x_unc(:)
real(RP), allocatable :: xhist(:, :)
real(RP), allocatable :: xhist_unc(:, :)
real(RP), allocatable :: xl(:)
real(RP), allocatable :: xu(:)
type(PROB_T) :: prob

if (present(probs)) then
    nprobs = int(size(probs), kind(nprobs))
    probs_loc(1:nprobs) = probs
else
    nprobs = 6
    probs_loc(1:nprobs) = ['ptinsq   ', 'chebyquad', 'chrosen  ', 'trigsabs ', 'trigssqs ', 'vardim   ']
end if

if (present(mindim)) then
    mindim_loc = mindim
else
    mindim_loc = MINDIM_DFT
end if

if (present(maxdim)) then
    maxdim_loc = maxdim
else
    maxdim_loc = MAXDIM_DFT
end if

if (present(nrand)) then
    nrand_loc = nrand
else
    nrand_loc = NRAND_DFT
end if

if (present(randseed)) then
    randseed_loc = randseed
else
    randseed_loc = RANDSEED_DFT
end if

if (present(testdim)) then
    testdim_loc = testdim
else
    testdim_loc = 'small'
end if


! Test the big/large problem
if (testdim_loc == 'big' .or. testdim_loc == 'large') then
    probname = bigprob
    n = merge(bign, largen, testdim_loc == 'big')
    call construct(prob, probname, n)
    do irand = 1, 1  ! The test is expensive
        seed = int(sum(istr(solname)) + sum(istr(probname)) + irand * RP + n + randseed_loc)
        call setseed(seed)
        npt = int(4.0_RP * rand() * real(n, RP), kind(npt))
        iprint = 2_IK
        maxfun = npt + int(min(1000.0_RP, real(2_IK*npt, RP)) * rand(), IK)
        maxhist = maxfun
        ftarget = -TEN**abs(real(min(range(ftarget), 12), RP) * rand())
        rhobeg = noisy(prob % Delta0)
        rhoend = min(0.1_RP * rhobeg, max(1.0E-3_RP, rhobeg * 10.0_RP**(-3.0_RP * rand())))
        call safealloc(x, n) ! Not all compilers support automatic allocation yet, e.g., Absoft.
        x = noisy(prob % x0)
        orig_calfun => prob % calfun

        print '(/A, I0, A, I0, A, I0, A, I0)', &
            & strip(probname)//': N = ', n, ' NPT = ', npt, ', MAXFUN = ', maxfun, ', Random test ', irand
        call bobyqa(noisy_calfun, x, f, xl=prob % xl, xu=prob % xu, &
            & npt=npt, rhobeg=rhobeg, rhoend=rhoend, maxfun=maxfun, maxhist=maxhist, fhist=fhist, xhist=xhist, &
            & ftarget=ftarget, iprint=iprint)

        deallocate (x)
        nullify (orig_calfun)
    end do
    ! DESTRUCT deallocates allocated arrays/pointers and nullify the pointers. Must be called.
    call destruct(prob)  ! Destruct the testing problem.

else

    do iprob = 1, nprobs

        probname = probs_loc(iprob)

        do irand = 1, max(0_IK, nrand_loc) + 1_IK
            ! Initialize the random seed using IRAND, RP, and RANDSEED_LOC. Do not include IK so
            ! that the results for different IK are the same.
            seed = int(sum(istr(solname)) + sum(istr(probname)) + irand * RP + randseed_loc)
            call setseed(seed)

            ! Set the problem dimension N to a random value in the range [MINDIM, MAXDIM].
            n = mindim_loc +  floor(rand() * real(maxdim_loc - mindim_loc + 1_IK, RP), kind(n))
            if (strip(probname) == 'ptinsq') then
                n = 2_IK * int(ceiling(real(n) / 2.0), IK)  ! Ensure that N is even for PTINSQ
            end if

            ! Construct the testing problem.
            call construct(prob, probname, n)

            ! NPT_LIST defines some extreme values of NPT.
            nnpt = 11
            npt_list(1:nnpt) = [0_IK, 1_IK, &
                & n + 1_IK, n + 2_IK, n + 3_IK, &
                & 2_IK * n, 2_IK * n + 1_IK, 2_IK * n + 2_IK, &
                & (n + 1_IK) * (n + 2_IK) / 2_IK - 1_IK, (n + 1_IK) * (n + 2_IK) / 2_IK, &
                & (n + 1_IK) * (n + 2_IK) / 2_IK + 1_IK]

            if (irand <= 1) then
                npt = npt_list(ceiling(real(nnpt, RP)*rand()))  ! Randomly select NPT from NPT_LIST
            else
                npt = int(TEN * rand() * real(n, RP), kind(npt))
            end if

            iprint = int(randn(), kind(iprint))
            maxfun = int(1.0E2_RP * rand() * real(n, RP), kind(maxfun))
            maxhist = int(TWO * rand() * real(max(10_IK * n, maxfun), RP), kind(maxhist))
            if (rand() <= 0.1_RP) then
                maxhist = -maxhist
            end if
            if (rand() <= 0.8_RP) then
                ftarget = -TEN**abs(real(min(range(ftarget), 12), RP) * rand())
            elseif (rand() <= 0.5_RP) then  ! Note that the value of rand() changes.
                ftarget = REALMAX
            else
                ftarget = -REALMAX
            end if

            rhobeg = noisy(prob % Delta0)
            rhoend = max(1.0E-5_RP, rhobeg * 10.0_RP**(6.0_RP * rand() - 5.0_RP))
            if (rand() <= 0.1_RP) then
                rhoend = rhobeg
            elseif (rand() <= 0.1_RP) then  ! Note that the value of rand() changes.
                rhobeg = ZERO
            end if

            call safealloc(x0, n) ! Not all compilers support automatic allocation yet, e.g., Absoft.
            x0 = noisy(prob % x0)
            orig_calfun => prob % calfun

            print '(/A, I0, A, I0, A, I0)', strip(probname)//': N = ', n, ' NPT = ', npt, ', Random test ', irand

            call safealloc(x, n)
            x = x0
            call bobyqa(noisy_calfun, x, f, xl=prob % xl, xu=prob % xu, npt=npt, &
                & rhobeg=rhobeg, rhoend=rhoend, maxfun=maxfun, maxhist=maxhist, fhist=fhist, &
                & xhist=xhist, ftarget=ftarget, iprint=iprint)

            if (prob % probtype == 'u') then  ! Run the test without constraints
                call safealloc(x_unc, n)
                x_unc = x0
                call bobyqa(noisy_calfun, x_unc, f_unc, npt=npt, rhobeg=rhobeg, rhoend=rhoend, maxfun=maxfun, &
                    & maxhist=maxhist, fhist=fhist_unc, xhist=xhist_unc, ftarget=ftarget, iprint=iprint)
                call validate(all(abs(x - x_unc) <= 0), 'X == X_UNC', srname)
                call validate(abs(f - f_unc) <= 0 .or. (is_neginf(f) .and. is_neginf(f_unc)), 'F == F_UNC', srname)
            end if

            deallocate (x)
            nullify (orig_calfun)
        end do

        ! DESTRUCT deallocates allocated arrays/pointers and nullify the pointers. Must be called.
        call destruct(prob)  ! Destruct the testing problem.
    end do


    ! Test recursive call.
    ! The depth of the recursion is 2. The first recursion is in RECURSIVE_FUN1, and the second is in
    ! RECURSIVE_FUN2. RECURSIVE_FUN1(Y) is defined by minimizing the CHROSEN function subject to
    ! -2 <= X <= 2 with Y being the starting point. RECURSIVE_FUN2(Y) is defined by RECURSIVE_FUN1
    ! in a similar way. Note that RECURSIVE_FUN1 is essentially a constant function.
    n = 3_IK
    print '(/A, I0)', 'Testing recursive call of '//solname//' on a problem with N = ', n
    call safealloc(xl, n)
    xl = -2.0_RP
    call safealloc(xu, n)
    xu = 2.0_RP
    call safealloc(x, n)
    x = randn(n)
    call bobyqa(recursive_fun2, x, f, xl=xl, xu=xu, iprint=2_IK)
    deallocate (xl, xu, x)

end if

end subroutine test_solver


end module test_solver_mod
