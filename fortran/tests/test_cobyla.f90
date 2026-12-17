module recursive_mod
implicit none
private
public :: recursive_fun2

contains

subroutine chrosen(x, f, constr)
use, non_intrinsic :: consts_mod, only : RP
implicit none
real(RP), intent(in) :: x(:)
real(RP), intent(out) :: f
real(RP), intent(out) :: constr(:)
integer :: n
real(RP), parameter :: alpha = 4.0_RP
n = size(x)
f = sum((x(1:n - 1) - 1.0_RP)**2 + alpha * (x(2:n) - x(1:n - 1)**2)**2);
constr = x(1:n - 1) - x(2:n)**2;
end subroutine chrosen

subroutine recursive_fun1(x, f, constr)
use, non_intrinsic :: consts_mod, only : RP, IK
use, non_intrinsic :: cobyla_mod, only : cobyla
implicit none
real(RP), intent(in) :: x(:)
real(RP), intent(out) :: f
real(RP), intent(out) :: constr(:)
real(RP) :: x_loc(size(x))
x_loc = x
call cobyla(chrosen, int(size(x) - 1, IK), x_loc, f, nlconstr=constr)
end subroutine recursive_fun1

subroutine recursive_fun2(x, f, constr)
use, non_intrinsic :: consts_mod, only : RP, IK
use, non_intrinsic :: cobyla_mod, only : cobyla
implicit none
real(RP), intent(in) :: x(:)
real(RP), intent(out) :: f
real(RP), intent(out) :: constr(:)
real(RP) :: x_loc(size(x))
x_loc = x
call cobyla(recursive_fun1, int(size(x) - 1, IK), x_loc, f, nlconstr=constr)
end subroutine recursive_fun2

end module recursive_mod


module test_solver_mod
!--------------------------------------------------------------------------------------------------!
! This module tests COBYLA on a few simple problems.
!
! Coded by Zaikun ZHANG (www.zhangzk.net).
!
! Started: September 2021
!
! Last Modified: Sat 14 Feb 2026 10:48:16 AM CET
!--------------------------------------------------------------------------------------------------!

implicit none
private
public :: test_solver


contains


subroutine test_solver(probs, mindim, maxdim, nrand, randseed, testdim)

use, non_intrinsic :: cobyla_mod, only : cobyla
use, non_intrinsic :: consts_mod, only : RP, IK, TWO, TEN, ZERO, REALMAX
use, non_intrinsic :: debug_mod, only : validate
use, non_intrinsic :: infnan_mod, only : is_neginf
use, non_intrinsic :: memory_mod, only : safealloc
use, non_intrinsic :: noise_mod, only : noisy, noisy_calcfc, orig_calcfc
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
character(len=*), parameter :: solname = 'cobyla'
character(len=*), parameter :: srname = 'TEST_COBYLA'
character(len=:), allocatable :: testdim_loc
character(len=PNLEN) :: fix_dim_probs(100)  ! Problems with fixed dimensions
character(len=PNLEN) :: probname
character(len=PNLEN) :: probs_loc(100)  ! Maximal number of problems to test: 100
integer :: randseed_loc
integer :: seed
integer(IK) :: iprint
integer(IK) :: iprob
integer(IK) :: irand
integer(IK) :: m
integer(IK) :: maxdim_loc
integer(IK) :: maxfilt
integer(IK) :: maxfun
integer(IK) :: maxhist
integer(IK) :: mindim_loc
integer(IK) :: n
integer(IK) :: nprobs
integer(IK) :: nrand_loc
integer(IK), parameter :: bign = 80_IK  ! Dimension of the big problems
integer(IK), parameter :: largen = 1000_IK  ! Dimension of the large problems
real(RP) :: cstrv
real(RP) :: ctol
real(RP) :: f
real(RP) :: f_alt
real(RP) :: ftarget
real(RP) :: rhobeg
real(RP) :: rhoend
real(RP), allocatable :: Aeq(:, :)
real(RP), allocatable :: Aineq(:, :)
real(RP), allocatable :: beq(:)
real(RP), allocatable :: bineq(:)
real(RP), allocatable :: chist(:)
real(RP), allocatable :: fhist(:)
real(RP), allocatable :: fhist_alt(:)
real(RP), allocatable :: nlchist(:, :)
real(RP), allocatable :: nlconstr(:)
real(RP), allocatable :: x(:)
real(RP), allocatable :: x0(:)
real(RP), allocatable :: x_alt(:)
real(RP), allocatable :: xhist(:, :)
real(RP), allocatable :: xhist_alt(:, :)
real(RP), allocatable :: xl(:)
real(RP), allocatable :: xu(:)
type(PROB_T) :: prob

if (present(probs)) then
    nprobs = int(size(probs), kind(nprobs))
    probs_loc(1:nprobs) = probs
else
    nprobs = 12
    probs_loc(1:nprobs) = ['circle   ', 'ellipsoid', 'fletcheq1', 'fletcheq2', 'hs100    ', 'hexagon  ', 'rsnszk   ', &
        & 'chebyquad', 'chrosen  ', 'trigsabs ', 'trigssqs ', 'vardim   ']
end if
fix_dim_probs = '         '   ! Initialization, or compilers complain that the array is not (completely) defined.
fix_dim_probs(1:7) = ['circle   ', 'ellipsoid', 'fletcheq1', 'fletcheq2', 'hs100    ', 'hexagon  ', 'rsnszk   ']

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
    do irand = 1, 1  ! The test is expensive
        seed = int(sum(istr(solname)) + sum(istr(probname)) + irand * RP + n + randseed_loc)
        call setseed(seed)
        m = int(min(int(3.0_RP * rand() * real(n, RP)), 10**min(range(0), range(0_IK))), IK)
        m = min(m, floor(real(huge(m)) / 8.0, IK) - n - 2_IK)  ! Avoid integer overflow when calculating UNIT_MEMO in PREPROC/HISTORY
        call construct(prob, probname, n, m)
        iprint = 2_IK
        maxfun = n + int(min(1000.0_RP, real(4_IK*n, RP)) * rand(), IK)
        maxhist = maxfun
        maxfilt = int(TWO * rand() * real(maxfun, RP), kind(maxfilt))
        if (rand() <= 0.5_RP) then
            ctol = TEN**(-abs(5.0_RP * randn()))
        else
            ctol = ZERO
        end if
        ftarget = -TEN**abs(real(min(range(ftarget), 12), RP) * rand())
        rhobeg = noisy(prob % Delta0)
        rhoend = min(0.1_RP * rhobeg, max(1.0E-3_RP, rhobeg * 10.0_RP**(-3.0_RP * rand())))
        call safealloc(x, n) ! Not all compilers support automatic allocation yet, e.g., Absoft.
        x = noisy(prob % x0)
        orig_calcfc => prob % calcfc
        call safealloc(xl, n)
        xl = prob % xl
        call safealloc(xu, n)
        xu = prob % xu
        call safealloc(Aineq, int(size(prob % Aineq, 1), IK), int(size(prob % Aineq, 2), IK))
        Aineq = prob % Aineq
        call safealloc(bineq, int(size(prob % bineq), IK))
        bineq = prob % bineq
        call safealloc(Aeq, int(size(prob % Aeq, 1), IK), int(size(prob % Aeq, 2), IK))
        Aeq = prob % Aeq
        call safealloc(beq, int(size(prob % beq), IK))
        beq = prob % beq

        print '(/A, I0, A, I0, A, I0, A, I0, A, I0, A, I0)', &
           & strip(probname)//': N = ', n, ' M = ', m, ' Mineq = ', size(Aineq, 1), &
           & ' Meq = ', size(Aeq, 1), ', MAXFUN = ', maxfun, ', Random test ', irand

        call safealloc(nlconstr, m)
        call cobyla(noisy_calcfc, m, x, f, cstrv=cstrv, nlconstr=nlconstr, Aineq=Aineq, bineq=bineq, &
            & Aeq=Aeq, beq=beq, xl=xl, xu=xu, rhobeg=rhobeg, rhoend=rhoend, maxfun=maxfun, maxfilt=maxfilt,&
            & maxhist=maxhist, fhist=fhist, xhist=xhist, chist=chist, nlchist=nlchist,&
            & ftarget=ftarget, ctol=ctol, iprint=iprint)

        deallocate (x)
        deallocate (nlconstr)
        nullify (orig_calcfc)
        ! DESTRUCT deallocates allocated arrays/pointers and nullify the pointers. Must be called.
        call destruct(prob)  ! Destruct the testing problem.
    end do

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
            if (strip(probname) == 'ptinsq' .and. modulo(n, 2_IK) == 1) then
                n = n + 1_IK  ! Must be even
            end if

            ! Construct the testing problem.
            if (any(probname == fix_dim_probs)) then
                call construct(prob, probname)
            else
                call construct(prob, probname, n=n)
            end if
            m = prob % m
            n = prob % n

            iprint = int(randn(), kind(iprint))
            maxfun = int(1.0E2_RP * rand() * real(n, RP), kind(maxfun))
            maxhist = int(TWO * rand() * real(max(10_IK * n, maxfun), RP), kind(maxhist))
            if (rand() <= 0.1_RP) then
                maxhist = -maxhist
            end if
            maxfilt = int(TWO * rand() * real(maxfun, RP), kind(maxfilt))
            if (rand() <= 0.1_RP) then
                maxfilt = 0
            end if
            if (rand() <= 0.1_RP) then
                ctol = randn() * TEN**(-abs(TWO * randn()))
            elseif (rand() <= 0.1_RP) then  ! Note that the value of rand() changes.
                ctol = REALMAX
            else
                ctol = ZERO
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
            orig_calcfc => prob % calcfc

            call safealloc(xl, n)
            xl = prob % xl
            call safealloc(xu, n)
            xu = prob % xu
            call safealloc(Aineq, int(size(prob % Aineq, 1), IK), int(size(prob % Aineq, 2), IK))
            Aineq = prob % Aineq
            call safealloc(bineq, int(size(prob % bineq), IK))
            bineq = prob % bineq
            call safealloc(Aeq, int(size(prob % Aeq, 1), IK), int(size(prob % Aeq, 2), IK))
            Aeq = prob % Aeq
            call safealloc(beq, int(size(prob % beq), IK))
            beq = prob % beq

            print '(/A, I0, A, I0, A, I0, A, I0, A, I0, A, I0)', strip(probname)//': N = ', n, ' M = ', m, &
                & ' Mineq = ', size(Aineq, 1), ' Meq = ', size(Aeq, 1), ', Random test ', irand

            call safealloc(x, n)
            x = x0
            call safealloc(nlconstr, m)
            call cobyla(noisy_calcfc, m, x, f, cstrv=cstrv, nlconstr=nlconstr, Aineq=Aineq, bineq=bineq, &
                & Aeq=Aeq, beq=beq, xl=xl, xu=xu, rhobeg=rhobeg, rhoend=rhoend, &
                & maxfun=maxfun, maxhist=maxhist, fhist=fhist, xhist=xhist, nlchist=nlchist, chist=chist, &
                & ctol=ctol, ftarget=ftarget, maxfilt=maxfilt, iprint=iprint)

            if (prob % probtype == 'l') then  ! Run the test without nonlinear constraints
                call safealloc(x_alt, n)
                x_alt = x0
                call cobyla(noisy_calcfc, m, x_alt, f_alt, Aineq=Aineq, bineq=bineq, Aeq=Aeq, beq=beq, &
                    & xl=xl, xu=xu, rhobeg=rhobeg, rhoend=rhoend, maxfun=maxfun, maxhist=maxhist, &
                    & fhist=fhist_alt, xhist=xhist_alt, ftarget=ftarget, maxfilt=maxfilt, iprint=iprint)
                call validate(all(abs(x - x_alt) <= 0), 'X == X_ALT', srname)
                call validate(abs(f - f_alt) <= 0 .or. (is_neginf(f) .and. is_neginf(f_alt)), 'F == F_ALT', srname)
            end if

            if (prob % probtype == 'b') then  ! Run the test without linear/nonlinear constraints
                call safealloc(x_alt, n)
                x_alt = x0
                call cobyla(noisy_calcfc, m, x_alt, f_alt, xl=xl, xu=xu, rhobeg=rhobeg, rhoend=rhoend, &
                    & maxfun=maxfun, maxhist=maxhist, fhist=fhist_alt, xhist=xhist_alt, ftarget=ftarget, &
                    & maxfilt=maxfilt, iprint=iprint)
                call validate(all(abs(x - x_alt) <= 0), 'X == X_ALT', srname)
                call validate(abs(f - f_alt) <= 0 .or. (is_neginf(f) .and. is_neginf(f_alt)), 'F == F_ALT', srname)
            end if

            if (prob % probtype == 'u') then  ! Run the test without constraints
                call safealloc(x_alt, n)
                x_alt = x0
                call cobyla(noisy_calcfc, m, x_alt, f_alt, rhobeg=rhobeg, rhoend=rhoend, maxfun=maxfun, &
                    &maxhist=maxhist, fhist=fhist_alt, xhist=xhist_alt, ftarget=ftarget, maxfilt=maxfilt, iprint=iprint)
                call validate(all(abs(x - x_alt) <= 0), 'X == X_ALT', srname)
                call validate(abs(f - f_alt) <= 0 .or. (is_neginf(f) .and. is_neginf(f_alt)), 'F == F_ALT', srname)
            end if

            deallocate (x)
            deallocate (nlconstr)
            nullify (orig_calcfc)
        end do

        ! DESTRUCT deallocates allocated arrays/pointers and nullify the pointers. Must be called.
        call destruct(prob)  ! Destruct the testing problem.
    end do


    ! Test recursive call.
    ! The depth of the recursion is 2. The first recursion is in RECURSIVE_FUN1, and the second is in
    ! RECURSIVE_FUN2. RECURSIVE_FUN1(Y) is defined by minimizing the CHROSEN function subject to
    ! X(1:N-1) - X(2:N)**2 <= 0 with Y being the starting point. RECURSIVE_FUN2(Y) is defined by
    ! RECURSIVE_FUN1 in a similar way. Note that RECURSIVE_FUN1 is essentially a constant function.
    n = 3_IK
    print '(/A, I0)', 'Testing recursive call of '//solname//' on a problem with N = ', n
    call safealloc(x, n)
    x = randn(n)
    call safealloc(nlconstr, n - 1_IK)
    call cobyla(recursive_fun2, n - 1_IK, x, f, nlconstr=nlconstr, iprint=2_IK)
    deallocate (x, nlconstr)

end if

end subroutine test_solver


end module test_solver_mod
