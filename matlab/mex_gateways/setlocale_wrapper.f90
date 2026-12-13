module setlocale_wrapper_mod
!--------------------------------------------------------------------------------------------------!
! This module wraps setlocale to circumvent a MinGW libgfortran issue that may crash MATLAB on
! Windows during formatted I/O in MEX functions, which did happen with MinGW 12.1 (see
! https://github.com/libprima/prima/issues/296). Briefly speaking, libgfortran may save a pointer
! returned by setlocale before changing LC_NUMERIC; UCRT can invalidate that pointer before it is
! restored. We return a stable copy of the locale name. If the saved-name copy cannot be allocated,
! libgfortran receives a null saved locale; its later setlocale(LC_NUMERIC, NULL) call only queries
! the current locale, so the "C" locale remains set process-wide after formatted I/O.
! For details, see https://github.com/libprima/prima/pull/321.
!
! N.B.:
! 1. Due to the module variable numeric_locale, this module is NOT thread-safe or reentrant. This is
! why we should apply this workaround only when necessary.
! 2. the `wrap_setlocale` function is private to this module and inaccessible to other Fortran code
! through `use setlocale_wrapper_mod`. However, it does not hide the C-linkage symbol declared by
! `bind(c, name="__wrap_setlocale")`. The linker uses that external symbol: `-Wl,--wrap=setlocale`
! redirects unresolved `setlocale` references to `__wrap_setlocale`, while the wrapper’s
! `__real_setlocale` call resolves to the original function. Keeping the Fortran procedure private
! is intentional; the linker can use it without exposing it as part of the Fortran module’s API.
!--------------------------------------------------------------------------------------------------!

use iso_c_binding, only: c_char, c_int, c_ptr, c_size_t
implicit none
private

integer(c_int), parameter :: lc_numeric = 4
character(kind=c_char), allocatable, target, save :: numeric_locale(:)

interface
    ! The interface for the C strlen function, which returns the length of a null-terminated string,
    ! not including the null terminator.
    function c_strlen(string) result(length) bind(c, name="strlen")
    import c_ptr, c_size_t
    type(c_ptr), value, intent(in) :: string
    integer(c_size_t) :: length
    end function c_strlen

    ! The interface for the real setlocale function, which is called by wrap_setlocale.
    function real_setlocale(category, locale) result(result) bind(c, name="__real_setlocale")
    import c_int, c_ptr
    integer(c_int), value, intent(in) :: category
    type(c_ptr), value, intent(in) :: locale
    type(c_ptr) :: result
    end function real_setlocale
end interface

contains

function wrap_setlocale(category, locale) result(result) bind(c, name="__wrap_setlocale")
use iso_c_binding, only: c_associated, c_char, c_f_pointer, c_int, c_loc, c_null_ptr, c_ptr, c_size_t
implicit none

! Inputs
integer(c_int), value, intent(in) :: category
type(c_ptr), value, intent(in) :: locale
! Outputs
type(c_ptr) :: result
! Local variables
character(kind=c_char), pointer :: current_locale(:)
integer(c_size_t) :: length
integer :: alloc_status

! Call the real setlocale function to get the locale string.
result = real_setlocale(category, locale)

! If the condition is false, the wrapper leaves result as returned by the real setlocale and returns
! it unchanged. That is expected for other categories, locale-setting calls, or failed queries. The
! wrapper only needs to copy the string when there is a successful LC_NUMERIC query, because that is
! the pointer libgfortran may retain and later use to restore the locale.
if (category == lc_numeric .and. .not. c_associated(locale) .and. c_associated(result)) then
    ! Get the length of the locale string returned by real_setlocale. The string is null-terminated,
    ! so we can use c_strlen to determine its length. The length does not include the null
    ! terminator, so we will add 1 to it when allocating numeric_locale.
    length = c_strlen(result)

    ! Reject an unrepresentable length and avoid overflow when adding space for the null byte.
    if (length < 0_c_size_t .or. length == huge(length)) then
        result = c_null_ptr
        return
    end if

    ! Reuse the existing buffer when it is large enough for the new locale string, including its
    ! null terminator. If it is too small, the code deallocates it; then the following allocation
    ! block creates a larger one.
    length = length + 1_c_size_t
    if (allocated(numeric_locale)) then
        if (size(numeric_locale, kind=c_size_t) < length) deallocate(numeric_locale)
    end if
    if (.not. allocated(numeric_locale)) then
        allocate(numeric_locale(length), stat=alloc_status)
        ! If allocation fails, returning c_null_ptr means libgfortran will not restore the saved
        ! locale; "C" may remain active process-wide after formatted I/O. It probably won’t crash
        ! just because allocation failed, but it is degraded behavior.
        if (alloc_status /= 0) then
            result = c_null_ptr
            return
        end if
    end if

    ! Copy the locale string into the module variable numeric_locale and return a pointer to it.
    call c_f_pointer(result, current_locale, [length])
    numeric_locale(1:length) = current_locale
    result = c_loc(numeric_locale(1))
end if
end function wrap_setlocale

end module setlocale_wrapper_mod
