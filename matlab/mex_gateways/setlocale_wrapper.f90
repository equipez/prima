module setlocale_wrapper_mod
!--------------------------------------------------------------------------------------------------!
! This module wraps setlocale to circumvent a MinGW libgfortran issue that may crash MATLAB on
! Windows during formatted I/O in MEX functions, which did happen with MinGW 12.1--16.2 (see
! https://github.com/libprima/prima/issues/296). Briefly speaking, libgfortran may save a pointer
! returned by setlocale before changing LC_NUMERIC; UCRT can invalidate that pointer before it is
! restored. We return a stable copy of the locale name. Names too long for the fixed buffer of size
! NUMERIC_LOCALE_CAPACITY are not copied (rather than truncated); libgfortran receives a null saved
! locale and the "C" locale may remain set process-wide after formatted I/O.
! For details, see https://github.com/libprima/prima/pull/321.
!
! N.B.:
! 1. Due to the module variable `numeric_locale`, this module is NOT thread-safe or reentrant. This
! is why we should apply this workaround only when necessary. Nevertheless, it is observed that
! the package can be called recursively and concurrently from MATLAB under Windows with MinGW as of
! 20261215, and the wrapper does not crash MATLAB. See the following GitHub Actions workflows:
! https://github.com/zequipe/prima/actions/workflows/recursive_test_matlab_mingw.yml
! https://github.com/zequipe/prima/actions/workflows/parallel_test_matlab_mingw.yml
! However, do not rely on this behavior; it is not guaranteed by the Fortran standard.
! 2. The `wrap_setlocale` function is private to this module and inaccessible to other Fortran code
! through `use setlocale_wrapper_mod`. However, it does not hide the C-linkage symbol declared by
! `bind(c, name="__wrap_setlocale")`. The linker uses that external symbol: `-Wl,--wrap=setlocale`
! redirects unresolved `setlocale` references to `__wrap_setlocale`, while the wrapper’s
! `__real_setlocale` call resolves to the original function. Keeping the Fortran procedure private
! is intentional; the linker can use it without exposing it as part of the Fortran module’s API.
!--------------------------------------------------------------------------------------------------!

use, intrinsic :: iso_c_binding, only: c_char, c_int, c_size_t
implicit none
private

integer(c_int), parameter :: LC_NUMERIC = 4  ! C locale.h category for numeric formatting.
integer(c_size_t), parameter :: NUMERIC_LOCALE_CAPACITY = 256_c_size_t
character(kind=c_char), target, save :: numeric_locale(NUMERIC_LOCALE_CAPACITY)

interface
    ! The interface for the C strlen function, which returns the length of a null-terminated string,
    ! not including the null terminator.
    function c_strlen(string) result(length) bind(c, name="strlen")
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    type(c_ptr), value, intent(in) :: string
    integer(c_size_t) :: length
    end function c_strlen

    ! The interface for the real setlocale function, which is called by wrap_setlocale.
    ! Avoid `real_setlocale` as the Fortran name: MinGW 12.1.0 gfortran rejected it in the generated
    ! fixed-form procedure-pointer declaration. `original_setlocale` is only a Fortran name;
    ! BIND(C) still maps it to __real_setlocale, the linker symbol for the original C function.
    function original_setlocale(category, locale) result(result) bind(c, name="__real_setlocale")
    use, intrinsic :: iso_c_binding, only: c_int, c_ptr
    integer(c_int), value, intent(in) :: category
    type(c_ptr), value, intent(in) :: locale
    type(c_ptr) :: result
    end function original_setlocale
end interface

! MinGW may call via __imp_setlocale, which must point to a function pointer, not the function.
! N.B.: We rely on MinGW (gfortran) to emit `prima_setlocale_import` as a statically initialized
! function pointer without module name mangling. This behavior is NOT guaranteed by the Fortran
! standard but has been verified in the GCC source code for all releases from 12.1.0 through
! 16.2.0 (as of 20261215). Since this wrapper is only needed for MinGW 12--16, we tolerate this
! nonstandard behavior and non-portability.
procedure(original_setlocale), pointer, public, bind(c) :: prima_setlocale_import => wrap_setlocale

contains

function copy_numeric_locale(locale_name) result(saved_locale)
!--------------------------------------------------------------------------------------------------!
! This function copies the null-terminated locale name at LOCALE_NAME into the saved buffer and
! returns a pointer to the copy, or a null pointer if the input is null or the name is too long.
!--------------------------------------------------------------------------------------------------!
use, intrinsic :: iso_c_binding, only: c_associated, c_char, c_f_pointer, c_loc, c_null_ptr, c_ptr, c_size_t
implicit none

! Inputs
type(c_ptr), value, intent(in) :: locale_name
! Outputs
type(c_ptr) :: saved_locale
! Local variables
character(kind=c_char), pointer :: current_locale(:)
integer(c_size_t) :: length

saved_locale = c_null_ptr

! A null input does not point to a locale name to copy.
if (.not. c_associated(locale_name)) return

length = c_strlen(locale_name)
! Reserve a byte for the null terminator and reject oversized names rather than truncating.
if (length >= NUMERIC_LOCALE_CAPACITY) return

! Include the null terminator and associate the C string with a Fortran array of that length.
length = length + 1_c_size_t
call c_f_pointer(locale_name, current_locale, [length])
! Copy the complete string into the saved buffer and return its address.
numeric_locale(1:length) = current_locale
saved_locale = c_loc(numeric_locale(1))
end function copy_numeric_locale

function wrap_setlocale(category, locale) result(result) bind(c, name="__wrap_setlocale")
!--------------------------------------------------------------------------------------------------!
! This function calls the original C setlocale and preserves successful LC_NUMERIC query results in
! the saved buffer so that libgfortran can safely restore the locale after formatted I/O.
!--------------------------------------------------------------------------------------------------!
use, intrinsic :: iso_c_binding, only: c_associated, c_int, c_ptr
implicit none

! Inputs
integer(c_int), value, intent(in) :: category
type(c_ptr), value, intent(in) :: locale
! Outputs
type(c_ptr) :: result

! Call the real setlocale function to get the locale string.
result = original_setlocale(category, locale)

! If the condition is false, the wrapper leaves result as returned by the real setlocale and returns
! it unchanged. That is expected for other categories, locale-setting calls, or failed queries. The
! wrapper only needs to copy the string when there is a successful LC_NUMERIC query, because that is
! the pointer libgfortran may retain and later use to restore the locale.
if (category == LC_NUMERIC .and. .not. c_associated(locale) .and. c_associated(result)) then
    result = copy_numeric_locale(result)
end if
end function wrap_setlocale

end module setlocale_wrapper_mod
