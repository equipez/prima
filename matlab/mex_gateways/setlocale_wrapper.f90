module setlocale_wrapper_mod
!--------------------------------------------------------------------------------------------------!
! This module wraps setlocale to work around a MinGW libgfortran issue that may crash MATLAB during
! formatted I/O, which did happen with MinGW 12.1 (https://github.com/libprima/prima/issues/296).
! libgfortran may save a pointer returned by setlocale before changing LC_NUMERIC; UCRT can invalidate
! that pointer before it is restored. We return a stable copy of the locale name.
! For details, see https://github.com/libprima/prima/pull/321.
!--------------------------------------------------------------------------------------------------!

    use iso_c_binding, only: c_associated, c_char, c_f_pointer, c_int, c_loc, c_null_char, c_ptr
    implicit none
    private

    integer(c_int), parameter :: lc_numeric = 4
    character(kind=c_char), target, save :: numeric_locale(256)

    interface
        function real_setlocale(category, locale) result(result) bind(c, name="__real_setlocale")
            import c_int, c_ptr
            integer(c_int), value :: category
            type(c_ptr), value :: locale
            type(c_ptr) :: result
        end function real_setlocale
    end interface

contains

    function wrap_setlocale(category, locale) result(result) bind(c, name="__wrap_setlocale")
        integer(c_int), value :: category
        type(c_ptr), value :: locale
        type(c_ptr) :: result
        character(kind=c_char), pointer :: current_locale(:)
        integer :: i

        result = real_setlocale(category, locale)
        if (category == lc_numeric .and. .not. c_associated(locale) .and. c_associated(result)) then
            call c_f_pointer(result, current_locale, [size(numeric_locale)])
            do i = 1, size(numeric_locale)
                numeric_locale(i) = current_locale(i)
                if (current_locale(i) == c_null_char) exit
            end do
            if (i > size(numeric_locale)) numeric_locale(size(numeric_locale)) = c_null_char
            result = c_loc(numeric_locale(1))
        end if
    end function wrap_setlocale

end module setlocale_wrapper_mod
