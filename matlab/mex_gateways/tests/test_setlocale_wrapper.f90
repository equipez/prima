program test_setlocale_wrapper
!--------------------------------------------------------------------------------------------------!
! This program tests that direct and DLL-import calls to setlocale reach the wrapper and that
! formatted Fortran output refreshes the wrapper's saved copy of the numeric locale.
!--------------------------------------------------------------------------------------------------!

    use iso_c_binding, only: c_associated, c_char, c_f_pointer, c_int, c_null_char, c_null_ptr, c_ptr
    implicit none
    integer(c_int), parameter :: lc_numeric = 4
    type(c_ptr) :: saved, imported, changed
    character(kind=c_char), pointer :: locale(:)
    character(len=10) :: output
    interface
        function setlocale(category, name) result(value) bind(c, name="setlocale")
            import c_int, c_ptr
            integer(c_int), value :: category
            type(c_ptr), value :: name
            type(c_ptr) :: value
        end function setlocale
        function imported_setlocale(category, name) result(value) bind(c, name="test_imported_setlocale")
            import c_int, c_ptr
            integer(c_int), value :: category
            type(c_ptr), value :: name
            type(c_ptr) :: value
        end function imported_setlocale
    end interface

    saved = setlocale(lc_numeric, c_null_ptr)
    if (.not. c_associated(saved)) stop 1
    call c_f_pointer(saved, locale, [2])
    if (locale(1) /= 'C' .or. locale(2) /= c_null_char) stop 2
    imported = imported_setlocale(lc_numeric, c_null_ptr)
    if (.not. c_associated(imported, saved)) stop 3

    ! A formatted write must refresh the wrapper's saved copy through libgfortran.
    locale(1) = 'X'
    write(output, '(i0)') 42
    if (trim(output) /= '42' .or. locale(1) /= 'C') stop 4
    changed = imported_setlocale(lc_numeric, c_null_ptr)
    if (.not. c_associated(changed, saved)) stop 5

end program test_setlocale_wrapper
