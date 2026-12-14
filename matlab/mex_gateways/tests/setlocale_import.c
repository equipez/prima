/*
 * Helper for testing the DLL-import call path to the setlocale wrapper.
 * This file is needed only to test the wrapper used to circumvent a MinGW libgfortran bug;
 * it is not needed if that workaround is unnecessary. See https://github.com/libprima/prima/pull/322.
 */
#include <locale.h>

/* Force the DLL-import form even when the toolchain's headers use a direct call. */
__declspec(dllimport) char *setlocale(int, const char *);

char *test_imported_setlocale(int category, const char *locale)
{
    return setlocale(category, locale);
}
