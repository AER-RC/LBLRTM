/*
 * macOS blank-common workaround for LBLRTM (GitHub issue AER-RC/LBLRTM#82).
 *
 * The routines of LBLRTM reference Fortran blank common ``___BLNK__`` with
 * two different sizes: lblrtm.o declares a small amount, while lblatm.o and
 * lbllow.o declare 144026 default-integer words (576104 bytes for single
 * precision builds, 1152208 bytes for double precision builds).  The macOS
 * linker allocates a common symbol using the FIRST size it sees instead of
 * the largest one, so the HIRAC1 array (stored in blank common) overruns
 * the allocation and clobbers /BNDPRP/ (surface boundary properties).
 *
 * Defining the symbol here as a strong, full-size object forces the linker
 * to reserve enough storage for every routine.  Compile with -fno-common.
 * LBLRTM_BLANK_COMMON_BYTES is supplied by build/make_lblrtm according to
 * P_TYPE (sgl: 576104, dbl: 1152208).
 */
#if defined(__APPLE__)
#ifndef LBLRTM_BLANK_COMMON_BYTES
#error "LBLRTM_BLANK_COMMON_BYTES must be defined when compiling blank_common.c"
#endif
char __BLNK__[LBLRTM_BLANK_COMMON_BYTES] __attribute__((aligned(16)));
#endif
