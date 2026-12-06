#include "EXTERN.h"
#include "config.h"
/* Some Conda Perls were built with glibc's former xlocale.h. The
 * matching declarations live in locale.h in newer Linux sysroots. */
#if defined(__linux__) && defined(__has_include) && defined(I_XLOCALE)
#  if !__has_include(<xlocale.h>)
#    undef I_XLOCALE
#  endif
#endif
#include "perl.h"
#include "XSUB.h"
#include <stdint.h>

extern int32_t pasa_exon_overlaps(const unsigned char *, size_t, int64_t, int64_t);

MODULE = PASA::RustOverlap PACKAGE = PASA::RustOverlap
PROTOTYPES: DISABLE

int
exon_overlaps(packed, start, end)
    SV *packed
    IV start
    IV end
    PREINIT:
        STRLEN bytes;
        const unsigned char *pairs;
    CODE:
        pairs = (const unsigned char *)SvPVbyte(packed, bytes);
        if (bytes % 16 != 0)
            croak("Invalid length for packed PASA segment coordinates");
        RETVAL = pasa_exon_overlaps(pairs, bytes / 16, start, end);
    OUTPUT:
        RETVAL
