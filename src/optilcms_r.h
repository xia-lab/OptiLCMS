#ifndef OPTILCMS_R_H
#define OPTILCMS_R_H

/* Clang with -pedantic flags R 4.6's fixed-base Rboolean enum before C23. */
#if defined(__clang__) && !defined(__cplusplus)
# if __has_warning("-Wc23-extensions")
#  pragma clang diagnostic push
#  pragma clang diagnostic ignored "-Wc23-extensions"
# endif
#endif

#include <R.h>

#if defined(__clang__) && !defined(__cplusplus)
# if __has_warning("-Wc23-extensions")
#  pragma clang diagnostic pop
# endif
#endif

#endif
