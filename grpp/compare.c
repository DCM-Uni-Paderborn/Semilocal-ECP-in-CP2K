#include "rpp.h"
#include <stdlib.h>
void full_ref(char *file, int z, double *b, double *c, double norm, double zeta, double *v) {
    double a[3] = {0, 0, 0};
    if (!libgrpp_is_initialized()) libgrpp_init();
    libgrpp_grpp_t *p = read_grpp(file, z);
    if (!p) abort();
    libgrpp_shell_t *sa = libgrpp_new_shell(a, 1, 1, &norm, &zeta);
    libgrpp_shell_t *sb = libgrpp_new_shell(b, 1, 1, &norm, &zeta);
    libgrpp_full_grpp_integrals(sa, sb, p, c, v, v+9, v+18, v+27);
    libgrpp_delete_shell(sa);
    libgrpp_delete_shell(sb);
    libgrpp_delete_grpp(p);
}
