/* rest */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* rest: springs keep their rest length even when the mesh is scaled */
static double scaled_rest(double rest, double scale) {
    if (rest <= 0.0 || scale <= 0.0) return -1.0;
    return rest * scale;
}
/* effective bending stiffness scales with the square of the rest length */
static double effective(double k, double rest) {
    if (k <= 0.0 || rest <= 0.0) return -1.0;
    return k * rest * rest;
}
int main(void) {
    check("scaled", fabs(scaled_rest(1.0, 2.0) - 2.0) < 1e-9);
    check("s_bad", scaled_rest(0.0, 2.0) < 0.0);
    check("eff", fabs(effective(1.0, 2.0) - 4.0) < 1e-9);
    check("longer_stiffer", effective(1.0, 3.0) > effective(1.0, 2.0));
    check("e_bad", effective(0.0, 2.0) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
