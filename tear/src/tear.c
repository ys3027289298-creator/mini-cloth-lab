/* tear */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* tear: strain above a threshold breaks the spring */
static double strain(double rest, double cur) {
    if (rest <= 0.0) return -1.0;
    return (cur - rest) / rest;
}
static int breaks(double s, double limit) {
    if (limit <= 0.0) return -1;
    return fabs(s) > limit ? 1 : 0;
}
int main(void) {
    check("strain", fabs(strain(1.0, 1.5) - 0.5) < 1e-9);
    check("compressed", strain(1.0, 0.5) < 0.0);
    check("s_bad", strain(0.0, 1.0) < 0.0);
    check("break", breaks(0.6, 0.5) == 1);
    check("hold", breaks(0.4, 0.5) == 0);
    check("b_bad", breaks(0.6, 0.0) == -1);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
