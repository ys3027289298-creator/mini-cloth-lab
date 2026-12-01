/* damping */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* damping: velocity damping that must not overshoot */
static double decay(double v, double factor) {
    if (factor < 0.0 || factor > 1.0) return -1.0;
    return v * (1.0 - factor);
}
/* a critically damped spring settles without oscillation */
static int critical(double damping, double mass, double k) {
    if (mass <= 0.0 || k <= 0.0 || damping < 0.0) return -1;
    double c = 2.0 * sqrt(k * mass);
    return fabs(damping - c) < c * 0.01 ? 1 : 0;
}
int main(void) {
    check("decay", fabs(decay(1.0, 0.5) - 0.5) < 1e-9);
    check("full", decay(1.0, 1.0) == 0.0);
    check("d_bad", decay(1.0, 2.0) < 0.0);
    check("crit", critical(2.0, 1.0, 1.0) == 1);
    check("under", critical(0.5, 1.0, 1.0) == 0);
    check("c_bad", critical(1.0, 0.0, 1.0) == -1);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
