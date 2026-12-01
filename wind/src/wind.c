/* wind */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* wind: force on a cloth patch depends on facing */
static double force(double pressure, double area, double cos_normal) {
    if (pressure < 0.0 || area < 0.0) return -1.0;
    return pressure * area * cos_normal;
}
/* a patch edge-on to the wind gets almost nothing */
static int edge_on(double cos_normal, double eps) {
    if (eps <= 0.0) return -1;
    return fabs(cos_normal) < eps ? 1 : 0;
}
int main(void) {
    check("full", force(1.0, 2.0, 1.0) == 2.0);
    check("angle", force(1.0, 2.0, 0.5) < force(1.0, 2.0, 1.0));
    check("f_bad", force(-1.0, 2.0, 1.0) < 0.0);
    check("edge", edge_on(0.01, 0.05) == 1);
    check("not_edge", edge_on(0.5, 0.05) == 0);
    check("e_bad", edge_on(0.0, 0.0) == -1);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
