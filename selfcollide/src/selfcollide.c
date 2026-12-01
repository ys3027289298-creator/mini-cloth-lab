/* selfcollide */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* selfcollide: reject pairs that are already close in rest space */
static double dist3(double ax,double ay,double az,double bx,double by,double bz){
    double dx=ax-bx,dy=ay-by,dz=az-bz;
    return sqrt(dx*dx+dy*dy+dz*dz);
}
static int should_test(double rest_dist, double thresh, double cur_dist, double min_gap) {
    if (thresh <= 0.0 || min_gap <= 0.0) return -1;
    if (rest_dist < thresh) return 0;     /* neighbours, skip */
    return cur_dist < min_gap ? 1 : 0;
}
int main(void) {
    check("d", fabs(dist3(0,0,0,1,0,0) - 1.0) < 1e-9);
    check("skip_rest", should_test(0.01, 0.05, 0.001, 0.02) == 0);
    check("test", should_test(0.2, 0.05, 0.001, 0.02) == 1);
    check("far", should_test(0.2, 0.05, 0.5, 0.02) == 0);
    check("bad", should_test(0.2, 0.0, 0.001, 0.02) == -1);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
