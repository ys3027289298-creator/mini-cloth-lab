/* bend */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* bend: bending stiffness from wavelength */
static double wavelength(double stiffness, double line_density) {
    if (stiffness <= 0.0 || line_density <= 0.0) return -1.0;
    return 2.0 * M_PI * sqrt(stiffness / line_density);
}
/* anisotropic stiffness gives two wavelengths; the ratio is the sqrt of the ratio */
static double ratio(double k_par, double k_perp) {
    if (k_par <= 0.0 || k_perp <= 0.0) return -1.0;
    return sqrt(k_par / k_perp);
}
int main(void) {
    check("wl", wavelength(1.0, 1.0) > 0.0);
    check("stiffer_longer", wavelength(4.0, 1.0) > wavelength(1.0, 1.0));
    check("w_bad", wavelength(0.0, 1.0) < 0.0);
    check("ratio", fabs(ratio(4.0, 1.0) - 2.0) < 1e-9);
    check("iso", fabs(ratio(1.0, 1.0) - 1.0) < 1e-9);
    check("r_bad", ratio(0.0, 1.0) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
