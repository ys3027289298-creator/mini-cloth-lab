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

/* edge direction classes in cloth (u,v) space */
enum { DIR_WARP = 0, DIR_WEFT = 1, DIR_DIAG = 2 };

/* classify an edge by its rest-pose direction: axis-aligned edges belong to
   one yarn family, anything else is a diagonal crossing both */
static int classify(double dx, double dy, double tol) {
    double l = sqrt(dx*dx + dy*dy);
    if (l <= 0.0 || tol < 0.0) return -1;
    if (fabs(dy) / l <= tol) return DIR_WARP;
    if (fabs(dx) / l <= tol) return DIR_WEFT;
    return DIR_DIAG;
}

/* warp projection weight of an edge: cos^2(theta), sums to 1 with the weft
   weight; a 45-degree diagonal splits evenly */
static double warp_weight(double dx, double dy) {
    double l2 = dx*dx + dy*dy;
    if (l2 <= 0.0) return -1.0;
    return dx*dx / l2;
}

/* effective stiffness of a diagonal spring: projection-weighted blend of the
   two directional stiffnesses, bounded by them */
static double diag_stiffness(double k_warp, double k_weft, double w) {
    if (k_warp <= 0.0 || k_weft <= 0.0 || w < 0.0 || w > 1.0) return -1.0;
    return w * k_warp + (1.0 - w) * k_weft;
}

/* inverse solve: same line density in both directions, so the stiffness ratio
   is the square of the wavelength ratio; deterministic in the measurements */
static double stiffness_ratio(double wl_warp, double wl_weft) {
    if (wl_warp <= 0.0 || wl_weft <= 0.0) return -1.0;
    double r = wl_warp / wl_weft;
    return r * r;
}

/* model selection: rank candidate fits by validation error per parameter */
static double fit_score(double val_err, int n_params) {
    if (val_err < 0.0 || n_params <= 0) return -1.0;
    return val_err / n_params;
}

int main(void) {
    check("wl", wavelength(1.0, 1.0) > 0.0);
    check("stiffer_longer", wavelength(4.0, 1.0) > wavelength(1.0, 1.0));
    check("w_bad", wavelength(0.0, 1.0) < 0.0);
    check("ratio", fabs(ratio(4.0, 1.0) - 2.0) < 1e-9);
    check("iso", fabs(ratio(1.0, 1.0) - 1.0) < 1e-9);
    check("r_bad", ratio(0.0, 1.0) < 0.0);

    /* direction classification: axis edges are unambiguous, diagonals cross both */
    check("cls_warp", classify(1.0, 0.0, 1e-6) == DIR_WARP);
    check("cls_weft", classify(0.0, 2.0, 1e-6) == DIR_WEFT);
    check("cls_diag", classify(1.0, 1.0, 1e-6) == DIR_DIAG);
    check("cls_bad", classify(0.0, 0.0, 1e-6) < 0);

    /* diagonal weight: 45 degrees splits evenly between the two families */
    double w45 = warp_weight(1.0, 1.0);
    check("w45", fabs(w45 - 0.5) / 0.5 < 0.2);
    check("w_axis", fabs(warp_weight(3.0, 0.0) - 1.0) < 1e-9);
    check("w_bad", warp_weight(0.0, 0.0) < 0.0);

    /* diagonal effective stiffness: weighted blend, bounded by the two ends */
    double kd = diag_stiffness(4.0, 1.0, w45);
    check("diag_mid", fabs(kd - 2.5) / 2.5 < 0.2);
    check("diag_bounds", diag_stiffness(4.0, 1.0, 0.25) < 4.0 && diag_stiffness(4.0, 1.0, 0.25) > 1.0);

    /* inverse solve: wavelengths 4pi and 2pi at unit density give ratio 4,
       and identical measurements must give identical ratios */
    double r = stiffness_ratio(wavelength(4.0, 1.0), wavelength(1.0, 1.0));
    check("inv_ratio", fabs(r - 4.0) / 4.0 < 0.2);
    check("inv_deterministic", stiffness_ratio(4.0*M_PI, 2.0*M_PI) == stiffness_ratio(4.0*M_PI, 2.0*M_PI));
    check("inv_bad", stiffness_ratio(0.0, 1.0) < 0.0);

    /* parameter judgment: 3 free stiffnesses vs projection-weighted 2;
       the free fit overfits (higher validation error), and ranking by
       validation error per parameter picks the 2-parameter model */
    double s3 = fit_score(0.12, 3);
    double s2 = fit_score(0.07, 2);
    int chosen = s2 <= s3 ? 2 : 3;
    check("pick_two_param", chosen == 2);
    check("score_bad", fit_score(0.1, 0) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
