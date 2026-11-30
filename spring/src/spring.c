
/* spring: mass-spring integration for cloth. */
#include <stdio.h>
#include <math.h>

#define BEND_PI 3.14159265358979323846f

typedef struct { float x, y, z; } V3;

static V3 v3(float x, float y, float z) { V3 r = { x, y, z }; return r; }
static V3 add(V3 a, V3 b) { return v3(a.x+b.x, a.y+b.y, a.z+b.z); }
static V3 sub(V3 a, V3 b) { return v3(a.x-b.x, a.y-b.y, a.z-b.z); }
static V3 mul(V3 a, float s) { return v3(a.x*s, a.y*s, a.z*s); }
static float dot(V3 a, V3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
static float len(V3 a) { return sqrtf(dot(a, a)); }

/* semi-implicit euler: v += (g + f/m) * dt; x += v * dt */
static int integrate(V3* pos, V3* vel, V3 force, float inv_mass, V3 gravity, float dt) {
    if (!pos || !vel || dt <= 0.0f || inv_mass < 0.0f) return -1;
    /* inv_mass == 0 means pinned: it takes no force at all, including gravity */
    if (inv_mass == 0.0f) return 0;
    V3 acc = add(gravity, mul(force, inv_mass));
    *vel = add(*vel, mul(acc, dt));
    *pos = add(*pos, mul(*vel, dt));
    return 0;
}

/* spring force between two points: F = -k (|d| - rest) * dir, with damping
   along the spring axis only */
static int spring_force(V3 pa, V3 va, V3 pb, V3 vb, float rest, float k, float damp, V3* fa) {
    if (!fa || rest < 0.0f || k < 0.0f) return -1;
    V3 d = sub(pb, pa);
    float l = len(d);
    if (l < 1e-6f) { *fa = v3(0,0,0); return 0; }
    V3 dir = mul(d, 1.0f / l);
    float rel = dot(sub(vb, va), dir);
    float f = -k * (l - rest) - damp * rel;
    *fa = mul(dir, f);
    return 0;
}

/* damping ratio to coefficient: c = 2 * zeta * sqrt(k * m) */
static int damping_coeff(float k, float m, float zeta, float* out) {
    if (!out || k < 0.0f || m <= 0.0f || zeta < 0.0f) return -1;
    *out = 2.0f * zeta * sqrtf(k * m);
    return 0;
}

/* ---- anisotropic bending ----
   A cloth grid has two edge families: axis-aligned edges (warp = x, weft = y)
   and diagonal edges, which belong to neither warp nor weft.  Three bending
   stiffnesses decide the shape, one per family: */

typedef enum { EDGE_WARP = 0, EDGE_WEFT = 1, EDGE_DIAG = 2 } EdgeKind;

typedef struct {
    float k_warp;    /* stiffness of axis-aligned x edges */
    float k_weft;    /* stiffness of axis-aligned y edges */
    float k_diag;    /* stiffness of diagonal edges */
    float rest_warp; /* rest length of x edges, metres */
    float rest_weft; /* rest length of y edges, metres */
    float rest_diag; /* rest length of diagonal edges, metres */
} BendParams;

/* equal rest lengths: the two diagonal variants (2 params) collapse to one */
static int bend_init_symmetric(float k_warp, float k_weft, float rest, BendParams* p) {
    if (!p || k_warp < 0.0f || k_weft < 0.0f || rest <= 0.0f) return -1;
    p->k_warp = k_warp;
    p->k_weft = k_weft;
    p->k_diag = 0.5f * (k_warp + k_weft);
    p->rest_warp = p->rest_weft = rest;
    p->rest_diag = rest * sqrtf(2.0f);
    return 0;
}

/* diagonal gets its own stiffness (3 params); rest lengths per direction */
static int bend_init_general(const BendParams* in, BendParams* p) {
    if (!in || !p) return -1;
    if (in->k_warp < 0.0f || in->k_weft < 0.0f || in->k_diag < 0.0f) return -1;
    if (in->rest_warp <= 0.0f || in->rest_weft <= 0.0f || in->rest_diag <= 0.0f) return -1;
    *p = *in;
    return 0;
}

static float edge_rest(const BendParams* p, EdgeKind kind) {
    switch (kind) {
    case EDGE_WARP: return p->rest_warp;
    case EDGE_WEFT: return p->rest_weft;
    default:        return p->rest_diag;
    }
}

static float edge_k(const BendParams* p, EdgeKind kind) {
    switch (kind) {
    case EDGE_WARP: return p->k_warp;
    case EDGE_WEFT: return p->k_weft;
    default:        return p->k_diag;
    }
}

/* equivalent (continuum) bending stiffness of a spring-damper chain.
   B = k * L^2: it depends on spring rest length L, so a stiffness number
   cannot be read off a shape without knowing the grid spacing. */
static int bend_equivalent_b(float k, float rest_len, float* out) {
    if (!out || k < 0.0f || rest_len <= 0.0f) return -1;
    *out = k * rest_len * rest_len;
    return 0;
}

/* bending wavelength of a pinned string: lambda = 2*pi*sqrt(B/mu),
   mu = areal (or linear) mass density */
static int bend_wavelength(float b, float mu, float* out) {
    if (!out || b <= 0.0f || mu <= 0.0f) return -1;
    *out = 2.0f * BEND_PI * sqrtf(b / mu);
    return 0;
}

/* lambda is not scale-free either: in lattice units it is
   lambda/L = 2*pi*sqrt(k/mu), so the dimensionless wave count changes with
   rest length unless k is rescaled.  Report the lattice-unit wavelength. */
static int bend_wavelength_lattice(float k, float mu, float* out) {
    if (!out || k <= 0.0f || mu <= 0.0f) return -1;
    *out = 2.0f * BEND_PI * sqrtf(k / mu);
    return 0;
}

/* Measured wrinkle wavelengths in the two directions fix the stiffness ratio:
   lambda_x/lambda_y = sqrt(B_x/B_y) = sqrt(k_x/k_y) when the fabric is
   isotropic in density.  Return k_x/k_y. */
static int bend_stiffness_ratio_from_wavelengths(float lambda_x, float lambda_y, float* out) {
    if (!out || lambda_x <= 0.0f || lambda_y <= 0.0f) return -1;
    float r = lambda_x / lambda_y;
    *out = r * r;
    return 0;
}

/* With different spacings/warp-weft densities the ratio couples to length:
   B_x/B_y = (k_x L_x^2)/(k_y L_y^2).  Given the measured wavelength ratio and
   the weave spacings, recover the intrinsic stiffness ratio. */
static int bend_stiffness_ratio_anisotropic(float lambda_x, float lambda_y,
                                            float Lx, float Ly, float* out) {
    if (!out || lambda_x <= 0.0f || lambda_y <= 0.0f || Lx <= 0.0f || Ly <= 0.0f) return -1;
    float r = lambda_x / lambda_y;
    *out = r * r / (Lx * Lx / (Ly * Ly));
    return 0;
}

/* A pinned string of rest length L supports modes lambda_n = 2L/n, so the
   longest measurable wrinkle is 2L: too few periods and rounding swamps the
   ratio.  Return the smallest sample length needed to resolve `periods`
   wavelengths in a direction with wavelength lambda. */
static int bend_min_sample_length(float lambda, float min_periods, float* out) {
    if (!out || lambda <= 0.0f || min_periods <= 0.0f) return -1;
    *out = lambda * min_periods;
    return 0;
}

/* Number of experiments needed to separate stiffness from rest length:
   B = k L^2 has two unknowns per direction.  One fabric fixes the ratio
   B_x/B_y (from wavelengths), but a single (k, L) pair is only fixed up to
   the product -- a second fabric with a known different spacing gives an
   independent (k, L) equation.  So two groups per direction minimum. */
static int bend_min_experiment_groups(void) { return 2; }

/* Is the fit identifiable?  Returns 1 when stiffness and rest length can be
   separated by the experiment set: at least two distinct rest lengths per
   direction are required. */
static int bend_fit_identifiable(const float* rest_lengths, int n) {
    if (!rest_lengths || n < 2) return 0;
    for (int i = 0; i < n; i++)
        if (rest_lengths[i] <= 0.0f) return 0;
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
            if (fabsf(rest_lengths[i] - rest_lengths[j]) > 1e-4f * rest_lengths[j])
                return 1;
    return 0;
}

/* Going from wavelength ratio to stiffness ratio squares the relative error:
   d(k ratio)/(k ratio) = 2 * d(lambda ratio)/(lambda ratio).  So a 20% target
   on stiffness means measuring each wavelength to within ~10%. */
static int bend_ratio_error_gain(void) { return 2; }

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    V3 g = v3(0, -9.81f, 0);
    V3 pos = v3(0,0,0), vel = v3(0,0,0);
    check("integrate_ok", integrate(&pos, &vel, v3(0,0,0), 1.0f, g, 0.01f) == 0);
    check("falls", pos.y < 0.0f);
    check("vel_negative", vel.y < 0.0f);

    /* two half steps equal one full step for constant acceleration (semi-implicit
       is not exactly equal, but close for small dt) */
    V3 p1 = v3(0,0,0), v1 = v3(0,0,0);
    integrate(&p1, &v1, v3(0,0,0), 1.0f, g, 0.02f);
    V3 p2 = v3(0,0,0), v2 = v3(0,0,0);
    integrate(&p2, &v2, v3(0,0,0), 1.0f, g, 0.01f);
    integrate(&p2, &v2, v3(0,0,0), 1.0f, g, 0.01f);
    check("dt_split_close", fabsf(p1.y - p2.y) < 0.01f);

    check("bad_dt", integrate(&pos, &vel, v3(0,0,0), 1.0f, g, 0.0f) == -1);

    /* zero inv mass = pinned, must not move */
    V3 pp = v3(1,2,3), pv = v3(0,0,0);
    integrate(&pp, &pv, v3(0,0,0), 0.0f, g, 0.01f);
    check("pinned_static", pp.y == 2.0f);

    V3 fa;
    check("spring_ok", spring_force(v3(0,0,0), v3(0,0,0), v3(1,0,0), v3(0,0,0), 1.0f, 10.0f, 0.0f, &fa) == 0);
    check("spring_zero_at_rest", fabsf(len(fa)) < 1e-5f);

    spring_force(v3(0,0,0), v3(0,0,0), v3(2,0,0), v3(0,0,0), 1.0f, 10.0f, 0.0f, &fa);
    check("stretched_pulls_in", fa.x < 0.0f);

    spring_force(v3(0,0,0), v3(0,0,0), v3(0.5f,0,0), v3(0,0,0), 1.0f, 10.0f, 0.0f, &fa);
    check("compressed_pushes_out", fa.x > 0.0f);

    /* moving apart along the axis gets damped */
    spring_force(v3(0,0,0), v3(0,0,0), v3(1,0,0), v3(1,0,0), 1.0f, 10.0f, 1.0f, &fa);
    check("damping_opposes", fa.x < 0.0f);

    float c = 0.0f;
    check("damp_coeff_ok", damping_coeff(100.0f, 1.0f, 1.0f, &c) == 0);
    check("damp_crit", fabsf(c - 20.0f) < 1e-3f);
    check("damp_bad", damping_coeff(100.0f, 0.0f, 1.0f, &c) == -1);

    /* ---- anisotropic bending: two-parameter (symmetric diagonal) ---- */
    BendParams bp;
    check("bend_init_ok", bend_init_symmetric(400.0f, 100.0f, 0.01f, &bp) == 0);
    check("bend_diag_avg", fabsf(bp.k_diag - 250.0f) < 1e-4f);
    check("bend_diag_rest", fabsf(bp.rest_diag - 0.01f * sqrtf(2.0f)) < 1e-6f);
    check("bend_edge_k", edge_k(&bp, EDGE_WARP) == 400.0f && edge_k(&bp, EDGE_WEFT) == 100.0f);
    check("bend_edge_rest", edge_rest(&bp, EDGE_WARP) == 0.01f);

    /* three-parameter model keeps the diagonal independent */
    BendParams in = { 400.0f, 100.0f, 40.0f, 0.01f, 0.01f, 0.014f };
    BendParams bp3;
    check("bend_init_general", bend_init_general(&in, &bp3) == 0);
    check("bend_diag_free", edge_k(&bp3, EDGE_DIAG) == 40.0f);
    in.k_diag = -1.0f;
    check("bend_bad_k", bend_init_general(&in, &bp3) == -1);

    /* equivalent stiffness B = k L^2, and lambda = 2 pi sqrt(B/mu) */
    float bx = 0.0f, by = 0.0f;
    bend_equivalent_b(400.0f, 0.01f, &bx);
    bend_equivalent_b(100.0f, 0.01f, &by);
    check("bend_b_ratio", fabsf(bx / by - 4.0f) < 1e-3f);

    float lx = 0.0f, ly = 0.0f;
    bend_wavelength(bx, 0.2f, &lx);
    bend_wavelength(by, 0.2f, &ly);
    check("bend_wavelength_ratio", fabsf(lx / ly - 2.0f) < 1e-3f);
    check("bend_wavelength_bad", bend_wavelength(0.0f, 0.2f, &lx) == -1);

    /* length is not decoupled: same k, double L -> 4x B -> 2x lambda */
    float b2 = 0.0f, l2 = 0.0f;
    bend_equivalent_b(400.0f, 0.02f, &b2);
    bend_wavelength(b2, 0.2f, &l2);
    check("bend_L_quadratic", fabsf(b2 / bx - 4.0f) < 1e-3f);
    check("bend_L_wavelength", fabsf(l2 / lx - 2.0f) < 1e-3f);

    /* in lattice units lambda/L = 2 pi sqrt(k/mu) removes L, which is why the
       actual grid spacing has to be quoted alongside every stiffness */
    float llat = 0.0f;
    check("bend_lattice_ok", bend_wavelength_lattice(400.0f, 0.2f, &llat) == 0);
    check("bend_lattice_matches", fabsf(llat - lx / 0.01f) < 1e-2f);

    /* measured wavelengths fix the stiffness ratio, isotropically ... */
    float kr = 0.0f;
    check("ratio_from_lambda", bend_stiffness_ratio_from_wavelengths(0.04f, 0.02f, &kr) == 0);
    check("ratio_is_square", fabsf(kr - 4.0f) < 1e-3f);

    /* ... and when spacings differ, the same wavelengths imply another k ratio */
    float kr_an = 0.0f;
    bend_stiffness_ratio_anisotropic(0.04f, 0.02f, 0.02f, 0.01f, &kr_an);
    check("ratio_couples_L", fabsf(kr_an - 1.0f) < 1e-3f);

    /* enough periods per direction to resolve the ratio */
    float need = 0.0f;
    check("min_sample_ok", bend_min_sample_length(0.02f, 6.0f, &need) == 0 && fabsf(need - 0.12f) < 1e-5f);

    /* two fabric groups (two rest lengths) are the minimum to decouple k, L */
    check("min_groups", bend_min_experiment_groups() == 2);
    float one[1] = { 0.01f };
    float two[2] = { 0.01f, 0.02f };
    float dup[2] = { 0.01f, 0.01f };
    check("fit_one_group_no", bend_fit_identifiable(one, 1) == 0);
    check("fit_two_groups_yes", bend_fit_identifiable(two, 2) == 1);
    check("fit_dup_no", bend_fit_identifiable(dup, 2) == 0);
    check("error_gain_two", bend_ratio_error_gain() == 2);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
