
/* constraint: distance constraint solved by relaxation. */
#include <stdio.h>
#include <math.h>

typedef struct { float x, y, z; } V3;
static V3 v3(float x, float y, float z) { V3 r = { x, y, z }; return r; }
static V3 sub(V3 a, V3 b) { return v3(a.x-b.x, a.y-b.y, a.z-b.z); }
static V3 add(V3 a, V3 b) { return v3(a.x+b.x, a.y+b.y, a.z+b.z); }
static V3 mul(V3 a, float s) { return v3(a.x*s, a.y*s, a.z*s); }
static float dot(V3 a, V3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
static float len(V3 a) { return sqrtf(dot(a, a)); }

/* one relaxation step: push both ends toward the target distance,
   weighted by inverse mass */
static int relax_distance(V3* pa, float wa, V3* pb, float wb, float rest, float stiffness) {
    if (!pa || !pb || rest < 0.0f) return -1;
    if (stiffness < 0.0f || stiffness > 1.0f) return -2;
    float wsum = wa + wb;
    if (wsum <= 0.0f) return 0;   /* both pinned */
    V3 d = sub(*pb, *pa);
    float l = len(d);
    if (l < 1e-6f) return 0;
    float diff = (l - rest) / l * stiffness;
    V3 corr = mul(d, diff);
    *pa = add(*pa, mul(corr, wa / wsum));
    *pb = add(*pb, mul(corr, -wb / wsum));
    return 0;
}

/* strain: |l - rest| / rest */
static int strain(V3 a, V3 b, float rest, float* out) {
    if (!out || rest <= 0.0f) return -1;
    *out = fabsf(len(sub(b, a)) - rest) / rest;
    return 0;
}

/* total residual over N constraints, for convergence checks */
static float residual(V3* pa, V3* pb, float* rest, int n) {
    float r = 0.0f;
    for (int i = 0; i < n; i++) {
        float s = 0.0f;
        if (strain(pa[i], pb[i], rest[i], &s) == 0) r += s;
    }
    return r;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    V3 a = v3(0,0,0), b = v3(2,0,0);
    check("relax_ok", relax_distance(&a, 1.0f, &b, 1.0f, 1.0f, 1.0f) == 0);
    float l = len(sub(b, a));
    check("relax_to_rest", fabsf(l - 1.0f) < 1e-5f);

    /* symmetric: midpoint stays put */
    V3 a2 = v3(-1,0,0), b2 = v3(1,0,0);
    relax_distance(&a2, 1.0f, &b2, 1.0f, 2.0f, 1.0f);
    check("mid_symmetric", fabsf(a2.x + b2.x) < 1e-5f);

    /* pinned end takes no correction */
    V3 a3 = v3(0,0,0), b3 = v3(2,0,0);
    relax_distance(&a3, 0.0f, &b3, 1.0f, 1.0f, 1.0f);
    check("pinned_fixed", a3.x == 0.0f && a3.y == 0.0f);
    check("free_moves", fabsf(b3.x - 1.0f) < 1e-5f);

    /* partial stiffness leaves residual strain */
    V3 a4 = v3(0,0,0), b4 = v3(2,0,0);
    relax_distance(&a4, 1.0f, &b4, 1.0f, 1.0f, 0.5f);
    float s4 = 0.0f;
    strain(a4, b4, 1.0f, &s4);
    check("partial_has_strain", s4 > 0.0f);

    check("bad_stiffness", relax_distance(&a, 1.0f, &b, 1.0f, 1.0f, 1.5f) == -2);
    check("bad_rest", relax_distance(&a, 1.0f, &b, 1.0f, -1.0f, 1.0f) == -1);

    V3 pa[2] = { v3(0,0,0), v3(0.5f,0,0) };
    V3 pb[2] = { v3(2,0,0), v3(3,0,0) };
    float rest[2] = { 1.0f, 1.0f };
    float r0 = residual(pa, pb, rest, 2);
    check("residual_positive", r0 > 0.0f);
    for (int i = 0; i < 20; i++) {
        relax_distance(&pa[0], 1.0f, &pb[0], 1.0f, rest[0], 1.0f);
        relax_distance(&pa[1], 1.0f, &pb[1], 1.0f, rest[1], 1.0f);
    }
    float r1 = residual(pa, pb, rest, 2);
    check("residual_decreases", r1 < r0);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
