
/* spring: mass-spring integration for cloth. */
#include <stdio.h>
#include <math.h>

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

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
