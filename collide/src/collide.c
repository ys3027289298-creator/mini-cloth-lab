
/* collide: sphere and plane collision for cloth particles. */
#include <stdio.h>
#include <math.h>

typedef struct { float x, y, z; } V3;
static V3 v3(float x, float y, float z) { V3 r = { x, y, z }; return r; }
static V3 add(V3 a, V3 b) { return v3(a.x+b.x, a.y+b.y, a.z+b.z); }
static V3 sub(V3 a, V3 b) { return v3(a.x-b.x, a.y-b.y, a.z-b.z); }
static V3 mul(V3 a, float s) { return v3(a.x*s, a.y*s, a.z*s); }
static float dot(V3 a, V3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
static float len(V3 a) { return sqrtf(dot(a, a)); }

/* push the particle out of the sphere along the normal, and cancel the
   normal component of velocity (with restitution) */
static int collide_sphere(V3* p, V3* v, V3 center, float radius, float restitution) {
    if (!p || !v || radius <= 0.0f) return -1;
    if (restitution < 0.0f || restitution > 1.0f) return -2;
    V3 d = sub(*p, center);
    float l = len(d);
    if (l >= radius) return 0;
    if (l < 1e-6f) { d = v3(0,1,0); l = 1.0f; }
    V3 n = mul(d, 1.0f / l);
    *p = add(center, mul(n, radius));
    float vn = dot(*v, n);
    if (vn < 0.0f) {
        *v = sub(*v, mul(n, vn * (1.0f + restitution)));
    }
    return 0;
}

/* plane defined by point and normal; keep on the positive side */
static int collide_plane(V3* p, V3* v, V3 point, V3 normal, float friction) {
    if (!p || !v) return -1;
    if (friction < 0.0f || friction > 1.0f) return -2;
    float nl = len(normal);
    if (nl < 1e-6f) return -3;
    V3 n = mul(normal, 1.0f / nl);
    float d = dot(sub(*p, point), n);
    if (d >= 0.0f) return 0;
    *p = add(*p, mul(n, -d));
    float vn = dot(*v, n);
    if (vn < 0.0f) {
        V3 vnormal = mul(n, vn);
        V3 vtangent = sub(*v, vnormal);
        *v = add(mul(vtangent, 1.0f - friction), v3(0,0,0));
    }
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    V3 p = v3(0.5f,0,0), v = v3(-1,0,0);
    check("sphere_ok", collide_sphere(&p, &v, v3(0,0,0), 1.0f, 0.0f) == 0);
    check("pushed_out", fabsf(len(p) - 1.0f) < 1e-5f);
    check("normal_vel_killed", v.x >= -1e-6f);

    V3 p2 = v3(2,0,0), v2 = v3(-1,0,0);
    collide_sphere(&p2, &v2, v3(0,0,0), 1.0f, 0.0f);
    check("outside_untouched", p2.x == 2.0f && v2.x == -1.0f);

    V3 p3 = v3(0.5f,0,0), v3v = v3(-1,0,0);
    collide_sphere(&p3, &v3v, v3(0,0,0), 1.0f, 1.0f);
    check("bounce_reverses", v3v.x > 0.0f);

    check("bad_radius", collide_sphere(&p, &v, v3(0,0,0), 0.0f, 0.0f) == -1);
    check("bad_rest", collide_sphere(&p, &v, v3(0,0,0), 1.0f, 2.0f) == -2);

    V3 pp = v3(0,-0.5f,0), pv = v3(1,-1,0);
    check("plane_ok", collide_plane(&pp, &pv, v3(0,0,0), v3(0,1,0), 0.0f) == 0);
    check("plane_snaps", fabsf(pp.y) < 1e-5f);
    check("plane_normal_vel_killed", fabsf(pv.y) < 1e-6f);
    check("plane_tangent_kept", fabsf(pv.x - 1.0f) < 1e-6f);

    V3 pp2 = v3(0,-0.5f,0), pv2 = v3(1,-1,0);
    collide_plane(&pp2, &pv2, v3(0,0,0), v3(0,1,0), 1.0f);
    check("friction_kills_tangent", fabsf(pv2.x) < 1e-6f);

    check("bad_normal", collide_plane(&pp, &pv, v3(0,0,0), v3(0,0,0), 0.0f) == -3);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
