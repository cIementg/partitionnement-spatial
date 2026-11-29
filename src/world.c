#include "world.h"

/* surface moyenne réservée par objet : la densité reste constante quand
 * n augmente, ce qui permet de comparer les tailles de scène entre elles. */
#define AREA_PER_OBJECT 400.0f
#define HOMOGENEOUS_RADIUS 2.0f

uint64_t rng_next(uint64_t *s)
{
    uint64_t x = *s;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *s = x;
    return x * 0x2545F4914F6CDD1DULL;
}

float rng_float(uint64_t *s)
{
    return (float)(rng_next(s) >> 40) * (1.0f / 16777216.0f);
}

float rng_range(uint64_t *s, float a, float b)
{
    return a + (b - a) * rng_float(s);
}

float rng_gauss(uint64_t *s)
{
    /* Box-Muller */
    float u1 = rng_float(s), u2 = rng_float(s);
    if (u1 < 1e-7f) u1 = 1e-7f;
    return sqrtf(-2.0f * logf(u1)) * cosf(6.2831853f * u2);
}

static float clampf(float v, float lo, float hi)
{
    return v < lo ? lo : (v > hi ? hi : v);
}

void world_generate(World *w, const WorldParams *p)
{
    uint64_t s = p->seed ? p->seed : 0x9E3779B97F4A7C15ULL;
    int i, nclusters = 0;
    float side = sqrtf((float)p->n * AREA_PER_OBJECT);
    float cx[512], cy[512], sigma = side * 0.02f;
    double rsum = 0.0;

    rng_next(&s);
    w->n = p->n;
    w->width = w->height = side;
    w->obj = (Object *)xmalloc((size_t)(p->n > 0 ? p->n : 1) * sizeof(Object));
    w->rmax = 0.0f;

    if (p->dist == DIST_CLUSTERED) {
        nclusters = p->n / 1000;
        if (nclusters < 4) nclusters = 4;
        if (nclusters > 512) nclusters = 512;
        for (i = 0; i < nclusters; i++) {
            cx[i] = rng_range(&s, 0.1f * side, 0.9f * side);
            cy[i] = rng_range(&s, 0.1f * side, 0.9f * side);
        }
    }

    for (i = 0; i < p->n; i++) {
        Object *o = &w->obj[i];
        float ang, sp;
        if (p->dist == DIST_UNIFORM) {
            o->x = rng_range(&s, 0.0f, side);
            o->y = rng_range(&s, 0.0f, side);
        } else {
            int c = (int)(rng_next(&s) % (uint64_t)nclusters);
            o->x = clampf(cx[c] + sigma * rng_gauss(&s), 0.0f, side);
            o->y = clampf(cy[c] + sigma * rng_gauss(&s), 0.0f, side);
        }
        if (p->size == SIZE_HOMOGENEOUS) {
            o->r = HOMOGENEOUS_RADIUS;
        } else {
            /* beaucoup de petits objets, quelques très gros (1 à 32) */
            float u = rng_float(&s);
            float u2 = u * u, u4 = u2 * u2, u8 = u4 * u4;
            o->r = 1.0f + 31.0f * u8 * u2;
        }
        ang = rng_range(&s, 0.0f, 6.2831853f);
        sp = rng_range(&s, 0.0f, p->speed);
        o->vx = sp * cosf(ang);
        o->vy = sp * sinf(ang);
        if (o->r > w->rmax) w->rmax = o->r;
        rsum += o->r;
    }
    w->rmean = p->n > 0 ? (float)(rsum / p->n) : 1.0f;
}

void world_step(World *w, float dt)
{
    int i;
    for (i = 0; i < w->n; i++) {
        Object *o = &w->obj[i];
        o->x += o->vx * dt;
        o->y += o->vy * dt;
        /* rebond sur les bords du monde */
        if (o->x < 0.0f) { o->x = -o->x; o->vx = -o->vx; }
        if (o->x > w->width) { o->x = 2.0f * w->width - o->x; o->vx = -o->vx; }
        if (o->y < 0.0f) { o->y = -o->y; o->vy = -o->vy; }
        if (o->y > w->height) { o->y = 2.0f * w->height - o->y; o->vy = -o->vy; }
        o->x = clampf(o->x, 0.0f, w->width);
        o->y = clampf(o->y, 0.0f, w->height);
    }
}

void world_free(World *w)
{
    free(w->obj);
    w->obj = NULL;
    w->n = 0;
}

const char *dist_name(Distribution d)
{
    return d == DIST_UNIFORM ? "uniform" : "clustered";
}

const char *size_name(SizeMode s)
{
    return s == SIZE_HOMOGENEOUS ? "homogeneous" : "variable";
}
