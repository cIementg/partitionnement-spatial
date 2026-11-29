/* world.h - génération de scènes de test et simulation du mouvement */
#ifndef WORLD_H
#define WORLD_H

#include "common.h"

typedef enum { DIST_UNIFORM = 0, DIST_CLUSTERED = 1 } Distribution;
typedef enum { SIZE_HOMOGENEOUS = 0, SIZE_VARIABLE = 1 } SizeMode;

typedef struct {
    int n;
    Distribution dist;
    SizeMode size;
    float speed;   /* vitesse max des objets (0 = scène statique) */
    uint64_t seed;
} WorldParams;

/* générateur pseudo-aléatoire reproductible (xorshift64*) */
uint64_t rng_next(uint64_t *s);
float rng_float(uint64_t *s);               /* [0, 1) */
float rng_range(uint64_t *s, float a, float b);
float rng_gauss(uint64_t *s);               /* N(0, 1) */

void world_generate(World *w, const WorldParams *p);
void world_step(World *w, float dt);
void world_free(World *w);

const char *dist_name(Distribution d);
const char *size_name(SizeMode s);

#endif
