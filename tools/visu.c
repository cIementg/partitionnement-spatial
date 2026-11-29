/*
 * visu.c - visualisation SVG d'une structure, des collisions et des requêtes.
 *
 *   visu <structure|all> [n] [uniform|clustered] [homogeneous|variable] [dossier] [images]
 *
 * Produit <dossier>/<structure>_<dist>_<taille>.svg avec :
 *   - la structure (cellules, nœuds, plans de coupe, intervalles...)
 *   - les objets, en rouge s'ils sont en collision
 *   - une requête rectangle (bleu) et ses résultats (contour vert)
 *   - les 8 plus proches voisins d'un point (segments orange)
 */
#include <stdio.h>
#include <string.h>
#include "index.h"
#include "world.h"

#define CANVAS 800.0f

static void render(const IndexVTable *vt, const WorldParams *p, int frames, const char *dir)
{
    World w;
    void *s;
    PairList pl = { 0 };
    IdList res = { 0 };
    char *colliding;
    char path[512];
    FILE *f;
    float sc;
    int i, knn_ids[8], nk;
    AABB q;
    float kx, ky;

    world_generate(&w, p);
    s = vt->create(&w);
    vt->build(s, &w);
    for (i = 0; i < frames; i++) {
        world_step(&w, 1.0f / 60.0f);
        vt->update(s, &w);
    }
    vt->pairs(s, &w, &pl);

    colliding = (char *)xcalloc((size_t)w.n, 1);
    for (i = 0; i < (int)pl.n; i++) colliding[pl.data[i].a] = colliding[pl.data[i].b] = 1;

    q.minx = w.width * 0.55f; q.miny = w.height * 0.15f;
    q.maxx = w.width * 0.75f; q.maxy = w.height * 0.35f;
    vt->query_rect(s, &w, q, &res);
    kx = w.width * 0.3f; ky = w.height * 0.7f;
    nk = vt->knn(s, &w, kx, ky, 8, knn_ids);

    snprintf(path, sizeof(path), "%s/%s_%s_%s.svg", dir, vt->name, dist_name(p->dist), size_name(p->size));
    f = fopen(path, "w");
    if (!f) { perror(path); exit(1); }
    sc = CANVAS / w.width;

    fprintf(f, "<svg xmlns='http://www.w3.org/2000/svg' width='%d' height='%d' viewBox='0 0 %d %d' font-family='sans-serif'>\n",
            (int)CANVAS, (int)CANVAS + 120, (int)CANVAS, (int)CANVAS + 120);
    fprintf(f, "<rect width='100%%' height='100%%' fill='#ffffff'/>\n");
    fprintf(f, "<rect x='0' y='0' width='%.1f' height='%.1f' fill='#f8fafc' stroke='#334155'/>\n",
            w.width * sc, w.height * sc);
    if (vt->draw_svg) vt->draw_svg(s, &w, f, sc);

    /* objets */
    fprintf(f, "<g stroke-width='0.4'>\n");
    for (i = 0; i < w.n; i++) {
        const Object *o = &w.obj[i];
        fprintf(f, "<circle cx='%.2f' cy='%.2f' r='%.2f' fill='%s' fill-opacity='0.8' stroke='%s'/>\n",
                o->x * sc, o->y * sc, fmaxf(o->r * sc, 0.6f),
                colliding[i] ? "#ef4444" : "#64748b", colliding[i] ? "#991b1b" : "#334155");
    }
    fprintf(f, "</g>\n");

    /* requête rectangle */
    fprintf(f, "<rect x='%.2f' y='%.2f' width='%.2f' height='%.2f' fill='#3b82f6' fill-opacity='0.08' "
               "stroke='#1d4ed8' stroke-width='1.5' stroke-dasharray='6,3'/>\n",
            q.minx * sc, q.miny * sc, (q.maxx - q.minx) * sc, (q.maxy - q.miny) * sc);
    for (i = 0; i < res.n; i++) {
        const Object *o = &w.obj[res.data[i]];
        fprintf(f, "<circle cx='%.2f' cy='%.2f' r='%.2f' fill='none' stroke='#16a34a' stroke-width='1.2'/>\n",
                o->x * sc, o->y * sc, fmaxf(o->r * sc, 0.6f) + 1.0f);
    }
    /* k plus proches voisins */
    for (i = 0; i < nk; i++) {
        const Object *o = &w.obj[knn_ids[i]];
        fprintf(f, "<line x1='%.2f' y1='%.2f' x2='%.2f' y2='%.2f' stroke='#ea580c' stroke-width='1.5'/>\n",
                kx * sc, ky * sc, o->x * sc, o->y * sc);
    }
    fprintf(f, "<circle cx='%.2f' cy='%.2f' r='4' fill='#ea580c'/>\n", kx * sc, ky * sc);

    fprintf(f, "<text x='8' y='%.1f' font-size='15' fill='#0f172a'>%s - n=%d, %s, %s</text>\n",
            CANVAS + 95.0f, vt->name, w.n, dist_name(p->dist), size_name(p->size));
    fprintf(f, "<text x='8' y='%.1f' font-size='13' fill='#334155'>%zu paires en collision (rouge) - "
               "%d objets dans le rectangle (vert) - 8 plus proches voisins (orange) - %.0f Ko</text>\n",
            CANVAS + 113.0f, pl.n, res.n, vt->memory(s) / 1024.0);
    fprintf(f, "</svg>\n");
    fclose(f);
    printf("%s\n", path);

    free(colliding);
    pairlist_free(&pl);
    idlist_free(&res);
    vt->destroy(s);
    world_free(&w);
}

int main(int argc, char **argv)
{
    const char *which = argc > 1 ? argv[1] : "all";
    WorldParams p = { 800, DIST_CLUSTERED, SIZE_VARIABLE, 60.0f, 42 };
    const char *dir = argc > 5 ? argv[5] : ".";
    int frames = argc > 6 ? atoi(argv[6]) : 0, i;

    if (argc > 2) p.n = atoi(argv[2]);
    if (argc > 3) p.dist = strcmp(argv[3], "uniform") == 0 ? DIST_UNIFORM : DIST_CLUSTERED;
    if (argc > 4) p.size = strcmp(argv[4], "homogeneous") == 0 ? SIZE_HOMOGENEOUS : SIZE_VARIABLE;

    if (strcmp(which, "all") == 0) {
        for (i = 0; i < NUM_INDICES; i++) render(ALL_INDICES[i], &p, frames, dir);
        return 0;
    }
    if (!index_by_name(which)) {
        fprintf(stderr, "structure inconnue : %s\n", which);
        return 1;
    }
    render(index_by_name(which), &p, frames, dir);
    return 0;
}
