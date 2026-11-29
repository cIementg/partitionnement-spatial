/*
 * sap.c - Sweep and Prune (Cohen et al. 1995, I-COLLIDE) sur l'axe x.
 *
 * Les objets sont triés selon le début de leur intervalle en x (x - r).
 * Pour détecter les paires, on balaie la liste : un objet ne peut toucher
 * que les suivants dont l'intervalle commence avant la fin du sien.
 *
 * Cohérence temporelle : d'une image à l'autre, l'ordre change peu. La mise
 * à jour est donc un tri par insertion sur une liste presque triée, en
 * O(n + s) où s est le nombre d'échanges (petit si les objets bougent peu).
 *
 *   construction : O(n log n)   paires : O(n + nombre de chevauchements en x)
 *   mise à jour  : O(n + s)     mémoire : O(n)
 *   requêtes zone / k-NN : recherche dichotomique puis balayage, O(log n + bande)
 *   (efficaces seulement si la bande en x est fine)
 */
#include "index.h"

typedef struct {
    float minx;
    int id;
} SapEntry;

typedef struct {
    SapEntry *e;
    int n;
    float rmax;
    size_t last_swaps;
    KnnEntry *heap;
    int heap_cap;
} Sap;

static void *sap_create(const World *w)
{
    Sap *s = (Sap *)xcalloc(1, sizeof(Sap));
    s->n = w->n;
    s->e = (SapEntry *)xmalloc((size_t)(w->n > 0 ? w->n : 1) * sizeof(SapEntry));
    return s;
}

static void sap_destroy(void *self)
{
    Sap *s = (Sap *)self;
    free(s->e);
    free(s->heap);
    free(s);
}

static int cmp_entry(const void *a, const void *b)
{
    const SapEntry *p = (const SapEntry *)a, *q = (const SapEntry *)b;
    if (p->minx < q->minx) return -1;
    if (p->minx > q->minx) return 1;
    return (p->id > q->id) - (p->id < q->id);
}

static void sap_build(void *self, const World *w)
{
    Sap *s = (Sap *)self;
    int i;
    for (i = 0; i < w->n; i++) {
        s->e[i].minx = w->obj[i].x - w->obj[i].r;
        s->e[i].id = i;
    }
    s->rmax = w->rmax;
    qsort(s->e, (size_t)w->n, sizeof(SapEntry), cmp_entry);
}

static void sap_update(void *self, const World *w)
{
    Sap *s = (Sap *)self;
    int i, j;
    size_t swaps = 0;
    for (i = 0; i < s->n; i++) {
        const Object *o = &w->obj[s->e[i].id];
        s->e[i].minx = o->x - o->r;
    }
    /* tri par insertion : quasi linéaire grâce à la cohérence temporelle */
    for (i = 1; i < s->n; i++) {
        SapEntry v = s->e[i];
        j = i - 1;
        while (j >= 0 && s->e[j].minx > v.minx) {
            s->e[j + 1] = s->e[j];
            j--;
            swaps++;
        }
        s->e[j + 1] = v;
    }
    s->last_swaps = swaps;
}

/* premier indice dont minx >= v */
static int lower_bound(const Sap *s, float v)
{
    int lo = 0, hi = s->n;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        if (s->e[mid].minx < v) lo = mid + 1; else hi = mid;
    }
    return lo;
}

static void sap_query_rect(void *self, const World *w, AABB rect, IdList *out)
{
    Sap *s = (Sap *)self;
    /* un objet touchant le rectangle a minx >= rect.minx - 2 rmax */
    int i = lower_bound(s, rect.minx - 2.0f * s->rmax);
    for (; i < s->n && s->e[i].minx <= rect.maxx; i++) {
        const Object *o = &w->obj[s->e[i].id];
        if (o->x + o->r < rect.minx) continue;
        if (obj_in_rect(o, rect)) idlist_push(out, s->e[i].id);
    }
}

static void sap_query_circle(void *self, const World *w, float cx, float cy,
                             float rad, IdList *out)
{
    Sap *s = (Sap *)self;
    int i = lower_bound(s, cx - rad - 2.0f * s->rmax);
    for (; i < s->n && s->e[i].minx <= cx + rad; i++) {
        const Object *o = &w->obj[s->e[i].id];
        if (obj_in_circle(o, cx, cy, rad)) idlist_push(out, s->e[i].id);
    }
}

/*
 * k-NN : on part de la position de px dans la liste et on s'étend des deux
 * côtés. À droite, cx >= minx donc dist >= minx - px. À gauche,
 * cx <= minx + rmax donc dist >= px - minx - rmax. On s'arrête de chaque
 * côté quand la borne dépasse le k-ième meilleur.
 */
static int sap_knn(void *self, const World *w, float px, float py, int k, int *out)
{
    Sap *s = (Sap *)self;
    KnnHeap h;
    int r = lower_bound(s, px), l = r - 1;
    int lopen = l >= 0, ropen = r < s->n;
    if (k > s->heap_cap) {
        s->heap_cap = k;
        s->heap = (KnnEntry *)xrealloc(s->heap, (size_t)k * sizeof(KnnEntry));
    }
    knn_init(&h, s->heap, k);
    while (lopen || ropen) {
        float lbl = INFINITY, lbr = INFINITY, worst = knn_worst(&h);
        if (lopen) {
            float d = px - s->e[l].minx - s->rmax;
            lbl = d > 0.0f ? d * d : 0.0f;
            if (lbl > worst) { lopen = 0; lbl = INFINITY; }
        }
        if (ropen) {
            float d = s->e[r].minx - px;
            lbr = d > 0.0f ? d * d : 0.0f;
            if (lbr > worst) { ropen = 0; lbr = INFINITY; }
        }
        if (!lopen && !ropen) break;
        if (lopen && (!ropen || lbl <= lbr)) {
            const Object *o = &w->obj[s->e[l].id];
            knn_push(&h, dist2_points(px, py, o->x, o->y), s->e[l].id);
            if (--l < 0) lopen = 0;
        } else {
            const Object *o = &w->obj[s->e[r].id];
            knn_push(&h, dist2_points(px, py, o->x, o->y), s->e[r].id);
            if (++r >= s->n) ropen = 0;
        }
    }
    return knn_finish(&h, out);
}

static void sap_pairs(void *self, const World *w, PairList *out)
{
    Sap *s = (Sap *)self;
    int i, j;
    for (i = 0; i < s->n; i++) {
        const Object *a = &w->obj[s->e[i].id];
        float maxx = a->x + a->r;
        for (j = i + 1; j < s->n && s->e[j].minx < maxx; j++) {
            const Object *b = &w->obj[s->e[j].id];
            float dy = a->y - b->y, rs = a->r + b->r;
            if (dy >= rs || -dy >= rs) continue; /* élimination sur y */
            if (obj_collide(a, b)) pairlist_push(out, s->e[i].id, s->e[j].id);
        }
    }
}

static size_t sap_memory(const void *self)
{
    const Sap *s = (const Sap *)self;
    return sizeof(Sap) + (size_t)s->n * sizeof(SapEntry) + (size_t)s->heap_cap * sizeof(KnnEntry);
}

static void sap_draw_svg(const void *self, const World *w, FILE *f, float sc)
{
    /* projection des intervalles sur l'axe x, empilés sous la scène */
    const Sap *s = (const Sap *)self;
    int i, step = s->n > 400 ? s->n / 400 : 1;
    float y0 = w->height * sc + 6.0f;
    for (i = 0; i < s->n; i += step) {
        const Object *o = &w->obj[s->e[i].id];
        float y = y0 + (float)(i / step % 40) * 2.0f;
        fprintf(f, "<line x1='%.2f' y1='%.2f' x2='%.2f' y2='%.2f' stroke='#7c3aed' stroke-width='1.2'/>\n",
                (o->x - o->r) * sc, y, (o->x + o->r) * sc, y);
    }
}

const IndexVTable SAP_INDEX = {
    "sweep_prune", sap_create, sap_destroy, sap_build, sap_update,
    sap_query_rect, sap_query_circle, sap_knn, sap_pairs,
    sap_memory, sap_draw_svg
};
