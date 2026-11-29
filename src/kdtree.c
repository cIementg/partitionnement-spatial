/*
 * kdtree.c - kd-tree (Bentley 1975) sur les centres des objets.
 *
 * Construction descendante : on coupe à la médiane (sélection rapide, O(n))
 * selon le plus long côté de la cellule, jusqu'à des feuilles de KD_LEAF objets.
 * Chaque nœud garde deux boîtes :
 *   - box  : englobe les AABB des objets (pour les requêtes de zone et les
 *            collisions, car les objets ont une taille) ;
 *   - cbox : englobe les centres (borne inférieure pour le k-NN).
 *
 * Mise à jour : "refit" en O(n) - on garde la topologie et on recalcule les
 * boîtes de bas en haut. Les résultats restent exacts mais la qualité de
 * l'arbre se dégrade si les objets se déplacent beaucoup. On reconstruit donc
 * automatiquement quand l'aire cumulée des feuilles a doublé depuis la
 * dernière construction. Après refit, l'arbre se comporte comme une BVH.
 *
 *   construction : O(n log n)   requête zone : O(sqrt(n) + k) pire cas, ~O(log n + k)
 *   k-NN         : ~O(log n + k)  paires (auto-traversée) : ~O(n log n + k)
 *   mise à jour  : O(n) (refit), O(n log n) amorti sur les reconstructions
 *   mémoire      : O(n)
 */
#include "index.h"

#define KD_LEAF 8
#define KD_REBUILD_RATIO 2.0f

typedef struct {
    AABB box;
    AABB cbox;
    int left, right; /* -1 pour une feuille */
    int start, count;
} KNode;

typedef struct {
    float lb;
    int node;
} KHeapItem;

typedef struct {
    float c[2]; /* centre (x, y) */
    int id;
} KPoint;

typedef struct {
    KNode *nodes;
    int nnodes, nodes_cap;
    int *idx;
    KPoint *pts; /* tampon de construction */
    int n;
    int *stack;
    int stack_cap;
    KHeapItem *nheap;
    int nheap_cap;
    KnnEntry *heap;
    int heap_cap;
    float built_leaf_area; /* aire des feuilles juste après construction */
    int rebuilds;
} KdTree;

static void *kd_create(const World *w)
{
    KdTree *t = (KdTree *)xcalloc(1, sizeof(KdTree));
    int n = w->n > 0 ? w->n : 1;
    t->n = w->n;
    t->idx = (int *)xmalloc((size_t)n * sizeof(int));
    t->pts = (KPoint *)xmalloc((size_t)n * sizeof(KPoint));
    t->nodes_cap = 2 * (n / (KD_LEAF / 2) + 1);
    t->nodes = (KNode *)xmalloc((size_t)t->nodes_cap * sizeof(KNode));
    t->stack_cap = 256;
    t->stack = (int *)xmalloc((size_t)t->stack_cap * sizeof(int));
    return t;
}

static void kd_destroy(void *self)
{
    KdTree *t = (KdTree *)self;
    free(t->nodes);
    free(t->idx);
    free(t->pts);
    free(t->stack);
    free(t->nheap);
    free(t->heap);
    free(t);
}

/* sélection rapide : place le k-ième point (selon l'axe) à sa position,
 * les plus petits avant, les plus grands après. Les points sont copiés
 * dans un tableau contigu pour rester dans le cache. */
static void nth_element(KPoint *a, int lo, int hi, int k, int axis)
{
    while (hi > lo) {
        int mid = lo + (hi - lo) / 2, i = lo, j = hi;
        float pivot, x = a[lo].c[axis], y = a[mid].c[axis], z = a[hi].c[axis];
        KPoint tmp;
        /* médiane de trois */
        if ((x <= y && y <= z) || (z <= y && y <= x)) pivot = y;
        else if ((y <= x && x <= z) || (z <= x && x <= y)) pivot = x;
        else pivot = z;
        while (i <= j) {
            while (a[i].c[axis] < pivot) i++;
            while (a[j].c[axis] > pivot) j--;
            if (i <= j) {
                tmp = a[i]; a[i] = a[j]; a[j] = tmp;
                i++; j--;
            }
        }
        if (k <= j) hi = j;
        else if (k >= i) lo = i;
        else return;
    }
}

static void fit_leaf(KdTree *t, const World *w, KNode *nd)
{
    int i;
    nd->box = aabb_empty();
    nd->cbox = aabb_empty();
    for (i = nd->start; i < nd->start + nd->count; i++) {
        const Object *o = &w->obj[t->idx[i]];
        AABB c = { o->x, o->y, o->x, o->y };
        nd->box = aabb_union(nd->box, obj_aabb(o));
        nd->cbox = aabb_union(nd->cbox, c);
    }
}

/*
 * La construction ne calcule que la topologie : l'axe de coupe est le plus
 * long côté de la cellule (région de l'espace couverte par le nœud), coupée
 * à la médiane. Les boîtes exactes sont calculées ensuite par un seul refit
 * en O(n), au lieu d'un parcours de tous les objets à chaque niveau.
 */
static int build_rec(KdTree *t, KPoint *pts, int start, int count, AABB cell)
{
    int id = t->nnodes++, axis, half, l, r;
    KNode *nd;
    AABB lc = cell, rc = cell;
    float split;
    if (t->nnodes > t->nodes_cap) {
        t->nodes_cap *= 2;
        t->nodes = (KNode *)xrealloc(t->nodes, (size_t)t->nodes_cap * sizeof(KNode));
    }
    nd = &t->nodes[id];
    nd->start = start;
    nd->count = count;
    nd->left = nd->right = -1;
    if (count <= KD_LEAF) return id;

    axis = (cell.maxx - cell.minx) >= (cell.maxy - cell.miny) ? 0 : 1;
    half = count / 2;
    nth_element(pts, start, start + count - 1, start + half, axis);
    split = pts[start + half].c[axis];
    if (axis == 0) { lc.maxx = split; rc.minx = split; }
    else { lc.maxy = split; rc.miny = split; }
    l = build_rec(t, pts, start, half, lc);
    r = build_rec(t, pts, start + half, count - half, rc);
    t->nodes[id].left = l; /* le tableau a pu être réalloué */
    t->nodes[id].right = r;
    return id;
}

static float refit(KdTree *t, const World *w);

static void kd_build(void *self, const World *w)
{
    KdTree *t = (KdTree *)self;
    AABB cell = { 0.0f, 0.0f, w->width, w->height };
    int i;
    for (i = 0; i < w->n; i++) {
        t->pts[i].c[0] = w->obj[i].x;
        t->pts[i].c[1] = w->obj[i].y;
        t->pts[i].id = i;
    }
    t->nnodes = 0;
    build_rec(t, t->pts, 0, w->n, cell);
    for (i = 0; i < w->n; i++) t->idx[i] = t->pts[i].id;
    t->built_leaf_area = refit(t, w);
}

/* refit : les enfants ont un indice supérieur au parent (ordre préfixe),
 * un parcours à rebours traite donc toujours les enfants d'abord. */
static float refit(KdTree *t, const World *w)
{
    float leaf_area = 0.0f;
    int i;
    for (i = t->nnodes - 1; i >= 0; i--) {
        KNode *nd = &t->nodes[i];
        if (nd->left < 0) {
            fit_leaf(t, w, nd);
            leaf_area += (nd->box.maxx - nd->box.minx) * (nd->box.maxy - nd->box.miny);
        } else {
            nd->box = aabb_union(t->nodes[nd->left].box, t->nodes[nd->right].box);
            nd->cbox = aabb_union(t->nodes[nd->left].cbox, t->nodes[nd->right].cbox);
        }
    }
    return leaf_area;
}

/* Mise à jour : refit, puis reconstruction complète si la somme des aires
 * des feuilles a dépassé KD_REBUILD_RATIO fois sa valeur après la dernière
 * construction (les feuilles se chevauchent trop, les requêtes ralentissent). */
static void kd_update(void *self, const World *w)
{
    KdTree *t = (KdTree *)self;
    float area = refit(t, w);
    if (area > KD_REBUILD_RATIO * t->built_leaf_area) {
        kd_build(self, w);
        t->rebuilds++;
    }
}

static inline void stack_push(KdTree *t, int *sp, int v)
{
    if (*sp == t->stack_cap) {
        t->stack_cap *= 2;
        t->stack = (int *)xrealloc(t->stack, (size_t)t->stack_cap * sizeof(int));
    }
    t->stack[(*sp)++] = v;
}

static void kd_query_rect(void *self, const World *w, AABB rect, IdList *out)
{
    KdTree *t = (KdTree *)self;
    int sp = 0;
    if (t->nnodes == 0 || w->n == 0) return;
    stack_push(t, &sp, 0);
    while (sp > 0) {
        const KNode *nd = &t->nodes[t->stack[--sp]];
        int i;
        if (!aabb_overlap(nd->box, rect)) continue;
        if (nd->left < 0) {
            for (i = nd->start; i < nd->start + nd->count; i++)
                if (obj_in_rect(&w->obj[t->idx[i]], rect)) idlist_push(out, t->idx[i]);
        } else {
            stack_push(t, &sp, nd->left);
            stack_push(t, &sp, nd->right);
        }
    }
}

static void kd_query_circle(void *self, const World *w, float cx, float cy,
                            float rad, IdList *out)
{
    KdTree *t = (KdTree *)self;
    int sp = 0;
    if (t->nnodes == 0 || w->n == 0) return;
    stack_push(t, &sp, 0);
    while (sp > 0) {
        const KNode *nd = &t->nodes[t->stack[--sp]];
        int i;
        if (dist2_point_aabb(cx, cy, nd->box) > rad * rad) continue;
        if (nd->left < 0) {
            for (i = nd->start; i < nd->start + nd->count; i++)
                if (obj_in_circle(&w->obj[t->idx[i]], cx, cy, rad)) idlist_push(out, t->idx[i]);
        } else {
            stack_push(t, &sp, nd->left);
            stack_push(t, &sp, nd->right);
        }
    }
}

static void nheap_push(KdTree *t, int *n, float lb, int node)
{
    int i;
    if (*n == t->nheap_cap) {
        t->nheap_cap = t->nheap_cap ? t->nheap_cap * 2 : 256;
        t->nheap = (KHeapItem *)xrealloc(t->nheap, (size_t)t->nheap_cap * sizeof(KHeapItem));
    }
    i = (*n)++;
    while (i > 0) {
        int p = (i - 1) / 2;
        if (t->nheap[p].lb <= lb) break;
        t->nheap[i] = t->nheap[p];
        i = p;
    }
    t->nheap[i].lb = lb;
    t->nheap[i].node = node;
}

static KHeapItem nheap_pop(KdTree *t, int *n)
{
    KHeapItem top = t->nheap[0], last = t->nheap[--(*n)];
    int i = 0;
    for (;;) {
        int l = 2 * i + 1, r = l + 1, m = i;
        float best = last.lb;
        if (l < *n && t->nheap[l].lb < best) { m = l; best = t->nheap[l].lb; }
        if (r < *n && t->nheap[r].lb < best) { m = r; }
        if (m == i) break;
        t->nheap[i] = t->nheap[m];
        i = m;
    }
    if (*n > 0) t->nheap[i] = last;
    return top;
}

static int kd_knn(void *self, const World *w, float px, float py, int k, int *out)
{
    KdTree *t = (KdTree *)self;
    KnnHeap h;
    int hn = 0;
    if (k > t->heap_cap) {
        t->heap_cap = k;
        t->heap = (KnnEntry *)xrealloc(t->heap, (size_t)k * sizeof(KnnEntry));
    }
    knn_init(&h, t->heap, k);
    if (t->nnodes == 0 || w->n == 0) return 0;
    nheap_push(t, &hn, dist2_point_aabb(px, py, t->nodes[0].cbox), 0);
    while (hn > 0) {
        KHeapItem it = nheap_pop(t, &hn);
        const KNode *nd;
        if (it.lb > knn_worst(&h)) break;
        nd = &t->nodes[it.node];
        if (nd->left < 0) {
            int i;
            for (i = nd->start; i < nd->start + nd->count; i++) {
                const Object *o = &w->obj[t->idx[i]];
                knn_push(&h, dist2_points(px, py, o->x, o->y), t->idx[i]);
            }
        } else {
            float ll = dist2_point_aabb(px, py, t->nodes[nd->left].cbox);
            float lr = dist2_point_aabb(px, py, t->nodes[nd->right].cbox);
            if (ll <= knn_worst(&h)) nheap_push(t, &hn, ll, nd->left);
            if (lr <= knn_worst(&h)) nheap_push(t, &hn, lr, nd->right);
        }
    }
    return knn_finish(&h, out);
}

static void leaf_pairs(const KdTree *t, const World *w, const KNode *a, const KNode *b,
                       PairList *out)
{
    int i, j;
    if (a == b) {
        for (i = a->start; i < a->start + a->count; i++)
            for (j = i + 1; j < a->start + a->count; j++)
                if (obj_collide(&w->obj[t->idx[i]], &w->obj[t->idx[j]]))
                    pairlist_push(out, t->idx[i], t->idx[j]);
        return;
    }
    for (i = a->start; i < a->start + a->count; i++) {
        const Object *oa = &w->obj[t->idx[i]];
        AABB ba = obj_aabb(oa);
        if (!aabb_overlap(ba, b->box)) continue;
        for (j = b->start; j < b->start + b->count; j++)
            if (obj_collide(oa, &w->obj[t->idx[j]])) pairlist_push(out, t->idx[i], t->idx[j]);
    }
}

/*
 * Auto-traversée de l'arbre : on empile des couples de nœuds (A, B).
 * (A, A) se décompose en (G, G), (D, D), (G, D) ; (A, B) n'est exploré que si
 * leurs boîtes se touchent. Les objets étant partitionnés entre les feuilles,
 * chaque paire est produite une seule fois.
 */
static void kd_pairs(void *self, const World *w, PairList *out)
{
    KdTree *t = (KdTree *)self;
    int sp = 0;
    if (t->nnodes == 0 || w->n < 2) return;
    stack_push(t, &sp, 0);
    stack_push(t, &sp, 0);
    while (sp > 0) {
        int ib = t->stack[--sp], ia = t->stack[--sp];
        const KNode *a = &t->nodes[ia], *b = &t->nodes[ib];
        if (ia == ib) {
            if (a->left < 0) { leaf_pairs(t, w, a, a, out); continue; }
            stack_push(t, &sp, a->left);  stack_push(t, &sp, a->left);
            stack_push(t, &sp, a->right); stack_push(t, &sp, a->right);
            stack_push(t, &sp, a->left);  stack_push(t, &sp, a->right);
            continue;
        }
        if (!aabb_overlap(a->box, b->box)) continue;
        if (a->left < 0 && b->left < 0) { leaf_pairs(t, w, a, b, out); continue; }
        /* on descend dans le plus gros des deux nœuds */
        if (b->left < 0 || (a->left >= 0 && a->count >= b->count)) {
            stack_push(t, &sp, a->left);  stack_push(t, &sp, ib);
            stack_push(t, &sp, a->right); stack_push(t, &sp, ib);
        } else {
            stack_push(t, &sp, ia); stack_push(t, &sp, b->left);
            stack_push(t, &sp, ia); stack_push(t, &sp, b->right);
        }
    }
}

static size_t kd_memory(const void *self)
{
    const KdTree *t = (const KdTree *)self;
    return sizeof(KdTree) + (size_t)t->nodes_cap * sizeof(KNode) +
           (size_t)t->n * (sizeof(int) + sizeof(KPoint)) + (size_t)t->stack_cap * sizeof(int) +
           (size_t)t->nheap_cap * sizeof(KHeapItem) + (size_t)t->heap_cap * sizeof(KnnEntry);
}

static void draw_rec(const KdTree *t, FILE *f, float s, int node, AABB cell, int depth)
{
    const KNode *nd = &t->nodes[node];
    if (nd->left < 0) {
        fprintf(f, "<rect x='%.2f' y='%.2f' width='%.2f' height='%.2f' fill='none' "
                   "stroke='#f59e0b' stroke-width='0.6' stroke-dasharray='2,2'/>\n",
                nd->box.minx * s, nd->box.miny * s, (nd->box.maxx - nd->box.minx) * s,
                (nd->box.maxy - nd->box.miny) * s);
        return;
    }
    {
        /* plan de coupe (même règle que la construction) */
        const KNode *l = &t->nodes[nd->left], *r = &t->nodes[nd->right];
        int axis = (cell.maxx - cell.minx) >= (cell.maxy - cell.miny) ? 0 : 1;
        AABB lc = cell, rc = cell;
        float sw = fmaxf(0.4f, 2.0f - 0.25f * depth);
        if (axis == 0) {
            float x = 0.5f * (l->cbox.maxx + r->cbox.minx);
            lc.maxx = rc.minx = x;
            fprintf(f, "<line x1='%.2f' y1='%.2f' x2='%.2f' y2='%.2f' stroke='#dc2626' stroke-width='%.2f'/>\n",
                    x * s, cell.miny * s, x * s, cell.maxy * s, sw);
        } else {
            float y = 0.5f * (l->cbox.maxy + r->cbox.miny);
            lc.maxy = rc.miny = y;
            fprintf(f, "<line x1='%.2f' y1='%.2f' x2='%.2f' y2='%.2f' stroke='#dc2626' stroke-width='%.2f'/>\n",
                    cell.minx * s, y * s, cell.maxx * s, y * s, sw);
        }
        draw_rec(t, f, s, nd->left, lc, depth + 1);
        draw_rec(t, f, s, nd->right, rc, depth + 1);
    }
}

static void kd_draw_svg(const void *self, const World *w, FILE *f, float s)
{
    const KdTree *t = (const KdTree *)self;
    AABB all = { 0.0f, 0.0f, w->width, w->height };
    if (t->nnodes > 0) draw_rec(t, f, s, 0, all, 0);
}

const IndexVTable KDTREE_INDEX = {
    "kdtree", kd_create, kd_destroy, kd_build, kd_update,
    kd_query_rect, kd_query_circle, kd_knn, kd_pairs,
    kd_memory, kd_draw_svg
};
