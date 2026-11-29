/*
 * plot.c - trace les courbes du benchmark en SVG (échelles log-log).
 *
 *   plot results.csv dossier_sortie
 *
 * Un graphique par (métrique, répartition, taille) : une courbe par
 * structure, en fonction du nombre d'objets.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXROWS 2048
#define NMETRICS 8

typedef struct {
    char index[32], dist[16], size[16];
    int n;
    double v[NMETRICS];
} Row;

static const char *metric_col[NMETRICS] = { "build_ms", "mem_kb", "rect_us", "circle_us",
                                            "knn_us", "pairs_ms", "update_ms", "frame_ms" };
static const char *metric_label[NMETRICS] = {
    "Construction (ms)", "Mémoire (Ko)", "Requête rectangle (µs)", "Requête disque (µs)",
    "8 plus proches voisins (µs)", "Toutes les paires, statique (ms)",
    "Mise à jour par image (ms)", "Image dynamique : update + paires (ms)"
};
static const char *names[] = { "naive", "grid", "spatial_hash", "quadtree", "kdtree", "sweep_prune" };
static const char *colors[] = { "#6b7280", "#2563eb", "#0891b2", "#16a34a", "#d97706", "#9333ea" };
#define NNAMES 6

static Row rows[MAXROWS];
static int nrows = 0;

static int load(const char *path)
{
    FILE *f = fopen(path, "r");
    char line[1024];
    if (!f) { perror(path); return 0; }
    if (!fgets(line, sizeof line, f)) { fclose(f); return 0; } /* en-tête */
    while (fgets(line, sizeof line, f) && nrows < MAXROWS) {
        Row *r = &rows[nrows];
        double build, mem, rect, circ, knn, pairs, upd, dynp, frame, after;
        size_t np;
        char *p = line;
        int k;
        for (k = 0; p[k]; k++) if (p[k] == ',') p[k] = ' ';
        if (sscanf(p, "%31s %d %15s %15s %lf %lf %lf %lf %lf %lf %zu %lf %lf %lf %lf", r->index, &r->n,
                   r->dist, r->size, &build, &mem, &rect, &circ, &knn, &pairs, &np, &upd, &dynp,
                   &frame, &after) != 15)
            continue;
        r->v[0] = build; r->v[1] = mem; r->v[2] = rect; r->v[3] = circ;
        r->v[4] = knn; r->v[5] = pairs; r->v[6] = upd; r->v[7] = frame;
        nrows++;
    }
    fclose(f);
    return 1;
}

static void chart(const char *dir, int m, const char *dist, const char *size)
{
    const double W = 640, H = 420, L = 70, R = 150, T = 40, B = 50;
    double xmin = 1e30, xmax = -1e30, ymin = 1e30, ymax = -1e30, e;
    char path[512];
    FILE *f;
    int i, k;

    for (i = 0; i < nrows; i++) {
        double v = rows[i].v[m];
        if (strcmp(rows[i].dist, dist) || strcmp(rows[i].size, size) || v <= 0) continue;
        if (rows[i].n < xmin) xmin = rows[i].n;
        if (rows[i].n > xmax) xmax = rows[i].n;
        if (v < ymin) ymin = v;
        if (v > ymax) ymax = v;
    }
    if (xmin >= xmax) return;
    xmin = log10(xmin); xmax = log10(xmax);
    ymin = floor(log10(ymin)); ymax = ceil(log10(ymax));
    if (ymin == ymax) ymax += 1;

#define PX(x) (L + (log10(x) - xmin) / (xmax - xmin) * (W - L - R))
#define PY(y) (H - B - (log10(y) - ymin) / (ymax - ymin) * (H - T - B))

    snprintf(path, sizeof path, "%s/%s_%s_%s.svg", dir, metric_col[m], dist, size);
    f = fopen(path, "w");
    if (!f) { perror(path); return; }
    fprintf(f, "<svg xmlns='http://www.w3.org/2000/svg' width='%.0f' height='%.0f' font-family='sans-serif' font-size='12'>\n", W, H);
    fprintf(f, "<rect width='100%%' height='100%%' fill='#ffffff'/>\n");
    fprintf(f, "<text x='%.0f' y='22' font-size='15' font-weight='bold' fill='#0f172a'>%s - %s / %s</text>\n",
            L, metric_label[m], dist, size);
    /* grille verticale (log) */
    for (e = ymin; e <= ymax + 1e-9; e += 1) {
        double y = H - B - (e - ymin) / (ymax - ymin) * (H - T - B);
        fprintf(f, "<line x1='%.0f' y1='%.1f' x2='%.0f' y2='%.1f' stroke='#e2e8f0'/>\n", L, y, W - R, y);
        fprintf(f, "<text x='%.0f' y='%.1f' text-anchor='end' fill='#475569'>%g</text>\n", L - 6, y + 4, pow(10, e));
    }
    {
        int ticks[] = { 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000 };
        for (k = 0; k < 8; k++) {
            double x;
            if (log10(ticks[k]) < xmin - 1e-9 || log10(ticks[k]) > xmax + 1e-9) continue;
            x = PX(ticks[k]);
            fprintf(f, "<line x1='%.1f' y1='%.0f' x2='%.1f' y2='%.0f' stroke='#e2e8f0'/>\n", x, T, x, H - B);
            fprintf(f, "<text x='%.1f' y='%.0f' text-anchor='middle' fill='#475569'>%d</text>\n", x, H - B + 16, ticks[k]);
        }
    }
    fprintf(f, "<text x='%.0f' y='%.0f' text-anchor='middle' fill='#334155'>nombre d'objets (log)</text>\n",
            L + (W - L - R) / 2, H - 12);
    fprintf(f, "<rect x='%.0f' y='%.0f' width='%.0f' height='%.0f' fill='none' stroke='#94a3b8'/>\n",
            L, T, W - L - R, H - T - B);

    for (k = 0; k < NNAMES; k++) {
        int first = 1, cnt = 0;
        fprintf(f, "<path fill='none' stroke='%s' stroke-width='2' d='", colors[k]);
        for (i = 0; i < nrows; i++) {
            Row *r = &rows[i];
            if (strcmp(r->index, names[k]) || strcmp(r->dist, dist) || strcmp(r->size, size) || r->v[m] <= 0)
                continue;
            fprintf(f, "%s%.1f %.1f ", first ? "M" : "L", PX(r->n), PY(r->v[m]));
            first = 0;
            cnt++;
        }
        fprintf(f, "'/>\n");
        for (i = 0; i < nrows; i++) {
            Row *r = &rows[i];
            if (strcmp(r->index, names[k]) || strcmp(r->dist, dist) || strcmp(r->size, size) || r->v[m] <= 0)
                continue;
            fprintf(f, "<circle cx='%.1f' cy='%.1f' r='3' fill='%s'/>\n", PX(r->n), PY(r->v[m]), colors[k]);
        }
        if (cnt) {
            double ly = T + 14 + 20 * k;
            fprintf(f, "<line x1='%.0f' y1='%.0f' x2='%.0f' y2='%.0f' stroke='%s' stroke-width='3'/>\n",
                    W - R + 12, ly, W - R + 32, ly, colors[k]);
            fprintf(f, "<text x='%.0f' y='%.0f' fill='#0f172a'>%s</text>\n", W - R + 38, ly + 4, names[k]);
        }
    }
    fprintf(f, "</svg>\n");
    fclose(f);
    printf("%s\n", path);
#undef PX
#undef PY
}

int main(int argc, char **argv)
{
    const char *dists[] = { "uniform", "clustered" }, *sizes[] = { "homogeneous", "variable" };
    int m, d, s;
    if (argc < 3) {
        fprintf(stderr, "usage: %s results.csv dossier\n", argv[0]);
        return 1;
    }
    if (!load(argv[1])) return 1;
    for (m = 0; m < NMETRICS; m++)
        for (d = 0; d < 2; d++)
            for (s = 0; s < 2; s++) chart(argv[2], m, dists[d], sizes[s]);
    return 0;
}
