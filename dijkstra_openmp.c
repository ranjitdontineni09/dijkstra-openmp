#include <limits.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define INF (LLONG_MAX / 4)

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void die(const char *msg) {
    fprintf(stderr, "%s\n", msg);
    exit(EXIT_FAILURE);
}

/* Undirected CSR graph. Each input edge is stored in both directions. */
typedef struct {
    int n;
    int m2;
    int *off;       /* n + 1 */
    int *to;        /* m2 */
    int *weight;    /* m2 */
} Graph;

static Graph load_graph(const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) {
        perror(path);
        exit(EXIT_FAILURE);
    }

    int n, m;
    if (fscanf(fp, "%d %d", &n, &m) != 2 || n <= 0 || m < 0) {
        die("Bad graph header. Expected: num_nodes num_edges");
    }

    int *eu = malloc((size_t)m * sizeof(int));
    int *ev = malloc((size_t)m * sizeof(int));
    int *ew = malloc((size_t)m * sizeof(int));
    int *deg = calloc((size_t)n, sizeof(int));
    if (!eu || !ev || !ew || !deg) die("Out of memory");

    int kept = 0;
    for (int i = 0; i < m; i++) {
        int u, v, w;
        if (fscanf(fp, "%d %d %d", &u, &v, &w) != 3) {
            die("Edge list ended early");
        }
        if (u < 0 || v < 0 || u >= n || v >= n || w < 0 || u == v) continue;
        eu[kept] = u;
        ev[kept] = v;
        ew[kept] = w;
        deg[u]++;
        deg[v]++;
        kept++;
    }
    fclose(fp);

    Graph g;
    g.n = n;
    g.m2 = kept * 2;
    g.off = malloc((size_t)(n + 1) * sizeof(int));
    g.to = malloc((size_t)g.m2 * sizeof(int));
    g.weight = malloc((size_t)g.m2 * sizeof(int));
    if (!g.off || !g.to || !g.weight) die("Out of memory");

    g.off[0] = 0;
    for (int i = 0; i < n; i++) g.off[i + 1] = g.off[i] + deg[i];

    int *cursor = malloc((size_t)n * sizeof(int));
    if (!cursor) die("Out of memory");
    memcpy(cursor, g.off, (size_t)n * sizeof(int));

    for (int i = 0; i < kept; i++) {
        int u = eu[i], v = ev[i], w = ew[i];
        int pu = cursor[u]++;
        int pv = cursor[v]++;
        g.to[pu] = v;
        g.weight[pu] = w;
        g.to[pv] = u;
        g.weight[pv] = w;
    }

    free(eu);
    free(ev);
    free(ew);
    free(deg);
    free(cursor);
    return g;
}

static void free_graph(Graph *g) {
    free(g->off);
    free(g->to);
    free(g->weight);
}

typedef struct {
    long long d;
    int u;
    char pad[64];
} Slot;

/* One vertex per iteration. The thread team is created once.
   Each iteration, threads split the search for the minimum distance,
   then one thread picks the winner and the team splits that vertex's
   neighbor list when the list is long enough. */
static double dijkstra(const Graph *g, int source, int threads, long long *dist) {
    int n = g->n;
    if (source < 0 || source >= n) die("Source node is out of range");

    omp_set_num_threads(threads);
    Slot *slot = calloc((size_t)threads, sizeof(Slot));
    unsigned char *used = calloc((size_t)n, 1);
    if (!slot || !used) die("Out of memory");

    for (int i = 0; i < n; i++) dist[i] = INF;
    dist[source] = 0;

    int stop = 0;
    int u = -1;
    double t0 = now_sec();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        for (int iter = 0; iter < n; iter++) {
            int team = omp_get_num_threads();
            int chunk = (n + team - 1) / team;
            int from = tid * chunk;
            int to = from + chunk;
            if (to > n) to = n;

            long long md = INF;
            int mu = -1;
            for (int i = from; i < to; i++) {
                if (used[i]) continue;
                if (dist[i] < md || (dist[i] == md && mu >= 0 && i < mu)) {
                    md = dist[i];
                    mu = i;
                }
            }
            slot[tid].d = md;
            slot[tid].u = mu;
            #pragma omp barrier

            if (tid == 0) {
                long long best_d = INF;
                u = -1;
                for (int t = 0; t < team; t++) {
                    if (slot[t].u < 0) continue;
                    if (slot[t].d < best_d || (slot[t].d == best_d && slot[t].u < u)) {
                        best_d = slot[t].d;
                        u = slot[t].u;
                    }
                }
                if (u < 0 || best_d >= INF) stop = 1;
                else {
                    used[u] = 1;
                    int begin0 = g->off[u];
                    int end0 = g->off[u + 1];
                    /* Short neighbor lists stay on thread 0. A parallel
                       for would cost more than the update. */
                    if (end0 - begin0 < 128 || threads == 1) {
                        for (int e = begin0; e < end0; e++) {
                            int v = g->to[e];
                            if (used[v]) continue;
                            long long nd = dist[u] + (long long)g->weight[e];
                            if (nd < dist[v]) dist[v] = nd;
                        }
                    }
                }
            }
            #pragma omp barrier

            if (stop) break;

            int begin = g->off[u];
            int end = g->off[u + 1];
            if (end - begin >= 128 && threads > 1) {
                #pragma omp for schedule(static)
                for (int e = begin; e < end; e++) {
                    int v = g->to[e];
                    if (used[v]) continue;
                    long long nd = dist[u] + (long long)g->weight[e];
                    long long old = dist[v];
                    while (nd < old && !__sync_bool_compare_and_swap(&dist[v], old, nd)) {
                        old = dist[v];
                    }
                }
            }
        }
    }

    double elapsed = now_sec() - t0;
    free(slot);
    free(used);
    return elapsed;
}

static void print_distances(int n, int source, const long long *dist) {
    printf("Shortest distances from node %d:\n", source);
    for (int i = 0; i < n; i++) {
        if (dist[i] >= INF) printf("Node %d: INF\n", i);
        else printf("Node %d: %lld\n", i, dist[i]);
    }
}

int main(int argc, char **argv) {
    if (argc < 2 || argc > 4) {
        fprintf(stderr, "Usage: %s <graph_file> [source] [threads]\n", argv[0]);
        return EXIT_FAILURE;
    }

    Graph g = load_graph(argv[1]);
    int source = (argc >= 3) ? atoi(argv[2]) : 0;
    int threads = (argc >= 4) ? atoi(argv[3]) : omp_get_max_threads();
    if (threads < 1) die("Thread count must be positive");

    long long *dist = malloc((size_t)g.n * sizeof(long long));
    if (!dist) die("Out of memory");

    double elapsed = dijkstra(&g, source, threads, dist);
    print_distances(g.n, source, dist);

    if (getenv("DIJKSTRA_TIME")) {
        fprintf(stderr, "threads=%d time_sec=%.6f nodes=%d\n", threads, elapsed, g.n);
    }

    free(dist);
    free_graph(&g);
    return EXIT_SUCCESS;
}
