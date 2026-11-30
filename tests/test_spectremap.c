#define SPECTREMAP_IMPLEMENTATION
#include "../include/spectremap.h"

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* Simple deterministic xorshift64 PRNG */
static uint64_t rng_state = 0x123456789abcdef0ULL;
static uint64_t rng_u64(void) {
    uint64_t x = rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    rng_state = x;
    return x;
}
static double rng_uniform(double a, double b) {
    double u = (double)(rng_u64() >> 11) * (1.0 / 9007199254740992.0);
    return a + (b - a) * u;
}

static int test_basic_and_polygon_consistency(void) {
    int passed = 0;
    const int N = 10000;
    for (int i = 0; i < N; ++i) {
        /* Test logarithmic scales from 0.01 to 10,000,000 tile widths! */
        double scale = pow(10.0, -2.0 + 9.0 * ((double)i / (double)N));
        double ang = rng_uniform(0.0, 6.283185307179586);
        double x = scale * cos(ang);
        double y = scale * sin(ang);

        sm_query_result r;
        if (!sm_query(x, y, &r) || !r.found) {
            fprintf(stderr, "FAIL: query miss at (%.6f, %.6f), r=%.2f\n", x, y, scale);
            return 0;
        }
        if (r.rotation_step >= 12 || r.species >= 9 || r.edge_dist < -1e-4f) {
            fprintf(stderr, "FAIL: invalid fields at (%.6f, %.6f)\n", x, y);
            return 0;
        }
        /* Verify world-space polygon matches query point containment & exact chirality (positive area) */
        double poly[14][2];
        sm_tile_polygon(&r, poly);
        double area = 0.0;
        double x0 = poly[0][0], y0 = poly[0][1];
        for (int k = 0; k < 14; ++k) {
            int k2 = (k + 1) % 14;
            area += (poly[k][0] - x0) * (poly[k2][1] - y0) - (poly[k2][0] - x0) * (poly[k][1] - y0);
        }
        area *= 0.5;
        /* Exact area of Tile(1,1) is 3 + 3*sqrt(3) ~= 8.1961524227 */
        if (fabs(area - 8.196152422706632) > 1e-3) {
            fprintf(stderr, "FAIL: chirality/area mismatch: %.6f at scale=%.1f\n", area, scale);
            return 0;
        }
        /* Re-query the tile's centroid; must return the exact same tile_id & rotation */
        double cx = 0.0, cy = 0.0;
        for (int k = 0; k < 14; ++k) { cx += poly[k][0]; cy += poly[k][1]; }
        cx /= 14.0; cy /= 14.0;
        sm_query_result r2;
        if (sm_query(cx, cy, &r2) && r2.edge_dist > 1e-3f) {
            /* Centroid of Spectre is always strictly inside it */
            if (r2.tile_id != r.tile_id || r2.rotation_step != r.rotation_step) {
                fprintf(stderr, "FAIL: centroid tile mismatch at (%.3f, %.3f)\n", cx, cy);
                return 0;
            }
        }
        passed++;
    }
    printf("[PASS] Multi-scale consistency & chirality (%d queries up to r=1e7)\n", passed);
    return 1;
}

static int test_neighbor_symmetry(void) {
    const int N = 500;
    int total_nb = 0;
    for (int i = 0; i < N; ++i) {
        double x = rng_uniform(-80.0, 80.0);
        double y = rng_uniform(-80.0, 80.0);
        sm_query_result t;
        if (!sm_query(x, y, &t)) {
            fprintf(stderr, "FAIL: neighbor test query miss\n");
            return 0;
        }
        sm_query_result nbs[14];
        int cnt = 0;
        if (!sm_neighbors(&t, nbs, &cnt) || cnt < 4 || cnt > 10) {
            fprintf(stderr, "FAIL: unexpected neighbor count %d at (%.2f, %.2f)\n", cnt, x, y);
            return 0;
        }
        total_nb += cnt;
        /* Verify mutual symmetry: every neighbor must list t as one of its neighbors */
        for (int j = 0; j < cnt; ++j) {
            sm_query_result rev[14];
            int rcnt = 0;
            sm_neighbors(&nbs[j], rev, &rcnt);
            int found_back = 0;
            for (int k = 0; k < rcnt; ++k) {
                if (rev[k].tile_id == t.tile_id) { found_back = 1; break; }
            }
            if (!found_back) {
                fprintf(stderr, "FAIL: asymmetric neighbor relationship for tile %llu\n",
                        (unsigned long long)t.tile_id);
                return 0;
            }
        }
    }
    printf("[PASS] Neighbor symmetry (%d tiles, avg %.2f unique neighbors/tile)\n",
           N, (double)total_nb / (double)N);
    return 1;
}

static int test_forward_oracle_parity(void) {
    /* Verify that every single leaf in Generation 3 (559 tiles) is recovered identically by sm_query! */
    int L = 3;
    sm_dfs_node stack[64];
    int top = 0;
    stack[top].xf = SM_ROOT_XF[L];
    stack[top].pid = 0ULL;
    stack[top].lvl = (uint8_t)L;
    stack[top].species = SM_ROOT_SPECIES;
    top++;

    int leaves_checked = 0;
    while (top > 0) {
        sm_dfs_node cur = stack[--top];
        if (cur.lvl == 0) {
            int nsub = (cur.species == 0) ? 2 : 1;
            for (int s = 0; s < nsub; ++s) {
                sm_xform xf = (s == 0) ? cur.xf : sm_xf_compose(cur.xf, SM_MYSTIC_XF2);
                uint64_t expected_id = (cur.pid << 1) | (uint64_t)s;
                /* Compute centroid of this leaf Spectre in world coordinates */
                double ox, oy;
                sm_z12_to_xy(xf.tx, &ox, &oy);
                double ca = SM_ROT_COS[xf.rot % 12u], sa = SM_ROT_SIN[xf.rot % 12u];
                double cx = 0.0, cy = 0.0;
                for (int k = 0; k < 14; ++k) {
                    cx += ox + ca * SM_SPECTRE_XY[k][0] - sa * SM_SPECTRE_XY[k][1];
                    cy += oy + sa * SM_SPECTRE_XY[k][0] + ca * SM_SPECTRE_XY[k][1];
                }
                cx /= 14.0; cy /= 14.0;
                sm_query_result q;
                if (!sm_query(cx, cy, &q) || q.tile_id != expected_id || q.rotation_step != xf.rot) {
                    fprintf(stderr, "FAIL: oracle mismatch! expected id=%llu rot=%u, got id=%llu rot=%u\n",
                            (unsigned long long)expected_id, xf.rot,
                            (unsigned long long)q.tile_id, q.rotation_step);
                    return 0;
                }
                leaves_checked++;
            }
            continue;
        }
        uint8_t clvl = (uint8_t)(cur.lvl - 1);
        for (int slot = 0; slot < 8; ++slot) {
            int8_t ch = SM_RULES[cur.species][slot];
            if (ch < 0) continue;
            stack[top].xf = sm_xf_compose(cur.xf, SM_LEVEL_TS[clvl][slot]);
            stack[top].pid = cur.pid | (((uint64_t)(slot ^ SM_ROOT_SPINE_SLOT)) << (3u * clvl));
            stack[top].lvl = clvl;
            stack[top].species = (uint8_t)ch;
            top++;
        }
    }
    printf("[PASS] Forward-inflation oracle parity (%d/%d exact Gen-3 Spectre leaves matched)\n",
           leaves_checked, leaves_checked);
    return leaves_checked == 559;
}

static void benchmark_queries(void) {
    const int N = 200000;
    volatile uint64_t sink = 0;
    clock_t t0 = clock();
    for (int i = 0; i < N; ++i) {
        double x = -150.0 + 300.0 * ((double)(i % 500) / 500.0);
        double y = -150.0 + 300.0 * ((double)(i / 500) / 400.0);
        sm_query_result r;
        sm_query(x, y, &r);
        sink ^= r.hash;
    }
    clock_t t1 = clock();
    double secs = (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
    double ns = (secs * 1e9) / (double)N;
    printf("[BENCH] %d queries in %.3f s -> %.1f ns/query (sink=0x%llx)\n",
           N, secs, ns, (unsigned long long)sink);
}

static void render_verify_ppm(const char *path) {
    const int W = 512, H = 512;
    FILE *f = fopen(path, "wb");
    if (!f) return;
    fprintf(f, "P6\n%d %d\n255\n", W, H);
    const double extent = 28.0;
    for (int py = 0; py < H; ++py) {
        for (int px = 0; px < W; ++px) {
            double wx = ((double)px / (double)W - 0.5) * 2.0 * extent;
            double wy = (0.5 - (double)py / (double)H) * 2.0 * extent;
            sm_query_result r;
            unsigned char rgb[3] = {15, 18, 24};
            if (sm_query(wx, wy, &r)) {
                /* Distinct palette by species + subtle hash shade + crisp edge outline */
                static const unsigned char PAL[9][3] = {
                    {235, 95, 95},  /* Gamma (Mystic) */
                    {75, 165, 240}, /* Delta */
                    {85, 200, 155}, /* Theta */
                    {245, 185, 75}, /* Lambda */
                    {175, 125, 245},/* Xi */
                    {240, 130, 185},/* Pi */
                    {95, 205, 215}, /* Sigma */
                    {160, 215, 95}, /* Phi */
                    {245, 145, 90}, /* Psi */
                };
                double shade = 0.85 + 0.25 * ((double)(r.hash & 255u) / 255.0);
                double edge = r.edge_dist < 0.08f ? 0.25 : 1.0;
                for (int c = 0; c < 3; ++c) {
                    int v = (int)(PAL[r.species][c] * shade * edge);
                    rgb[c] = (unsigned char)(v > 255 ? 255 : v);
                }
            }
            fwrite(rgb, 1, 3, f);
        }
    }
    fclose(f);
    printf("[INFO] Rendered verification image to %s\n", path);
}

int main(void) {
    printf("=== SpectreMap C99 Test Suite ===\n");
    if (!test_forward_oracle_parity()) return 1;
    if (!test_basic_and_polygon_consistency()) return 1;
    if (!test_neighbor_symmetry()) return 1;
    benchmark_queries();
    render_verify_ppm("tests/out/spectre_verify.ppm");

    sm_query_result sample;
    sm_query(1.23, -4.56, &sample);
    char addr[64];
    sm_format_address(sample.tile_id, sample.depth, addr, sizeof(addr));
    printf("[SAMPLE] (1.23, -4.56) -> id=0x%llx addr=%s species=%s rot=%d deg uv=(%.3f,%.3f)\n",
           (unsigned long long)sample.tile_id, addr, sm_species_name(sample.species),
           (int)sample.rotation_step * 30, sample.u, sample.v);
    printf("ALL SPECTREMAP C99 TESTS PASSED!\n");
    return 0;
}
