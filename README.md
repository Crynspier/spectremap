# SpectreMap

**Zero-allocation, $O(\log r)$ stateless spatial query engine and shader library for the chiral aperiodic monotile ("Spectre" / `Tile(1,1)`).**

**[Live Interactive Demo](https://crynspier.github.io/spectremap/)**

Based on Smith, Myers, Kaplan, and Goodman-Strauss (2023), *"A chiral aperiodic monotile"* (`arXiv:2305.17743`). Given any continuous 2D coordinate $(x, y) \in \mathbb{R}^2$, `SpectreMap` deterministically returns the enclosing Spectre tile's canonical level-invariant 64-bit address, metatile species (`Gamma`..`Psi`), discrete $30^\circ$ rotation, local UV coordinates, signed edge distance, and all unique edge-adjacent neighbors—with **`0 bytes` of heap allocation** and zero cached geometry.

## Highlights

- **Single-header C99 (`include/spectremap.h`)**: Zero external dependencies (`stb`-style `#define SPECTREMAP_IMPLEMENTATION`).
- **Exact $\mathbb{Z}[\zeta_{12}]$ algebraic integer coordinates**: Prevents floating-point drift across 18 hierarchy levels (guaranteed coverage radius **> 20,800,000 tile widths** while fitting cleanly in `int32_t`).
- **Bit-exact GPU & Wasm parity**: Includes drop-in `shaders/spectremap.glsl` (WebGL2 / OpenGL), `shaders/spectremap.wgsl` (WebGPU), and a **`9.7 KB` `no_std` WebAssembly module** (`demo/spectremap.wasm`).
- **Strictly chiral**: Every leaf Spectre has identical positive handedness (zero reflections), enabling seamless non-mirrored normal maps and 3D assets.
- **Interactive split-screen playground**: Open `demo/index.html` to compare Square Grid vs. Wang Tiling vs. SpectreMap side-by-side with a live zero-allocation Wasm inspector and neighbor-ring highlighter.

## Quick Start (C99)

```c
#define SPECTREMAP_IMPLEMENTATION
#include "include/spectremap.h"
#include <stdio.h>

int main(void) {
    sm_query_result tile;
    if (sm_query(1.23, -4.56, &tile)) {
        char addr[64];
        sm_format_address(tile.tile_id, tile.depth, addr, sizeof(addr));
        printf("id=0x%llx addr=%s species=%s rot=%d deg uv=(%.3f, %.3f)\n",
               (unsigned long long)tile.tile_id, addr,
               sm_species_name(tile.species),
               (int)tile.rotation_step * 30, tile.u, tile.v);

        sm_query_result neighbors[14];
        int count = 0;
        sm_neighbors(&tile, neighbors, &count);
        printf("Unique edge-adjacent neighbors: %d\n", count);
    }
    return 0;
}
```

## Build & Verify

```bash
# Regenerate exact Z[zeta_12] LUTs for C99, Rust/Wasm, GLSL, and WGSL
python tools/gen_tables.py

# Build & run C99 verification suite (559-tile Gen-3 oracle, 10k multi-scale up to r=1e7, neighbor symmetry)
cmake -S . -B build -G Ninja && cmake --build build && ctest --test-dir build --output-on-failure

# Build <10 KB no_std WebAssembly binary
cd wasm && cargo build --release --target wasm32-unknown-unknown
```

## Verified Metrics

| Metric | Measured Result |
| :--- | :--- |
| **Compiled Wasm (`no_std`)** | **9,947 bytes (9.71 KB)** |
| **Heap RAM** | **0 bytes** (fixed stack DFS) |
| **Guaranteed world radius** | **20,813,341 tile widths** (18 levels) |
| **C99 query latency** | **~1.0 µs / query** (across 300×300 world) |
| **Oracle parity** | **559 / 559** Gen-3 leaves exact; **10,000 / 10,000** multi-scale checks passed |

## License

MIT — see [LICENSE](LICENSE).
