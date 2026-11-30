# SpectreMap — Zero-Allocation Stateless Spatial Engine for the Chiral Aperiodic Monotile

## 1. Name and Concept
**`SpectreMap`** is a zero-allocation, $O(\log N)$ random-access spatial engine and shader library for the **chiral aperiodic monotile ("Spectre")** discovered by Smith, Myers, Kaplan, and Goodman-Strauss (2023). Given any continuous 2D world coordinate $(x, y) \in \mathbb{R}^2$, it deterministically returns the enclosing Spectre tile's unique hierarchical ID, discrete rotation angle, local barycentric UV coordinates, and immediate neighbors—without ever generating, storing, or caching the tiling in memory.

---

## 2. Originality & Competitive Verification
* **Verification Date:** November 30, 2026
* **Qualification Status:** **QUALIFIES — Condition 1 (No meaningful existing equivalent)**

### Existing Projects Discovered
1. **`shrx/spectre`** (`https://github.com/shrx/spectre`)
   * **Last meaningful activity:** ~2023 (3 years ago).
   * **Status:** Inactive / static port.
   * **Overlap:** Generates Spectre tilings in Python (ported from the original paper's JS web app).
   * **Difference:** Forward inflation generator that builds explicit polygon lists in memory; no stateless $(x, y) \mapsto \text{Tile}$ query, no shader port, no UV mapping.
2. **`christianp/aperiodic-monotile`** (`https://github.com/christianp/aperiodic-monotile`)
   * **Last meaningful activity:** ~2023 (3 years ago).
   * **Status:** Static asset/tool repository.
   * **Overlap:** Provides Spectre SVG, OpenSCAD, STL, and a basic JS drawing tool.
   * **Difference:** Focused on 3D printing and vector illustration, not real-time spatial indexing or procedural texturing.
3. **`necocen/spectre`** (`https://github.com/necocen/spectre`)
   * **Last meaningful activity:** Unverified exact date (Rust + `wgpu` demo).
   * **Status:** Standalone viewer demo.
   * **Overlap:** Renders an infinite Spectre tiling using Rust and `wgpu`.
   * **Difference:** Application-level renderer rather than a zero-allocation, embeddable C99/GLSL/WGSL random-access spatial query library with deterministic local UVs and cross-supertile neighbor lookup.

### Why `SpectreMap` Is Different
Existing Spectre codebases are *forward* generators that inflate a root patch into polygons in RAM. `SpectreMap` is an *inverse* stateless query engine: $(x, y) \mapsto (\text{TileID}, \theta, u, v)$. Because the Spectre monotile is **chiral** (it tiles the plane using only translations and rotations, never reflections), a single tileable texture, normal map, or 3D modular asset can be mapped onto an infinite aperiodic plane without mirrored normals or flipped geometry.

---

## 3. Purpose and Usefulness
* **Problem solved:** Eliminates grid repetition and axial alignment artifacts in procedural terrain, infinite textures, architectural paving, and open-world chunking without storing large noise lookup tables or multi-tile Wang sets.
* **Target audience:** Graphics programmers, technical artists, game engine developers, generative architects, and demoscene creators.

---

## 4. Technical Approach
1. **Substitution Hierarchy:** Represent the Spectre tiling using its finite set of supertile clusters (8–9 cluster types) that inflate by a fixed linear scaling factor $\lambda$ per generation.
2. **Packed Supertile Address:** Encode any tile's global identity as a packed 64-bit or 128-bit integer (e.g., 4 bits per hierarchy level $\times$ 16–24 levels, covering a radius exceeding $10^7$ tile widths).
3. **Stateless Top-Down Deflation:**
   * Given $(x, y)$, determine the minimum root level $L$ whose bounding radius contains $(x, y)$.
   * Walk downward from level $L$ to $0$. At each level, test $(x, y)$ against the 7–9 child sub-clusters using precomputed 2D rigid transforms and tight bounding circles/convex hulls, descending into the matching child and appending its index to the address.
4. **Local UV & Hashing:** At level $0$, apply the inverse rigid transform of the leaf Spectre polygon to obtain canonical local coordinates $(u, v)$ and discrete orientation $\theta \in \{0^\circ, 30^\circ, \dots, 330^\circ\}$. Hash the packed address for deterministic per-tile properties.
5. **Precision Management:** Track tile origins in exact algebraic integer arithmetic in $\mathbb{Z}[\sqrt{3}]$ (or $\mathbb{Q}(\zeta_{12})$), converting to `float32` only at the leaf level to prevent floating-point drift at deep hierarchy levels.

---

## 5. Recommended Technology
* **Core library:** **C99** (single-header `spectremap.h`) or **Zig** (clean C ABI + zero-runtime WebAssembly).
* **GPU port:** **GLSL / WGSL** include (~150 lines) sharing identical lookup tables so CPU logic and GPU fragment shaders agree bit-for-bit.
* **Why this stack:** Zero dependencies, trivial FFI into Rust/Python/C++/JS, and direct translatability to GPU shaders where recursion and heap allocation are unavailable.

---

## 6. Resource Requirements
*Assumptions: 16-level hierarchy ($\approx 10^7$ world radius), 9 supertile rules, single-precision output with integer-basis origin tracking.*

| Metric | Realistic Estimate | Aspirational Target |
| :--- | :--- | :--- |
| **Source code** | 600–900 lines (~20 KB) | Under 400 lines (~12 KB) |
| **Compressed distribution (gzip/brotli)** | 4–8 KB | Under 3 KB |
| **Compiled binary / Wasm** | 6–14 KB | Under 5 KB |
| **RAM consumption** | 0 B heap; ~256 B stack | 0 B heap; < 128 B stack |
| **CPU cost** | ~300–600 ns per $(x, y)$ query | Under 150 ns (SIMD) |
| **GPU cost** | ~120–200 ALU ops/fragment | Under 100 ALU ops/fragment |
| **Startup time** | < 0.1 ms (static const LUTs) | Instant (compile-time tables) |

---

## 7. Demonstration
An interactive WebGL2/WebGPU split-screen browser playground:
* **Left panel:** Infinite zoomable/pannable 2D plane comparing standard square-grid tiling vs. Wang tiling vs. `SpectreMap` applied to the exact same 256×256 texture.
* **Right panel:** Live inspector hovering over any pixel displays its 64-bit supertile address path, hierarchy depth, discrete rotation, local UV, and highlighted neighbor ring—all computed in real time with `0 bytes` allocated.

---

## 8. Distribution
* Single-header C99 file (`spectremap.h`).
* Companion `.glsl` / `.wgsl` shader include.
* Precompiled `< 10 KB` `.wasm` module published on GitHub under MIT/zlib license.

---

## 9. Development Difficulty & MVP
* **Complexity:** Medium-high mathematically; low engineering boilerplate.
* **Hardest components:** Deriving the minimal, bug-free exact substitution table in $\mathbb{Z}[\sqrt{3}]$ coordinates and verifying zero gaps/overlaps at supertile boundaries across deep levels.
* **Minimum Viable Prototype (MVP):** A 300-line C99/Wasm implementation of `spectre_query(x, y)` returning `(tile_id, rotation, local_u, local_v)` for a 10-level hierarchy, verified by rendering a 1024×1024 PNG where each tile is colored by `hash(tile_id)`.

---

## 10. Long-Term Potential
Strong potential to become a standard micro-library (in the spirit of `stb_*` or `FastNoiseLite`) for indie game engines, procedural texture tools, and shader artists who want true non-periodic tiling without complexity.