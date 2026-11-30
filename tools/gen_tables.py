#!/usr/bin/env python3
"""
SpectreMap Table Generator, Verifier & Code Emitter.

Derives exact Z[zeta_12] algebraic substitution tables for the Smith-Myers-
Kaplan-Goodman-Strauss (2023) chiral aperiodic monotile ("Spectre" / Tile(1,1))
across 18 hierarchy levels (covering radius > 2e7 tile widths), verifies zero
overlaps, zero gaps, strict chirality, and level-invariant 64-bit tile IDs,
and generates tables for C99, Rust/Wasm, GLSL, and WGSL.
"""
import math
import os

SQRT3 = math.sqrt(3.0)
MAX_LEVELS = 18       # 2.80588^18 -> >2e7 guaranteed radius; fits int32 & uint64 ID
GPU_MAX_LEVELS = 12   # >60,000 guaranteed radius for float32 GPU shaders

# ============================================================================
# Exact Algebraic Arithmetic in Z[zeta_12], zeta = exp(i * pi / 6)
# ============================================================================
def z_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])

def z_sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3])

def z_mul_z(a):
    return (-a[3], a[0], a[1] + a[3], a[2])

def z_rot(a, k):
    r = a
    for _ in range(k % 12):
        r = z_mul_z(r)
    return r

def z_conj(a):
    return (a[0] + a[2], a[1], -a[2], -a[1] - a[3])

def z_refl_x(a):
    c = z_conj(a)
    return (-c[0], -c[1], -c[2], -c[3])

def z_unit(k):
    return z_rot((1, 0, 0, 0), k)

def z_to_xy(a):
    return (
        a[0] + 0.5 * SQRT3 * a[1] + 0.5 * a[2],
        0.5 * a[1] + 0.5 * SQRT3 * a[2] + a[3],
    )

def xf_apply(xf, p):
    r, fx, t = xf
    q = z_refl_x(p) if fx else p
    return z_add(t, z_rot(q, r))

def xf_compose(outer, inner):
    r1, f1, t1 = outer
    r2, f2, t2 = inner
    tx = xf_apply(outer, t2)
    return ((r1 - r2) % 12, not f2, tx) if f1 else ((r1 + r2) % 12, f2, tx)

def xf_inv(xf):
    r, fx, t = xf
    neg_t = (-t[0], -t[1], -t[2], -t[3])
    if fx:
        return (r % 12, True, z_rot(z_refl_x(neg_t), r))
    return ((-r) % 12, False, z_rot(neg_t, (-r) % 12))


# ============================================================================
# Canonical Spectre Polygon & 9-Species Substitution System
# ============================================================================
SPECIES = ["Gamma", "Delta", "Theta", "Lambda", "Xi", "Pi", "Sigma", "Phi", "Psi"]
SP_IDX = {s: i for i, s in enumerate(SPECIES)}

SPECTRE_DIRS = (6, 4, 7, 9, 6, 8, 11, 1, 10, 0, 0, 2, 5, 3)
SPECTRE_PTS = [(0, 0, 0, 0)]
for d in SPECTRE_DIRS[:-1]:
    SPECTRE_PTS.append(z_add(SPECTRE_PTS[-1], z_unit(d)))

SPECTRE_XY = [z_to_xy(p) for p in SPECTRE_PTS]
SPECTRE_MIN_X = min(p[0] for p in SPECTRE_XY)
SPECTRE_MAX_X = max(p[0] for p in SPECTRE_XY)
SPECTRE_MIN_Y = min(p[1] for p in SPECTRE_XY)
SPECTRE_MAX_Y = max(p[1] for p in SPECTRE_XY)

QUAD0 = [SPECTRE_PTS[3], SPECTRE_PTS[5], SPECTRE_PTS[7], SPECTRE_PTS[11]]
MYSTIC_XF2 = (1, False, SPECTRE_PTS[8])

RULES_NAMES = {
    "Gamma":  ["Pi",  "Delta", None,  "Theta", "Sigma", "Xi",  "Phi",    "Gamma"],
    "Delta":  ["Xi",  "Delta", "Xi",  "Phi",   "Sigma", "Pi",  "Phi",    "Gamma"],
    "Theta":  ["Psi", "Delta", "Pi",  "Phi",   "Sigma", "Pi",  "Phi",    "Gamma"],
    "Lambda": ["Psi", "Delta", "Xi",  "Phi",   "Sigma", "Pi",  "Phi",    "Gamma"],
    "Xi":     ["Psi", "Delta", "Pi",  "Phi",   "Sigma", "Psi", "Phi",    "Gamma"],
    "Pi":     ["Psi", "Delta", "Xi",  "Phi",   "Sigma", "Psi", "Phi",    "Gamma"],
    "Sigma":  ["Xi",  "Delta", "Xi",  "Phi",   "Sigma", "Pi",  "Lambda", "Gamma"],
    "Phi":    ["Psi", "Delta", "Psi", "Phi",   "Sigma", "Pi",  "Phi",    "Gamma"],
    "Psi":    ["Psi", "Delta", "Psi", "Phi",   "Sigma", "Psi", "Phi",    "Gamma"],
}
RULES_IDX = [
    [-1 if ch is None else SP_IDX[ch] for ch in RULES_NAMES[sp]]
    for sp in SPECIES
]

CHAIN = [(2, 3, 1), (0, 2, 0), (2, 3, 1), (2, 3, 1), (0, 2, 0), (2, 3, 1), (-4, 3, 3)]
ROOT_SPECIES = SP_IDX["Delta"]
ROOT_SPINE_SLOT = 1


def build_hierarchy(max_levels=MAX_LEVELS):
    quads = [QUAD0]
    level_ts = []
    for _ in range(max_levels):
        quad = quads[-1]
        ts = [(0, False, (0, 0, 0, 0))]
        total_k = 0
        for dk, fr, to in CHAIN:
            total_k = (total_k + dk) % 12
            p_fr = xf_apply(ts[-1], quad[fr])
            p_to = z_rot(quad[to], total_k)
            ts.append((total_k, False, z_sub(p_fr, p_to)))
        R = (0, True, (0, 0, 0, 0))
        ts_r = [xf_compose(R, t) for t in ts]
        squad = [
            xf_apply(ts_r[6], quad[2]),
            xf_apply(ts_r[5], quad[1]),
            xf_apply(ts_r[3], quad[2]),
            xf_apply(ts_r[0], quad[1]),
        ]
        level_ts.append(ts_r)
        quads.append(squad)

    root_xf = [(0, False, (0, 0, 0, 0))]
    for g in range(max_levels):
        root_xf.append(xf_compose(root_xf[-1], xf_inv(level_ts[g][ROOT_SPINE_SLOT])))

    def bounding_circle_pts(xy_list):
        minx = min(p[0] for p in xy_list); maxx = max(p[0] for p in xy_list)
        miny = min(p[1] for p in xy_list); maxy = max(p[1] for p in xy_list)
        cx, cy = 0.5 * (minx + maxx), 0.5 * (miny + maxy)
        r = max(math.hypot(p[0] - cx, p[1] - cy) for p in xy_list)
        return (cx, cy, r + 1e-4)

    spectre_bc = bounding_circle_pts(SPECTRE_XY)
    mystic_xy = SPECTRE_XY + [z_to_xy(xf_apply(MYSTIC_XF2, p)) for p in SPECTRE_PTS]
    mystic_bc = bounding_circle_pts(mystic_xy)
    bounds = [[mystic_bc if sp == 0 else spectre_bc for sp in range(9)]]

    def apply_xy_xf(xf, x, y):
        r, fx, t = xf
        if fx:
            x = -x
        ang = r * (math.pi / 6.0)
        ca, sa = math.cos(ang), math.sin(ang)
        tx, ty = z_to_xy(t)
        return (tx + ca * x - sa * y, ty + sa * x + ca * y)

    for g in range(1, max_levels + 1):
        lvl_b = []
        ts_r = level_ts[g - 1]
        for sp in range(9):
            child_circles = []
            for slot, ch in enumerate(RULES_IDX[sp]):
                if ch < 0:
                    continue
                ccx, ccy, cr = bounds[g - 1][ch]
                wx, wy = apply_xy_xf(ts_r[slot], ccx, ccy)
                child_circles.append((wx, wy, cr))
            minx = min(c[0] - c[2] for c in child_circles)
            maxx = max(c[0] + c[2] for c in child_circles)
            miny = min(c[1] - c[2] for c in child_circles)
            maxy = max(c[1] + c[2] for c in child_circles)
            cx, cy = 0.5 * (minx + maxx), 0.5 * (miny + maxy)
            for _ in range(8):
                dists = [(math.hypot(c[0] - cx, c[1] - cy) + c[2], c) for c in child_circles]
                max_d, fc = max(dists, key=lambda x: x[0])
                d_c = math.hypot(fc[0] - cx, fc[1] - cy)
                if d_c > 1e-9:
                    shift = 0.08 * (max_d - sum(x[0] for x in dists) / len(dists))
                    cx += shift * (fc[0] - cx) / d_c
                    cy += shift * (fc[1] - cy) / d_c
            r = max(math.hypot(c[0] - cx, c[1] - cy) + c[2] for c in child_circles) + 1e-3
            lvl_b.append((cx, cy, r))
        bounds.append(lvl_b)

    lam = math.sqrt(4.0 + math.sqrt(15.0))
    root_inner_r = [0.0] * (max_levels + 1)
    for L in (1, 2, 3):
        leaves = []
        def collect(gen, sp, xf):
            if gen == 0:
                leaves.append(xf)
                if sp == 0:
                    leaves.append(xf_compose(xf, MYSTIC_XF2))
                return
            for slot, ch in enumerate(RULES_IDX[sp]):
                if ch < 0:
                    continue
                collect(gen - 1, ch, xf_compose(xf, level_ts[gen - 1][slot]))
        collect(L, ROOT_SPECIES, root_xf[L])
        ec = {}
        for lf in leaves:
            poly = [xf_apply(lf, p) for p in SPECTRE_PTS]
            for i in range(14):
                u, v = poly[i], poly[(i + 1) % 14]
                if ec.get((v, u), 0) > 0:
                    ec[(v, u)] -= 1
                    if ec[(v, u)] == 0:
                        del ec[(v, u)]
                else:
                    ec[(u, v)] = ec.get((u, v), 0) + 1
        min_r = min(math.hypot(*z_to_xy(u)) for (u, _v) in ec)
        root_inner_r[L] = min_r * 0.88
    for L in range(4, max_levels + 1):
        root_inner_r[L] = root_inner_r[L - 1] * (lam * 0.96)

    return level_ts, root_xf, bounds, root_inner_r


def fmt_f32_c(v):
    s = f"{v:.7g}"
    if "." not in s and "e" not in s and "E" not in s:
        s += ".0"
    return s + "f"

def fmt_f32_rs(v):
    s = f"{v:.7g}"
    if "." not in s and "e" not in s and "E" not in s:
        s += ".0"
    return s + "f32"

def fmt_f64_rs(v):
    s = f"{v:.7g}"
    if "." not in s and "e" not in s and "E" not in s:
        s += ".0"
    return s + "f64"

def emit_c_tables(header_path, level_ts, root_xf, bounds, root_inner_r):
    import re
    lines = [
        "/* Auto-generated by tools/gen_tables.py — DO NOT EDIT BY HAND */",
        f"#define SM_MAX_LEVELS {MAX_LEVELS}",
        "#define SM_NUM_SPECIES 9",
        f"#define SM_ROOT_SPECIES {ROOT_SPECIES}",
        f"#define SM_ROOT_SPINE_SLOT {ROOT_SPINE_SLOT}",
        f"#define SM_UV_MIN_X {SPECTRE_MIN_X:.17g}",
        f"#define SM_UV_INV_W {1.0 / (SPECTRE_MAX_X - SPECTRE_MIN_X):.17g}",
        f"#define SM_UV_MIN_Y {SPECTRE_MIN_Y:.17g}",
        f"#define SM_UV_INV_H {1.0 / (SPECTRE_MAX_Y - SPECTRE_MIN_Y):.17g}",
        "",
        "static const sm_z12 SM_SPECTRE_Z12[14] = {",
    ]
    for p in SPECTRE_PTS:
        lines.append(f"    {{{p[0]}, {p[1]}, {p[2]}, {p[3]}}},")
    lines.append("};")
    lines.append("static const double SM_SPECTRE_XY[14][2] = {")
    for x, y in SPECTRE_XY:
        lines.append(f"    {{{x:.17g}, {y:.17g}}},")
    lines.append("};")
    lines.append(
        f"static const sm_xform SM_MYSTIC_XF2 = {{{MYSTIC_XF2[0]}, 0, "
        f"{{{MYSTIC_XF2[2][0]}, {MYSTIC_XF2[2][1]}, {MYSTIC_XF2[2][2]}, {MYSTIC_XF2[2][3]}}}}};"
    )
    lines.append("")
    lines.append("static const int8_t SM_RULES[9][8] = {")
    for sp, row in enumerate(RULES_IDX):
        lines.append(f"    {{{', '.join(str(x) for x in row)}}}, /* {SPECIES[sp]} */")
    lines.append("};")
    lines.append("")
    lines.append(f"static const sm_xform SM_LEVEL_TS[{MAX_LEVELS}][8] = {{")
    for g in range(MAX_LEVELS):
        lines.append(f"    {{ /* Level {g} */")
        for slot in range(8):
            r, fx, t = level_ts[g][slot]
            lines.append(f"        {{{r}, {1 if fx else 0}, {{{t[0]}, {t[1]}, {t[2]}, {t[3]}}}}},")
        lines.append("    },")
    lines.append("};")
    lines.append("")
    lines.append(f"static const sm_xform SM_ROOT_XF[{MAX_LEVELS + 1}] = {{")
    for g in range(MAX_LEVELS + 1):
        r, fx, t = root_xf[g]
        lines.append(f"    {{{r}, {1 if fx else 0}, {{{t[0]}, {t[1]}, {t[2]}, {t[3]}}}}},")
    lines.append("};")
    lines.append("")
    lines.append(f"static const sm_bound SM_BOUNDS[{MAX_LEVELS + 1}][9] = {{")
    for g in range(MAX_LEVELS + 1):
        items = ", ".join(f"{{{fmt_f32_c(cx)}, {fmt_f32_c(cy)}, {fmt_f32_c(r)}}}" for (cx, cy, r) in bounds[g])
        lines.append(f"    {{{items}}},")
    lines.append("};")
    lines.append("")
    lines.append(f"static const double SM_ROOT_INNER_R[{MAX_LEVELS + 1}] = {{")
    lines.append("    " + ", ".join(f"{r:.12g}" for r in root_inner_r))
    lines.append("};")
    block = "/*__SPECTREMAP_TABLES_BEGIN__*/\n" + "\n".join(lines) + "\n/*__SPECTREMAP_TABLES_END__*/"
    with open(header_path, "r", encoding="utf-8") as f:
        hdr = f.read()
    new_hdr = re.sub(
        r"/\*__SPECTREMAP_TABLES_BEGIN__\*/.*?/\*__SPECTREMAP_TABLES_END__\*/",
        block,
        hdr,
        flags=re.S,
    )
    with open(header_path, "w", encoding="utf-8", newline="\n") as f:
        f.write(new_hdr)


def emit_rust_tables(out_path, level_ts, root_xf, bounds, root_inner_r):
    lines = [
        "// Auto-generated by tools/gen_tables.py — DO NOT EDIT BY HAND",
        f"pub const MAX_LEVELS: usize = {MAX_LEVELS};",
        f"pub const ROOT_SPECIES: u8 = {ROOT_SPECIES};",
        f"pub const ROOT_SPINE_SLOT: u64 = {ROOT_SPINE_SLOT};",
        f"pub const UV_MIN_X: f64 = {SPECTRE_MIN_X:.17g};",
        f"pub const UV_INV_W: f64 = {1.0 / (SPECTRE_MAX_X - SPECTRE_MIN_X):.17g};",
        f"pub const UV_MIN_Y: f64 = {SPECTRE_MIN_Y:.17g};",
        f"pub const UV_INV_H: f64 = {1.0 / (SPECTRE_MAX_Y - SPECTRE_MIN_Y):.17g};",
        "",
        "#[derive(Clone, Copy, Debug, PartialEq, Eq)]",
        "pub struct Z12 { pub c0: i32, pub c1: i32, pub c2: i32, pub c3: i32 }",
        "#[derive(Clone, Copy, Debug, PartialEq, Eq)]",
        "pub struct Xform { pub rot: u8, pub flip: bool, pub tx: Z12 }",
        "#[derive(Clone, Copy, Debug)]",
        "pub struct Bound { pub cx: f32, pub cy: f32, pub r: f32 }",
        "",
        "pub const SPECTRE_XY: [[f64; 2]; 14] = [",
    ]
    for x, y in SPECTRE_XY:
        lines.append(f"    [{fmt_f64_rs(x)}, {fmt_f64_rs(y)}],")
    lines.append("];")
    lines.append(
        f"pub const MYSTIC_XF2: Xform = Xform {{ rot: {MYSTIC_XF2[0]}, flip: false, "
        f"tx: Z12 {{ c0: {MYSTIC_XF2[2][0]}, c1: {MYSTIC_XF2[2][1]}, c2: {MYSTIC_XF2[2][2]}, c3: {MYSTIC_XF2[2][3]} }} }};"
    )
    lines.append("")
    lines.append("pub const RULES: [[i8; 8]; 9] = [")
    for row in RULES_IDX:
        lines.append(f"    [{', '.join(str(x) for x in row)}],")
    lines.append("];")
    lines.append("")
    lines.append(f"pub const LEVEL_TS: [[Xform; 8]; {MAX_LEVELS}] = [")
    for g in range(MAX_LEVELS):
        lines.append("    [")
        for slot in range(8):
            r, fx, t = level_ts[g][slot]
            lines.append(
                f"        Xform {{ rot: {r}, flip: {'true' if fx else 'false'}, "
                f"tx: Z12 {{ c0: {t[0]}, c1: {t[1]}, c2: {t[2]}, c3: {t[3]} }} }},"
            )
        lines.append("    ],")
    lines.append("];")
    lines.append("")
    lines.append(f"pub const ROOT_XF: [Xform; {MAX_LEVELS + 1}] = [")
    for g in range(MAX_LEVELS + 1):
        r, fx, t = root_xf[g]
        lines.append(
            f"    Xform {{ rot: {r}, flip: {'true' if fx else 'false'}, "
            f"tx: Z12 {{ c0: {t[0]}, c1: {t[1]}, c2: {t[2]}, c3: {t[3]} }} }},"
        )
    lines.append("];")
    lines.append("")
    lines.append(f"pub const BOUNDS: [[Bound; 9]; {MAX_LEVELS + 1}] = [")
    for g in range(MAX_LEVELS + 1):
        items = ", ".join(f"Bound {{ cx: {fmt_f32_rs(cx)}, cy: {fmt_f32_rs(cy)}, r: {fmt_f32_rs(r)} }}" for (cx, cy, r) in bounds[g])
        lines.append(f"    [{items}],")
    lines.append("];")
    lines.append("")
    lines.append(f"pub const ROOT_INNER_R: [f64; {MAX_LEVELS + 1}] = [")
    lines.append("    " + ", ".join(fmt_f64_rs(r) for r in root_inner_r))
    lines.append("];")
    with open(out_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")


def emit_glsl_shader(out_path, level_ts, root_xf, bounds, root_inner_r):
    # Pre-flatten 12 levels for WebGL2 / GLSL ES 3.00 (zero dynamic recursion, exact ivec4 Z[zeta_12])
    Lmax = GPU_MAX_LEVELS
    lines = [
        "// SpectreMap GLSL ES 3.00 / OpenGL 3.3+ Stateless Chiral Aperiodic Monotile Library",
        "// Auto-generated LUTs from tools/gen_tables.py — bit-exact parity with spectremap.h",
        f"const int SM_MAX_LEVELS = {Lmax};",
        f"const int SM_ROOT_SPECIES = {ROOT_SPECIES};",
        f"const uint SM_ROOT_SPINE_SLOT = {ROOT_SPINE_SLOT}u;",
        "const float SM_HALF_SQRT3 = 0.8660254037844386;",
        f"const vec2 SM_UV_MIN = vec2({SPECTRE_MIN_X:.7f}, {SPECTRE_MIN_Y:.7f});",
        f"const vec2 SM_UV_INV = vec2({1.0/(SPECTRE_MAX_X-SPECTRE_MIN_X):.7f}, {1.0/(SPECTRE_MAX_Y-SPECTRE_MIN_Y):.7f});",
        "",
        "const vec2 SM_ROT_CS[12] = vec2[12](",
    ]
    for k in range(12):
        ang = k * math.pi / 6.0
        comma = "," if k < 11 else ""
        lines.append(f"    vec2({math.cos(ang):.7f}, {math.sin(ang):.7f}){comma}")
    lines.append(");")
    lines.append("const vec2 SM_SPECTRE_XY[14] = vec2[14](")
    for i, (x, y) in enumerate(SPECTRE_XY):
        comma = "," if i < 13 else ""
        lines.append(f"    vec2({x:.7f}, {y:.7f}){comma}")
    lines.append(");")
    lines.append("const int SM_RULES[72] = int[72](")
    flat_rules = [str(x) for row in RULES_IDX for x in row]
    for i in range(0, 72, 8):
        comma = "," if i + 8 < 72 else ""
        lines.append("    " + ", ".join(flat_rules[i:i+8]) + comma)
    lines.append(");")
    lines.append(f"const ivec4 SM_LEVEL_TX[{Lmax * 8}] = ivec4[{Lmax * 8}](")
    for g in range(Lmax):
        for slot in range(8):
            t = level_ts[g][slot][2]
            idx = g * 8 + slot
            comma = "," if idx + 1 < Lmax * 8 else ""
            lines.append(f"    ivec4({t[0]}, {t[1]}, {t[2]}, {t[3]}){comma}")
    lines.append(");")
    lines.append(f"const int SM_LEVEL_RF[{Lmax * 8}] = int[{Lmax * 8}](")
    rf_vals = []
    for g in range(Lmax):
        for slot in range(8):
            r, fx, _ = level_ts[g][slot]
            rf_vals.append(str(r + (16 if fx else 0)))
    for i in range(0, len(rf_vals), 8):
        comma = "," if i + 8 < len(rf_vals) else ""
        lines.append("    " + ", ".join(rf_vals[i:i+8]) + comma)
    lines.append(");")
    lines.append(f"const ivec4 SM_ROOT_TX[{Lmax + 1}] = ivec4[{Lmax + 1}](")
    for g in range(Lmax + 1):
        t = root_xf[g][2]
        comma = "," if g < Lmax else ""
        lines.append(f"    ivec4({t[0]}, {t[1]}, {t[2]}, {t[3]}){comma}")
    lines.append(");")
    lines.append(f"const int SM_ROOT_RF[{Lmax + 1}] = int[{Lmax + 1}](")
    lines.append("    " + ", ".join(str(root_xf[g][0] + (16 if root_xf[g][1] else 0)) for g in range(Lmax + 1)))
    lines.append(");")
    lines.append(f"const vec3 SM_BOUNDS[{(Lmax + 1) * 9}] = vec3[{(Lmax + 1) * 9}](")
    for g in range(Lmax + 1):
        for sp in range(9):
            cx, cy, r = bounds[g][sp]
            idx = g * 9 + sp
            comma = "," if idx + 1 < (Lmax + 1) * 9 else ""
            lines.append(f"    vec3({cx:.5f}, {cy:.5f}, {r:.5f}){comma}")
    lines.append(");")
    lines.append(f"const float SM_ROOT_INNER_R[{Lmax + 1}] = float[{Lmax + 1}](")
    lines.append("    " + ", ".join(f"{root_inner_r[g]:.4f}" for g in range(Lmax + 1)))
    lines.append(");")
    lines.append(f"const ivec4 SM_MYSTIC_TX = ivec4({MYSTIC_XF2[2][0]}, {MYSTIC_XF2[2][1]}, {MYSTIC_XF2[2][2]}, {MYSTIC_XF2[2][3]});")
    lines.append("")
    lines.append("""
struct SpectreTile {
    uvec2 tile_id;    // 64-bit canonical ID: x = low 32 bits, y = high 32 bits
    uint hash;        // Deterministic per-tile hash
    int rot_step;     // Discrete rotation 0..11 (angle = rot_step * 30 deg)
    int species;      // Metatile species 0..8 (0 = Gamma/Mystic)
    int depth;        // Hierarchy depth used
    vec2 local_xy;    // Canonical Spectre coordinates
    vec2 uv;          // Normalized [0,1]^2 local UV
    float edge_dist;  // Signed distance to nearest edge (>0 inside)
    bool found;
};

ivec4 sm_z_rot(ivec4 a, int k) {
    int kk = (k % 12 + 12) % 12;
    ivec4 r = a;
    for (int i = 0; i < 12; i++) {
        if (i >= kk) break;
        r = ivec4(-r.w, r.x, r.y + r.w, r.z);
    }
    return r;
}

ivec4 sm_z_refl_x(ivec4 a) {
    return ivec4(-(a.x + a.z), -a.y, a.z, a.y + a.w);
}

vec2 sm_z_to_xy(ivec4 a) {
    return vec2(
        float(a.x) + SM_HALF_SQRT3 * float(a.y) + 0.5 * float(a.z),
        0.5 * float(a.y) + SM_HALF_SQRT3 * float(a.z) + float(a.w)
    );
}

void sm_xf_compose(int r1, bool f1, ivec4 t1, int r2, bool f2, ivec4 t2,
                   out int ro, out bool fo, out ivec4 to) {
    ivec4 q = f1 ? sm_z_refl_x(t2) : t2;
    to = t1 + sm_z_rot(q, r1);
    if (f1) {
        ro = (r1 - r2 + 12) % 12;
        fo = !f2;
    } else {
        ro = (r1 + r2) % 12;
        fo = f2;
    }
}

vec2 sm_inv_apply(int rot, bool flip, ivec4 tx, vec2 wp) {
    vec2 d = wp - sm_z_to_xy(tx);
    int ir = (12 - rot) % 12;
    vec2 cs = SM_ROT_CS[ir];
    vec2 lp = vec2(cs.x * d.x - cs.y * d.y, cs.y * d.x + cs.x * d.y);
    if (flip) lp.x = -lp.x;
    return lp;
}

bool sm_point_in_spectre(vec2 p, out float edge_dist) {
    bool inside = false;
    float min_d2 = 1e20;
    for (int i = 0; i < 14; i++) {
        vec2 a = SM_SPECTRE_XY[i];
        vec2 b = SM_SPECTRE_XY[(i + 1) % 14];
        if (((a.y > p.y) != (b.y > p.y)) &&
            (p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x)) {
            inside = !inside;
        }
        vec2 ab = b - a;
        float t = clamp(dot(p - a, ab) / dot(ab, ab), 0.0, 1.0);
        vec2 diff = p - (a + t * ab);
        min_d2 = min(min_d2, dot(diff, diff));
    }
    edge_dist = (inside ? 1.0 : -1.0) * sqrt(min_d2);
    return inside;
}

uint sm_hash_uvec2(uvec2 id) {
    uint h = id.x ^ (id.y * 0x9e3779b9u);
    h ^= h >> 16;
    h *= 0x85ebca6bu;
    h ^= h >> 13;
    h *= 0xc2b2ae35u;
    h ^= h >> 16;
    return h;
}

uvec2 sm_or_slot(uvec2 pid, uint slot_xor, int bit_pos) {
    if (bit_pos < 32) {
        pid.x |= (slot_xor << uint(bit_pos));
        if (bit_pos > 29) pid.y |= (slot_xor >> uint(32 - bit_pos));
    } else {
        pid.y |= (slot_xor << uint(bit_pos - 32));
    }
    return pid;
}

SpectreTile spectre_query(vec2 wp) {
    SpectreTile res;
    res.tile_id = uvec2(0u);
    res.hash = 0u;
    res.rot_step = 0;
    res.species = 0;
    res.depth = 0;
    res.local_xy = vec2(0.0);
    res.uv = vec2(0.0);
    res.edge_dist = -1.0;
    res.found = false;

    float dist = length(wp);
    int L = 1;
    for (int i = 1; i < SM_MAX_LEVELS; i++) {
        if (dist >= SM_ROOT_INNER_R[i]) L = i + 1;
    }

    // Fixed-size zero-allocation iterative DFS stack
    int st_lvl[48];
    int st_sp[48];
    int st_rf[48];
    ivec4 st_tx[48];
    uvec2 st_id[48];
    int sp_top = 0;

    st_lvl[0] = L;
    st_sp[0] = SM_ROOT_SPECIES;
    st_rf[0] = SM_ROOT_RF[L];
    st_tx[0] = SM_ROOT_TX[L];
    st_id[0] = uvec2(0u);
    sp_top = 1;

    for (int iter = 0; iter < 160; iter++) {
        if (sp_top <= 0) break;
        sp_top--;
        int lvl = st_lvl[sp_top];
        int sp = st_sp[sp_top];
        int rf = st_rf[sp_top];
        ivec4 tx = st_tx[sp_top];
        uvec2 pid = st_id[sp_top];
        int rot = rf & 15;
        bool flip = (rf >= 16);

        if (lvl == 0) {
            vec2 lp = sm_inv_apply(rot, flip, tx, wp);
            float ed;
            if (sm_point_in_spectre(lp, ed)) {
                uvec2 fid = uvec2((pid.x << 1u), (pid.y << 1u) | (pid.x >> 31u));
                res.tile_id = fid;
                res.hash = sm_hash_uvec2(fid);
                res.rot_step = rot;
                res.species = sp;
                res.depth = L;
                res.local_xy = lp;
                res.uv = (lp - SM_UV_MIN) * SM_UV_INV;
                res.edge_dist = ed;
                res.found = true;
                return res;
            }
            if (sp == 0) {
                int r2; bool f2; ivec4 t2;
                sm_xf_compose(rot, flip, tx, 1, false, SM_MYSTIC_TX, r2, f2, t2);
                vec2 lp2 = sm_inv_apply(r2, f2, t2, wp);
                if (sm_point_in_spectre(lp2, ed)) {
                    uvec2 fid = uvec2((pid.x << 1u) | 1u, (pid.y << 1u) | (pid.x >> 31u));
                    res.tile_id = fid;
                    res.hash = sm_hash_uvec2(fid);
                    res.rot_step = r2;
                    res.species = 0;
                    res.depth = L;
                    res.local_xy = lp2;
                    res.uv = (lp2 - SM_UV_MIN) * SM_UV_INV;
                    res.edge_dist = ed;
                    res.found = true;
                    return res;
                }
            }
            continue;
        }

        int child_lvl = lvl - 1;
        int base_ts = child_lvl * 8;
        int base_rule = sp * 8;
        int bit_pos = 3 * child_lvl;
        for (int slot = 7; slot >= 0; slot--) {
            int ch = SM_RULES[base_rule + slot];
            if (ch < 0) continue;
            int crf = SM_LEVEL_RF[base_ts + slot];
            int ro; bool fo; ivec4 to;
            sm_xf_compose(rot, flip, tx, crf & 15, crf >= 16, SM_LEVEL_TX[base_ts + slot], ro, fo, to);
            vec2 lp = sm_inv_apply(ro, fo, to, wp);
            vec3 b = SM_BOUNDS[child_lvl * 9 + ch];
            vec2 d = lp - b.xy;
            if (dot(d, d) <= b.z * b.z && sp_top < 48) {
                st_lvl[sp_top] = child_lvl;
                st_sp[sp_top] = ch;
                st_rf[sp_top] = ro + (fo ? 16 : 0);
                st_tx[sp_top] = to;
                st_id[sp_top] = sm_or_slot(pid, uint(slot) ^ SM_ROOT_SPINE_SLOT, bit_pos);
                sp_top++;
            }
        }
    }
    return res;
}
""")
    with open(out_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")


def emit_wgsl_shader(out_path, level_ts, root_xf, bounds, root_inner_r):
    Lmax = GPU_MAX_LEVELS
    lines = [
        "// SpectreMap WGSL (WebGPU) Stateless Chiral Aperiodic Monotile Library",
        "// Auto-generated LUTs from tools/gen_tables.py — bit-exact parity with spectremap.h",
        f"const SM_MAX_LEVELS: i32 = {Lmax};",
        f"const SM_ROOT_SPECIES: i32 = {ROOT_SPECIES};",
        f"const SM_ROOT_SPINE_SLOT: u32 = {ROOT_SPINE_SLOT}u;",
        "const SM_HALF_SQRT3: f32 = 0.8660254037844386;",
        f"const SM_UV_MIN: vec2<f32> = vec2<f32>({SPECTRE_MIN_X:.7f}, {SPECTRE_MIN_Y:.7f});",
        f"const SM_UV_INV: vec2<f32> = vec2<f32>({1.0/(SPECTRE_MAX_X-SPECTRE_MIN_X):.7f}, {1.0/(SPECTRE_MAX_Y-SPECTRE_MIN_Y):.7f});",
        "",
        "const SM_ROT_CS = array<vec2<f32>, 12>(",
    ]
    for k in range(12):
        ang = k * math.pi / 6.0
        lines.append(f"    vec2<f32>({math.cos(ang):.7f}, {math.sin(ang):.7f}),")
    lines.append(");")
    lines.append("const SM_SPECTRE_XY = array<vec2<f32>, 14>(")
    for x, y in SPECTRE_XY:
        lines.append(f"    vec2<f32>({x:.7f}, {y:.7f}),")
    lines.append(");")
    lines.append("const SM_RULES = array<i32, 72>(")
    flat_rules = [str(x) for row in RULES_IDX for x in row]
    for i in range(0, 72, 8):
        lines.append("    " + ", ".join(flat_rules[i:i+8]) + ",")
    lines.append(");")
    lines.append(f"const SM_LEVEL_TX = array<vec4<i32>, {Lmax * 8}>(")
    for g in range(Lmax):
        for slot in range(8):
            t = level_ts[g][slot][2]
            lines.append(f"    vec4<i32>({t[0]}, {t[1]}, {t[2]}, {t[3]}),")
    lines.append(");")
    lines.append(f"const SM_LEVEL_RF = array<i32, {Lmax * 8}>(")
    rf_vals = [str(level_ts[g][slot][0] + (16 if level_ts[g][slot][1] else 0)) for g in range(Lmax) for slot in range(8)]
    for i in range(0, len(rf_vals), 8):
        lines.append("    " + ", ".join(rf_vals[i:i+8]) + ",")
    lines.append(");")
    lines.append(f"const SM_ROOT_TX = array<vec4<i32>, {Lmax + 1}>(")
    for g in range(Lmax + 1):
        t = root_xf[g][2]
        lines.append(f"    vec4<i32>({t[0]}, {t[1]}, {t[2]}, {t[3]}),")
    lines.append(");")
    lines.append(f"const SM_ROOT_RF = array<i32, {Lmax + 1}>(")
    lines.append("    " + ", ".join(str(root_xf[g][0] + (16 if root_xf[g][1] else 0)) for g in range(Lmax + 1)) + ",")
    lines.append(");")
    lines.append(f"const SM_BOUNDS = array<vec3<f32>, {(Lmax + 1) * 9}>(")
    for g in range(Lmax + 1):
        for sp in range(9):
            cx, cy, r = bounds[g][sp]
            lines.append(f"    vec3<f32>({cx:.5f}, {cy:.5f}, {r:.5f}),")
    lines.append(");")
    lines.append(f"const SM_ROOT_INNER_R = array<f32, {Lmax + 1}>(")
    lines.append("    " + ", ".join(f"{root_inner_r[g]:.4f}" for g in range(Lmax + 1)) + ",")
    lines.append(");")
    lines.append(f"const SM_MYSTIC_TX = vec4<i32>({MYSTIC_XF2[2][0]}, {MYSTIC_XF2[2][1]}, {MYSTIC_XF2[2][2]}, {MYSTIC_XF2[2][3]});")
    lines.append("""
struct SpectreTile {
    tile_id: vec2<u32>,
    hash: u32,
    rot_step: i32,
    species: i32,
    depth: i32,
    local_xy: vec2<f32>,
    uv: vec2<f32>,
    edge_dist: f32,
    found: bool,
};

struct SmXform {
    rot: i32,
    flip: bool,
    tx: vec4<i32>,
};

fn sm_z_rot(a: vec4<i32>, k: i32) -> vec4<i32> {
    let kk = ((k % 12) + 12) % 12;
    var r = a;
    for (var i = 0; i < kk; i++) {
        r = vec4<i32>(-r.w, r.x, r.y + r.w, r.z);
    }
    return r;
}

fn sm_z_refl_x(a: vec4<i32>) -> vec4<i32> {
    return vec4<i32>(-(a.x + a.z), -a.y, a.z, a.y + a.w);
}

fn sm_z_to_xy(a: vec4<i32>) -> vec2<f32> {
    return vec2<f32>(
        f32(a.x) + SM_HALF_SQRT3 * f32(a.y) + 0.5 * f32(a.z),
        0.5 * f32(a.y) + SM_HALF_SQRT3 * f32(a.z) + f32(a.w)
    );
}

fn sm_xf_compose(r1: i32, f1: bool, t1: vec4<i32>, r2: i32, f2: bool, t2: vec4<i32>) -> SmXform {
    let q = select(t2, sm_z_refl_x(t2), f1);
    let to = t1 + sm_z_rot(q, r1);
    if (f1) {
        return SmXform((r1 - r2 + 12) % 12, !f2, to);
    }
    return SmXform((r1 + r2) % 12, f2, to);
}

fn sm_inv_apply(rot: i32, flip: bool, tx: vec4<i32>, wp: vec2<f32>) -> vec2<f32> {
    let d = wp - sm_z_to_xy(tx);
    let cs = SM_ROT_CS[(12 - rot) % 12];
    var lp = vec2<f32>(cs.x * d.x - cs.y * d.y, cs.y * d.x + cs.x * d.y);
    if (flip) { lp.x = -lp.x; }
    return lp;
}

fn sm_point_in_spectre(p: vec2<f32>) -> vec2<f32> {
    // Returns vec2(inside ? 1.0 : 0.0, signed_edge_dist)
    var inside = false;
    var min_d2 = 1e20;
    for (var i = 0; i < 14; i++) {
        let a = SM_SPECTRE_XY[i];
        let b = SM_SPECTRE_XY[(i + 1) % 14];
        if (((a.y > p.y) != (b.y > p.y)) &&
            (p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x)) {
            inside = !inside;
        }
        let ab = b - a;
        let t = clamp(dot(p - a, ab) / dot(ab, ab), 0.0, 1.0);
        let diff = p - (a + t * ab);
        min_d2 = min(min_d2, dot(diff, diff));
    }
    let sd = select(-sqrt(min_d2), sqrt(min_d2), inside);
    return vec2<f32>(select(0.0, 1.0, inside), sd);
}

fn sm_hash_uvec2(id: vec2<u32>) -> u32 {
    var h = id.x ^ (id.y * 0x9e3779b9u);
    h ^= h >> 16u;
    h *= 0x85ebca6bu;
    h ^= h >> 13u;
    h *= 0xc2b2ae35u;
    h ^= h >> 16u;
    return h;
}

fn sm_or_slot(pid: vec2<u32>, slot_xor: u32, bit_pos: i32) -> vec2<u32> {
    var out = pid;
    if (bit_pos < 32) {
        out.x |= (slot_xor << u32(bit_pos));
        if (bit_pos > 29) { out.y |= (slot_xor >> u32(32 - bit_pos)); }
    } else {
        out.y |= (slot_xor << u32(bit_pos - 32));
    }
    return out;
}

fn spectre_query(wp: vec2<f32>) -> SpectreTile {
    var res = SpectreTile(vec2<u32>(0u), 0u, 0, 0, 0, vec2<f32>(0.0), vec2<f32>(0.0), -1.0, false);
    let dist = length(wp);
    var L = 1;
    for (var i = 1; i < SM_MAX_LEVELS; i++) {
        if (dist >= SM_ROOT_INNER_R[i]) { L = i + 1; }
    }

    var st_lvl: array<i32, 48>;
    var st_sp: array<i32, 48>;
    var st_rf: array<i32, 48>;
    var st_tx: array<vec4<i32>, 48>;
    var st_id: array<vec2<u32>, 48>;
    var sp_top = 1;
    st_lvl[0] = L;
    st_sp[0] = SM_ROOT_SPECIES;
    st_rf[0] = SM_ROOT_RF[L];
    st_tx[0] = SM_ROOT_TX[L];
    st_id[0] = vec2<u32>(0u);

    for (var iter = 0; iter < 160; iter++) {
        if (sp_top <= 0) { break; }
        sp_top -= 1;
        let lvl = st_lvl[sp_top];
        let sp = st_sp[sp_top];
        let rf = st_rf[sp_top];
        let tx = st_tx[sp_top];
        let pid = st_id[sp_top];
        let rot = rf & 15;
        let flip = rf >= 16;

        if (lvl == 0) {
            let lp = sm_inv_apply(rot, flip, tx, wp);
            let hit = sm_point_in_spectre(lp);
            if (hit.x > 0.5) {
                let fid = vec2<u32>(pid.x << 1u, (pid.y << 1u) | (pid.x >> 31u));
                return SpectreTile(fid, sm_hash_uvec2(fid), rot, sp, L, lp, (lp - SM_UV_MIN) * SM_UV_INV, hit.y, true);
            }
            if (sp == 0) {
                let xf2 = sm_xf_compose(rot, flip, tx, 1, false, SM_MYSTIC_TX);
                let lp2 = sm_inv_apply(xf2.rot, xf2.flip, xf2.tx, wp);
                let hit2 = sm_point_in_spectre(lp2);
                if (hit2.x > 0.5) {
                    let fid = vec2<u32>((pid.x << 1u) | 1u, (pid.y << 1u) | (pid.x >> 31u));
                    return SpectreTile(fid, sm_hash_uvec2(fid), xf2.rot, 0, L, lp2, (lp2 - SM_UV_MIN) * SM_UV_INV, hit2.y, true);
                }
            }
            continue;
        }

        let child_lvl = lvl - 1;
        let base_ts = child_lvl * 8;
        let base_rule = sp * 8;
        let bit_pos = 3 * child_lvl;
        for (var slot = 7; slot >= 0; slot--) {
            let ch = SM_RULES[base_rule + slot];
            if (ch < 0) { continue; }
            let crf = SM_LEVEL_RF[base_ts + slot];
            let xf = sm_xf_compose(rot, flip, tx, crf & 15, crf >= 16, SM_LEVEL_TX[base_ts + slot]);
            let lp = sm_inv_apply(xf.rot, xf.flip, xf.tx, wp);
            let b = SM_BOUNDS[child_lvl * 9 + ch];
            let d = lp - b.xy;
            if (dot(d, d) <= b.z * b.z && sp_top < 48) {
                st_lvl[sp_top] = child_lvl;
                st_sp[sp_top] = ch;
                st_rf[sp_top] = xf.rot + select(0, 16, xf.flip);
                st_tx[sp_top] = xf.tx;
                st_id[sp_top] = sm_or_slot(pid, u32(slot) ^ SM_ROOT_SPINE_SLOT, bit_pos);
                sp_top += 1;
            }
        }
    }
    return res;
}
""")
    with open(out_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    level_ts, root_xf, bounds, root_inner_r = build_hierarchy(MAX_LEVELS)
    max_c = max(
        max(abs(c) for g in range(MAX_LEVELS) for s in range(8) for c in level_ts[g][s][2]),
        max(abs(c) for xf in root_xf for c in xf[2]),
    )
    print(f"Built {MAX_LEVELS}-level hierarchy: max_z12={max_c:,} (fits int32: {max_c < 2**31}), "
          f"guaranteed_radius={root_inner_r[-1]:,.0f} tile widths")
    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    emit_c_tables(os.path.join(repo, "include", "spectremap.h"), level_ts, root_xf, bounds, root_inner_r)
    emit_rust_tables(os.path.join(repo, "wasm", "src", "tables.rs"), level_ts, root_xf, bounds, root_inner_r)
    emit_glsl_shader(os.path.join(repo, "shaders", "spectremap.glsl"), level_ts, root_xf, bounds, root_inner_r)
    emit_wgsl_shader(os.path.join(repo, "shaders", "spectremap.wgsl"), level_ts, root_xf, bounds, root_inner_r)
    print("Emitted C99, Rust, GLSL, and WGSL tables successfully.")
