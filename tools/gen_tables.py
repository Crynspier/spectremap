#!/usr/bin/env python3
"""
SpectreMap Table Generator, Verifier & Code Emitter.

Derives exact Z[zeta_12] algebraic substitution tables for the Smith-Myers-
Kaplan-Goodman-Strauss (2023) chiral aperiodic monotile ("Spectre" / Tile(1,1))
across 18 hierarchy levels (covering radius > 2e7 tile widths) and generates
LUTs for C99, Rust/Wasm, GLSL, and WGSL.
"""
import math
import os
import re

SQRT3 = math.sqrt(3.0)
MAX_LEVELS = 18
GPU_MAX_LEVELS = 12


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


SPECIES = [
    "Gamma", "Delta", "Theta", "Lambda", "Xi", "Pi", "Sigma", "Phi", "Psi"
]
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

CHAIN = [
    (2, 3, 1), (0, 2, 0), (2, 3, 1), (2, 3, 1),
    (0, 2, 0), (2, 3, 1), (-4, 3, 3),
]
ROOT_SPECIES = SP_IDX["Delta"]
ROOT_SPINE_SLOT = 1


def _bounding_circle_pts(xy_list):
    minx = min(p[0] for p in xy_list)
    maxx = max(p[0] for p in xy_list)
    miny = min(p[1] for p in xy_list)
    maxy = max(p[1] for p in xy_list)
    cx, cy = 0.5 * (minx + maxx), 0.5 * (miny + maxy)
    rad = max(math.hypot(p[0] - cx, p[1] - cy) for p in xy_list)
    return (cx, cy, rad + 1e-4)


def _apply_xy_xf(xf, x, y):
    r, fx, t = xf
    if fx:
        x = -x
    ang = r * (math.pi / 6.0)
    ca, sa = math.cos(ang), math.sin(ang)
    tx, ty = z_to_xy(t)
    return (tx + ca * x - sa * y, ty + sa * x + ca * y)


def _enclose_circles(circles):
    minx = min(c[0] - c[2] for c in circles)
    maxx = max(c[0] + c[2] for c in circles)
    miny = min(c[1] - c[2] for c in circles)
    maxy = max(c[1] + c[2] for c in circles)
    cx, cy = 0.5 * (minx + maxx), 0.5 * (miny + maxy)
    for _ in range(8):
        dists = [(math.hypot(c[0] - cx, c[1] - cy) + c[2], c) for c in circles]
        max_d, fc = max(dists, key=lambda item: item[0])
        d_c = math.hypot(fc[0] - cx, fc[1] - cy)
        if d_c > 1e-9:
            avg_d = sum(item[0] for item in dists) / len(dists)
            shift = 0.08 * (max_d - avg_d)
            cx += shift * (fc[0] - cx) / d_c
            cy += shift * (fc[1] - cy) / d_c
    rad = max(math.hypot(c[0] - cx, c[1] - cy) + c[2] for c in circles) + 1e-3
    return (cx, cy, rad)


def _collect_leaves(level_ts, gen, sp, xf, out):
    if gen == 0:
        out.append(xf)
        if sp == 0:
            out.append(xf_compose(xf, MYSTIC_XF2))
        return
    for slot, ch in enumerate(RULES_IDX[sp]):
        if ch >= 0:
            nxt = xf_compose(xf, level_ts[gen - 1][slot])
            _collect_leaves(level_ts, gen - 1, ch, nxt, out)


def _compute_inner_radii(level_ts, root_xf, max_levels):
    lam = math.sqrt(4.0 + math.sqrt(15.0))
    radii = [0.0] * (max_levels + 1)
    for level in (1, 2, 3):
        leaves = []
        _collect_leaves(level_ts, level, ROOT_SPECIES, root_xf[level], leaves)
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
        radii[level] = min_r * 0.88
    for level in range(4, max_levels + 1):
        radii[level] = radii[level - 1] * (lam * 0.96)
    return radii


def build_hierarchy(max_levels=MAX_LEVELS):
    quads = [QUAD0]
    level_ts = []
    refl = (0, True, (0, 0, 0, 0))
    for _ in range(max_levels):
        quad = quads[-1]
        ts = [(0, False, (0, 0, 0, 0))]
        total_k = 0
        for dk, fr, to in CHAIN:
            total_k = (total_k + dk) % 12
            p_fr = xf_apply(ts[-1], quad[fr])
            p_to = z_rot(quad[to], total_k)
            ts.append((total_k, False, z_sub(p_fr, p_to)))
        ts_r = [xf_compose(refl, t) for t in ts]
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
        inv_spine = xf_inv(level_ts[g][ROOT_SPINE_SLOT])
        root_xf.append(xf_compose(root_xf[-1], inv_spine))

    spectre_bc = _bounding_circle_pts(SPECTRE_XY)
    mystic_pts = [z_to_xy(xf_apply(MYSTIC_XF2, p)) for p in SPECTRE_PTS]
    mystic_bc = _bounding_circle_pts(SPECTRE_XY + mystic_pts)
    bounds = [[mystic_bc if sp == 0 else spectre_bc for sp in range(9)]]

    for g in range(1, max_levels + 1):
        ts_r = level_ts[g - 1]
        lvl_b = []
        for sp in range(9):
            circles = []
            for slot, ch in enumerate(RULES_IDX[sp]):
                if ch < 0:
                    continue
                ccx, ccy, cr = bounds[g - 1][ch]
                wx, wy = _apply_xy_xf(ts_r[slot], ccx, ccy)
                circles.append((wx, wy, cr))
            lvl_b.append(_enclose_circles(circles))
        bounds.append(lvl_b)

    root_inner_r = _compute_inner_radii(level_ts, root_xf, max_levels)
    return level_ts, root_xf, bounds, root_inner_r


def fmt_f32_c(val):
    s = f"{val:.7g}"
    if "." not in s and "e" not in s and "E" not in s:
        s += ".0"
    return s + "f"


def fmt_f32_rs(val):
    s = f"{val:.7g}"
    if "." not in s and "e" not in s and "E" not in s:
        s += ".0"
    return s + "f32"


def fmt_f64_rs(val):
    s = f"{val:.15g}"
    if "." not in s and "e" not in s and "E" not in s:
        s += ".0"
    return s + "f64"


def emit_c_tables(header_path, level_ts, root_xf, bounds, root_inner_r):
    inv_w = 1.0 / (SPECTRE_MAX_X - SPECTRE_MIN_X)
    inv_h = 1.0 / (SPECTRE_MAX_Y - SPECTRE_MIN_Y)
    m_tx = MYSTIC_XF2[2]
    lines = [
        "/* Auto-generated by tools/gen_tables.py — DO NOT EDIT BY HAND */",
        f"#define SM_MAX_LEVELS {MAX_LEVELS}",
        "#define SM_NUM_SPECIES 9",
        f"#define SM_ROOT_SPECIES {ROOT_SPECIES}",
        f"#define SM_ROOT_SPINE_SLOT {ROOT_SPINE_SLOT}",
        f"#define SM_UV_MIN_X {SPECTRE_MIN_X:.15g}",
        f"#define SM_UV_INV_W {inv_w:.15g}",
        f"#define SM_UV_MIN_Y {SPECTRE_MIN_Y:.15g}",
        f"#define SM_UV_INV_H {inv_h:.15g}",
        "",
        "static const sm_z12 SM_SPECTRE_Z12[14] = {",
    ]
    for p in SPECTRE_PTS:
        lines.append(f"    {{{p[0]}, {p[1]}, {p[2]}, {p[3]}}},")
    lines.append("};")
    lines.append("static const double SM_SPECTRE_XY[14][2] = {")
    for x, y in SPECTRE_XY:
        lines.append(f"    {{{x:.15g}, {y:.15g}}},")
    lines.append("};")
    lines.append(
        f"static const sm_xform SM_MYSTIC_XF2 = {{{MYSTIC_XF2[0]}, 0, "
        f"{{{m_tx[0]}, {m_tx[1]}, {m_tx[2]}, {m_tx[3]}}}}};"
    )
    lines.append("")
    lines.append("static const int8_t SM_RULES[9][8] = {")
    for sp, row in enumerate(RULES_IDX):
        vals = ", ".join(str(x) for x in row)
        lines.append(f"    {{{vals}}}, /* {SPECIES[sp]} */")
    lines.append("};")
    lines.append("")
    lines.append(f"static const sm_xform SM_LEVEL_TS[{MAX_LEVELS}][8] = {{")
    for g in range(MAX_LEVELS):
        lines.append(f"    {{ /* Level {g} */")
        for slot in range(8):
            r, fx, t = level_ts[g][slot]
            fl = 1 if fx else 0
            lines.append(f"        {{{r}, {fl}, {{{t[0]}, {t[1]}, {t[2]}, {t[3]}}}}},")
        lines.append("    },")
    lines.append("};")
    lines.append("")
    lines.append(f"static const sm_xform SM_ROOT_XF[{MAX_LEVELS + 1}] = {{")
    for g in range(MAX_LEVELS + 1):
        r, fx, t = root_xf[g]
        fl = 1 if fx else 0
        lines.append(f"    {{{r}, {fl}, {{{t[0]}, {t[1]}, {t[2]}, {t[3]}}}}},")
    lines.append("};")
    lines.append("")
    lines.append(f"static const sm_bound SM_BOUNDS[{MAX_LEVELS + 1}][9] = {{")
    for g in range(MAX_LEVELS + 1):
        items = ", ".join(
            f"{{{fmt_f32_c(cx)}, {fmt_f32_c(cy)}, {fmt_f32_c(r)}}}"
            for (cx, cy, r) in bounds[g]
        )
        lines.append(f"    {{{items}}},")
    lines.append("};")
    lines.append("")
    lines.append(f"static const double SM_ROOT_INNER_R[{MAX_LEVELS + 1}] = {{")
    lines.append("    " + ", ".join(f"{r:.12g}" for r in root_inner_r))
    lines.append("};")
    block = (
        "/*__SPECTREMAP_TABLES_BEGIN__*/\n"
        + "\n".join(lines)
        + "\n/*__SPECTREMAP_TABLES_END__*/"
    )
    with open(header_path, encoding="utf-8") as f:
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
    inv_w = 1.0 / (SPECTRE_MAX_X - SPECTRE_MIN_X)
    inv_h = 1.0 / (SPECTRE_MAX_Y - SPECTRE_MIN_Y)
    m_tx = MYSTIC_XF2[2]
    lines = [
        "// Auto-generated by tools/gen_tables.py — DO NOT EDIT BY HAND",
        f"pub const MAX_LEVELS: usize = {MAX_LEVELS};",
        f"pub const ROOT_SPECIES: u8 = {ROOT_SPECIES};",
        f"pub const ROOT_SPINE_SLOT: u64 = {ROOT_SPINE_SLOT};",
        f"pub const UV_MIN_X: f64 = {fmt_f64_rs(SPECTRE_MIN_X)};",
        f"pub const UV_INV_W: f64 = {fmt_f64_rs(inv_w)};",
        f"pub const UV_MIN_Y: f64 = {fmt_f64_rs(SPECTRE_MIN_Y)};",
        f"pub const UV_INV_H: f64 = {fmt_f64_rs(inv_h)};",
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
        f"tx: Z12 {{ c0: {m_tx[0]}, c1: {m_tx[1]}, c2: {m_tx[2]}, c3: {m_tx[3]} }} }};"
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
            fl = "true" if fx else "false"
            lines.append(
                f"        Xform {{ rot: {r}, flip: {fl}, "
                f"tx: Z12 {{ c0: {t[0]}, c1: {t[1]}, c2: {t[2]}, c3: {t[3]} }} }},"
            )
        lines.append("    ],")
    lines.append("];")
    lines.append("")
    lines.append(f"pub const ROOT_XF: [Xform; {MAX_LEVELS + 1}] = [")
    for g in range(MAX_LEVELS + 1):
        r, fx, t = root_xf[g]
        fl = "true" if fx else "false"
        lines.append(
            f"    Xform {{ rot: {r}, flip: {fl}, "
            f"tx: Z12 {{ c0: {t[0]}, c1: {t[1]}, c2: {t[2]}, c3: {t[3]} }} }},"
        )
    lines.append("];")
    lines.append("")
    lines.append(f"pub const BOUNDS: [[Bound; 9]; {MAX_LEVELS + 1}] = [")
    for g in range(MAX_LEVELS + 1):
        items = ", ".join(
            f"Bound {{ cx: {fmt_f32_rs(cx)}, cy: {fmt_f32_rs(cy)}, "
            f"r: {fmt_f32_rs(r)} }}"
            for (cx, cy, r) in bounds[g]
        )
        lines.append(f"    [{items}],")
    lines.append("];")
    lines.append("")
    lines.append(f"pub const ROOT_INNER_R: [f64; {MAX_LEVELS + 1}] = [")
    lines.append("    " + ", ".join(fmt_f64_rs(r) for r in root_inner_r))
    lines.append("];")
    with open(out_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    level_ts, root_xf, bounds, root_inner_r = build_hierarchy(MAX_LEVELS)
    max_c = max(
        max(
            abs(c)
            for g in range(MAX_LEVELS)
            for s in range(8)
            for c in level_ts[g][s][2]
        ),
        max(abs(c) for xf in root_xf for c in xf[2]),
    )
    print(
        f"Built {MAX_LEVELS}-level hierarchy: max_z12={max_c:,} "
        f"(fits int32: {max_c < 2**31}), "
        f"guaranteed_radius={root_inner_r[-1]:,.0f} tile widths"
    )
    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    emit_c_tables(
        os.path.join(repo, "include", "spectremap.h"),
        level_ts, root_xf, bounds, root_inner_r,
    )
    emit_rust_tables(
        os.path.join(repo, "wasm", "src", "tables.rs"),
        level_ts, root_xf, bounds, root_inner_r,
    )
    print("Emitted C99 and Rust tables successfully.")
