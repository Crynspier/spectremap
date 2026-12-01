#![no_std]

mod tables;
use tables::*;

#[cfg(target_arch = "wasm32")]
#[panic_handler]
fn panic(_info: &core::panic::PanicInfo) -> ! {
    loop {}
}

const HALF_SQRT3: f64 = 0.8660254037844386;
const ROT_COS: [f64; 12] = [
     1.0,                 0.8660254037844386,  0.5,
     0.0,                -0.5,                -0.8660254037844386,
    -1.0,                -0.8660254037844386, -0.5,
     0.0,                 0.5,                 0.8660254037844386,
];
const ROT_SIN: [f64; 12] = [
     0.0,                 0.5,                 0.8660254037844386,
     1.0,                 0.8660254037844386,  0.5,
     0.0,                -0.5,                -0.8660254037844386,
    -1.0,                -0.8660254037844386, -0.5,
];

#[inline]
fn sqrt_f64(x: f64) -> f64 {
    if x <= 0.0 { return 0.0; }
    // Newton-Raphson with IEEE-754 initial guess (no_std, exact to 53 bits in 5 steps)
    let bits = x.to_bits();
    let mut y = f64::from_bits((bits >> 1) + 0x1ff8_0000_0000_0000);
    y = 0.5 * (y + x / y);
    y = 0.5 * (y + x / y);
    y = 0.5 * (y + x / y);
    y = 0.5 * (y + x / y);
    0.5 * (y + x / y)
}

#[inline]
fn z_add(a: Z12, b: Z12) -> Z12 {
    Z12 { c0: a.c0 + b.c0, c1: a.c1 + b.c1, c2: a.c2 + b.c2, c3: a.c3 + b.c3 }
}

#[inline]
fn z_refl_x(a: Z12) -> Z12 {
    Z12 { c0: -(a.c0 + a.c2), c1: -a.c1, c2: a.c2, c3: a.c1 + a.c3 }
}

#[inline]
fn z_rot(mut a: Z12, k: u8) -> Z12 {
    let kk = k % 12;
    let mut i = 0;
    while i < kk {
        a = Z12 { c0: -a.c3, c1: a.c0, c2: a.c1 + a.c3, c3: a.c2 };
        i += 1;
    }
    a
}

#[inline]
fn z_to_xy(p: Z12) -> (f64, f64) {
    (
        (p.c0 as f64) + HALF_SQRT3 * (p.c1 as f64) + 0.5 * (p.c2 as f64),
        0.5 * (p.c1 as f64) + HALF_SQRT3 * (p.c2 as f64) + (p.c3 as f64),
    )
}

#[inline]
fn xf_compose(outer: Xform, inner: Xform) -> Xform {
    let q = if outer.flip { z_refl_x(inner.tx) } else { inner.tx };
    let tx = z_add(outer.tx, z_rot(q, outer.rot));
    if outer.flip {
        Xform { rot: (outer.rot + 12 - inner.rot) % 12, flip: !inner.flip, tx }
    } else {
        Xform { rot: (outer.rot + inner.rot) % 12, flip: inner.flip, tx }
    }
}

#[inline]
fn xf_inv_apply(xf: Xform, wx: f64, wy: f64) -> (f64, f64) {
    let (tx, ty) = z_to_xy(xf.tx);
    let dx = wx - tx;
    let dy = wy - ty;
    let ir = ((12 - xf.rot) % 12) as usize;
    let ca = ROT_COS[ir];
    let sa = ROT_SIN[ir];
    let rx = ca * dx - sa * dy;
    let ry = sa * dx + ca * dy;
    (if xf.flip { -rx } else { rx }, ry)
}

fn point_in_spectre(px: f64, py: f64) -> (bool, f64) {
    let mut inside = false;
    let mut min_d2 = 1e30_f64;
    let mut i = 0;
    while i < 14 {
        let j = if i + 1 == 14 { 0 } else { i + 1 };
        let ax = SPECTRE_XY[i][0];
        let ay = SPECTRE_XY[i][1];
        let bx = SPECTRE_XY[j][0];
        let by = SPECTRE_XY[j][1];
        if ((ay > py) != (by > py)) && (px < (bx - ax) * (py - ay) / (by - ay) + ax) {
            inside = !inside;
        }
        let abx = bx - ax;
        let aby = by - ay;
        let t = (((px - ax) * abx + (py - ay) * aby) / (abx * abx + aby * aby)).clamp(0.0, 1.0);
        let dx = px - (ax + t * abx);
        let dy = py - (ay + t * aby);
        let d2 = dx * dx + dy * dy;
        if d2 < min_d2 { min_d2 = d2; }
        i += 1;
    }
    let d = sqrt_f64(min_d2);
    (inside, if inside { d } else { -d })
}

#[no_mangle]
pub extern "C" fn sm_hash64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e3779b97f4a7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

#[derive(Clone, Copy)]
struct DfsNode {
    xf: Xform,
    pid: u64,
    lvl: u8,
    species: u8,
}

#[derive(Clone, Copy)]
struct QueryHit {
    tile_id: u64,
    hash: u64,
    rot: u8,
    species: u8,
    depth: u8,
    mystic_sub: u8,
    lx: f64,
    ly: f64,
    u: f64,
    v: f64,
    edge_dist: f64,
    ox: f64,
    oy: f64,
}

fn query_internal(x: f64, y: f64) -> Option<QueryHit> {
    let dist = sqrt_f64(x * x + y * y);
    let mut l = 1usize;
    while l < MAX_LEVELS && dist >= ROOT_INNER_R[l] {
        l += 1;
    }

    let empty = DfsNode {
        xf: Xform { rot: 0, flip: false, tx: Z12 { c0: 0, c1: 0, c2: 0, c3: 0 } },
        pid: 0,
        lvl: 0,
        species: 0,
    };
    let mut stack = [empty; 96];
    let mut top = 1usize;
    stack[0] = DfsNode { xf: ROOT_XF[l], pid: 0, lvl: l as u8, species: ROOT_SPECIES };

    while top > 0 {
        top -= 1;
        let cur = stack[top];
        if cur.lvl == 0 {
            let (lx, ly) = xf_inv_apply(cur.xf, x, y);
            let (hit, ed) = point_in_spectre(lx, ly);
            if hit {
                let tid = cur.pid << 1;
                let (ox, oy) = z_to_xy(cur.xf.tx);
                return Some(QueryHit {
                    tile_id: tid,
                    hash: sm_hash64(tid),
                    rot: cur.xf.rot,
                    species: cur.species,
                    depth: l as u8,
                    mystic_sub: 0,
                    lx, ly,
                    u: (lx - UV_MIN_X) * UV_INV_W,
                    v: (ly - UV_MIN_Y) * UV_INV_H,
                    edge_dist: ed,
                    ox, oy,
                });
            }
            if cur.species == 0 {
                let xf2 = xf_compose(cur.xf, MYSTIC_XF2);
                let (lx2, ly2) = xf_inv_apply(xf2, x, y);
                let (hit2, ed2) = point_in_spectre(lx2, ly2);
                if hit2 {
                    let tid = (cur.pid << 1) | 1;
                    let (ox, oy) = z_to_xy(xf2.tx);
                    return Some(QueryHit {
                        tile_id: tid,
                        hash: sm_hash64(tid),
                        rot: xf2.rot,
                        species: 0,
                        depth: l as u8,
                        mystic_sub: 1,
                        lx: lx2, ly: ly2,
                        u: (lx2 - UV_MIN_X) * UV_INV_W,
                        v: (ly2 - UV_MIN_Y) * UV_INV_H,
                        edge_dist: ed2,
                        ox, oy,
                    });
                }
            }
            continue;
        }

        let clvl = (cur.lvl - 1) as usize;
        let mut slot = 8usize;
        while slot > 0 {
            slot -= 1;
            let ch = RULES[cur.species as usize][slot];
            if ch < 0 { continue; }
            let cxf = xf_compose(cur.xf, LEVEL_TS[clvl][slot]);
            let (lx, ly) = xf_inv_apply(cxf, x, y);
            let b = BOUNDS[clvl][ch as usize];
            let dx = lx - (b.cx as f64);
            let dy = ly - (b.cy as f64);
            let r = b.r as f64;
            if dx * dx + dy * dy <= r * r && top < 96 {
                stack[top] = DfsNode {
                    xf: cxf,
                    pid: cur.pid | (((slot as u64) ^ ROOT_SPINE_SLOT) << (3 * clvl)),
                    lvl: clvl as u8,
                    species: ch as u8,
                };
                top += 1;
            }
        }
    }
    None
}

// Static scratch buffer (0 heap allocations!) for clean JS/Wasm interop:
// Query output: 16 f64 values + 28 f64 polygon coords + up to 14 neighbor polygons
static mut QUERY_OUT: [f64; 16] = [0.0; 16];
static mut POLY_OUT: [f64; 28] = [0.0; 28];
static mut NEIGHBOR_POLYS: [f64; 14 * 28] = [0.0; 14 * 28];
static mut NEIGHBOR_IDS: [u64; 14] = [0; 14];

#[no_mangle]
pub extern "C" fn sm_query_out_ptr() -> *const f64 {
    core::ptr::addr_of!(QUERY_OUT) as *const f64
}

#[no_mangle]
pub extern "C" fn sm_poly_out_ptr() -> *const f64 {
    core::ptr::addr_of!(POLY_OUT) as *const f64
}

#[no_mangle]
pub extern "C" fn sm_neighbor_polys_ptr() -> *const f64 {
    core::ptr::addr_of!(NEIGHBOR_POLYS) as *const f64
}

fn write_poly_ptr(ox: f64, oy: f64, rot: u8, dst: *mut f64) {
    let r = (rot % 12) as usize;
    let ca = ROT_COS[r];
    let sa = ROT_SIN[r];
    let mut i = 0;
    while i < 14 {
        let lx = SPECTRE_XY[i][0];
        let ly = SPECTRE_XY[i][1];
        unsafe {
            *dst.add(i * 2) = ox + ca * lx - sa * ly;
            *dst.add(i * 2 + 1) = oy + sa * lx + ca * ly;
        }
        i += 1;
    }
}

/// Stateless query. Writes 16 f64 fields into QUERY_OUT and 14 (x,y) vertices into POLY_OUT.
/// Layout of QUERY_OUT:
/// [0] id_lo (u32 as f64), [1] id_hi (u32 as f64), [2] hash_lo, [3] hash_hi,
/// [4] rot_step, [5] species, [6] depth, [7] mystic_sub,
/// [8] local_x, [9] local_y, [10] u, [11] v, [12] edge_dist, [13] origin_x, [14] origin_y, [15] found
#[no_mangle]
pub extern "C" fn sm_query(x: f64, y: f64) -> i32 {
    unsafe {
        let qptr = core::ptr::addr_of_mut!(QUERY_OUT) as *mut f64;
        if let Some(h) = query_internal(x, y) {
            *qptr.add(0) = (h.tile_id & 0xffff_ffff) as f64;
            *qptr.add(1) = (h.tile_id >> 32) as f64;
            *qptr.add(2) = (h.hash & 0xffff_ffff) as f64;
            *qptr.add(3) = (h.hash >> 32) as f64;
            *qptr.add(4) = h.rot as f64;
            *qptr.add(5) = h.species as f64;
            *qptr.add(6) = h.depth as f64;
            *qptr.add(7) = h.mystic_sub as f64;
            *qptr.add(8) = h.lx;
            *qptr.add(9) = h.ly;
            *qptr.add(10) = h.u;
            *qptr.add(11) = h.v;
            *qptr.add(12) = h.edge_dist;
            *qptr.add(13) = h.ox;
            *qptr.add(14) = h.oy;
            *qptr.add(15) = 1.0;
            write_poly_ptr(h.ox, h.oy, h.rot, core::ptr::addr_of_mut!(POLY_OUT) as *mut f64);
            1
        } else {
            *qptr.add(15) = 0.0;
            0
        }
    }
}

/// Queries tile at (x, y) and computes all unique edge-adjacent neighbor polygons.
/// Returns number of unique neighbors found (stored in NEIGHBOR_POLYS as count * 28 f64s).
#[no_mangle]
pub extern "C" fn sm_query_with_neighbors(x: f64, y: f64) -> i32 {
    if sm_query(x, y) == 0 {
        return 0;
    }
    unsafe {
        let qptr = core::ptr::addr_of!(QUERY_OUT) as *const f64;
        let my_id = (*qptr.add(0) as u64) | ((*qptr.add(1) as u64) << 32);
        let poly = core::ptr::read(core::ptr::addr_of!(POLY_OUT));
        let nb_ids = core::ptr::addr_of_mut!(NEIGHBOR_IDS) as *mut u64;
        let nb_polys = core::ptr::addr_of_mut!(NEIGHBOR_POLYS) as *mut f64;
        let mut count = 0usize;
        let eps = 0.08_f64;
        let mut i = 0usize;
        while i < 14 {
            let j = if i + 1 == 14 { 0 } else { i + 1 };
            let ax = poly[i * 2];
            let ay = poly[i * 2 + 1];
            let bx = poly[j * 2];
            let by = poly[j * 2 + 1];
            let mx = 0.5 * (ax + bx);
            let my = 0.5 * (ay + by);
            let ex = bx - ax;
            let ey = by - ay;
            if let Some(nb) = query_internal(mx + eps * ey, my - eps * ex) {
                if nb.tile_id != my_id {
                    let mut dup = false;
                    let mut k = 0;
                    while k < count {
                        if *nb_ids.add(k) == nb.tile_id { dup = true; break; }
                        k += 1;
                    }
                    if !dup && count < 14 {
                        *nb_ids.add(count) = nb.tile_id;
                        write_poly_ptr(nb.ox, nb.oy, nb.rot, nb_polys.add(count * 28));
                        count += 1;
                    }
                }
            }
            i += 1;
        }
        count as i32
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_c99_reference_sample() {
        let h = query_internal(1.23, -4.56).expect("tile hit");
        assert_eq!(h.tile_id, 0x174);
        assert_eq!(h.rot, 10);
        assert_eq!(h.species, 7);
        assert!(h.edge_dist >= 0.0);
    }

    #[test]
    fn finds_tiles_across_logarithmic_scales() {
        for &(x, y) in &[(0.1, 0.2), (-45.3, 18.7), (12500.0, -8400.0), (1_500_000.0, 750_000.0)] {
            let h = query_internal(x, y).expect("tile hit at scale");
            assert!(h.rot < 12 && h.species < 9);
        }
    }

    #[test]
    fn neighbor_count_within_valid_bounds() {
        let nb = sm_query_with_neighbors(1.23, -4.56);
        assert!((4..=10).contains(&nb), "unexpected neighbor count: {nb}");
    }
}
