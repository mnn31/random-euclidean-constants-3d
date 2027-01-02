// second_space.rs: second program for SPEC_SPACE.md, version 2 (the matching rule in space with columns that share boxes
// in both directions).  Written from the SPEC alone; the first program and the other programs of its folder were not opened.
// The rule inside a column (oldest point first, carry, the look, the moves with four points, the weights, the prices that
// cancel, the one-layer map, the integer potential) is due to Yi Yuan Yang (github.com/Paul4912/space-matching-bound).
//
// What it does: reads a geometry file and checks it with exact integers; builds its own tables of mean distances (upper
// bounds); then either applies the one-layer map of SPEC 4 ONCE to a given table phi and reports the largest and the least
// rise and the bound, or repeats the map to make its own table.  All potentials are integers in units of 2^-24, everything
// is rounded up.  No move is left out and nothing is skipped.
//
// Organisation (other than the SPEC suggests, where there was a choice):
//  - a set of ages is found by a rank formula (no index table, no hashing);
//  - one table of distances for a fine split (first box in 4 x 4 x 2 parts, second in 2 x 2 x 2 parts); c_s, d_st, h_s and c
//    are means of its entries, rounded up;
//  - the distances: for each axis the difference of the two coordinates has a density that is linear on three pieces; each
//    piece is cut into NCH cells and the function is replaced by its chords (an upper bound, the distance is convex in each
//    difference); the sums are taken in floating point with positive terms only and the result is raised by a factor that
//    is larger than the bound for all rounding errors (see dist_entry);
//  - for every set the values of all 64 patterns of bits are worked out together;
//  - two tables only are held (the values after and before the present box).
//
// Build:  rustc -O -C target-cpu=native -C overflow-checks=on second_space.rs
// Use:    second_space GEOM W check PHI [look]      one application of the map to the table in the file PHI
//         second_space GEOM W iter NL NA [OUT]      own table: NL sweeps with the one look only, then NA with all moves
//         second_space GEOM W sweep PHI OUT [look]  one sweep with two tables in memory; the next table goes to OUT
//         second_space GEOM W lift PHI0 W0 OUT      a start table for limit W from a table of the smaller limit W0
//         second_space GEOM W count                 number of sets only
//         second_space GEOM W tabtest               tables against random samples
//         second_space GEOM W onebox PHI B OUT      a test: one step, for box B, with the table PHI as the values after it
// Environment: MY, MX prices in units of 2^-24 (default 1008309, 956301), NCH (default 24), THREADS (default 4), TABFILE,
// PROGRESS (a line for every box), SAVE (file for saved work in check mode; a run that was cut off goes on), SAVE_EVERY.
// Author: Manan Gupta.  Computer-assisted, not peer reviewed.

use std::convert::TryInto;
use std::env;
use std::fs;
use std::io::{Read, Write};
use std::sync::atomic::{AtomicI32, AtomicUsize, Ordering};
use std::time::Instant;

const NPAT: usize = 64;
const CAP: i32 = 1 << 30;
const UNITS: f64 = 16777216.0; // 2^24
const WEIGHTS: [u32; 5] = [4, 5, 6, 7, 8];
const MAXP: usize = 8; // most points at hand (W <= 28: 7 waiting points and the new one)
type Row = [i32; NPAT];

#[derive(Clone, Copy, Debug)]
struct Bx {
    x0: i64,
    y0: i64,
    z0: i64,
    wx: i64,
    wy: i64,
    kind: u8, // 0 own, 1 in-y, 2 out-y, 3 in-x, 4 out-x
    group: usize,
}

struct Geo {
    nb: usize,
    dz: i64,
    unit: i64,
    a: usize,
    bx: Vec<Bx>,
    px: i64,
    py: i64,
    ngy: usize,
    ngx: usize,
}

fn read_geo(path: &str) -> Geo {
    let txt = fs::read_to_string(path).expect("geometry file");
    let mut it = txt.split_whitespace().map(|x| x.parse::<i64>().expect("whole number"));
    let nb = it.next().unwrap() as usize;
    let dz = it.next().unwrap();
    let unit = it.next().unwrap();
    let a = it.next().unwrap() as usize;
    let mut bx = Vec::new();
    for _ in 0..nb {
        let v: Vec<i64> = (0..7).map(|_| it.next().expect("box line")).collect();
        bx.push(Bx { x0: v[0], y0: v[1], z0: v[2], wx: v[3], wy: v[4], kind: v[5] as u8, group: v[6] as usize });
    }
    assert!(it.next().is_none(), "more numbers than boxes");
    assert!(a == 5 && nb * a <= 127 && dz > 0 && unit > 0);
    // groups: 1, 2, ... in the order of the scan for each kind, 0 for own boxes; every group is one box here
    let mut cnt = [0usize; 5];
    for b in &bx {
        assert!(b.wx > 0 && b.wy > 0 && b.kind <= 4);
        if b.kind == 0 {
            assert!(b.group == 0);
        } else {
            cnt[b.kind as usize] += 1;
            assert!(b.group == cnt[b.kind as usize], "groups must be numbered in the order of the scan, one box each");
        }
    }
    assert!(cnt[1] == cnt[2] && cnt[3] == cnt[4] && cnt[1] >= 1 && cnt[3] >= 1);
    // (G1): the in-boxes moved by one vector are the out-boxes with the same group numbers
    let find = |kind: u8, g: usize| -> Bx { *bx.iter().find(|b| b.kind == kind && b.group == g).unwrap() };
    let shift = |kin: u8, kout: u8, n: usize| -> (i64, i64, i64) {
        let s0 = (find(kout, 1).x0 - find(kin, 1).x0, find(kout, 1).y0 - find(kin, 1).y0, find(kout, 1).z0 - find(kin, 1).z0);
        for g in 1..=n {
            let (i, o) = (find(kin, g), find(kout, g));
            assert!((o.x0 - i.x0, o.y0 - i.y0, o.z0 - i.z0) == s0 && o.wx == i.wx && o.wy == i.wy, "shift of a stream");
        }
        s0
    };
    let sy = shift(1, 2, cnt[1]);
    let sx = shift(3, 4, cnt[3]);
    assert!(sy.0 == 0 && sy.1 > 0 && sx.1 == 0 && sx.0 > 0);
    let (px, py) = (sx.0, sy.1);
    // (G2): the boxes that are not in-boxes have the area of a cell and do not overlap under the lattice; then they tile
    let rest: Vec<Bx> = bx.iter().filter(|b| b.kind == 0 || b.kind == 2 || b.kind == 4).cloned().collect();
    let area: i64 = rest.iter().map(|b| b.wx * b.wy).sum();
    assert!(area == px * py, "area of a cell");
    for (i, p) in rest.iter().enumerate() {
        for (j, q) in rest.iter().enumerate() {
            for kx in -4i64..=4 {
                for ky in -4i64..=4 {
                    if i == j && kx == 0 && ky == 0 {
                        continue;
                    }
                    let (qx, qy) = (q.x0 + kx * px, q.y0 + ky * py);
                    let ox = (p.x0 + p.wx).min(qx + q.wx) - p.x0.max(qx);
                    let oy = (p.y0 + p.wy).min(qy + q.wy) - p.y0.max(qy);
                    assert!(!(ox > 0 && oy > 0), "two boxes overlap under the lattice");
                }
            }
        }
    }
    for b in &bx {
        assert!(b.x0 >= -px && b.x0 + b.wx <= 3 * px && b.y0 >= -py && b.y0 + b.wy <= 3 * py, "box far from the cell");
    }
    println!(
        "geometry checked with whole numbers: {} boxes, cell {} x {}, dz {}, unit {}; y stream shift ({}, z {}), {} groups; x stream shift ({}, z {}), {} groups; area and overlaps right",
        nb, px, py, dz, unit, sy.1, sy.2, cnt[1], sx.0, sx.2, cnt[3]
    );
    Geo { nb, dz, unit, a, bx, px, py, ngy: cnt[1], ngx: cnt[3] }
}

// ---------------------------------------------------------------------------------------------------------------------
// Tables of distances
// ---------------------------------------------------------------------------------------------------------------------

/// One axis: the first coordinate is uniform on [p0, p0 + a], the second on [q0, q0 + b] (whole numbers).  The difference
/// second - first has a density that rises linearly on [l, l + m], is constant on [l + m, l + mm] and falls on
/// [l + mm, l + mm + m] (m = min(a, b), mm = max(a, b), l = q0 - p0 - a).  Each piece is cut into n equal cells; on a cell
/// the density is linear, so the integral of the chord of a function against it is
/// (cell length) [ (2 r0 + r1) f(left) + (r0 + 2 r1) f(right) ] / 6.  Returned: the points times n (whole numbers, as
/// f64), and their weights times 6 n^2 a b (whole numbers, as f64).  The weights add up to 6 n^2 a b exactly.
fn axis(p0: i64, a: i64, q0: i64, b: i64, n: i64) -> (Vec<f64>, Vec<f64>, f64) {
    let (m, mm) = (a.min(b), a.max(b));
    let l = q0 - p0 - a;
    let mut pts: Vec<i64> = Vec::new();
    let mut w: Vec<i64> = Vec::new();
    pts.push(n * l);
    w.push(0);
    for j in 0..n {
        // rising cell j
        let last = w.len() - 1;
        w[last] += m * m * (3 * j + 1);
        pts.push(n * l + (j + 1) * m);
        w.push(m * m * (3 * j + 2));
    }
    if mm > m {
        for j in 0..n {
            let last = w.len() - 1;
            w[last] += 3 * n * (mm - m) * m;
            pts.push(n * (l + m) + (j + 1) * (mm - m));
            w.push(3 * n * (mm - m) * m);
        }
    }
    for j in 0..n {
        // falling cell j, the mirror image of the rising cell n - 1 - j
        let jj = n - 1 - j;
        let last = w.len() - 1;
        w[last] += m * m * (3 * jj + 2);
        pts.push(n * (l + mm) + (j + 1) * m);
        w.push(m * m * (3 * jj + 1));
    }
    let den = 6 * n * n * a * b;
    assert!(w.iter().sum::<i64>() == den, "weights of an axis");
    assert!(*pts.last().unwrap() == n * (q0 + b - p0) && pts.windows(2).all(|x| x[0] < x[1]));
    assert!(w.iter().all(|&x| x >= 0 && x < (1i64 << 52)) && pts.iter().all(|&x| x.abs() < (1i64 << 25)));
    (pts.iter().map(|&x| (x * x) as f64).collect(), w.iter().map(|&x| x as f64).collect(), den as f64)
}

/// Upper bound, in units of 2^-24, of the mean distance of two independent uniform points, from three axes.
/// The squares of the points are whole numbers below 2^50 each, so their sum is exact in f64.  The square root is rounded
/// to nearest (relative error at most 2^-53); all terms are positive; the sum of N terms, each a product of two numbers,
/// has a relative error of at most (N + 3) 2^-53 whatever the order of the additions; four more operations follow.  With
/// N < 4 * 10^6 this is below 5 * 10^-10, and the result is multiplied by 1 + 2 * 10^-9 before it is rounded up.
fn dist_entry(x: &(Vec<f64>, Vec<f64>, f64), y: &(Vec<f64>, Vec<f64>, f64), z: &(Vec<f64>, Vec<f64>, f64), scale: f64) -> i32 {
    let nz = z.0.len();
    assert!((x.0.len() * y.0.len() * nz) < 4_000_000);
    let mut total = 0.0f64;
    for i in 0..x.0.len() {
        let mut sy = 0.0f64;
        for j in 0..y.0.len() {
            let base = x.0[i] + y.0[j];
            let mut acc = [0.0f64; 8];
            let mut k = 0;
            while k + 8 <= nz {
                for l in 0..8 {
                    acc[l] += z.1[k + l] * (base + z.0[k + l]).sqrt();
                }
                k += 8;
            }
            let mut s = 0.0;
            while k < nz {
                s += z.1[k] * (base + z.0[k]).sqrt();
                k += 1;
            }
            for l in 0..8 {
                s += acc[l];
            }
            sy += y.1[j] * s;
        }
        total += x.1[i] * sy;
    }
    // total / (den_x den_y den_z) is the mean of n F unit times the distance
    let v = total / x.2 / y.2 / z.2 / scale * UNITS * (1.0 + 2e-9);
    assert!(v > 0.0 && v < 1.0e9);
    v.ceil() as i32
}

struct Tab {
    nb: usize,
    na: usize, // 2 A + 1
    cs: Vec<i32>,   // [pair][32]  c_s(P,Q)
    d8: Vec<i32>,   // [pair][8][8] d_st(P,Q)
    h: Vec<i32>,    // [pair][8]   h_s(P,Q)
    cc: Vec<i32>,   // [pair]      c(P,Q)
    fine: Vec<i32>, // [pair][32][8]
}

impl Tab {
    /// index of the pair: first box at file position pp, kp layers back; second at pq, kq layers back
    #[inline]
    fn pair(&self, pp: usize, kp: usize, pq: usize, kq: usize) -> usize {
        (pp * self.nb + pq) * self.na + (kp + (self.na - 1) / 2 - kq)
    }
}

fn ceil_div(x: i64, d: i64) -> i64 {
    assert!(x >= 0 && d > 0);
    (x + d - 1) / d
}

fn build_tab(g: &Geo, nch: i64, threads: usize) -> Tab {
    let nb = g.nb;
    let a = g.a as i64;
    let na = (2 * a + 1) as usize;
    let npair = nb * nb * na;
    let mut fine = vec![0i32; npair * 256];
    let next = AtomicUsize::new(0);
    let scale = (nch * 4 * g.unit) as f64; // the points are in units of 1/(4 unit), times nch
    {
        let chunks: Vec<std::sync::Mutex<&mut [i32]>> = fine.chunks_mut(na * 256).map(std::sync::Mutex::new).collect();
        std::thread::scope(|sc| {
            for _ in 0..threads {
                sc.spawn(|| loop {
                    let w = next.fetch_add(1, Ordering::Relaxed);
                    if w >= nb * nb {
                        break;
                    }
                    let (p, q) = (g.bx[w / nb], g.bx[w % nb]);
                    let mut out = chunks[w].lock().unwrap();
                    // x and y: the first box in quarters, the second in halves (units of 1/(4 unit))
                    let ax: Vec<Vec<_>> = (0..4).map(|i| (0..2).map(|j| axis(4 * p.x0 + i * p.wx, p.wx, 4 * q.x0 + j * 2 * q.wx, 2 * q.wx, nch)).collect()).collect();
                    let ay: Vec<Vec<_>> = (0..4).map(|i| (0..2).map(|j| axis(4 * p.y0 + i * p.wy, p.wy, 4 * q.y0 + j * 2 * q.wy, 2 * q.wy, nch)).collect()).collect();
                    for d in 0..na {
                        // the first box is kp layers back, the second kq, d = kp - kq + A: z of the second minus z of the first
                        // is (z0_q - z0_p) + (kp - kq) dz
                        let del = d as i64 - a;
                        let az: Vec<Vec<_>> = (0..2).map(|i| (0..2).map(|j| axis(4 * p.z0 + i * 2 * g.dz, 2 * g.dz, 4 * (q.z0 + del * g.dz) + j * 2 * g.dz, 2 * g.dz, nch)).collect()).collect();
                        for s in 0..32usize {
                            let (sa, sb, sc2) = (s >> 3, (s >> 1) & 3, s & 1);
                            for t in 0..8usize {
                                let (ta, tb, tc) = (t >> 2, (t >> 1) & 1, t & 1);
                                out[d * 256 + s * 8 + t] = dist_entry(&ax[sa][ta], &ay[sb][tb], &az[sc2][tc], scale);
                            }
                        }
                    }
                });
            }
        });
    }
    let mut t = Tab { nb, na, cs: vec![0; npair * 32], d8: vec![0; npair * 64], h: vec![0; npair * 8], cc: vec![0; npair], fine };
    derive(&mut t);
    t
}

/// c_s, d_st, h_s and c from the fine table, every mean rounded up
fn derive(t: &mut Tab) {
    let npair = t.cc.len();
    for pr in 0..npair {
        let f = &t.fine[pr * 256..pr * 256 + 256];
        let mut sum_c = 0i64;
        for s in 0..32 {
            let v = ceil_div((0..8).map(|u| f[s * 8 + u] as i64).sum(), 8);
            t.cs[pr * 32 + s] = v as i32;
            sum_c += v;
        }
        t.cc[pr] = ceil_div(sum_c, 32) as i32;
        for s in 0..8usize {
            // part s = 4 a + 2 b + c of the 2 x 2 x 2 split is the union of four parts (a', b', c) of the 4 x 4 x 2 split
            let (sa, sb, sc) = (s >> 2, (s >> 1) & 1, s & 1);
            let mut sum_h = 0i64;
            for u in 0..8usize {
                let mut sum = 0i64;
                for i in 0..2 {
                    for j in 0..2 {
                        let fs = ((2 * sa + i) * 4 + (2 * sb + j)) * 2 + sc;
                        sum += f[fs * 8 + u] as i64;
                    }
                }
                let v = ceil_div(sum, 4);
                t.d8[pr * 64 + s * 8 + u] = v as i32;
                sum_h += v;
            }
            t.h[pr * 8 + s] = ceil_div(sum_h, 8) as i32;
        }
    }
    assert!(t.fine.iter().chain(&t.cs).chain(&t.d8).chain(&t.h).chain(&t.cc).all(|&x| x > 0 && x < CAP), "table entry out of range");
}

/// bounds for x = (1 - exp(-2 v)) / 2: (lower, upper).  The series of exp(-t), 0 < t < 1, alternates with falling terms;
/// 30 terms leave a rest below 10^-30; the floating sum of these terms has an error below 10^-14.
fn odd_chance(v: f64) -> (f64, f64) {
    let t = 2.0 * v;
    assert!(t > 0.0 && t < 1.0);
    let (mut e, mut term) = (1.0f64, 1.0f64);
    for n in 1..30 {
        term = -term * t / n as f64;
        e += term;
    }
    let x = (1.0 - e) / 2.0;
    (x - 1e-13, x + 1e-13)
}

// ---------------------------------------------------------------------------------------------------------------------
// Sets of ages
// ---------------------------------------------------------------------------------------------------------------------

struct Sets {
    d: usize,       // largest age NB A
    nbx: usize,     // NB
    w: usize,       // weight limit
    cum: Vec<u64>,  // cum[r][g] = sum over g' <= g with weight(g') <= r of N(g', r - weight(g'))
    n: usize,       // number of sets
    list: Vec<[u8; 8]>, // the sets in the order of SPEC 7: ages increasing, then the number of ages in the last byte
}

impl Sets {
    #[inline]
    fn wt(&self, g: usize) -> usize {
        WEIGHTS[(g - 1) / self.nbx] as usize
    }
    /// position of a set (increasing ages, total weight at most W) in the order of SPEC 7
    #[inline]
    fn rank(&self, ages: &[u8]) -> usize {
        let (mut idx, mut prev, mut r) = (0u64, 0usize, self.w);
        for &g in ages {
            let g = g as usize;
            idx += 1 + self.cum[r * (self.d + 1) + g - 1] - self.cum[r * (self.d + 1) + prev];
            r -= self.wt(g);
            prev = g;
        }
        idx as usize
    }
    fn new(nbx: usize, a: usize, w: usize, store: bool) -> Sets {
        let d = nbx * a;
        assert!(w >= 8 && w / 4 < MAXP && d <= 127, "weight limit out of range");
        let mut s = Sets { d, nbx, w, cum: vec![0; (w + 1) * (d + 1)], n: 0, list: Vec::new() };
        // cnt[g][r] = number of sets (the empty one too) with all ages above g and weight at most r
        let mut cnt = vec![0u64; (d + 2) * (w + 1)];
        for g in (0..=d).rev() {
            for r in 0..=w {
                let mut c = 1u64;
                for g2 in g + 1..=d {
                    if s.wt(g2) <= r {
                        c += cnt[g2 * (w + 1) + r - s.wt(g2)];
                    }
                }
                cnt[g * (w + 1) + r] = c;
            }
        }
        for r in 0..=w {
            for g in 1..=d {
                let add = if s.wt(g) <= r { cnt[g * (w + 1) + r - s.wt(g)] } else { 0 };
                s.cum[r * (d + 1) + g] = s.cum[r * (d + 1) + g - 1] + add;
            }
        }
        s.n = cnt[w] as usize; // cnt[0][w]
        if store {
            // the recursion of SPEC 7, and a test of the rank formula on every set
            let mut cur: Vec<u8> = Vec::new();
            let mut listv: Vec<[u8; 8]> = Vec::with_capacity(s.n);
            fn rec(s: &Sets, cur: &mut Vec<u8>, r: usize, out: &mut Vec<[u8; 8]>) {
                let mut e = [0u8; 8];
                e[..cur.len()].copy_from_slice(cur);
                e[7] = cur.len() as u8;
                assert!(s.rank(cur) == out.len(), "rank formula");
                out.push(e);
                let from = cur.last().map(|&x| x as usize + 1).unwrap_or(1);
                for g in from..=s.d {
                    if s.wt(g) > r {
                        break;
                    }
                    cur.push(g as u8);
                    rec(s, cur, r - s.wt(g), out);
                    cur.pop();
                }
            }
            rec(&s, &mut cur, w, &mut listv);
            assert!(listv.len() == s.n, "number of sets");
            s.list = listv;
        }
        s
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// The one-layer map
// ---------------------------------------------------------------------------------------------------------------------

struct Ctx<'a> {
    g: &'a Geo,
    t: &'a Tab,
    s: &'a Sets,
    my: Vec<i32>,  // prices of the groups of the y stream (index group - 1)
    mx: Vec<i32>,
    dzu: i32,      // dz in units, rounded up
    xhi: Vec<i64>, // per box: upper bound of x times 2^32
    omx: Vec<i64>, // per box: upper bound of 1 - x times 2^32
    kq: Vec<i32>,  // per box: c(Q,Q)(v - x)/2 rounded up
    k4: Vec<AtomicI32>, // mean cost of the move with four points, by the four boxes; 0 = not yet worked out
    allmoves: bool,
}

#[derive(Clone, Copy, Default)]
struct Pt {
    pos: usize,  // file position of the accounted box
    k: usize,    // layers back
    aged: u8,    // age after this step
    wa: usize,   // weight after this step
}

struct SharedMut<T>(*mut T);
unsafe impl<T> Sync for SharedMut<T> {}
unsafe impl<T> Send for SharedMut<T> {}

fn binom(n: usize, k: usize) -> usize {
    if k > n {
        return 0;
    }
    let mut r = 1usize;
    for i in 0..k {
        r = r * (n - i) / (i + 1);
    }
    r
}

impl<'a> Ctx<'a> {
    /// mean over the parts (8 each) of the four points of the cheapest of the three ways to pair them; rounded up.
    /// Depends on the four boxes only; kept in a table by the four slots (the layer counted from the oldest of them).
    fn four_cost(&self, p: &[Pt; 4]) -> i32 {
        let kmax = p.iter().map(|x| x.k).max().unwrap();
        let mut id = [0usize; 4];
        for i in 0..4 {
            id[i] = (kmax - p[i].k) * self.g.nb + p[i].pos;
        }
        let mut ord = [0usize, 1, 2, 3];
        ord.sort_by_key(|&i| id[i]);
        let q = [p[ord[0]], p[ord[1]], p[ord[2]], p[ord[3]]];
        let sid = [id[ord[0]], id[ord[1]], id[ord[2]], id[ord[3]]];
        assert!(sid[0] < sid[1] && sid[1] < sid[2] && sid[2] < sid[3]);
        let key = binom(sid[0], 1) + binom(sid[1], 2) + binom(sid[2], 3) + binom(sid[3], 4);
        let got = self.k4[key].load(Ordering::Relaxed);
        if got != 0 {
            return got;
        }
        let t = self.t;
        let d = |i: usize, j: usize| -> &[i32] {
            let pr = t.pair(q[i].pos, q[i].k, q[j].pos, q[j].k);
            &t.d8[pr * 64..pr * 64 + 64]
        };
        let (d01, d23, d02, d13, d03, d12) = (d(0, 1), d(2, 3), d(0, 2), d(1, 3), d(0, 3), d(1, 2));
        let mut sum = 0i64;
        for s0 in 0..8 {
            for s1 in 0..8 {
                for s2 in 0..8 {
                    for s3 in 0..8 {
                        let a = d01[s0 * 8 + s1] + d23[s2 * 8 + s3];
                        let b = d02[s0 * 8 + s2] + d13[s1 * 8 + s3];
                        let c = d03[s0 * 8 + s3] + d12[s1 * 8 + s2];
                        sum += a.min(b).min(c) as i64;
                    }
                }
            }
        }
        let v = ceil_div(sum, 4096) as i32;
        assert!(v > 0);
        self.k4[key].store(v, Ordering::Relaxed);
        v
    }
}

/// the work for one set at one box: the points at hand, and the values "after" for every subset of them
struct Work<'a, 'b> {
    c: &'b Ctx<'a>,
    vn: &'b [i32], // values after this step (all sets, 64 patterns each)
    pts: [Pt; MAXP],
    stamp: [u32; 1 << MAXP],
    gen: u32,
    aft: Vec<Row>, // by the mask of the points that stay
}

/// m = min(m, a + c).  No overflow: every value is at most CAP = 2^30 and every cost is below 2^30 (both are tested where
/// they are made), so the sum is below 2^31.  The additions are written as wrapping ones only so that the compiler can do
/// eight at a time; the same holds for the sums of at most 32 values in 64-bit integers below.
#[inline]
fn vmin_add(m: &mut Row, a: &Row, c: i32) {
    debug_assert!(c >= 0 && c < CAP);
    for i in 0..NPAT {
        let v = a[i].wrapping_add(c);
        if v < m[i] {
            m[i] = v;
        }
    }
}

impl<'a, 'b> Work<'a, 'b> {
    /// after(S) of SPEC 3.5 for the points of the mask: ages up by one; the value of the next step if the set is light
    /// enough, else the cheapest blind match and after' of the rest
    fn after(&mut self, mask: usize) {
        if self.stamp[mask] == self.gen {
            return;
        }
        let s = self.c.s;
        let mut ages = [0u8; MAXP];
        let (mut n, mut w) = (0usize, 0usize);
        let mut idx = [0usize; MAXP];
        for i in 0..MAXP {
            if (mask >> i) & 1 == 1 {
                ages[n] = self.pts[i].aged;
                w += self.pts[i].wa;
                idx[n] = i;
                n += 1;
            }
        }
        if w <= s.w {
            let r = s.rank(&ages[..n]);
            let mut row = [0i32; NPAT];
            row.copy_from_slice(&self.vn[r * NPAT..r * NPAT + NPAT]);
            self.aft[mask] = row;
        } else {
            let mut best = [CAP; NPAT];
            for i in 0..n {
                for j in i + 1..n {
                    let (p, q) = (self.pts[idx[i]], self.pts[idx[j]]);
                    let t = self.c.t;
                    let cost = t.cc[t.pair(p.pos, p.k, q.pos, q.k)].min(t.cc[t.pair(q.pos, q.k, p.pos, p.k)]);
                    let rest = mask & !(1 << idx[i]) & !(1 << idx[j]);
                    self.after(rest);
                    let a = self.aft[rest];
                    vmin_add(&mut best, &a, cost);
                }
            }
            assert!(best.iter().all(|&x| x < CAP), "a minimum ended at the cap");
            self.aft[mask] = best;
        }
        self.stamp[mask] = self.gen;
    }

    /// the smallest of the moves of SPEC 3.4 with the points of the mask
    fn best(&mut self, mask: usize) -> Row {
        let t = self.c.t;
        let mut ix = [0usize; MAXP];
        let mut n = 0;
        for i in 0..MAXP {
            if (mask >> i) & 1 == 1 {
                ix[n] = i;
                n += 1;
            }
        }
        // nothing
        self.after(mask);
        let mut res = self.aft[mask];
        if n < 2 {
            return res;
        }
        // one look
        for a in 0..n {
            let p = self.pts[ix[a]];
            let mut m = [[CAP; NPAT]; 32];
            for b in 0..n {
                if b == a {
                    continue;
                }
                let q = self.pts[ix[b]];
                let rest = mask & !(1 << ix[a]) & !(1 << ix[b]);
                self.after(rest);
                let af = &self.aft[rest];
                let pr = t.pair(p.pos, p.k, q.pos, q.k);
                for s in 0..32 {
                    vmin_add(&mut m[s], af, t.cs[pr * 32 + s]);
                }
            }
            let mut sum = [0i64; NPAT];
            for s in 0..32 {
                for i in 0..NPAT {
                    sum[i] = sum[i].wrapping_add(m[s][i] as i64);
                }
            }
            for i in 0..NPAT {
                let v = (sum[i].wrapping_add(31) >> 5) as i32;
                if v < res[i] {
                    res[i] = v;
                }
            }
        }
        if !self.c.allmoves {
            return res;
        }
        // four
        if n >= 4 {
            for a in 0..n {
                for b in a + 1..n {
                    for c in b + 1..n {
                        for d in c + 1..n {
                            let four = [self.pts[ix[a]], self.pts[ix[b]], self.pts[ix[c]], self.pts[ix[d]]];
                            let cost = self.c.four_cost(&four);
                            let rest = mask & !(1 << ix[a]) & !(1 << ix[b]) & !(1 << ix[c]) & !(1 << ix[d]);
                            self.after(rest);
                            let af = self.aft[rest];
                            vmin_add(&mut res, &af, cost);
                        }
                    }
                }
            }
        }
        // chain
        for a in 0..n {
            let p = self.pts[ix[a]];
            let mut m1 = [[CAP; NPAT]; 8];
            for b in 0..n {
                if b == a {
                    continue;
                }
                let q = self.pts[ix[b]];
                let rest2 = mask & !(1 << ix[a]) & !(1 << ix[b]);
                self.after(rest2);
                let pr = t.pair(p.pos, p.k, q.pos, q.k);
                // the pairs r, w of the other points: the set that is left, and the cost min(h_s(p,r) + h_u(q,w),
                // h_s(p,w) + h_u(q,r)) for the 8 x 8 parts of p and q
                let mut rests = [0usize; 16];
                let mut costs = [[0i32; 64]; 16];
                let mut np = 0;
                for c in 0..n {
                    if c == a || c == b {
                        continue;
                    }
                    for d in c + 1..n {
                        if d == a || d == b {
                            continue;
                        }
                        let rest4 = rest2 & !(1 << ix[c]) & !(1 << ix[d]);
                        self.after(rest4);
                        let (pr_, pw_) = (self.pts[ix[c]], self.pts[ix[d]]);
                        let hp_r = &t.h[t.pair(p.pos, p.k, pr_.pos, pr_.k) * 8..][..8];
                        let hp_w = &t.h[t.pair(p.pos, p.k, pw_.pos, pw_.k) * 8..][..8];
                        let hq_r = &t.h[t.pair(q.pos, q.k, pr_.pos, pr_.k) * 8..][..8];
                        let hq_w = &t.h[t.pair(q.pos, q.k, pw_.pos, pw_.k) * 8..][..8];
                        for s in 0..8 {
                            for u in 0..8 {
                                costs[np][s * 8 + u] = (hp_r[s] + hq_w[u]).min(hp_w[s] + hq_r[u]);
                            }
                        }
                        rests[np] = rest4;
                        np += 1;
                    }
                }
                let aft = &self.aft;
                let af2 = &aft[rest2];
                let dd = &t.d8[pr * 64..pr * 64 + 64];
                for s in 0..8 {
                    let mut acc = [0i64; NPAT];
                    for u in 0..8 {
                        let mut v = [CAP; NPAT];
                        vmin_add(&mut v, af2, dd[s * 8 + u]);
                        for e in 0..np {
                            vmin_add(&mut v, &aft[rests[e]], costs[e][s * 8 + u]);
                        }
                        for i in 0..NPAT {
                            acc[i] = acc[i].wrapping_add(v[i] as i64);
                        }
                    }
                    for i in 0..NPAT {
                        let v = (acc[i].wrapping_add(7) >> 3) as i32;
                        if v < m1[s][i] {
                            m1[s][i] = v;
                        }
                    }
                }
            }
            let mut sum = [0i64; NPAT];
            for s in 0..8 {
                for i in 0..NPAT {
                    sum[i] = sum[i].wrapping_add(m1[s][i] as i64);
                }
            }
            for i in 0..NPAT {
                let v = (sum[i].wrapping_add(7) >> 3) as i32;
                if v < res[i] {
                    res[i] = v;
                }
            }
        }
        res
    }
}

/// slot of a point of age g at the step for box b (SPEC 2)
#[inline]
fn slot(nb: usize, b: usize, g: usize) -> (usize, usize) {
    let pos = (b + nb * 8 - g) % nb;
    let k = if g > b { (g - b + nb - 1) / nb } else { 0 };
    (pos, k)
}

/// the values before box b (vc) from the values after it (vn)
fn step(c: &Ctx, b: usize, vn: &[i32], vc: &mut [i32], threads: usize) {
    let s = c.s;
    let nb = c.g.nb;
    let bx = c.g.bx[b];
    let dmax = s.d;
    let out = SharedMut(vc.as_mut_ptr());
    let outref = &out;
    let n = s.n;
    const CH: usize = 64;
    // first the sets without a point of age D
    let next = AtomicUsize::new(0);
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| {
                let mut wk = Work { c, vn, pts: [Pt::default(); MAXP], stamp: [0; 1 << MAXP], gen: 0, aft: vec![[0i32; NPAT]; 1 << MAXP] };
                loop {
                    let start = next.fetch_add(CH, Ordering::Relaxed);
                    if start >= n {
                        break;
                    }
                    for si in start..(start + CH).min(n) {
                        let e = s.list[si];
                        let m = e[7] as usize;
                        if m > 0 && e[m - 1] as usize == dmax {
                            continue;
                        }
                        // the points at hand: number 0 is the new point of this box, then the waiting points by age
                        wk.gen += 1;
                        wk.pts[0] = Pt { pos: b, k: 0, aged: 1, wa: s.wt(1) };
                        for i in 0..m {
                            let gq = e[i] as usize;
                            let (pos, k) = slot(nb, b, gq);
                            wk.pts[i + 1] = Pt { pos, k, aged: (gq + 1) as u8, wa: s.wt(gq + 1) };
                        }
                        let full = (1usize << (m + 1)) - 1;
                        let even = wk.best(full & !1);
                        // stay = even; open = (1 - x) even + x odd + c(Q,Q)(v - x)/2
                        let mut open = [0i32; NPAT];
                        let odd = wk.best(full);
                        for i in 0..NPAT {
                            let v = c.omx[b] * even[i] as i64 + c.xhi[b] * odd[i] as i64;
                            open[i] = (((v + (1i64 << 32) - 1) >> 32) + c.kq[b] as i64) as i32;
                        }
                        let mut res = [0i32; NPAT];
                        match bx.kind {
                            0 => res = open,
                            2 | 4 => {
                                let price = if bx.kind == 2 { c.my[bx.group - 1] } else { c.mx[bx.group - 1] };
                                for i in 0..NPAT {
                                    res[i] = open[i].min(price + even[i]);
                                }
                            }
                            1 | 3 => {
                                // in-box: Z by the first bit of its stream; then the bits move on and the new bit e is the
                                // worse of the two; (1 - e) times the price of the group that becomes visible
                                let (sh, ng, prices) = if bx.kind == 1 { (0, c.g.ngy, &c.my) } else { (3, c.g.ngx, &c.mx) };
                                let price = prices[(bx.group - 1 + 3) % ng];
                                for p in 0..NPAT {
                                    let bits = (p >> sh) & 7;
                                    let z = if bits & 1 == 1 { &open } else { &even };
                                    let keep = p & !(7 << sh);
                                    let p0 = keep | ((bits >> 1) << sh);
                                    let p1 = keep | (((bits >> 1) | 4) << sh);
                                    res[p] = (z[p0] + price).max(z[p1]);
                                }
                            }
                            _ => unreachable!(),
                        }
                        assert!(res.iter().all(|&x| x >= 0 && x < CAP), "value out of range");
                        unsafe {
                            std::ptr::copy_nonoverlapping(res.as_ptr(), outref.0.add(si * NPAT), NPAT);
                        }
                    }
                }
            });
        }
    });
    // then the sets with a point of age D: carry it, or look at it (SPEC 3.1); they need sets without that point only
    let next = AtomicUsize::new(0);
    let t = c.t;
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| loop {
                let start = next.fetch_add(CH, Ordering::Relaxed);
                if start >= n {
                    break;
                }
                for si in start..(start + CH).min(n) {
                    let e = s.list[si];
                    let m = e[7] as usize;
                    if m == 0 || e[m - 1] as usize != dmax {
                        continue;
                    }
                    let row = |ages: &[u8]| -> Row {
                        let r = s.rank(ages);
                        let mut x = [0i32; NPAT];
                        unsafe {
                            std::ptr::copy_nonoverlapping(outref.0.add(r * NPAT) as *const i32, x.as_mut_ptr(), NPAT);
                        }
                        x
                    };
                    let mut res = [CAP; NPAT];
                    let carried = (dmax - nb) as u8;
                    if !e[..m - 1].contains(&carried) {
                        let mut ages: Vec<u8> = e[..m - 1].to_vec();
                        ages.push(carried);
                        ages.sort();
                        let r = row(&ages);
                        vmin_add(&mut res, &r, c.dzu);
                    }
                    if m >= 2 {
                        let (ppos, pk) = slot(nb, b, dmax);
                        let mut mm = [[CAP; NPAT]; 32];
                        for j in 0..m - 1 {
                            let (qpos, qk) = slot(nb, b, e[j] as usize);
                            let ages: Vec<u8> = (0..m - 1).filter(|&i| i != j).map(|i| e[i]).collect();
                            let r = row(&ages);
                            let pr = t.pair(ppos, pk, qpos, qk);
                            for sp in 0..32 {
                                vmin_add(&mut mm[sp], &r, t.cs[pr * 32 + sp]);
                            }
                        }
                        for i in 0..NPAT {
                            let sum: i64 = (0..32).map(|sp| mm[sp][i] as i64).sum();
                            let v = ((sum + 31) / 32) as i32;
                            if v < res[i] {
                                res[i] = v;
                            }
                        }
                    }
                    assert!(res.iter().all(|&x| x >= 0 && x < CAP), "a minimum ended at the cap");
                    unsafe {
                        std::ptr::copy_nonoverlapping(res.as_ptr(), outref.0.add(si * NPAT), NPAT);
                    }
                }
            });
        }
    });
}

/// one application of the one-layer map: v holds phi at the start and V before box 0 at the end; tmp is the second table
fn layer(c: &Ctx, v: &mut Vec<i32>, tmp: &mut Vec<i32>, threads: usize) {
    layer_from(c, v, tmp, threads, c.g.nb, None);
}

fn as_bytes(v: &[i32]) -> &[u8] {
    // the table as bytes, for reading and writing a file of saved work (same machine, same byte order)
    unsafe { std::slice::from_raw_parts(v.as_ptr() as *const u8, v.len() * 4) }
}

fn as_bytes_mut(v: &mut [i32]) -> &mut [u8] {
    unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr() as *mut u8, v.len() * 4) }
}

/// the boxes first - 1, ..., 0.  With save = (file, tag, every): after every so many boxes the table is written to the
/// file, with the tag of the run and the number of the next box, so that a run that was cut off can go on.
fn layer_from(c: &Ctx, v: &mut Vec<i32>, tmp: &mut Vec<i32>, threads: usize, first: usize, save: Option<(&str, u64, usize)>) {
    let t = Instant::now();
    for b in (0..first).rev() {
        step(c, b, v, tmp, threads);
        std::mem::swap(v, tmp);
        if env::var("PROGRESS").is_ok() {
            println!("  box {:2} done, {} s", b, t.elapsed().as_secs());
        }
        if let Some((file, tag, every)) = save {
            if b > 0 && b % every == 0 {
                let part = format!("{}.part", file);
                let mut o = std::io::BufWriter::with_capacity(1 << 22, fs::File::create(&part).unwrap());
                o.write_all(&tag.to_le_bytes()).unwrap();
                o.write_all(&(b as u64).to_le_bytes()).unwrap();
                o.write_all(as_bytes(v)).unwrap();
                o.flush().unwrap();
                drop(o);
                fs::rename(&part, file).unwrap();
                println!("  saved before box {}: the values before box {} are in {}, {} s", b - 1, b, file, t.elapsed().as_secs());
            }
        }
    }
}

fn bound_string(rise: i64, mtot: i64, g: &Geo) -> String {
    // (R' - M) unit^3 / (2^24 px py dz), rounded up to 10 places, in whole numbers
    let num = (rise - mtot) as i128 * (g.unit as i128).pow(3) * 10_000_000_000i128;
    let den = (1i128 << 24) * g.px as i128 * g.py as i128 * g.dz as i128;
    assert!(num > 0);
    let q = (num + den - 1) / den;
    format!("{}.{:010}", q / 10_000_000_000, q % 10_000_000_000)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 4 {
        eprintln!("use: second_space GEOM W check PHI [look] | iter NL NA [OUT] | count | tabtest");
        std::process::exit(2);
    }
    let t0 = Instant::now();
    let envnum = |name: &str, def: i64| -> i64 { env::var(name).ok().map(|x| x.parse().expect("number")).unwrap_or(def) };
    let threads = envnum("THREADS", 4) as usize;
    let nch = envnum("NCH", 24);
    let (my, mx) = (envnum("MY", 1008309), envnum("MX", 956301));
    let g = read_geo(&args[1]);
    let w: usize = args[2].parse().expect("weight limit");
    let mode = args[3].as_str();
    let sets = Sets::new(g.nb, g.a, w, mode != "count");
    println!("weight limit {}: {} sets of ages, {} states", w, sets.n, sets.n * NPAT);
    if mode == "count" {
        return;
    }
    // tables
    let tab = match env::var("TABFILE") {
        Ok(f) if fs::metadata(&f).is_ok() => {
            let mut bytes = Vec::new();
            fs::File::open(&f).unwrap().read_to_end(&mut bytes).unwrap();
            let npair = g.nb * g.nb * (2 * g.a + 1);
            assert!(bytes.len() == 16 + npair * 256 * 4, "table file of another size");
            let head = i64::from_le_bytes(bytes[0..8].try_into().unwrap());
            let sum = i64::from_le_bytes(bytes[8..16].try_into().unwrap());
            let geosum: i64 = g.bx.iter().enumerate().map(|(i, b)| (i as i64 + 1) * (b.x0 + 3 * b.y0 + 7 * b.z0 + 11 * b.wx + 13 * b.wy)).sum::<i64>() + 1000003 * g.dz + g.unit;
            assert!(head == nch && sum == geosum, "table file for other cells or another geometry");
            let fine: Vec<i32> = bytes[16..].chunks(4).map(|x| i32::from_le_bytes(x.try_into().unwrap())).collect();
            let mut t = Tab { nb: g.nb, na: 2 * g.a + 1, cs: vec![0; npair * 32], d8: vec![0; npair * 64], h: vec![0; npair * 8], cc: vec![0; npair], fine };
            derive(&mut t);
            println!("tables of distances read from {} ({} cells a piece)", f, nch);
            t
        }
        other => {
            let t = build_tab(&g, nch, threads);
            println!("tables of distances: chords, {} cells on each of the three pieces of an axis, {} s", nch, t0.elapsed().as_secs());
            if let Ok(f) = other {
                let geosum: i64 = g.bx.iter().enumerate().map(|(i, b)| (i as i64 + 1) * (b.x0 + 3 * b.y0 + 7 * b.z0 + 11 * b.wx + 13 * b.wy)).sum::<i64>() + 1000003 * g.dz + g.unit;
                let mut o = fs::File::create(&f).unwrap();
                o.write_all(&nch.to_le_bytes()).unwrap();
                o.write_all(&geosum.to_le_bytes()).unwrap();
                let bytes: Vec<u8> = t.fine.iter().flat_map(|x| x.to_le_bytes()).collect();
                o.write_all(&bytes).unwrap();
            }
            t
        }
    };
    if mode == "tabtest" {
        tabtest(&g, &tab);
        return;
    }
    // numbers of the boxes
    let (mut xhi, mut omx, mut kq) = (Vec::new(), Vec::new(), Vec::new());
    for (b, bxb) in g.bx.iter().enumerate() {
        let v = (bxb.wx * bxb.wy * g.dz) as f64 / (g.unit as f64).powi(3);
        let (xl, xh) = odd_chance(v);
        xhi.push((xh * 4294967296.0).ceil() as i64 + 1);
        omx.push(((1.0 - xl) * 4294967296.0).ceil() as i64 + 1);
        let cqq = tab.cc[tab.pair(b, 0, b, 0)] as f64;
        kq.push((cqq * (v - xl) / 2.0 * (1.0 + 1e-12)).ceil() as i32 + 1);
    }
    let dzu = ((g.dz as i128 * (1i128 << 24) + g.unit as i128 - 1) / g.unit as i128) as i32;
    let mtot = g.ngy as i64 * my + g.ngx as i64 * mx;
    println!("prices: y {} for each of {} groups, x {} for each of {} groups, M = {}; dz = {} units; weights {:?}; look 4 x 4 x 2, four and chain 2 x 2 x 2", my, g.ngy, mx, g.ngx, mtot, dzu, WEIGHTS);
    let mut ctx = Ctx {
        g: &g,
        t: &tab,
        s: &sets,
        my: vec![my as i32; g.ngy],
        mx: vec![mx as i32; g.ngx],
        dzu,
        xhi,
        omx,
        kq,
        k4: (0..binom(g.nb * (g.a + 1), 4)).map(|_| AtomicI32::new(0)).collect(),
        allmoves: true,
    };
    let n = sets.n;
    if env::var("CONSTS").is_ok() {
        for b in 0..g.nb {
            println!("CONST {} {} {} {}", b, ctx.xhi[b], ctx.omx[b], ctx.kq[b]);
        }
    }
    if mode == "onebox" {
        // a test only: the table in the file is taken as the values after box B, and the values before it are written
        let b: usize = args[5].parse().unwrap();
        let mut bytes = Vec::new();
        fs::File::open(&args[4]).expect("table").read_to_end(&mut bytes).unwrap();
        assert!(bytes.len() == 16 + n * NPAT * 4);
        let vn: Vec<i32> = bytes[16..].chunks(4).map(|x| i32::from_le_bytes(x.try_into().unwrap())).collect();
        let mut vc = vec![0i32; n * NPAT];
        step(&ctx, b, &vn, &mut vc, threads);
        let mut o = fs::File::create(&args[6]).unwrap();
        o.write_all(&bytes[0..16]).unwrap();
        let out: Vec<u8> = vc.iter().flat_map(|x| x.to_le_bytes()).collect();
        o.write_all(&out).unwrap();
        println!("values before box {} written to {}", b, args[6]);
        return;
    }
    if mode == "lift" {
        // a start table for this weight limit from a table of a smaller limit W0: a set that is too heavy for W0 takes
        // the cheapest blind matches (boxes as before box 0) until it is light enough.  Any table >= 0 is allowed as
        // phi, so nothing has to be proved about this one.
        let w0: usize = args[5].parse().unwrap();
        assert!(w0 < w);
        let s0 = Sets::new(g.nb, g.a, w0, false);
        let mut bytes = Vec::new();
        fs::File::open(&args[4]).expect("table").read_to_end(&mut bytes).unwrap();
        assert!(bytes.len() == 16 + s0.n * NPAT * 4, "the table is not one of the smaller limit");
        let old: Vec<i32> = bytes[16..].chunks(4).map(|x| i32::from_le_bytes(x.try_into().unwrap())).collect();
        drop(bytes);
        fn lift(ages: &[u8], s: &Sets, s0: &Sets, t: &Tab, old: &[i32]) -> Row {
            let wsum: usize = ages.iter().map(|&a| s.wt(a as usize)).sum();
            if wsum <= s0.w {
                let r = s0.rank(ages);
                let mut row = [0i32; NPAT];
                row.copy_from_slice(&old[r * NPAT..r * NPAT + NPAT]);
                return row;
            }
            let mut best = [CAP; NPAT];
            for i in 0..ages.len() {
                for j in i + 1..ages.len() {
                    let (pi, ki) = slot(s.nbx, 0, ages[i] as usize);
                    let (pj, kj) = slot(s.nbx, 0, ages[j] as usize);
                    let cost = t.cc[t.pair(pi, ki, pj, kj)].min(t.cc[t.pair(pj, kj, pi, ki)]);
                    let rest: Vec<u8> = (0..ages.len()).filter(|&l| l != i && l != j).map(|l| ages[l]).collect();
                    let sub = lift(&rest, s, s0, t, old);
                    vmin_add(&mut best, &sub, cost);
                }
            }
            best
        }
        let mut o = std::io::BufWriter::with_capacity(1 << 22, fs::File::create(&args[6]).unwrap());
        o.write_all(&(n as u64).to_le_bytes()).unwrap();
        o.write_all(&(NPAT as u64).to_le_bytes()).unwrap();
        for si in 0..n {
            let e = sets.list[si];
            let row = lift(&e[..e[7] as usize], &sets, &s0, &tab, &old);
            assert!(row.iter().all(|&x| x >= 0 && x < CAP / 2));
            o.write_all(as_bytes(&row)).unwrap();
        }
        o.flush().unwrap();
        println!("table of weight limit {} lifted to limit {}: {}", w0, w, args[6]);
        return;
    }
    if mode == "sweep" {
        // one application to the table PHI with two tables in memory; the new table (the values minus the smallest one)
        // is written to OUT.  For making an own potential at a large limit, one sweep a call.
        ctx.allmoves = !(args.len() > 6 && args[6] == "look");
        let mut v = vec![0i32; n * NPAT];
        {
            let mut f = fs::File::open(&args[4]).expect("table phi");
            assert!(f.metadata().unwrap().len() == (16 + n * NPAT * 4) as u64, "table phi of another size");
            let mut h = [0u8; 16];
            f.read_exact(&mut h).unwrap();
            f.read_exact(as_bytes_mut(&mut v)).unwrap();
        }
        assert!(v.iter().all(|&x| x >= 0 && x < CAP / 2), "phi must be >= 0 and below the cap");
        let mut tag: u64 = 0xcbf29ce484222325 ^ (ctx.allmoves as u64) ^ ((my as u64) << 1) ^ ((mx as u64) << 32) ^ 0x5555;
        for &x in tab.fine.iter().step_by(97) {
            tag = (tag ^ x as u64).wrapping_mul(0x100000001b3);
        }
        for &x in v.iter() {
            tag = (tag ^ x as u64).wrapping_mul(0x100000001b3);
        }
        let mut tmp = vec![0i32; n * NPAT];
        // SAVE=file: as in check mode, the work is saved every few boxes and a sweep that was cut off goes on
        let save = env::var("SAVE").ok();
        let mut first = g.nb;
        if let Some(f) = &save {
            if let Ok(mut file) = fs::File::open(f) {
                let mut h = [0u8; 16];
                file.read_exact(&mut h).unwrap();
                let (ftag, fb) = (u64::from_le_bytes(h[0..8].try_into().unwrap()), u64::from_le_bytes(h[8..16].try_into().unwrap()) as usize);
                if ftag == tag && file.metadata().unwrap().len() == (16 + n * NPAT * 4) as u64 && fb >= 1 && fb < g.nb {
                    file.read_exact(as_bytes_mut(&mut v)).unwrap();
                    first = fb;
                    println!("saved work read from {}: going on with box {}", f, fb - 1);
                } else {
                    println!("the saved work in {} belongs to another sweep and is not used", f);
                }
            }
        }
        let every = envnum("SAVE_EVERY", 4) as usize;
        layer_from(&ctx, &mut v, &mut tmp, threads, first, save.as_deref().map(|f| (f, tag, every)));
        // tmp becomes phi again (from the file), for the rises
        {
            let mut f = fs::File::open(&args[4]).unwrap();
            let mut h = [0u8; 16];
            f.read_exact(&mut h).unwrap();
            f.read_exact(as_bytes_mut(&mut tmp)).unwrap();
        }
        let (mut lo, mut hi, mut vmin) = (i64::MAX, i64::MIN, i32::MAX);
        for i in 0..n * NPAT {
            let r = v[i] as i64 - tmp[i] as i64;
            lo = lo.min(r);
            hi = hi.max(r);
            vmin = vmin.min(v[i]);
        }
        println!("sweep {} on {}: rise in [{}, {}]  bound from the largest rise {}  {} s", if ctx.allmoves { "all " } else { "look" }, args[4], lo, hi, bound_string(hi, mtot, &g), t0.elapsed().as_secs());
        drop(tmp);
        for x in v.iter_mut() {
            *x -= vmin;
        }
        let part = format!("{}.part", args[5]);
        let mut o = std::io::BufWriter::with_capacity(1 << 22, fs::File::create(&part).unwrap());
        o.write_all(&(n as u64).to_le_bytes()).unwrap();
        o.write_all(&(NPAT as u64).to_le_bytes()).unwrap();
        o.write_all(as_bytes(&v)).unwrap();
        o.flush().unwrap();
        drop(o);
        fs::rename(&part, &args[5]).unwrap();
        println!("next table written to {}", args[5]);
        return;
    }
    if mode == "check" {
        ctx.allmoves = !(args.len() > 5 && args[5] == "look");
        let open_phi = |path: &str| -> std::io::BufReader<fs::File> {
            let f = fs::File::open(path).expect("table phi");
            assert!(f.metadata().unwrap().len() == (16 + n * NPAT * 4) as u64, "table phi of another size");
            let mut r = std::io::BufReader::with_capacity(1 << 22, f);
            let mut h = [0u8; 16];
            r.read_exact(&mut h).unwrap();
            assert!(u64::from_le_bytes(h[0..8].try_into().unwrap()) as usize == n && u64::from_le_bytes(h[8..16].try_into().unwrap()) == NPAT as u64, "head of the table phi");
            r
        };
        let mut v = vec![0i32; n * NPAT];
        // a tag of the run: the table phi (all its bytes), the moves, the prices, the fine table of distances
        let mut tag: u64 = 0xcbf29ce484222325 ^ (ctx.allmoves as u64) ^ ((my as u64) << 1) ^ ((mx as u64) << 32);
        for &x in tab.fine.iter().step_by(97) {
            tag = (tag ^ x as u64).wrapping_mul(0x100000001b3);
        }
        {
            let mut r = open_phi(&args[4]);
            let mut buf = [0u8; NPAT * 4];
            for si in 0..n {
                r.read_exact(&mut buf).unwrap();
                for i in 0..NPAT {
                    let x = i32::from_le_bytes(buf[4 * i..4 * i + 4].try_into().unwrap());
                    assert!(x >= 0 && x < CAP / 2, "phi must be >= 0 and below the cap");
                    v[si * NPAT + i] = x;
                    tag = (tag ^ x as u64).wrapping_mul(0x100000001b3);
                }
            }
        }
        let mut tmp = vec![0i32; n * NPAT];
        println!("table phi read, {} s", t0.elapsed().as_secs());
        // SAVE=file: the work is saved every few boxes and a run that was cut off goes on from there
        let save = env::var("SAVE").ok();
        let mut first = g.nb;
        if let Some(f) = &save {
            if let Ok(mut file) = fs::File::open(f) {
                let mut h = [0u8; 16];
                file.read_exact(&mut h).unwrap();
                let (ftag, fb) = (u64::from_le_bytes(h[0..8].try_into().unwrap()), u64::from_le_bytes(h[8..16].try_into().unwrap()) as usize);
                assert!(ftag == tag, "the saved work in the file SAVE belongs to another run; remove the file");
                assert!(file.metadata().unwrap().len() == (16 + n * NPAT * 4) as u64 && fb >= 1 && fb < g.nb);
                file.read_exact(as_bytes_mut(&mut v)).unwrap();
                first = fb;
                println!("saved work read from {}: going on with box {}", f, fb - 1);
            }
        }
        let every = envnum("SAVE_EVERY", 4) as usize;
        layer_from(&ctx, &mut v, &mut tmp, threads, first, save.as_deref().map(|f| (f, tag, every)));
        drop(tmp);
        let (mut lo, mut hi) = (i64::MAX, i64::MIN);
        {
            let mut r = open_phi(&args[4]);
            let mut buf = [0u8; NPAT * 4];
            for si in 0..n {
                r.read_exact(&mut buf).unwrap();
                for i in 0..NPAT {
                    let x = i32::from_le_bytes(buf[4 * i..4 * i + 4].try_into().unwrap());
                    let d = v[si * NPAT + i] as i64 - x as i64;
                    lo = lo.min(d);
                    hi = hi.max(d);
                }
            }
        }
        println!("ONE APPLICATION ({}) to the table {}: rise in [{}, {}] units of 2^-24, {} s", if ctx.allmoves { "all moves" } else { "one look only" }, args[4], lo, hi, t0.elapsed().as_secs());
        println!("BOUND: largest rise {} units of 2^-24, prices {}; C <= ({} - {}) * {}^3 / (2^24 * {} * {} * {}) <= {}", hi, mtot, hi, mtot, g.unit, g.px, g.py, g.dz, bound_string(hi, mtot, &g));
        return;
    }
    assert!(mode == "iter");
    let (nl, na): (usize, usize) = (args[4].parse().unwrap(), args[5].parse().unwrap());
    let mut phi = vec![0i32; n * NPAT];
    let mut v = vec![0i32; n * NPAT];
    let mut tmp = vec![0i32; n * NPAT];
    let mut last = 0i64;
    for sweep in 1..=nl + na {
        ctx.allmoves = sweep > nl;
        v.copy_from_slice(&phi);
        layer(&ctx, &mut v, &mut tmp, threads);
        let (mut lo, mut hi, mut vmin) = (i64::MAX, i64::MIN, i32::MAX);
        for i in 0..n * NPAT {
            let r = v[i] as i64 - phi[i] as i64;
            lo = lo.min(r);
            hi = hi.max(r);
            vmin = vmin.min(v[i]);
        }
        println!("sweep {:2} {} rise in [{}, {}]  bound from the largest rise {}  {} s", sweep, if ctx.allmoves { "all " } else { "look" }, lo, hi, bound_string(hi, mtot, &g), t0.elapsed().as_secs());
        last = hi;
        if sweep < nl + na {
            // the next table: the values minus the smallest one
            for i in 0..n * NPAT {
                phi[i] = v[i] - vmin;
            }
        }
    }
    println!("BOUND ({}): largest rise {} units of 2^-24 on the table before the last sweep, prices {}; C <= {}", if na > 0 { "all moves" } else { "one look only" }, last, mtot, bound_string(last, mtot, &g));
    if args.len() > 6 {
        let mut o = fs::File::create(&args[6]).unwrap();
        o.write_all(&(n as u64).to_le_bytes()).unwrap();
        o.write_all(&(NPAT as u64).to_le_bytes()).unwrap();
        let bytes: Vec<u8> = phi.iter().flat_map(|x| x.to_le_bytes()).collect();
        o.write_all(&bytes).unwrap();
        println!("table phi (the one of the last sweep) written to {}", args[6]);
    }
}

/// tables against means of random samples (a test, not a proof)
fn tabtest(g: &Geo, t: &Tab) {
    let mut seed = 88172645463325252u64;
    let mut rnd = move || -> f64 {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / 9007199254740992.0
    };
    let u = g.unit as f64;
    let (mut worst_low, mut worst_high) = (f64::MAX, f64::MIN);
    for _ in 0..60 {
        let (pp, pq) = ((rnd() * g.nb as f64) as usize, (rnd() * g.nb as f64) as usize);
        let (kp, kq) = ((rnd() * (g.a + 1) as f64) as usize, (rnd() * (g.a + 1) as f64) as usize);
        let (s, tt) = ((rnd() * 32.0) as usize, (rnd() * 8.0) as usize);
        let (p, q) = (g.bx[pp], g.bx[pq]);
        let (sa, sb, sc) = (s >> 3, (s >> 1) & 3, s & 1);
        let (ta, tb, tc) = (tt >> 2, (tt >> 1) & 1, tt & 1);
        let n = 400000;
        let (mut sum, mut sq) = (0.0, 0.0);
        for _ in 0..n {
            let x1 = p.x0 as f64 + (sa as f64 + rnd()) * p.wx as f64 / 4.0;
            let y1 = p.y0 as f64 + (sb as f64 + rnd()) * p.wy as f64 / 4.0;
            let z1 = p.z0 as f64 - (kp as f64) * g.dz as f64 + (sc as f64 + rnd()) * g.dz as f64 / 2.0;
            let x2 = q.x0 as f64 + (ta as f64 + rnd()) * q.wx as f64 / 2.0;
            let y2 = q.y0 as f64 + (tb as f64 + rnd()) * q.wy as f64 / 2.0;
            let z2 = q.z0 as f64 - (kq as f64) * g.dz as f64 + (tc as f64 + rnd()) * g.dz as f64 / 2.0;
            let d = ((x1 - x2).powi(2) + (y1 - y2).powi(2) + (z1 - z2).powi(2)).sqrt() / u;
            sum += d;
            sq += d * d;
        }
        let mean = sum / n as f64;
        let sd = ((sq / n as f64 - mean * mean) / n as f64).sqrt();
        let tv = t.fine[t.pair(pp, kp, pq, kq) * 256 + s * 8 + tt] as f64 / UNITS;
        let dev = (tv - mean) / sd;
        worst_low = worst_low.min(dev);
        worst_high = worst_high.max(dev);
        println!("boxes {:2} ({} back) part {:2}, {:2} ({} back) part {}: table {:.6}  sample {:.6} +- {:.6}  ({:+.1} sd)", pp, kp, s, pq, kq, tt, tv, mean, sd, dev);
    }
    println!("tabtest: 60 entries, table minus sample between {:+.1} and {:+.1} standard deviations", worst_low, worst_high);
}
