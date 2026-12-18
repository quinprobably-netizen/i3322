// npa.rs - std-only primal-dual interior-point solver for the NPA / sum-of-squares
// relaxations of the I3322 Bell expression.
//
// This program is NOT part of the proof.  It only produces a floating-point Gram
// matrix X.  gen_cert.py turns X into an exact rational certificate and check.py
// verifies that certificate in exact arithmetic.
//
// Algebra: +-1 observables a1,a2,a3 (Alice) and b1,b2,b3 (Bob), x^2 = 1,
// [a_i, b_j] = 0.  A monomial is a pair (alice word, bob word) of reduced words.
//
//   T = -a1 - a2 + b1 + b2 + a1b1 + a1b2 + a1b3 + a2b1 + a2b2 - a2b3 + a3b1 - a3b2
//   S = (T - 4)/4   (S is the I3322 score in projector form)
//
// SDP (Gram side):   min tr X   s.t.  sum_{(i,j) in class w} X_ij = coeff_w(-T)  (w != 1), X >= 0
// Dual (moment side): max b.y   s.t.  Z = I - sum_w y_w E_w >= 0
// Both optimal values equal tau_k = 4 + 4*beta_k.
//
// usage: npa <level> <out.json> [tol] [maxit] [threads]
//   level: "1", "2", "3", "4", "1+AB", or explicit list like "0.0,1.0,0.1,1.1"

use std::collections::HashMap;
use std::env;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::time::Instant;

type Word = Vec<u8>;
type Mono = (Word, Word);

fn mul_words(x: &[u8], y: &[u8]) -> Word {
    let mut out = x.to_vec();
    for &c in y {
        if out.last() == Some(&c) {
            out.pop();
        } else {
            out.push(c);
        }
    }
    out
}

fn rev(x: &[u8]) -> Word {
    let mut v = x.to_vec();
    v.reverse();
    v
}

fn words_of_len(l: usize) -> Vec<Word> {
    let mut res: Vec<Word> = vec![vec![]];
    for _ in 0..l {
        let mut next = Vec::new();
        for w in &res {
            for c in 0..3u8 {
                if w.last() != Some(&c) {
                    let mut v = w.clone();
                    v.push(c);
                    next.push(v);
                }
            }
        }
        res = next;
    }
    res
}

fn parse_level(spec: &str) -> Vec<(usize, usize)> {
    if spec == "1+AB" {
        return vec![(0, 0), (1, 0), (0, 1), (1, 1)];
    }
    if let Ok(k) = spec.parse::<usize>() {
        let mut v = Vec::new();
        for t in 0..=k {
            for la in (0..=t).rev() {
                v.push((la, t - la));
            }
        }
        return v;
    }
    spec.split(',')
        .map(|p| {
            let mut it = p.split('.');
            let la = it.next().unwrap().parse::<usize>().unwrap();
            let lb = it.next().unwrap().parse::<usize>().unwrap();
            (la, lb)
        })
        .collect()
}

// ---------- dense linear algebra (row-major) ----------

#[inline]
fn dot(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len().min(y.len());
    let (x, y) = (&x[..n], &y[..n]);
    let mut acc = [0.0f64; 8];
    let cx = x.chunks_exact(8);
    let cy = y.chunks_exact(8);
    let rx = cx.remainder();
    let ry = cy.remainder();
    for (a, b) in cx.zip(cy) {
        for k in 0..8 {
            acc[k] += a[k] * b[k];
        }
    }
    let mut s = (acc[0] + acc[1]) + (acc[2] + acc[3]) + ((acc[4] + acc[5]) + (acc[6] + acc[7]));
    for (a, b) in rx.iter().zip(ry.iter()) {
        s += a * b;
    }
    s
}

/// Cholesky A = L L^T (lower, row-major).  None if not numerically positive definite.
fn chol(a: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut l = vec![0.0f64; n * n];
    for i in 0..n {
        for j in 0..=i {
            let s = if j < i {
                let (head, tail) = l.split_at(i * n);
                a[i * n + j] - dot(&tail[..j], &head[j * n..j * n + j])
            } else {
                let ri = &l[i * n..i * n + i];
                a[i * n + i] - dot(ri, ri)
            };
            if i == j {
                if !(s > 0.0) || !s.is_finite() {
                    return None;
                }
                l[i * n + i] = s.sqrt();
            } else {
                let d = l[j * n + j];
                l[i * n + j] = s / d;
            }
        }
    }
    Some(l)
}

fn chol_solve(l: &[f64], n: usize, b: &[f64]) -> Vec<f64> {
    let mut x = b.to_vec();
    for i in 0..n {
        let s = dot(&l[i * n..i * n + i], &x[..i]);
        x[i] = (x[i] - s) / l[i * n + i];
    }
    for i in (0..n).rev() {
        let mut s = x[i];
        for k in i + 1..n {
            s -= l[k * n + i] * x[k];
        }
        x[i] = s / l[i * n + i];
    }
    x
}

fn chol_inverse(l: &[f64], n: usize) -> Vec<f64> {
    // inverse of L (lower), then A^-1 = L^-T L^-1
    let mut li = vec![0.0f64; n * n];
    for c in 0..n {
        li[c * n + c] = 1.0 / l[c * n + c];
        for r in c + 1..n {
            let mut s = 0.0;
            for k in c..r {
                s += l[r * n + k] * li[k * n + c];
            }
            li[r * n + c] = -s / l[r * n + r];
        }
    }
    let mut inv = vec![0.0f64; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = 0.0;
            for k in i..n {
                s += li[k * n + i] * li[k * n + j];
            }
            inv[i * n + j] = s;
            inv[j * n + i] = s;
        }
    }
    inv
}

fn matmul(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let mut c = vec![0.0f64; n * n];
    for i in 0..n {
        let ci = &mut c[i * n..(i + 1) * n];
        for k in 0..n {
            let aik = a[i * n + k];
            if aik == 0.0 {
                continue;
            }
            let bk = &b[k * n..(k + 1) * n];
            for j in 0..n {
                ci[j] += aik * bk[j];
            }
        }
    }
    c
}

fn symmetrize(a: &mut [f64], n: usize) {
    for i in 0..n {
        for j in 0..i {
            let v = 0.5 * (a[i * n + j] + a[j * n + i]);
            a[i * n + j] = v;
            a[j * n + i] = v;
        }
    }
}

/// largest alpha in (0, cap] with A + alpha*D positive definite (bisection on Cholesky)
fn max_step(a: &[f64], d: &[f64], n: usize, cap: f64) -> f64 {
    let try_alpha = |al: f64| -> bool {
        let m: Vec<f64> = a.iter().zip(d.iter()).map(|(x, y)| x + al * y).collect();
        chol(&m, n).is_some()
    };
    if try_alpha(cap) {
        return cap;
    }
    let mut lo = 0.0;
    let mut hi = cap;
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if try_alpha(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
        if hi - lo < 1e-4 * hi {
            break;
        }
    }
    lo
}

struct Problem {
    n: usize,
    m: usize,
    cls: Vec<u32>, // n*n, value m on the diagonal (dummy class)
    b: Vec<f64>,
}

impl Problem {
    fn a_op(&self, mat: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0f64; self.m + 1];
        for (v, &c) in mat.iter().zip(self.cls.iter()) {
            out[c as usize] += v;
        }
        out.truncate(self.m);
        out
    }
    fn at_op(&self, y: &[f64]) -> Vec<f64> {
        let mut yy = y.to_vec();
        yy.push(0.0);
        self.cls.iter().map(|&c| yy[c as usize]).collect()
    }
    /// Schur complement O_ij = tr(E_i Zinv E_j X), built with `threads` threads.
    fn schur(&self, zinv: &[f64], x: &[f64], threads: usize) -> Vec<f64> {
        let (n, m) = (self.n, self.m);
        // pairs grouped by class
        let mut by_class: Vec<Vec<(u32, u32)>> = vec![Vec::new(); m];
        for r in 0..n {
            for s in 0..n {
                if r != s {
                    by_class[self.cls[r * n + s] as usize].push((r as u32, s as u32));
                }
            }
        }
        let mut o = vec![0.0f64; m * m];
        let threads = threads.max(1);
        // split rows into contiguous groups with balanced pair counts
        let total: usize = n * n - n;
        let mut bounds = vec![0usize];
        let mut acc = 0usize;
        let mut next = 1usize;
        for j in 0..m {
            acc += by_class[j].len();
            if acc * threads >= next * total && bounds.len() < threads {
                bounds.push(j + 1);
                next += 1;
            }
        }
        if *bounds.last().unwrap() != m {
            bounds.push(m);
        }
        let cls = &self.cls;
        let by_class = &by_class;
        std::thread::scope(|sc| {
            let mut rest: &mut [f64] = &mut o;
            for w in 0..bounds.len() - 1 {
                let (lo, hi) = (bounds[w], bounds[w + 1]);
                let (chunk, r2) = rest.split_at_mut((hi - lo) * m);
                rest = r2;
                sc.spawn(move || {
                    let mut row = vec![0.0f64; m + 1];
                    for j in lo..hi {
                        for v in row.iter_mut() {
                            *v = 0.0;
                        }
                        for &(r, s) in &by_class[j] {
                            let zr = &zinv[r as usize * n..(r as usize + 1) * n];
                            let xs = &x[s as usize * n..(s as usize + 1) * n];
                            for p in 0..n {
                                let xsp = xs[p];
                                let cp = &cls[p * n..(p + 1) * n];
                                for q in 0..n {
                                    row[cp[q] as usize] += zr[q] * xsp;
                                }
                            }
                        }
                        chunk[(j - lo) * m..(j - lo + 1) * m].copy_from_slice(&row[..m]);
                    }
                });
            }
        });
        // symmetrize
        for i in 0..m {
            for j in 0..i {
                let v = 0.5 * (o[i * m + j] + o[j * m + i]);
                o[i * m + j] = v;
                o[j * m + i] = v;
            }
        }
        o
    }
}

fn fmt_word(w: &Mono) -> String {
    let a: Vec<String> = w.0.iter().map(|c| c.to_string()).collect();
    let b: Vec<String> = w.1.iter().map(|c| c.to_string()).collect();
    format!("[[{}],[{}]]", a.join(","), b.join(","))
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: npa <level> <out.json> [tol] [maxit] [threads]");
        std::process::exit(2);
    }
    let spec = args[1].clone();
    let out_path = args[2].clone();
    let tol: f64 = args.get(3).map(|s| s.parse().unwrap()).unwrap_or(1e-11);
    let maxit: usize = args.get(4).map(|s| s.parse().unwrap()).unwrap_or(200);
    let threads: usize = args.get(5).map(|s| s.parse().unwrap()).unwrap_or(1);

    // ---- monomials ----
    let pairs = parse_level(&spec);
    let mut mons: Vec<Mono> = Vec::new();
    for &(la, lb) in &pairs {
        for wa in words_of_len(la) {
            for wb in words_of_len(lb) {
                mons.push((wa.clone(), wb));
            }
        }
    }
    let n = mons.len();
    assert!(mons[0].0.is_empty() && mons[0].1.is_empty(), "first monomial must be 1");

    // ---- classes of m_i^{-1} m_j up to inversion ----
    let mut class_of: HashMap<Mono, u32> = HashMap::new();
    let mut keys: Vec<Mono> = Vec::new();
    let mut cls = vec![0u32; n * n];
    for i in 0..n {
        for j in 0..n {
            if i == j {
                cls[i * n + j] = u32::MAX;
                continue;
            }
            let wa = mul_words(&rev(&mons[i].0), &mons[j].0);
            let wb = mul_words(&rev(&mons[i].1), &mons[j].1);
            let inv = (rev(&wa), rev(&wb));
            let w = (wa, wb);
            let key = if inv < w { inv } else { w };
            let id = match class_of.get(&key) {
                Some(&id) => id,
                None => {
                    let id = keys.len() as u32;
                    class_of.insert(key.clone(), id);
                    keys.push(key);
                    id
                }
            };
            cls[i * n + j] = id;
        }
    }
    let m = keys.len();
    for c in cls.iter_mut() {
        if *c == u32::MAX {
            *c = m as u32;
        }
    }

    // ---- targets: coefficients of -T ----
    // T = -a1 - a2 + b1 + b2 + a1b1 + a1b2 + a1b3 + a2b1 + a2b2 - a2b3 + a3b1 - a3b2
    let t_terms: Vec<(Vec<u8>, Vec<u8>, f64)> = vec![
        (vec![0], vec![], -1.0),
        (vec![1], vec![], -1.0),
        (vec![], vec![0], 1.0),
        (vec![], vec![1], 1.0),
        (vec![0], vec![0], 1.0),
        (vec![0], vec![1], 1.0),
        (vec![0], vec![2], 1.0),
        (vec![1], vec![0], 1.0),
        (vec![1], vec![1], 1.0),
        (vec![1], vec![2], -1.0),
        (vec![2], vec![0], 1.0),
        (vec![2], vec![1], -1.0),
    ];
    let mut b = vec![0.0f64; m];
    for (wa, wb, c) in &t_terms {
        let key = (wa.clone(), wb.clone());
        let id = *class_of.get(&key).expect("Bell term not representable at this level");
        b[id as usize] = -c;
    }

    let prob = Problem { n, m, cls, b };
    eprintln!("level {spec}: n = {n} monomials, m = {m} constraint classes, threads = {threads}");

    // ---- interior point ----
    let mut x = vec![0.0f64; n * n];
    for i in 0..n {
        x[i * n + i] = 1.0;
    }
    let mut y = vec![0.0f64; m];
    let gamma = 0.95;
    let t0 = Instant::now();
    let mut best: Option<(Vec<f64>, Vec<f64>, f64, f64, f64)> = None;
    for iter in 0..maxit {
        // Z = I - A^T(y)
        let mut z = prob.at_op(&y);
        for v in z.iter_mut() {
            *v = -*v;
        }
        for i in 0..n {
            z[i * n + i] = 1.0;
        }
        let lz = match chol(&z, n) {
            Some(l) => l,
            None => {
                eprintln!("Z lost positive definiteness; stopping");
                break;
            }
        };
        let zinv = chol_inverse(&lz, n);
        let ax = prob.a_op(&x);
        let rp: Vec<f64> = prob.b.iter().zip(ax.iter()).map(|(p, q)| p - q).collect();
        let pinf = rp.iter().fold(0.0f64, |a, v| a.max(v.abs()));
        let pobj: f64 = (0..n).map(|i| x[i * n + i]).sum();
        let dobj: f64 = dot(&prob.b, &y);
        let mu: f64 = dot(&x, &z) / n as f64;
        let gap = pobj - dobj;
        eprintln!(
            "it {iter:3}  pobj {pobj:.13}  dobj {dobj:.13}  gap {gap:9.2e}  pinf {pinf:8.1e}  mu {mu:8.1e}  t {:.1}s",
            t0.elapsed().as_secs_f64()
        );
        let score = gap.abs().max(pinf);
        if best.as_ref().map_or(true, |bst| score < bst.4) {
            best = Some((x.clone(), y.clone(), pobj, dobj, score));
        }
        if gap.abs() < tol && pinf < tol {
            break;
        }

        let mut o = prob.schur(&zinv, &x, threads);
        let mut lo_opt = chol(&o, m);
        let mut reg = 1e-16;
        while lo_opt.is_none() && reg < 1e-9 {
            // numerically singular near the optimum: tiny relative diagonal regularisation
            for i in 0..m {
                o[i * m + i] *= 1.0 + reg;
            }
            lo_opt = chol(&o, m);
            reg *= 10.0;
        }
        let lo = match lo_opt {
            Some(l) => l,
            None => {
                eprintln!("Schur complement not PD; stopping");
                break;
            }
        };
        // predictor
        let dy_a = chol_solve(&lo, m, &prob.b);
        let mut dz_a = prob.at_op(&dy_a);
        for v in dz_a.iter_mut() {
            *v = -*v;
        }
        let t1 = matmul(&zinv, &dz_a, n);
        let t2 = matmul(&t1, &x, n);
        let mut dx_a: Vec<f64> = x.iter().zip(t2.iter()).map(|(a, c)| -a - c).collect();
        symmetrize(&mut dx_a, n);
        let ap_a = max_step(&x, &dx_a, n, 1.0);
        let ad_a = max_step(&z, &dz_a, n, 1.0);
        let mut mu_aff = 0.0;
        for k in 0..n * n {
            mu_aff += (x[k] + ap_a * dx_a[k]) * (z[k] + ad_a * dz_a[k]);
        }
        mu_aff /= n as f64;
        let mut sigma = (mu_aff / mu).powi(3);
        if !(sigma.is_finite()) {
            sigma = 0.5;
        }
        sigma = sigma.clamp(1e-6, 0.9);
        // corrector
        let t3 = matmul(&t1, &dx_a, n);
        let azinv = prob.a_op(&zinv);
        let at3 = prob.a_op(&t3);
        let rhs: Vec<f64> = (0..m).map(|k| prob.b[k] - sigma * mu * azinv[k] + at3[k]).collect();
        let dy = chol_solve(&lo, m, &rhs);
        let mut dz = prob.at_op(&dy);
        for v in dz.iter_mut() {
            *v = -*v;
        }
        let u1 = matmul(&zinv, &dz, n);
        let u2 = matmul(&u1, &x, n);
        let mut dx: Vec<f64> = (0..n * n).map(|k| sigma * mu * zinv[k] - x[k] - u2[k] - t3[k]).collect();
        symmetrize(&mut dx, n);
        let ap = (gamma * max_step(&x, &dx, n, 1.0 / gamma)).min(1.0);
        let ad = (gamma * max_step(&z, &dz, n, 1.0 / gamma)).min(1.0);
        if ap < 1e-9 && ad < 1e-9 {
            eprintln!("steps collapsed; stopping");
            break;
        }
        for k in 0..n * n {
            x[k] += ap * dx[k];
        }
        for k in 0..m {
            y[k] += ad * dy[k];
        }
    }

    let (x, y, pobj, dobj, _) = best.expect("no iterate");
    eprintln!(
        "final: tau_primal = {pobj:.15}  tau_dual = {dobj:.15}\n       beta_primal = {:.15}  beta_dual = {:.15}",
        (pobj - 4.0) / 4.0,
        (dobj - 4.0) / 4.0
    );

    // ---- write JSON ----
    let f = File::create(&out_path).expect("cannot create output");
    let mut w = BufWriter::new(f);
    writeln!(w, "{{").unwrap();
    writeln!(w, "\"level\": \"{spec}\",").unwrap();
    writeln!(w, "\"n\": {n},").unwrap();
    writeln!(w, "\"pobj\": {pobj:e},").unwrap();
    writeln!(w, "\"dobj\": {dobj:e},").unwrap();
    let ms: Vec<String> = mons.iter().map(fmt_word).collect();
    writeln!(w, "\"monomials\": [{}],", ms.join(",")).unwrap();
    let ks: Vec<String> = keys.iter().map(fmt_word).collect();
    writeln!(w, "\"class_words\": [{}],", ks.join(",")).unwrap();
    let ys: Vec<String> = y.iter().map(|v| format!("{v:e}")).collect();
    writeln!(w, "\"y\": [{}],", ys.join(",")).unwrap();
    writeln!(w, "\"X\": [").unwrap();
    for i in 0..n {
        let row: Vec<String> = (0..n).map(|j| format!("{:e}", x[i * n + j])).collect();
        writeln!(w, "[{}]{}", row.join(","), if i + 1 < n { "," } else { "" }).unwrap();
    }
    writeln!(w, "]").unwrap();
    writeln!(w, "}}").unwrap();
}
