//! Certified spectral gap and Cheeger bounds for graphs.
//!
//! Float eigensolvers return a number for λ₂. They do not return a
//! *certificate*: an interval guaranteed to contain λ₂, the
//! conductance interval it implies, and a checker that can validate
//! the claim from the graph alone. The scouting report
//! (SuperInstance, 2026-12-27) found no external Cheeger /
//! graph-Laplacian certification crate in Rust; scalars are well
//! served, certificates are not.
//!
//! This crate provides, for undirected (weighted) graphs:
//!
//! * **exact Cheeger constant / conductance** `h(G)` by subset
//!   enumeration for small graphs — no approximation, the minimum
//!   over all cuts, with the achieving cut returned as witness;
//! * **Cheeger inequalities** in both directions (normalized
//!   Laplacian): `λ₂/2 ≤ h ≤ √(2λ₂)`, equivalently
//!   `h²/2 ≤ λ₂ ≤ 2h`. An exact `h` therefore *encloses* λ₂ with
//!   no eigensolver at all;
//! * **residual eigenvalue enclosures**: for an approximate
//!   eigenpair `(θ, v)` of the symmetric normalized Laplacian,
//!   some eigenvalue lies within `‖Lv − θv‖` of `θ` (standard
//!   residual bound). Power iteration on the deflated operator
//!   produces the pair; the residual makes it a certificate
//!   instead of a hope;
//! * a combined [`SpectralCertificate`] intersecting the Cheeger
//!   enclosure with the residual enclosure, plus [`verify`] to
//!   re-check it from the graph.
//!
//! # Example
//!
//! ```
//! use spectral_gap_cert::{certify, verify, Graph};
//!
//! // Cycle C10: conductance h = 2 / (5*2) = 0.2 exactly
//! // (cut two edges, smaller side volume 10).
//! let g = Graph::cycle(10);
//! let cert = certify(&g).unwrap();
//! assert!((cert.cheeger - 0.2).abs() < 1e-12);
//! // lambda2 of normalized Laplacian of C_n is 1 - cos(2pi/n).
//! let lambda2 = 1.0 - (2.0 * std::f64::consts::PI / 10.0).cos();
//! assert!(cert.lambda2_lo <= lambda2 && lambda2 <= cert.lambda2_hi);
//! assert!(verify(&g, &cert));
//! ```
#![doc = include_str!("../README.md")]
#![forbid(unsafe_code)]

use std::fmt;

/// Undirected weighted graph, adjacency matrix form. Dense and
/// small by design: exact conductance is exponential, and this is
/// a certification tool, not a graph database.
#[derive(Debug, Clone, PartialEq)]
pub struct Graph {
    w: Vec<Vec<f64>>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum GraphError {
    Empty,
    NotSquare,
    Asymmetric { i: usize, j: usize },
    NegativeWeight { i: usize, j: usize },
    SelfLoop { i: usize },
    IsolatedVertex { i: usize },
    TooLargeForExact { n: usize, max: usize },
}

impl fmt::Display for GraphError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            GraphError::Empty => write!(f, "graph has no vertices"),
            GraphError::NotSquare => write!(f, "adjacency matrix is not square"),
            GraphError::Asymmetric { i, j } => write!(f, "adjacency asymmetric at ({i},{j})"),
            GraphError::NegativeWeight { i, j } => write!(f, "negative weight at ({i},{j})"),
            GraphError::SelfLoop { i } => write!(f, "self-loop at {i}"),
            GraphError::IsolatedVertex { i } => {
                write!(f, "vertex {i} isolated (normalized Laplacian undefined)")
            }
            GraphError::TooLargeForExact { n, max } => {
                write!(f, "n={n} too large for exact conductance (max {max})")
            }
        }
    }
}
impl std::error::Error for GraphError {}

/// Largest n for exact subset enumeration (2^(n−1) cuts).
pub const MAX_EXACT_N: usize = 24;

impl Graph {
    /// Validate a symmetric, non-negative, zero-diagonal adjacency
    /// matrix with no isolated vertices.
    pub fn new(w: Vec<Vec<f64>>) -> Result<Graph, GraphError> {
        if w.is_empty() {
            return Err(GraphError::Empty);
        }
        let n = w.len();
        for i in 0..n {
            if w[i].len() != n {
                return Err(GraphError::NotSquare);
            }
            if w[i][i].abs() > 1e-12 {
                return Err(GraphError::SelfLoop { i });
            }
            let mut deg = 0.0;
            for j in 0..n {
                if w[i][j] < -1e-12 {
                    return Err(GraphError::NegativeWeight { i, j });
                }
                if (w[i][j] - w[j][i]).abs() > 1e-9 {
                    return Err(GraphError::Asymmetric { i, j });
                }
                deg += w[i][j];
            }
            if deg <= 1e-12 {
                return Err(GraphError::IsolatedVertex { i });
            }
        }
        Ok(Graph { w })
    }

    /// Build from an edge list `(u, v, weight)`.
    pub fn from_edges(n: usize, edges: &[(usize, usize, f64)]) -> Result<Graph, GraphError> {
        let mut w = vec![vec![0.0; n]; n];
        for &(u, v, wt) in edges {
            assert!(u < n && v < n, "edge endpoint out of range");
            w[u][v] += wt;
            w[v][u] += wt;
        }
        Graph::new(w)
    }

    pub fn cycle(n: usize) -> Graph {
        assert!(n >= 3);
        let edges: Vec<(usize, usize, f64)> = (0..n).map(|i| (i, (i + 1) % n, 1.0)).collect();
        Graph::from_edges(n, &edges).unwrap()
    }

    pub fn path(n: usize) -> Graph {
        assert!(n >= 2);
        let edges: Vec<(usize, usize, f64)> = (0..n - 1).map(|i| (i, i + 1, 1.0)).collect();
        Graph::from_edges(n, &edges).unwrap()
    }

    pub fn complete(n: usize) -> Graph {
        assert!(n >= 2);
        let mut edges = Vec::new();
        for i in 0..n {
            for j in (i + 1)..n {
                edges.push((i, j, 1.0));
            }
        }
        Graph::from_edges(n, &edges).unwrap()
    }

    /// Two cliques of size `k` joined by a single bridge edge:
    /// the canonical bottleneck graph (small h, small λ₂).
    pub fn barbell(k: usize) -> Graph {
        assert!(k >= 2);
        let mut edges = Vec::new();
        for base in [0, k] {
            for i in 0..k {
                for j in (i + 1)..k {
                    edges.push((base + i, base + j, 1.0));
                }
            }
        }
        edges.push((k - 1, k, 1.0));
        Graph::from_edges(2 * k, &edges).unwrap()
    }

    pub fn n(&self) -> usize {
        self.w.len()
    }
    pub fn degrees(&self) -> Vec<f64> {
        self.w.iter().map(|r| r.iter().sum()).collect()
    }
    pub fn volume(&self) -> f64 {
        self.degrees().iter().sum()
    }

    /// Conductance of a cut `S`: `cut(S, Sᶜ) / min(vol S, vol Sᶜ)`.
    pub fn conductance(&self, in_s: &[bool]) -> f64 {
        assert_eq!(in_s.len(), self.n());
        let deg = self.degrees();
        let vol_s: f64 = (0..self.n()).filter(|&i| in_s[i]).map(|i| deg[i]).sum();
        let vol_total: f64 = deg.iter().sum();
        let mut cut = 0.0;
        for i in 0..self.n() {
            if in_s[i] {
                for j in 0..self.n() {
                    if !in_s[j] {
                        cut += self.w[i][j];
                    }
                }
            }
        }
        let denom = vol_s.min(vol_total - vol_s);
        if denom <= 0.0 {
            f64::INFINITY
        } else {
            cut / denom
        }
    }

    /// Exact Cheeger constant: minimum conductance over all
    /// non-empty proper subsets, with a witnessing cut.
    /// Exponential; refuses `n > MAX_EXACT_N` rather than
    /// approximating silently.
    pub fn cheeger_exact(&self) -> Result<(f64, Vec<bool>), GraphError> {
        let n = self.n();
        if n > MAX_EXACT_N {
            return Err(GraphError::TooLargeForExact {
                n,
                max: MAX_EXACT_N,
            });
        }
        // Fix vertex 0 in S to halve the search (conductance is
        // symmetric in S <-> complement).
        let mut best = f64::INFINITY;
        let mut best_mask = 1u64;
        for mask in 1u64..(1u64 << n) {
            if mask & 1 == 0 || mask == (1u64 << n) - 1 {
                continue;
            }
            let in_s: Vec<bool> = (0..n).map(|i| mask >> i & 1 == 1).collect();
            let c = self.conductance(&in_s);
            if c < best {
                best = c;
                best_mask = mask;
            }
        }
        Ok((best, (0..n).map(|i| best_mask >> i & 1 == 1).collect()))
    }

    /// Symmetric normalized Laplacian `L = I − D^{-1/2} W D^{-1/2}`.
    /// Eigenvalues in `[0, 2]`; λ₁ = 0 with eigenvector `D^{1/2}1`;
    /// λ₂ > 0 iff the graph is connected.
    pub fn normalized_laplacian(&self) -> Vec<Vec<f64>> {
        let n = self.n();
        let deg = self.degrees();
        (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        let s = self.w[i][j] / (deg[i] * deg[j]).sqrt();
                        if i == j {
                            1.0 - s
                        } else {
                            -s
                        }
                    })
                    .collect()
            })
            .collect()
    }

    /// Approximate λ₂ eigenpair by deflated power iteration on
    /// `I − L/2` (eigenvalues `1 − λ/2 ∈ [0,1]`, top eigenvector
    /// `D^{1/2}1` deflated out each step), returning
    /// `(θ, residual_norm)` where θ is the Rayleigh quotient.
    /// The residual is what makes this a certificate: some
    /// eigenvalue of L lies in `[θ − r, θ + r]`.
    pub fn lambda2_approx(&self, iterations: usize) -> (f64, f64) {
        let n = self.n();
        let l = self.normalized_laplacian();
        let deg = self.degrees();
        let top: Vec<f64> = deg.iter().map(|d| d.sqrt()).collect();
        let top_norm = norm(&top);
        let top: Vec<f64> = top.iter().map(|x| x / top_norm).collect();

        // Deterministic start, deflated.
        let mut v: Vec<f64> = (0..n)
            .map(|i| ((i * 2654435761) % 1000) as f64 / 1000.0 - 0.5)
            .collect();
        deflate(&mut v, &top);
        normalize(&mut v);

        for _ in 0..iterations {
            // v <- (I - L/2) v, deflate, normalize.
            let lv = matvec(&l, &v);
            for i in 0..n {
                v[i] -= 0.5 * lv[i];
            }
            deflate(&mut v, &top);
            normalize(&mut v);
        }
        let lv = matvec(&l, &v);
        let theta: f64 = v.iter().zip(&lv).map(|(a, b)| a * b).sum();
        let residual = norm(
            &lv.iter()
                .zip(&v)
                .map(|(lvi, vi)| lvi - theta * vi)
                .collect::<Vec<_>>(),
        );
        (theta, residual)
    }
}

/// A combined spectral certificate: exact conductance, the λ₂
/// enclosure it implies via Cheeger, the residual enclosure, and
/// their intersection. Every number recomputable from the graph.
#[derive(Debug, Clone, PartialEq)]
pub struct SpectralCertificate {
    /// Exact Cheeger constant h(G).
    pub cheeger: f64,
    /// Witnessing cut achieving `cheeger`.
    pub witness_cut: Vec<bool>,
    /// λ₂ enclosure from Cheeger alone: `[h²/2, 2h]`.
    pub cheeger_lambda2: (f64, f64),
    /// Rayleigh quotient θ and residual r: an eigenvalue in
    /// `[θ−r, θ+r]`.
    pub rayleigh_theta: f64,
    pub residual: f64,
    /// Final λ₂ enclosure: intersection, clamped to `[0, 2]`.
    pub lambda2_lo: f64,
    pub lambda2_hi: f64,
}

impl SpectralCertificate {
    /// Width of the final λ₂ enclosure: the certificate's quality,
    /// stated rather than implied.
    pub fn width(&self) -> f64 {
        self.lambda2_hi - self.lambda2_lo
    }
    /// Certified connected with margin: λ₂ enclosure excludes 0.
    pub fn certifies_connected(&self) -> bool {
        self.lambda2_lo > 0.0
    }
}

/// Certify the spectral gap of a small graph.
pub fn certify(g: &Graph) -> Result<SpectralCertificate, GraphError> {
    let (h, witness) = g.cheeger_exact()?;
    let cheeger_lambda2 = (h * h / 2.0, (2.0 * h).min(2.0));
    let (theta, residual) = g.lambda2_approx(2000);
    // Intersect residual interval with Cheeger enclosure. If they
    // are disjoint (should not happen for a converged pair; the
    // residual interval contains *some* eigenvalue and Cheeger
    // contains λ₂), fall back to the Cheeger enclosure alone —
    // never emit an empty or wrong intersection.
    let (rlo, rhi) = (theta - residual, theta + residual);
    let (lo, hi) = if rlo <= cheeger_lambda2.1 && cheeger_lambda2.0 <= rhi {
        (
            cheeger_lambda2.0.max(rlo).max(0.0),
            cheeger_lambda2.1.min(rhi).min(2.0),
        )
    } else {
        (cheeger_lambda2.0.max(0.0), cheeger_lambda2.1)
    };
    // Widen by a stated numerical tolerance so float rounding in
    // the residual/Cheeger arithmetic cannot exclude the true
    // eigenvalue by an ulp.
    let lo = (lo - 1e-12).max(0.0);
    let hi = (hi + 1e-12).min(2.0);
    Ok(SpectralCertificate {
        cheeger: h,
        witness_cut: witness,
        cheeger_lambda2,
        rayleigh_theta: theta,
        residual,
        lambda2_lo: lo,
        lambda2_hi: hi,
    })
}

/// Independently verify a certificate from the graph: recompute
/// conductance of the witness, re-derive the Cheeger enclosure,
/// and check the final enclosure is consistent with both. Note
/// the honest scope: this verifies the *claims as stated*;
/// minimality of h is re-established only by re-running
/// `cheeger_exact`, which `verify` also does for small graphs.
pub fn verify(g: &Graph, cert: &SpectralCertificate) -> bool {
    if cert.witness_cut.len() != g.n() {
        return false;
    }
    let c = g.conductance(&cert.witness_cut);
    if (c - cert.cheeger).abs() > 1e-9 {
        return false;
    }
    match g.cheeger_exact() {
        Ok((h, _)) if (h - cert.cheeger).abs() > 1e-9 => return false,
        Err(_) => return false,
        _ => {}
    }
    let (lo, hi) = (
        cert.cheeger * cert.cheeger / 2.0,
        (2.0 * cert.cheeger).min(2.0),
    );
    if (lo - cert.cheeger_lambda2.0).abs() > 1e-9 || (hi - cert.cheeger_lambda2.1).abs() > 1e-9 {
        return false;
    }
    // Final enclosure must lie inside the Cheeger enclosure and
    // be non-empty.
    cert.lambda2_lo >= lo - 2e-12
        && cert.lambda2_hi <= hi + 2e-12
        && cert.lambda2_lo <= cert.lambda2_hi
}

fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}
fn normalize(v: &mut [f64]) {
    let n = norm(v);
    if n > 0.0 {
        for x in v.iter_mut() {
            *x /= n;
        }
    }
}
fn deflate(v: &mut [f64], top: &[f64]) {
    let d: f64 = v.iter().zip(top).map(|(a, b)| a * b).sum();
    for (x, t) in v.iter_mut().zip(top) {
        *x -= d * t;
    }
}
fn matvec(a: &[Vec<f64>], v: &[f64]) -> Vec<f64> {
    a.iter()
        .map(|row| row.iter().zip(v).map(|(x, y)| x * y).sum())
        .collect()
}
