//! Exact Vietoris-Rips Simplicial Complex (`0, 1, 2`-Simplices) & `F_2` Boundary Matrix
//! Column Reduction for Persistent Homology (`H_0` Clusters & `H_1` Circular Reasoning Loops).

#[derive(Debug, Clone)]
pub struct PersistenceInterval {
    pub dimension: usize,
    pub birth: f64,
    pub death: f64, // f64::INFINITY if essential / surviving past max_radius
}

impl PersistenceInterval {
    pub fn lifetime(&self, cap_radius: f64) -> f64 {
        let d = if self.death.is_infinite() {
            cap_radius
        } else {
            self.death
        };
        (d - self.birth).max(0.0)
    }
}

#[derive(Debug, Clone)]
pub struct PersistentHomologyReport {
    pub num_points: usize,
    pub num_simplices: usize,
    pub max_filtration_radius: f64,
    pub h0_intervals: Vec<PersistenceInterval>,
    pub h1_intervals: Vec<PersistenceInterval>,
    pub max_h1_loop_persistence: f64,
    pub h1_topological_loop_detected: bool,
}

#[derive(Debug, Clone)]
struct Simplex {
    dim: usize,
    verts: [usize; 3],
    filt: f64,
}

fn euclid_dist(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b.iter())
        .map(|(x, y)| {
            let d = x - y;
            d * d
        })
        .sum::<f64>()
        .sqrt()
}

/// Symmetric difference (XOR over `F_2`) of two sorted column row-index vectors.
fn xor_sorted_cols(a: &[usize], b: &[usize]) -> Vec<usize> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        if a[i] < b[j] {
            out.push(a[i]);
            i += 1;
        } else if b[j] < a[i] {
            out.push(b[j]);
            j += 1;
        } else {
            // 1 + 1 = 0 mod 2!
            i += 1;
            j += 1;
        }
    }
    if i < a.len() {
        out.extend_from_slice(&a[i..]);
    }
    if j < b.len() {
        out.extend_from_slice(&b[j..]);
    }
    out
}

/// Computes exact `H_0` and `H_1` Vietoris-Rips persistent homology over `F_2` up to `max_radius`.
pub fn compute_vr_persistent_homology(
    points: &[Vec<f64>],
    max_radius: f64,
    loop_persistence_threshold: f64,
) -> PersistentHomologyReport {
    let n = points.len();
    let mut dists = vec![0.0; n * n];
    for i in 0..n {
        for j in (i + 1)..n {
            let d = euclid_dist(&points[i], &points[j]);
            dists[i * n + j] = d;
            dists[j * n + i] = d;
        }
    }

    let mut simplices: Vec<Simplex> = Vec::new();
    // 0-simplices
    for v in 0..n {
        simplices.push(Simplex {
            dim: 0,
            verts: [v, 0, 0],
            filt: 0.0,
        });
    }
    // 1-simplices
    for u in 0..n {
        for v in (u + 1)..n {
            let d = dists[u * n + v];
            if d <= max_radius {
                simplices.push(Simplex {
                    dim: 1,
                    verts: [u, v, 0],
                    filt: d,
                });
            }
        }
    }
    // 2-simplices (triangles kill H_1 loops when filled in!)
    for u in 0..n {
        for v in (u + 1)..n {
            let duv = dists[u * n + v];
            if duv > max_radius {
                continue;
            }
            for w in (v + 1)..n {
                let dvw = dists[v * n + w];
                let duw = dists[u * n + w];
                let f = duv.max(dvw).max(duw);
                if f <= max_radius {
                    simplices.push(Simplex {
                        dim: 2,
                        verts: [u, v, w],
                        filt: f,
                    });
                }
            }
        }
    }

    // Sort by (filtration value, dimension, lexicographic vertices) for valid filtration order
    simplices.sort_by(|a, b| {
        a.filt
            .partial_cmp(&b.filt)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.dim.cmp(&b.dim))
            .then_with(|| a.verts.cmp(&b.verts))
    });

    let m = simplices.len();
    // Map 0-simplices and 1-simplices to their filtration index in `0..m`
    let mut v_idx = vec![0usize; n];
    let mut e_idx = vec![usize::MAX; n * n];
    for (idx, s) in simplices.iter().enumerate() {
        if s.dim == 0 {
            v_idx[s.verts[0]] = idx;
        } else if s.dim == 1 {
            e_idx[s.verts[0] * n + s.verts[1]] = idx;
        }
    }

    // Build sparse F_2 boundary columns (each column sorted ascending by row index)
    let mut cols: Vec<Vec<usize>> = Vec::with_capacity(m);
    for s in &simplices {
        match s.dim {
            0 => cols.push(Vec::new()),
            1 => {
                let mut c = vec![v_idx[s.verts[0]], v_idx[s.verts[1]]];
                c.sort_unstable();
                cols.push(c);
            }
            2 => {
                let [u, v, w] = s.verts;
                let mut c = vec![e_idx[u * n + v], e_idx[v * n + w], e_idx[u * n + w]];
                c.sort_unstable();
                cols.push(c);
            }
            _ => cols.push(Vec::new()),
        }
    }

    // Standard Persistent Homology Left-to-Right Column Reduction over F_2!
    let mut pivot_owner: Vec<Option<usize>> = vec![None; m];
    let mut paired_row = vec![false; m];
    let mut h0_intervals = Vec::new();
    let mut h1_intervals = Vec::new();

    for j in 0..m {
        while let Some(&low_row) = cols[j].last() {
            if let Some(prev_j) = pivot_owner[low_row] {
                cols[j] = xor_sorted_cols(&cols[j], &cols[prev_j]);
            } else {
                pivot_owner[low_row] = Some(j);
                paired_row[low_row] = true;
                // Simplex `low_row` gave birth to a homology class killed by `j`!
                let birth = simplices[low_row].filt;
                let death = simplices[j].filt;
                if death - birth > 1e-10 {
                    let iv = PersistenceInterval {
                        dimension: simplices[low_row].dim,
                        birth,
                        death,
                    };
                    if iv.dimension == 0 {
                        h0_intervals.push(iv);
                    } else if iv.dimension == 1 {
                        h1_intervals.push(iv);
                    }
                }
                break;
            }
        }
    }

    // Unpaired zeroed columns (that weren't killed as someone else's low_row) are essential classes!
    for i in 0..m {
        if cols[i].is_empty() && !paired_row[i] {
            let dim = simplices[i].dim;
            let iv = PersistenceInterval {
                dimension: dim,
                birth: simplices[i].filt,
                death: f64::INFINITY,
            };
            if dim == 0 {
                h0_intervals.push(iv);
            } else if dim == 1 {
                h1_intervals.push(iv);
            }
        }
    }

    let max_h1 = h1_intervals
        .iter()
        .map(|iv| iv.lifetime(max_radius))
        .fold(0.0_f64, f64::max);

    PersistentHomologyReport {
        num_points: n,
        num_simplices: m,
        max_filtration_radius: max_radius,
        h0_intervals,
        h1_intervals,
        max_h1_loop_persistence: max_h1,
        h1_topological_loop_detected: max_h1 >= loop_persistence_threshold,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_vr_persistent_homology_distinguishes_cyclic_trap_from_linear_chain() {
        // 1. Circular Latent Reasoning Trap: 16 states orbiting S^1 of radius 1.0 in R^4
        let n_loop = 16;
        let mut loop_pts = Vec::with_capacity(n_loop);
        for k in 0..n_loop {
            let theta = 2.0 * std::f64::consts::PI * (k as f64) / (n_loop as f64);
            loop_pts.push(vec![theta.cos(), theta.sin(), 0.05 * (k as f64).sin(), 0.0]);
        }
        // Birth of circle ~ chord length 2*sin(pi/16) ~ 0.39; death when equilateral triangle chord ~ sqrt(3) ~ 1.73!
        let rep_loop = compute_vr_persistent_homology(&loop_pts, 2.0, 0.55);
        assert!(
            rep_loop.h1_topological_loop_detected,
            "S^1 limit-cycle reasoning trajectory must trigger H_1 persistent bar!"
        );
        assert!(
            rep_loop.max_h1_loop_persistence > 1.15,
            "Expected ~1.34 persistence lifetime, got {}",
            rep_loop.max_h1_loop_persistence
        );

        // 2. Progressive Acyclic CoT Trajectory: 16 states advancing forward along a smooth curve
        let mut chain_pts = Vec::with_capacity(n_loop);
        for k in 0..n_loop {
            let t = (k as f64) * 0.25;
            chain_pts.push(vec![t, 0.2 * t.sin(), 0.1 * t, 0.0]);
        }
        let rep_chain = compute_vr_persistent_homology(&chain_pts, 2.0, 0.55);
        assert!(
            !rep_chain.h1_topological_loop_detected,
            "Progressive acyclic trajectory must have zero persistent H_1 loops"
        );
        assert!(rep_chain.max_h1_loop_persistence < 0.05);
    }
}
