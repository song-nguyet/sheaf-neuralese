//! Cellular Sheaf Cohomology `H^0, H^1(K; F)`, `O(d)` Connection Laplacians,
//! Discrete Hodge Decomposition & Surgical Paradox Cycle Excision.

use crate::linalg::{
    dot, jacobi_symmetric_eigen, matmul, matvec, norm_sq, project_onto_psd_range, transpose,
};

#[derive(Debug, Clone)]
pub struct SheafEdge {
    pub u: usize,
    pub v: usize,
    /// `stalk_dim x stalk_dim` linear/orthogonal restriction map `F_{u <- e}`
    pub r_u: Vec<f64>,
    /// `stalk_dim x stalk_dim` linear/orthogonal restriction map `F_{v <- e}`
    pub r_v: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct SheafTriangle {
    /// Indices into `edges`: `e_uv (u->v)`, `e_vw (v->w)`, `e_uw (u->w)`
    pub e_uv: usize,
    pub e_vw: usize,
    pub e_uw: usize,
    pub sign_uv: f64,
    pub sign_vw: f64,
    pub sign_uw: f64,
}

#[derive(Debug, Clone)]
pub struct CellularSheaf {
    pub num_vertices: usize,
    pub stalk_dim: usize,
    pub edges: Vec<SheafEdge>,
    pub triangles: Vec<SheafTriangle>,
}

#[derive(Debug, Clone)]
pub struct HodgeDecomposition {
    pub exact_cochain: Vec<f64>,
    pub coexact_cochain: Vec<f64>,
    pub harmonic_cochain: Vec<f64>,
    pub exact_energy: f64,
    pub coexact_energy: f64,
    pub harmonic_energy: f64,
    pub orthogonality_max_err: f64,
    pub h1_betti_dim: usize,
}

#[derive(Debug, Clone)]
pub struct SheafSpectralAudit {
    pub d0_dim: usize,
    pub d1_dim: usize,
    pub h0_global_section_dim: usize,
    pub holonomy_frustration_eta: f64,
    pub max_eigenvalue: f64,
    pub cochain_complex_d1_d0_err: f64,
    pub globally_consistent: bool,
}

#[derive(Debug, Clone)]
pub struct ParadoxResolutionReport {
    pub eta_before_cut: f64,
    pub residual_energy_before_cut: f64,
    pub excised_edge_index: usize,
    pub excised_edge_endpoints: (usize, usize),
    pub eta_after_cut: f64,
    pub residual_energy_after_cut: f64,
    pub h0_dim_after_cut: usize,
}

/// Builds a 2D `SO(2)` rotation matrix embedded in `d x d` (rotating plane `(0, 1)` by `theta`).
pub fn rotation_2d_embedded(d: usize, theta: f64) -> Vec<f64> {
    let mut m = vec![0.0; d * d];
    for i in 0..d {
        m[i * d + i] = 1.0;
    }
    if d >= 2 {
        let (s, c) = theta.sin_cos();
        m[0] = c;
        m[1] = -s;
        m[d] = s;
        m[d + 1] = c;
    }
    m
}

/// Builds a `d x d` reflection/Möbius parity flip on axis `0` (`O(d)` non-trivial holonomy).
pub fn mobius_flip_matrix(d: usize) -> Vec<f64> {
    let mut m = vec![0.0; d * d];
    for i in 0..d {
        m[i * d + i] = 1.0;
    }
    m[0] = -1.0;
    m
}

pub fn identity_matrix(d: usize) -> Vec<f64> {
    let mut m = vec![0.0; d * d];
    for i in 0..d {
        m[i * d + i] = 1.0;
    }
    m
}

impl CellularSheaf {
    /// Assembles 0-coboundary operator `delta_0: C^0 -> C^1` of shape `[|E|*d, |V|*d]`.
    /// `(delta_0 x)_e = R_u x_u - R_v x_v`.
    pub fn build_delta0(&self) -> Vec<f64> {
        let d = self.stalk_dim;
        let d0 = self.num_vertices * d;
        let d1 = self.edges.len() * d;
        let mut mat = vec![0.0; d1 * d0];

        for (e_idx, edge) in self.edges.iter().enumerate() {
            let row_base = e_idx * d;
            let col_u = edge.u * d;
            let col_v = edge.v * d;
            for r in 0..d {
                for c in 0..d {
                    mat[(row_base + r) * d0 + (col_u + c)] += edge.r_u[r * d + c];
                    mat[(row_base + r) * d0 + (col_v + c)] -= edge.r_v[r * d + c];
                }
            }
        }
        mat
    }

    /// Assembles 1-coboundary operator `delta_1: C^1 -> C^2` of shape `[|F|*d, |E|*d]`
    /// for trivial edge-to-face identity restrictions on commuting simplicial 2-cells.
    pub fn build_delta1(&self) -> Vec<f64> {
        let d = self.stalk_dim;
        let d1 = self.edges.len() * d;
        let d2 = self.triangles.len() * d;
        let mut mat = vec![0.0; d2 * d1];

        for (f_idx, tri) in self.triangles.iter().enumerate() {
            let row_base = f_idx * d;
            for r in 0..d {
                mat[(row_base + r) * d1 + (tri.e_uv * d + r)] += tri.sign_uv;
                mat[(row_base + r) * d1 + (tri.e_vw * d + r)] += tri.sign_vw;
                mat[(row_base + r) * d1 + (tri.e_uw * d + r)] += tri.sign_uw;
            }
        }
        mat
    }

    /// Computes 0-Sheaf Laplacian `L_F = delta_0^T delta_0` (`[|V|*d, |V|*d]`).
    pub fn build_sheaf_laplacian(&self) -> Vec<f64> {
        let d = self.stalk_dim;
        let d0 = self.num_vertices * d;
        let d1 = self.edges.len() * d;
        let delta0 = self.build_delta0();
        let delta0_t = transpose(&delta0, d1, d0);
        matmul(&delta0_t, d0, d1, &delta0, d0)
    }

    /// Runs full spectral cohomological audit (`H^0` dimension, frustration index `eta = lambda_min(L_F)`,
    /// and cochain complex `||delta_1 delta_0||_F` check).
    pub fn spectral_audit(&self) -> SheafSpectralAudit {
        let d = self.stalk_dim;
        let d0 = self.num_vertices * d;
        let d1 = self.edges.len() * d;
        let delta0 = self.build_delta0();
        let delta0_t = transpose(&delta0, d1, d0);
        let lap0 = matmul(&delta0_t, d0, d1, &delta0, d0);

        let (evals, _) = jacobi_symmetric_eigen(&lap0, d0, 50);
        let tol = 1e-7;
        let h0_dim = evals.iter().filter(|&&lam| lam.abs() <= tol).count();
        let eta = evals.first().copied().unwrap_or(0.0).max(0.0);
        let max_ev = evals.last().copied().unwrap_or(0.0);

        let d1_d0_err = if !self.triangles.is_empty() {
            let d2 = self.triangles.len() * d;
            let delta1 = self.build_delta1();
            let comp = matmul(&delta1, d2, d1, &delta0, d0);
            norm_sq(&comp).sqrt()
        } else {
            0.0
        };

        SheafSpectralAudit {
            d0_dim: d0,
            d1_dim: d1,
            h0_global_section_dim: h0_dim,
            holonomy_frustration_eta: eta,
            max_eigenvalue: max_ev,
            cochain_complex_d1_d0_err: d1_d0_err,
            globally_consistent: h0_dim >= d,
        }
    }

    /// Exact Orthogonal Discrete Hodge Decomposition of an edge 1-cochain `y in C^1(K; F)`:
    /// `y = y_exact (in im delta_0) + y_coexact (in im delta_1^T) + y_harmonic (in ker Delta_1 = H^1)`!
    pub fn hodge_decompose_1cochain(&self, y: &[f64]) -> HodgeDecomposition {
        let d = self.stalk_dim;
        let d0 = self.num_vertices * d;
        let d1 = self.edges.len() * d;
        assert_eq!(y.len(), d1);

        let delta0 = self.build_delta0();
        let delta0_t = transpose(&delta0, d1, d0);
        // Down-1 Laplacian `Delta_1^{down} = delta_0 delta_0^T` whose range is `im(delta_0)`!
        let down1 = matmul(&delta0, d1, d0, &delta0_t, d1);
        let (y_exact, rank_down) = project_onto_psd_range(&down1, d1, y, 1e-7);

        let (y_coexact, rank_up) = if !self.triangles.is_empty() {
            let d2 = self.triangles.len() * d;
            let delta1 = self.build_delta1();
            let delta1_t = transpose(&delta1, d2, d1);
            // Up-1 Laplacian `Delta_1^{up} = delta_1^T delta_1` whose range is `im(delta_1^T)`!
            let up1 = matmul(&delta1_t, d1, d2, &delta1, d1);
            project_onto_psd_range(&up1, d1, y, 1e-7)
        } else {
            (vec![0.0; d1], 0usize)
        };

        let mut y_harm = vec![0.0; d1];
        for i in 0..d1 {
            y_harm[i] = y[i] - y_exact[i] - y_coexact[i];
        }

        let e_ex = norm_sq(&y_exact);
        let e_co = norm_sq(&y_coexact);
        let e_ha = norm_sq(&y_harm);

        let err1 = dot(&y_exact, &y_harm).abs();
        let err2 = dot(&y_exact, &y_coexact).abs();
        let err3 = dot(&y_coexact, &y_harm).abs();
        let max_orth_err = err1.max(err2).max(err3);

        let h1_betti = d1.saturating_sub(rank_down + rank_up);

        HodgeDecomposition {
            exact_cochain: y_exact,
            coexact_cochain: y_coexact,
            harmonic_cochain: y_harm,
            exact_energy: e_ex,
            coexact_energy: e_co,
            harmonic_energy: e_ha,
            orthogonality_max_err: max_orth_err,
            h1_betti_dim: h1_betti,
        }
    }

    /// Runs Sheaf Heat Diffusion `x_{t+1} = x_t - alpha L_F x_t`, measures edgewise harmonic frustration
    /// `|| (delta_0 x)_e ||^2`, surgically excises the peak paradoxical edge, and verifies global consistency!
    pub fn diffuse_and_excise_paradox(&self, x_init: &[f64], steps: usize) -> ParadoxResolutionReport {
        let d = self.stalk_dim;
        let d0 = self.num_vertices * d;
        let d1 = self.edges.len() * d;
        assert_eq!(x_init.len(), d0);

        let audit_before = self.spectral_audit();
        let lap = self.build_sheaf_laplacian();
        let alpha = 0.85 / audit_before.max_eigenvalue.max(1.0);

        let mut x = x_init.to_vec();
        for _ in 0..steps {
            let lx = matvec(&lap, d0, d0, &x);
            for i in 0..d0 {
                x[i] -= alpha * lx[i];
            }
            // Keep state norm normalized so frustrated systems don't decay toward trivial zero vector!
            let nrm = norm_sq(&x).sqrt();
            if nrm > 1e-9 {
                for v in &mut x {
                    *v /= nrm;
                }
            }
        }

        let delta0 = self.build_delta0();
        let disc = matvec(&delta0, d1, d0, &x);
        let energy_before = norm_sq(&disc);

        // Locate edge carrying peak local sheaf coboundary stress
        let mut worst_edge = 0usize;
        let mut worst_stress = -1.0_f64;
        for e_idx in 0..self.edges.len() {
            let slice = &disc[(e_idx * d)..((e_idx + 1) * d)];
            let st = norm_sq(slice);
            if st > worst_stress {
                worst_stress = st;
                worst_edge = e_idx;
            }
        }

        let endpoints = (self.edges[worst_edge].u, self.edges[worst_edge].v);
        let mut repaired_edges = self.edges.clone();
        repaired_edges.remove(worst_edge);
        let repaired_sheaf = CellularSheaf {
            num_vertices: self.num_vertices,
            stalk_dim: d,
            edges: repaired_edges,
            triangles: Vec::new(),
        };

        let audit_after = repaired_sheaf.spectral_audit();
        let lap_after = repaired_sheaf.build_sheaf_laplacian();
        let alpha_after = 0.85 / audit_after.max_eigenvalue.max(1.0);

        let mut x2 = x_init.to_vec();
        for _ in 0..(steps * 2) {
            let lx = matvec(&lap_after, d0, d0, &x2);
            for i in 0..d0 {
                x2[i] -= alpha_after * lx[i];
            }
        }
        let d1_after = repaired_sheaf.edges.len() * d;
        let delta0_after = repaired_sheaf.build_delta0();
        let disc_after = matvec(&delta0_after, d1_after, d0, &x2);
        let energy_after = norm_sq(&disc_after);

        ParadoxResolutionReport {
            eta_before_cut: audit_before.holonomy_frustration_eta,
            residual_energy_before_cut: energy_before,
            excised_edge_index: worst_edge,
            excised_edge_endpoints: endpoints,
            eta_after_cut: audit_after.holonomy_frustration_eta,
            residual_energy_after_cut: energy_after,
            h0_dim_after_cut: audit_after.h0_global_section_dim,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_flat_sheaf_vs_mobius_holonomy_paradox_and_surgical_excision() {
        let d = 2;
        let id = identity_matrix(d);

        // 1. Flat consistent 4-agent ring: 0-1-2-3-0 with identity transports -> H^0 dim == 2, eta == 0!
        let flat_edges = vec![
            SheafEdge { u: 0, v: 1, r_u: id.clone(), r_v: id.clone() },
            SheafEdge { u: 1, v: 2, r_u: id.clone(), r_v: id.clone() },
            SheafEdge { u: 2, v: 3, r_u: id.clone(), r_v: id.clone() },
            SheafEdge { u: 3, v: 0, r_u: id.clone(), r_v: id.clone() },
        ];
        let flat_sheaf = CellularSheaf {
            num_vertices: 4,
            stalk_dim: d,
            edges: flat_edges,
            triangles: Vec::new(),
        };
        let flat_audit = flat_sheaf.spectral_audit();
        assert_eq!(flat_audit.h0_global_section_dim, 2);
        assert!(flat_audit.holonomy_frustration_eta < 1e-12);
        assert!(flat_audit.globally_consistent);

        // 2. Escher / Liar Holonomy Paradox Ring: every edge rotates by +45 deg around 4-cycle
        // Total monodromy around loop = +180 deg (-I != I)! Zero non-trivial global sections exist!
        let rot45 = rotation_2d_embedded(d, std::f64::consts::FRAC_PI_4);
        let paradox_edges = vec![
            SheafEdge { u: 0, v: 1, r_u: rot45.clone(), r_v: id.clone() },
            SheafEdge { u: 1, v: 2, r_u: rot45.clone(), r_v: id.clone() },
            SheafEdge { u: 2, v: 3, r_u: rot45.clone(), r_v: id.clone() },
            SheafEdge { u: 3, v: 0, r_u: rot45, r_v: id },
        ];
        let paradox_sheaf = CellularSheaf {
            num_vertices: 4,
            stalk_dim: d,
            edges: paradox_edges,
            triangles: Vec::new(),
        };
        let p_audit = paradox_sheaf.spectral_audit();
        assert_eq!(p_audit.h0_global_section_dim, 0, "Twisted SO(2) holonomy loop must kill H^0!");
        assert!(p_audit.holonomy_frustration_eta > 0.10);
        assert!(!p_audit.globally_consistent);

        // 3. Surgical Paradox Edge Excision restores exact global consensus (eta -> 0, H^0 dim -> 2)!
        let x0 = vec![1.0, 0.4, -0.5, 0.8, 0.3, -0.9, 0.7, 0.2];
        let res = paradox_sheaf.diffuse_and_excise_paradox(&x0, 90);
        assert!(res.eta_before_cut > 0.10);
        assert!(res.eta_after_cut < 1e-11);
        assert_eq!(res.h0_dim_after_cut, 2);
        assert!(res.residual_energy_after_cut < 1e-8);
    }

    #[test]
    fn test_hodge_decomposition_orthogonality_and_h1_hole_detection() {
        // Simplicial complex with a filled triangle (0,1,2) glued to an unfilled 4-cycle hole (1,2,3,4)!
        // V = 5, E = 6:
        //   e0: 0->1, e1: 1->2, e2: 0->2  (filled by triangle f0: e0 + e1 - e2 = 0)
        //   e3: 2->3, e4: 3->4, e5: 4->1  (unfilled cycle 1->2->3->4->1 => 1D H^1 harmonic hole per stalk dim!)
        let d = 1;
        let id = vec![1.0];
        let edges = vec![
            SheafEdge { u: 0, v: 1, r_u: id.clone(), r_v: id.clone() },
            SheafEdge { u: 1, v: 2, r_u: id.clone(), r_v: id.clone() },
            SheafEdge { u: 0, v: 2, r_u: id.clone(), r_v: id.clone() },
            SheafEdge { u: 2, v: 3, r_u: id.clone(), r_v: id.clone() },
            SheafEdge { u: 3, v: 4, r_u: id.clone(), r_v: id.clone() },
            SheafEdge { u: 4, v: 1, r_u: id.clone(), r_v: id },
        ];
        let triangles = vec![SheafTriangle {
            e_uv: 0,
            e_vw: 1,
            e_uw: 2,
            sign_uv: 1.0,
            sign_vw: 1.0,
            sign_uw: -1.0,
        }];
        let sheaf = CellularSheaf {
            num_vertices: 5,
            stalk_dim: d,
            edges,
            triangles,
        };

        let audit = sheaf.spectral_audit();
        assert!(audit.cochain_complex_d1_d0_err < 1e-13, "delta_1 * delta_0 == 0 identically!");

        // Inject mixed 1-cochain discrepancy with curl on triangle + circulation around unfilled hole!
        let y = vec![0.9, 1.2, -0.4, 1.1, 1.0, 1.3];
        let hodge = sheaf.hodge_decompose_1cochain(&y);

        assert_eq!(hodge.h1_betti_dim, 1, "Exact Betti_1 of filled-triangle + 1-hole graph must be 1");
        assert!(hodge.orthogonality_max_err < 1e-11);
        assert!(hodge.harmonic_energy > 0.25, "Unfilled cycle circulation must appear in harmonic H^1");
        let total = norm_sq(&y);
        let sum_parts = hodge.exact_energy + hodge.coexact_energy + hodge.harmonic_energy;
        assert!((total - sum_parts).abs() < 1e-10, "Pythagorean Hodge energy conservation");
    }
}
