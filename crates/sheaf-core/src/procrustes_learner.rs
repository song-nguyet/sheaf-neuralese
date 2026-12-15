//! Data-Driven `O(d)` Orthogonal Sheaf Restriction Learner via Polar / Procrustes Decomposition.
//!
//! Learns orthogonal transport matrices `Q in O(d)` minimizing `||X_u Q^T - X_v||_F^2`
//! directly from paired multi-agent latent observations in zero-dependency Rust!

use crate::linalg::{jacobi_symmetric_eigen, matmul, transpose};

/// Solves Orthogonal Procrustes `min_{Q in O(d)} ||X_u Q^T - X_v||_F^2` for `X_u, X_v: [N x d]`
/// via Polar Decomposition `Q = M (M^T M)^{-1/2}` where `M = X_v^T X_u`.
pub fn learn_orthogonal_transport_od(x_u: &[f64], x_v: &[f64], n_samples: usize, d: usize) -> Vec<f64> {
    assert_eq!(x_u.len(), n_samples * d);
    assert_eq!(x_v.len(), n_samples * d);
    let xv_t = transpose(x_v, n_samples, d);
    let m = matmul(&xv_t, d, n_samples, x_u, d); // [d x d]
    let mt = transpose(&m, d, d);
    let mtm = matmul(&mt, d, d, &m, d); // [d x d] symmetric PSD!

    let (evals, evecs) = jacobi_symmetric_eigen(&mtm, d, 50);
    // Construct (M^T M)^{-1/2} = V diag(1 / sqrt(lambda_i)) V^T
    let mut inv_sqrt = vec![0.0; d * d];
    for col in 0..d {
        let scale = 1.0 / evals[col].max(1e-12).sqrt();
        for r in 0..d {
            for c in 0..d {
                inv_sqrt[r * d + c] += scale * evecs[r * d + col] * evecs[c * d + col];
            }
        }
    }
    matmul(&m, d, d, &inv_sqrt, d)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sheaf_hodge::rotation_2d_embedded;

    #[test]
    fn test_polar_procrustes_recovers_exact_od_connection_transport() {
        let d = 3;
        let n = 48;
        let mut q_true = rotation_2d_embedded(d, 0.73);
        q_true[8] = -1.0; // Non-orientable O(3) reflection + rotation!

        let mut x_u = vec![0.0; n * d];
        for i in 0..n {
            x_u[i * d] = ((i as f64) * 1.13).sin();
            x_u[i * d + 1] = ((i as f64) * 0.79).cos();
            x_u[i * d + 2] = ((i as f64) * 1.91).sin() * 0.8;
        }
        let qt = transpose(&q_true, d, d);
        let x_v = matmul(&x_u, n, d, &qt, d);

        let q_est = learn_orthogonal_transport_od(&x_u, &x_v, n, d);
        let max_err = q_est
            .iter()
            .zip(q_true.iter())
            .map(|(a, b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        assert!(max_err < 1e-10, "Expected < 1e-10 O(d) recovery error, got {max_err}");
    }
}
