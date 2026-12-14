//! Zero-dependency Dense Linear Algebra, Cyclic Jacobi Symmetric Eigensolver & Moore-Penrose Pseudoinverse.

/// Computes all eigenvalues and orthonormal eigenvectors of an `n x n` real symmetric matrix `mat`
/// using classical cyclic Jacobi rotations.
/// Returns `(eigenvalues_ascending, eigenvectors_col_major_flat)` where column `k` (`vecs[i * n + k]`)
/// corresponds to `eigenvalues[k]`.
pub fn jacobi_symmetric_eigen(mat: &[f64], n: usize, max_sweeps: usize) -> (Vec<f64>, Vec<f64>) {
    assert_eq!(mat.len(), n * n);
    let mut a = mat.to_vec();
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }

    for _ in 0..max_sweeps {
        let mut off_norm = 0.0;
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                off_norm += apq * apq;
            }
        }
        if off_norm < 1e-24 {
            break;
        }

        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq.abs() < 1e-14 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                a[p * n + p] = app - t * apq;
                a[q * n + q] = aqq + t * apq;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;

                for r in 0..n {
                    if r != p && r != q {
                        let arp = a[r * n + p];
                        let arq = a[r * n + q];
                        a[r * n + p] = c * arp - s * arq;
                        a[p * n + r] = a[r * n + p];
                        a[r * n + q] = s * arp + c * arq;
                        a[q * n + r] = a[r * n + q];
                    }
                }

                for r in 0..n {
                    let vrp = v[r * n + p];
                    let vrq = v[r * n + q];
                    v[r * n + p] = c * vrp - s * vrq;
                    v[r * n + q] = s * vrp + c * vrq;
                }
            }
        }
    }

    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| {
        a[i * n + i]
            .partial_cmp(&a[j * n + j])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut eigvals = Vec::with_capacity(n);
    let mut eigvecs = vec![0.0; n * n]; // row-major: eigvecs[row * n + col]
    for (new_col, &old_col) in order.iter().enumerate() {
        eigvals.push(a[old_col * n + old_col]);
        for row in 0..n {
            eigvecs[row * n + new_col] = v[row * n + old_col];
        }
    }
    (eigvals, eigvecs)
}

/// Matrix-matrix multiplication `C = A * B` for `A: [m x k]`, `B: [k x n]`.
pub fn matmul(a: &[f64], m: usize, k: usize, b: &[f64], n: usize) -> Vec<f64> {
    assert_eq!(a.len(), m * k);
    assert_eq!(b.len(), k * n);
    let mut c = vec![0.0; m * n];
    for i in 0..m {
        for p in 0..k {
            let aip = a[i * k + p];
            if aip == 0.0 {
                continue;
            }
            for j in 0..n {
                c[i * n + j] += aip * b[p * n + j];
            }
        }
    }
    c
}

/// Transpose of `A: [m x n]` -> `A^T: [n x m]`.
pub fn transpose(a: &[f64], m: usize, n: usize) -> Vec<f64> {
    assert_eq!(a.len(), m * n);
    let mut at = vec![0.0; n * m];
    for i in 0..m {
        for j in 0..n {
            at[j * m + i] = a[i * n + j];
        }
    }
    at
}

/// Matrix-vector product `y = A * x` for `A: [m x n]`, `x: [n]`.
pub fn matvec(a: &[f64], m: usize, n: usize, x: &[f64]) -> Vec<f64> {
    assert_eq!(a.len(), m * n);
    assert_eq!(x.len(), n);
    let mut y = vec![0.0; m];
    for i in 0..m {
        let mut s = 0.0;
        for j in 0..n {
            s += a[i * n + j] * x[j];
        }
        y[i] = s;
    }
    y
}

/// Applies the orthogonal projector onto `im(B)` where `B: [m x k]`, i.e., `P_{im(B)} y = B (B^T B)^+ B^T y`
/// or equivalently via symmetric PSD operator `M = B B^T: [m x m]`, `P_{im(M)} y = sum_{lambda_i > tol} (u_i^T y) u_i`!
pub fn project_onto_psd_range(psd_mat: &[f64], n: usize, y: &[f64], tol: f64) -> (Vec<f64>, usize) {
    let (evals, evecs) = jacobi_symmetric_eigen(psd_mat, n, 45);
    let mut out = vec![0.0; n];
    let mut rank = 0usize;
    for col in 0..n {
        if evals[col] > tol {
            rank += 1;
            let mut dot = 0.0;
            for r in 0..n {
                dot += evecs[r * n + col] * y[r];
            }
            for r in 0..n {
                out[r] += dot * evecs[r * n + col];
            }
        }
    }
    (out, rank)
}

pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

pub fn norm_sq(a: &[f64]) -> f64 {
    dot(a, a)
}
