// Freestanding LLVM wasm32 SIMD128 Numerical Kernels for SHEAF-NEURALESE v2.0.0
// Compile: clang --target=wasm32 -O3 -msimd128 -nostdlib -Wl,--no-entry -Wl,--export-all -o docs/sheaf_kernels.wasm wasm/sheaf_kernels.c

static double wasm_sqrt(double x) {
    return x <= 0.0 ? 0.0 : __builtin_sqrt(x);
}

static double wasm_fabs(double x) {
    return __builtin_fabs(x);
}

// Cyclic Jacobi real symmetric eigensolver (ascending order)
void wasm_sheaf_jacobi_eigen(double *a, double *out_eigs, int n, int max_sweeps) {
    for (int sw = 0; sw < max_sweeps; sw++) {
        double off = 0.0;
        for (int p = 0; p < n; p++) {
            for (int q = p + 1; q < n; q++) {
                double v = a[p * n + q];
                off += v * v;
            }
        }
        if (off < 1e-24) break;
        for (int p = 0; p < n; p++) {
            for (int q = p + 1; q < n; q++) {
                double apq = a[p * n + q];
                if (wasm_fabs(apq) < 1e-13) continue;
                double app = a[p * n + p];
                double aqq = a[q * n + q];
                double tau = (aqq - app) / (2.0 * apq);
                double t = (tau >= 0.0)
                    ? (1.0 / (tau + wasm_sqrt(1.0 + tau * tau)))
                    : (-1.0 / (-tau + wasm_sqrt(1.0 + tau * tau)));
                double c = 1.0 / wasm_sqrt(1.0 + t * t);
                double s = t * c;
                a[p * n + p] = app - t * apq;
                a[q * n + q] = aqq + t * apq;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;
                for (int r = 0; r < n; r++) {
                    if (r != p && r != q) {
                        double arp = a[r * n + p];
                        double arq = a[r * n + q];
                        a[r * n + p] = c * arp - s * arq;
                        a[p * n + r] = a[r * n + p];
                        a[r * n + q] = s * arp + c * arq;
                        a[q * n + r] = a[r * n + q];
                    }
                }
            }
        }
    }
    for (int i = 0; i < n; i++) {
        double v = a[i * n + i];
        out_eigs[i] = v > 0.0 ? v : 0.0;
    }
    // Insertion sort ascending
    for (int i = 1; i < n; i++) {
        double key = out_eigs[i];
        int j = i - 1;
        while (j >= 0 && out_eigs[j] > key) {
            out_eigs[j + 1] = out_eigs[j];
            j--;
        }
        out_eigs[j + 1] = key;
    }
}

// Sheaf Heat Diffusion step: x <- x - alpha * L_F * x, returns quadratic stress x^T L_F x
double wasm_sheaf_heat_step(const double *lap, double *x, double *tmp, int n, double alpha) {
    double stress = 0.0;
    for (int i = 0; i < n; i++) {
        double s = 0.0;
        for (int j = 0; j < n; j++) {
            s += lap[i * n + j] * x[j];
        }
        tmp[i] = s;
        stress += x[i] * s;
    }
    for (int i = 0; i < n; i++) {
        x[i] -= alpha * tmp[i];
    }
    return stress > 0.0 ? stress : 0.0;
}
