# SHEAF-NEURALESE — Cellular Sheaf Cohomology & Topological Paradox Engine for Latent AI Swarms

> 📖 **[Sheaf-Neuralese Explained — scientific explainer EN/VI / Giải thích khoa học song ngữ](https://song-nguyet.github.io/sheaf-neuralese-explained.html)** · [mirror](https://song-nguyet.github.io/sheaf-neuralese/explained.html)

> **Zenodo DOI:** [`10.5281/zenodo.25467753`](https://doi.org/10.5281/zenodo.25467753) (record version `2.0.0`; archived from the archive-only patch release `v2.0.1`).

<p align="center">
  <a href="https://github.com/song-nguyet/sheaf-neuralese/actions"><img src="https://img.shields.io/github/actions/workflow/status/song-nguyet/sheaf-neuralese/ci.yml?branch=main&label=Algebraic%20Topology%20Rust%20CI" alt="CI Status" /></a>
  <a href="https://song-nguyet.github.io/sheaf-neuralese/"><img src="https://img.shields.io/badge/Live%20Topology%20Studio-GitHub%20Pages-a78bfa" alt="Live Studio" /></a>
  <img src="https://img.shields.io/badge/Release-v2.0.0%20(WASM%20SIMD%20%2B%20Multi--OS%20%2B%20PDF)-10b981" alt="v2.0.0" />
  <img src="https://img.shields.io/badge/Rust%20Core-Zero%20External%20Crates-fbbf24" alt="Zero External Crates" />
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-38bdf8" alt="MIT License" /></a>
</p>

<p align="center">
  <img src="assets/sheaf_cohomology_telemetry.png" alt="Sheaf-Neuralese Verified Algebraic Topology Telemetry" width="100%" />
</p>

<p align="center">
  <b>Why Pairwise-Consistent AI Agents Still Hallucinate Globally — Solved via Cellular Sheaf Cohomology $H^1(\mathcal{K}; \mathcal{F})$ &amp; $\mathbb{F}_2$ Persistent Homology.</b><br/>
  <a href="https://song-nguyet.github.io/sheaf-neuralese/"><b>🚀 Launch Interactive Sheaf Hodge &amp; Persistent Homology Studio</b></a> •
  <a href="https://song-nguyet.github.io/"><b>🌐 @song-nguyet Unified Hub</b></a> •
  <a href="#giải-thích-chi-tiết-bằng-tiếng-việt"><b>🇻🇳 Tiếng Việt</b></a>
</p>

> **Part IV of the Post-Language Scientific AI ecosystem (`@song-nguyet` — [Unified Hub](https://song-nguyet.github.io/)):**
> Sibling repositories (full 13-repo table at the hub): [`neuralese-sdk`](https://github.com/song-nguyet/neuralese-sdk) · [`neuralese-pocket-lab`](https://github.com/song-nguyet/neuralese-pocket-lab) · [`universal-cognitive-bus`](https://github.com/song-nguyet/universal-cognitive-bus) · [`neuralese-stego-sspj`](https://github.com/song-nguyet/neuralese-stego-sspj) · [`holoneuralese`](https://github.com/song-nguyet/holoneuralese) · [`axiom-latentshark`](https://github.com/song-nguyet/axiom-latentshark) · [`jko-neuralese`](https://github.com/song-nguyet/jko-neuralese) · [`koopman-neuralese`](https://github.com/song-nguyet/koopman-neuralese) · [`quantum-fisher-neuralese`](https://github.com/song-nguyet/quantum-fisher-neuralese) · [`yang-mills-rg-neuralese`](https://github.com/song-nguyet/yang-mills-rg-neuralese) · [`ads-cft-neuralese`](https://github.com/song-nguyet/ads-cft-neuralese) · [`category-topos-neuralese`](https://github.com/song-nguyet/category-topos-neuralese)
> **📋 Evidence status (Baseline 2026):** claim IDs, seeds, artifacts and limits live in the [claims ledger](https://github.com/song-nguyet/song-nguyet.github.io/blob/main/CLAIMS.md); rerun instructions in [REPRO.md](https://github.com/song-nguyet/song-nguyet.github.io/blob/main/REPRO.md). **External independent reproductions: 0** (2026-12-16). This repository is measured evidence for **C10**; its committed `artifacts/sheaf_telemetry.json` covers the synthetic 3-cycle validation, while the real 3-LLM cycle measurement (`0.8924`) lives in `jko-neuralese/artifacts/pentalogy_3llm_empirical.json`. Neither is a semantic truth metric.

## What's New in `v2.0.0`

- **Polar Procrustes $O(d)$ Learner (`crates/sheaf-core/src/procrustes_learner.rs`):** recovers exact orthogonal connection transport on synthetic $O(d)$ sheaves and supports the real 3-LLM cycle holonomy measurement (`0.8924` normalized curvature, C10).
- **LLVM `wasm32` SIMD128 kernel, multi-OS native binaries, and compiled LaTeX paper** — `Sheaf_Neuralese_Paper_v2.0.pdf` is attached to the [v2.0.0 release](https://github.com/song-nguyet/sheaf-neuralese/releases/tag/v2.0.0).
- **Quickstart unchanged:** the zero-dependency Rust algebraic-topology core and CLI verification below remain the canonical test path.

---

## 1. The Mathematical Frontier: Cohomological Obstructions to Global Reasoning

When $N$ autonomous AI agents exchange continuous latent representations along a communication graph $\mathcal{K} = (V, E, F)$ via orthogonal alignment maps $\mathcal{F}_{v \trianglelefteq e} \in O(d)$, **local pairwise agreement along every open path does NOT guarantee a coherent global world-model**. Just as an Escher staircase or Möbius bundle is locally flat everywhere yet globally impossible, non-trivial cycle holonomy ($\prod_{e \in \gamma} \mathcal{F}_{v \trianglelefteq e}^{-1}\mathcal{F}_{u \trianglelefteq e} \neq I$) creates an irreducible cohomological obstruction in **$H^1(\mathcal{K}; \mathcal{F})$**.

**SHEAF-NEURALESE** implements a **zero-external-crate native Rust algebraic topology & differential geometry engine**:

1. **$O(d)$ Cellular Sheaf Laplacian & Surgical Paradox Excision (`crates/sheaf-core/src/sheaf_hodge.rs`):**
   - Assembles exact coboundary operators $\delta_0: C^0 \to C^1$ and $\delta_1: C^1 \to C^2$ ($\|\delta_1 \delta_0\|_F < 10^{-13}$) and the Sheaf Laplacian $L_{\mathcal{F}} = \delta_0^\top \delta_0$.
   - Global sections correspond to $\ker(L_{\mathcal{F}}) = H^0(\mathcal{K}; \mathcal{F})$, while the **Holonomy Frustration Index** $\eta(\mathcal{K}) = \lambda_{\min}(L_{\mathcal{F}}) > 0$ certifies global logical impossibility.
   - **Sheaf Heat Diffusion & Surgical Paradox Edge Excision** pinpoints the peak harmonic stress edge $e^\star = \arg\max_e \|(\delta_0 x)_e\|_2^2$, excises $e^\star$, and restores exact global consistency ($\eta \to 0, \dim H^0 = d$).
2. **Exact Discrete Hodge Decomposition (`hodge_decompose_1cochain`):**
   - Orthogonally splits any multi-agent discrepancy 1-cochain $y \in C^1(\mathcal{K}; \mathcal{F})$ into:
     $$C^1(\mathcal{K}; \mathcal{F}) = \underbrace{\operatorname{im}(\delta_0)}_{\text{Exact Local Gradient}} \oplus \underbrace{\operatorname{im}(\delta_1^\top)}_{\text{Coexact 3-Agent Curl}} \oplus \underbrace{\ker(\Delta_1) \cong H^1(\mathcal{K}; \mathcal{F})}_{\text{Irreducible Global Paradox}}$$
     verified to inner-product orthogonality `< 1e-12`.
3. **Exact $\mathbb{F}_2$ Vietoris–Rips Persistent Homology (`crates/sheaf-core/src/persistent_homology.rs`):**
   - Constructs the filtered Vietoris–Rips 2-skeleton $\operatorname{VR}_\epsilon(X)$ over a sequence of latent reasoning states and performs **exact $\mathbb{F}_2$ boundary matrix left-to-right column reduction** to extract $H_0$ and $H_1$ persistence barcodes $[b_k, d_k)$, catching $S^1$ circular reasoning limit-cycle traps long before surface token repetition occurs.

---

## 2. Quickstart

```bash
git clone https://github.com/song-nguyet/sheaf-neuralese.git
cd sheaf-neuralese

# Run all zero-dependency native Rust algebraic topology unit tests
cargo test --release

# Build CLI & generate verified telemetry JSON
cargo build --release
./target/release/sheaf-cli verify-all ./artifacts
```

---

## Giải Thích Chi Tiết Bằng Tiếng Việt

**SHEAF-NEURALESE (`v2.0.0`)** là mảnh ghép thứ 4 (độ khó toán học 10/10) trong **hệ sinh thái 13 repo Khoa học AI Hậu-Ngôn-Ngữ `@song-nguyet`**, giải quyết bài toán nền tảng nhất của suy luận đa tác tử: **Tại sao từng cặp AI nói chuyện với nhau đều hợp lý cục bộ, nhưng tổng thể cả bầy đàn lại rơi vào nghịch lý toàn cục hoặc kẹt trong vòng lặp suy luận vô tận?**

1. **Đối đồng điều Bó Tế bào $H^1(\mathcal{K}; \mathcal{F})$ & Toán tử Sheaf Laplacian (`sheaf_hodge.rs`):**
   - Mô hình hóa mạng lưới Agent thành một **Bó Vector (*Cellular Sheaf*)** với các ánh xạ hạn chế trực giao $O(d)$. Nghiệm đồng thuận toàn cục chính là hạt nhân $\ker(L_{\mathcal{F}}) = H^0(\mathcal{K}; \mathcal{F})$. Khi tích holonomy quanh một chu trình bị xoắn (như dải Möbius hay cầu thang Escher), giá trị riêng nhỏ nhất $\eta = \lambda_{\min}(L_{\mathcal{F}}) > 0$ chứng minh **không tồn tại bất kỳ thế giới quan nhất quán nào**. Thuật toán khuếch tán nhiệt bó tự động khoanh vùng cạnh nghịch lý cực đại $e^\star$ và phẫu thuật cắt bỏ để khôi phục đồng thuận toàn cục ($\eta \to 0$).
2. **Phân rã Trực giao Hodge Rời rạc (`C¹ = Exact ⊕ Coexact ⊕ Harmonic H¹`):**
   - Tách mọi bất đồng trong mạng AI thành 3 thành phần trực giao tuyệt đối (`sai số < 1e-12`): bất đồng cục bộ tự triệt tiêu được ($\operatorname{im} \delta_0$), xoáy tam giác 3 bên ($\operatorname{im} \delta_1^\top$), và lỗ hổng nghịch lý toàn cục không thể khử ($\ker \Delta_1 \cong H^1$).
3. **Đồng điều Bền vững Vietoris–Rips trên Trường Hữu hạn $\mathbb{F}_2$ (`persistent_homology.rs`):**
   - Khử cột ma trận biên đơn hình chính xác trên $\mathbb{F}_2$ để trích xuất mã vạch $H_0, H_1$, bắt gọn các **bẫy suy luận lòng vòng ($S^1$ Limit-Cycle Trap)** trong không gian tiềm ẩn ngay trước khi mô hình kịp lặp chữ ở đầu ra.

## License
MIT License — see [LICENSE](LICENSE).
