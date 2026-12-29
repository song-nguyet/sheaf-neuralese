use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use sheaf_core::persistent_homology::compute_vr_persistent_homology;
use sheaf_core::sheaf_hodge::{
    identity_matrix, rotation_2d_embedded, CellularSheaf, SheafEdge, SheafTriangle,
};

fn run_full_verification(out_dir: PathBuf) -> Result<(), String> {
    let t0 = Instant::now();
    fs::create_dir_all(&out_dir).map_err(|e| e.to_string())?;

    // 1. Consistent vs Twisted Holonomy Paradox 5-Agent Swarm (d = 3 latent stalk)
    let d = 3;
    let id = identity_matrix(d);
    let mut rot_paradox = rotation_2d_embedded(d, std::f64::consts::PI / 5.0);
    rot_paradox[8] = -1.0; // Odd-cycle O(3) Mobius orientation reversal ((-1)^5 = -1 != +1 => H^0 = 0, eta = 0.381966!)

    let flat_edges: Vec<SheafEdge> = (0..5)
        .map(|i| SheafEdge {
            u: i,
            v: (i + 1) % 5,
            r_u: id.clone(),
            r_v: id.clone(),
        })
        .collect();
    let flat_sheaf = CellularSheaf {
        num_vertices: 5,
        stalk_dim: d,
        edges: flat_edges,
        triangles: Vec::new(),
    };
    let flat_audit = flat_sheaf.spectral_audit();

    let twisted_edges: Vec<SheafEdge> = (0..5)
        .map(|i| SheafEdge {
            u: i,
            v: (i + 1) % 5,
            r_u: rot_paradox.clone(),
            r_v: id.clone(),
        })
        .collect();
    let paradox_sheaf = CellularSheaf {
        num_vertices: 5,
        stalk_dim: d,
        edges: twisted_edges,
        triangles: Vec::new(),
    };
    let paradox_audit = paradox_sheaf.spectral_audit();

    let x_init: Vec<f64> = (0..(5 * d)).map(|k| ((k as f64) * 1.37).cos()).collect();
    let excision = paradox_sheaf.diffuse_and_excise_paradox(&x_init, 100);

    // 2. Discrete Hodge Decomposition on 2-Complex with Filled Triangle + Unfilled Hole
    let id1 = vec![1.0];
    let hodge_sheaf = CellularSheaf {
        num_vertices: 5,
        stalk_dim: 1,
        edges: vec![
            SheafEdge { u: 0, v: 1, r_u: id1.clone(), r_v: id1.clone() },
            SheafEdge { u: 1, v: 2, r_u: id1.clone(), r_v: id1.clone() },
            SheafEdge { u: 0, v: 2, r_u: id1.clone(), r_v: id1.clone() },
            SheafEdge { u: 2, v: 3, r_u: id1.clone(), r_v: id1.clone() },
            SheafEdge { u: 3, v: 4, r_u: id1.clone(), r_v: id1.clone() },
            SheafEdge { u: 4, v: 1, r_u: id1.clone(), r_v: id1 },
        ],
        triangles: vec![SheafTriangle {
            e_uv: 0,
            e_vw: 1,
            e_uw: 2,
            sign_uv: 1.0,
            sign_vw: 1.0,
            sign_uw: -1.0,
        }],
    };
    let hodge_audit = hodge_sheaf.spectral_audit();
    let hodge_dec = hodge_sheaf.hodge_decompose_1cochain(&[0.8, 1.3, -0.5, 1.2, 1.1, 1.4]);

    // 3. Exact F_2 Vietoris-Rips Persistent Homology (H_0, H_1) on Circular Trap vs Progressive Chain
    let n_pts = 18;
    let loop_traj: Vec<Vec<f64>> = (0..n_pts)
        .map(|k| {
            let th = 2.0 * std::f64::consts::PI * (k as f64) / (n_pts as f64);
            vec![th.cos(), th.sin(), 0.04 * (2.0 * th).cos(), 0.02 * th.sin()]
        })
        .collect();
    let chain_traj: Vec<Vec<f64>> = (0..n_pts)
        .map(|k| {
            let t = (k as f64) * 0.24;
            vec![t, 0.18 * t.sin(), 0.09 * t, 0.0]
        })
        .collect();

    let ph_loop = compute_vr_persistent_homology(&loop_traj, 2.0, 0.55);
    let ph_chain = compute_vr_persistent_homology(&chain_traj, 2.0, 0.55);
    let ms = t0.elapsed().as_secs_f64() * 1000.0;

    let report = format!(
        "{{\n  \"engine\": \"SHEAF-NEURALESE v2.0.0 Zero-Dependency Rust Algebraic Topology Core\",\n  \"runtime_ms\": {:.2},\n  \"claim_scope\": \"synthetic_5_agent_o3_mobius_hodge_and_f2_vr_fixtures_not_llm_measurements\",\n  \"cellular_sheaf_cohomology\": {{\n    \"flat_swarm_h0_dim\": {},\n    \"flat_swarm_eta\": {:.12},\n    \"twisted_paradox_h0_dim\": {},\n    \"twisted_paradox_frustration_eta\": {:.6},\n    \"excised_paradox_edge\": [{}, {}],\n    \"post_excision_eta\": {:.12},\n    \"post_excision_h0_dim\": {},\n    \"post_excision_residual_energy\": {:.12}\n  }},\n  \"discrete_hodge_theory\": {{\n    \"cochain_complex_d1_d0_norm\": {:.14},\n    \"h1_betti_number\": {},\n    \"exact_gradient_energy\": {:.6},\n    \"coexact_curl_energy\": {:.6},\n    \"harmonic_paradox_h1_energy\": {:.6},\n    \"orthogonality_max_error\": {:.14}\n  }},\n  \"f2_persistent_homology_vr\": {{\n    \"circular_trap_simplices\": {},\n    \"circular_trap_max_h1_persistence\": {:.5},\n    \"circular_trap_detected\": {},\n    \"progressive_chain_max_h1_persistence\": {:.5},\n    \"progressive_chain_detected\": {}\n  }}\n}}\n",
        ms,
        flat_audit.h0_global_section_dim,
        flat_audit.holonomy_frustration_eta,
        paradox_audit.h0_global_section_dim,
        paradox_audit.holonomy_frustration_eta,
        excision.excised_edge_endpoints.0,
        excision.excised_edge_endpoints.1,
        excision.eta_after_cut,
        excision.h0_dim_after_cut,
        excision.residual_energy_after_cut,
        hodge_audit.cochain_complex_d1_d0_err,
        hodge_dec.h1_betti_dim,
        hodge_dec.exact_energy,
        hodge_dec.coexact_energy,
        hodge_dec.harmonic_energy,
        hodge_dec.orthogonality_max_err,
        ph_loop.num_simplices,
        ph_loop.max_h1_loop_persistence,
        ph_loop.h1_topological_loop_detected,
        ph_chain.max_h1_loop_persistence,
        ph_chain.h1_topological_loop_detected
    );

    fs::write(out_dir.join("sheaf_telemetry.json"), &report).map_err(|e| e.to_string())?;
    println!("{report}");
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let dir = args
        .get(2)
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("artifacts"));
    if let Err(e) = run_full_verification(dir) {
        eprintln!("Error: {e}");
        std::process::exit(1);
    }
}
