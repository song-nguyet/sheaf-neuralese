use std::fs;
use std::path::Path;

#[test]
fn telemetry_discloses_synthetic_fixture_scope() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../artifacts/sheaf_telemetry.json");
    let text = fs::read_to_string(&path).expect("committed telemetry artifact must be readable");
    assert!(text.contains("\"claim_scope\": \"synthetic_5_agent_o3_mobius_hodge_and_f2_vr_fixtures_not_llm_measurements\""));
}
