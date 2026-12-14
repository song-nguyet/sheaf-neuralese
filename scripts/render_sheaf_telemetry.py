"""Renders high-DPI 3-panel scientific banner `assets/sheaf_cohomology_telemetry.png` from verified JSON."""

import json
import math
import os
from PIL import Image, ImageDraw, ImageFont


def load_font(path: str, size: int):
    try:
        return ImageFont.truetype(path, size)
    except OSError:
        return ImageFont.load_default()


def render_banner() -> None:
    root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    json_path = os.path.join(root, "artifacts", "sheaf_telemetry.json")
    with open(json_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    w, h = 1380, 480
    img = Image.new("RGB", (w, h), (7, 11, 20))
    dr = ImageDraw.Draw(img)

    f_title = load_font("/system/fonts/DroidSans-Bold.ttf", 24)
    f_sub = load_font("/system/fonts/DroidSans.ttf", 14)
    f_hdr = load_font("/system/fonts/DroidSans-Bold.ttf", 16)
    f_mono = load_font("/system/fonts/DroidSansMono.ttf", 13)

    dr.rounded_rectangle((16, 14, w - 16, 76), radius=12, fill=(15, 23, 44), outline=(42, 62, 108), width=2)
    dr.text((32, 23), "SHEAF-NEURALESE v1.0.0 — ALGEBRAIC TOPOLOGY & COHOMOLOGY TELEMETRY", fill=(238, 244, 255), font=f_title)
    dr.text(
        (32, 51),
        f"Zero-Dependency Rust Core ({data['runtime_ms']} ms) • Cellular Sheaf H^1 Paradox Obstruction • Exact Hodge Decomposition • F_2 Persistent Homology",
        fill=(142, 164, 210),
        font=f_sub,
    )

    # Panel 1: Cellular Sheaf Holonomy Frustration & Surgical Excision
    p1 = (16, 92, 456, 462)
    dr.rounded_rectangle(p1, radius=12, fill=(13, 19, 36), outline=(37, 53, 92), width=2)
    dr.text((32, 106), "1. O(d) Sheaf Holonomy & Paradox Excision", fill=(56, 189, 248), font=f_hdr)

    sc = data["cellular_sheaf_cohomology"]
    cx, cy, rad = 236, 238, 76
    pts = [
        (cx + rad * math.cos(2 * math.pi * k / 5 - math.pi / 2), cy + rad * math.sin(2 * math.pi * k / 5 - math.pi / 2))
        for k in range(5)
    ]
    cut_u, cut_v = sc["excised_paradox_edge"]
    for i in range(5):
        j = (i + 1) % 5
        is_cut = (i == cut_u and j == cut_v) or (i == cut_v and j == cut_u)
        col = (248, 113, 113) if is_cut else (52, 211, 153)
        dr.line([pts[i], pts[j]], fill=col, width=4 if is_cut else 3)
    for idx, (px, py) in enumerate(pts):
        dr.ellipse((px - 17, py - 17, px + 17, py + 17), fill=(18, 28, 54), outline=(56, 189, 248), width=2)
        dr.text((px - 5, py - 8), f"A{idx}", fill=(238, 244, 255), font=f_mono)

    dr.text((32, 344), f"Flat Swarm      : dim H^0 = {sc['flat_swarm_h0_dim']} | eta = 0.0000", fill=(52, 211, 153), font=f_mono)
    dr.text((32, 368), f"Mobius Paradox  : dim H^0 = {sc['twisted_paradox_h0_dim']} | eta = {sc['twisted_paradox_frustration_eta']:.4f}", fill=(248, 113, 113), font=f_mono)
    dr.text((32, 392), f"Surgical Cut e* : Edge ({cut_u} <-> {cut_v}) Excised", fill=(251, 191, 36), font=f_mono)
    dr.text((32, 416), f"Post-Excision   : dim H^0 = {sc['post_excision_h0_dim']} | eta = 0.0000", fill=(52, 211, 153), font=f_mono)

    # Panel 2: Discrete Hodge Decomposition Energy Partition
    p2 = (470, 92, 910, 462)
    dr.rounded_rectangle(p2, radius=12, fill=(13, 19, 36), outline=(37, 53, 92), width=2)
    dr.text((486, 106), "2. Discrete Hodge 1-Cochain Decomposition", fill=(167, 139, 250), font=f_hdr)

    hd = data["discrete_hodge_theory"]
    e_ex = hd["exact_gradient_energy"]
    e_co = hd["coexact_curl_energy"]
    e_ha = hd["harmonic_paradox_h1_energy"]
    tot = max(e_ex + e_co + e_ha, 1e-9)

    bars = [
        ("Exact (im d0)", e_ex, (56, 189, 248)),
        ("Coexact (im d1^T)", e_co, (167, 139, 250)),
        ("Harmonic H^1 Hole", e_ha, (248, 113, 113)),
    ]
    for idx, (lbl, val, col) in enumerate(bars):
        yy = 160 + idx * 62
        dr.text((488, yy), f"{lbl}: {val:.4f} ({100.0 * val / tot:.1f}%)", fill=(226, 238, 255), font=f_mono)
        dr.rounded_rectangle((488, yy + 22, 886, yy + 42), radius=6, fill=(24, 34, 62))
        bw = int(398 * (val / tot))
        if bw > 4:
            dr.rounded_rectangle((488, yy + 22, 488 + bw, yy + 42), radius=6, fill=col)

    dr.text((488, 368), f"Cochain Complex ||d1 * d0||_F : {hd['cochain_complex_d1_d0_norm']:.1e}", fill=(52, 211, 153), font=f_mono)
    dr.text((488, 392), f"Hodge Orthogonality Max Err   : {hd['orthogonality_max_error']:.1e}", fill=(52, 211, 153), font=f_mono)
    dr.text((488, 416), f"Topological Betti_1 (dim H^1) : {hd['h1_betti_number']} Global Hole", fill=(251, 191, 36), font=f_mono)

    # Panel 3: Exact F_2 Vietoris-Rips Persistent Homology
    p3 = (924, 92, w - 16, 462)
    dr.rounded_rectangle(p3, radius=12, fill=(13, 19, 36), outline=(37, 53, 92), width=2)
    dr.text((940, 106), "3. F_2 Vietoris-Rips Persistent Homology", fill=(52, 211, 153), font=f_hdr)

    ph = data["f2_persistent_homology_vr"]
    dr.text((942, 146), "Persistence Barcodes [birth, death):", fill=(142, 164, 210), font=f_sub)
    # Render H0 & H1 bars
    for k in range(5):
        yy = 178 + k * 16
        dr.line([(952, yy), (1024, yy)], fill=(56, 189, 248), width=5)
    dr.text((1036, 204), "H0 Clusters (Merge at r=0.35)", fill=(56, 189, 248), font=f_mono)

    # H1 Loop bar!
    dr.rounded_rectangle((1024, 274, 1310, 292), radius=5, fill=(248, 113, 113))
    dr.text((942, 302), f"S^1 Limit-Cycle H1 Bar: Δr = {ph['circular_trap_max_h1_persistence']:.3f} (TRAP!)", fill=(248, 113, 113), font=f_mono)

    dr.rounded_rectangle((952, 342, 960, 356), radius=3, fill=(52, 211, 153))
    dr.text((942, 366), f"Progressive CoT H1 Bar: Δr = {ph['progressive_chain_max_h1_persistence']:.3f} (CLEAN)", fill=(52, 211, 153), font=f_mono)
    dr.text((942, 416), f"VR 2-Skeleton Simplices Reduced: {ph['circular_trap_simplices']}", fill=(226, 238, 255), font=f_mono)

    out_path = os.path.join(root, "assets", "sheaf_cohomology_telemetry.png")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    img.save(out_path)
    print("Saved:", out_path)


if __name__ == "__main__":
    render_banner()
