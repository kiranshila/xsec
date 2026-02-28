use crate::geometry::Geometry;
use std::f64::consts::{E, PI};

const C_0: f64 = 299_792_458.0;
const ETA_0: f64 = 4.0 * PI * 1e-7 * C_0; // μ₀c₀ = 376.730313461… Ω

pub struct HammerstadJensen {
    pub z0: f64,
    pub eps_eff: f64,
    pub c: f64,
    pub l: f64,
}

/// Free-space characteristic impedance for width ratio u.
fn z_l1(u: f64) -> f64 {
    let f_u = 6.0 + (2.0 * PI - 6.0) * (-(30.666_f64 / u).powf(0.7528)).exp();
    (ETA_0 / (2.0 * PI)) * (f_u / u + (1.0 + (2.0 / u).powi(2)).sqrt()).ln()
}

pub fn hammerstad_jensen(geom: &Geometry) -> Option<HammerstadJensen> {
    // Only valid for microstrip (lower_air_gap ≈ 0)
    if geom.lower_air_gap > geom.substrate_thickness * 1e-6 {
        return None;
    }

    let w = geom.strip_width;
    let h = geom.substrate_thickness;
    let t = geom.strip_thickness;
    let eps_r = geom.substrate_material.epsilon_r;
    let u = w / h;
    let t_h = t / h;

    // Thickness corrections (Wheeler via Hammerstad-Jensen)
    let (u1, ur) = if t_h > 0.0 {
        let du1 = (t_h / PI) * (1.0 + 4.0 * E / t_h * (6.517 * u).sqrt().tanh().powi(2)).ln();
        let dur = du1 * (1.0 + 1.0 / (eps_r - 1.0).sqrt().cosh()) / 2.0;
        (u + du1, u + dur)
    } else {
        (u, u)
    };

    // Effective dielectric constant
    let a_ur = 1.0
        + (1.0 / 49.0) * ((ur.powi(4) + (ur / 52.0).powi(2)) / (ur.powi(4) + 0.432)).ln()
        + (1.0 / 18.7) * (1.0 + (ur / 18.1).powi(3)).ln();
    let b_er = 0.564 * ((eps_r - 0.9) / (eps_r + 3.0)).powf(0.053);
    let eps_eff_base =
        (eps_r + 1.0) / 2.0 + (eps_r - 1.0) / 2.0 * (1.0 + 10.0 / ur).powf(-a_ur * b_er);

    // Final results
    let z0 = z_l1(ur) / eps_eff_base.sqrt();
    let eps_eff = eps_eff_base * (z_l1(u1) / z_l1(ur)).powi(2);
    let c = eps_eff.sqrt() / (C_0 * z0);
    let l = z0 * eps_eff.sqrt() / C_0;

    Some(HammerstadJensen { z0, eps_eff, c, l })
}

pub fn print_comparison(
    hj: &HammerstadJensen,
    fdm_z0: f64,
    fdm_eps_eff: f64,
    fdm_c: f64,
    fdm_l: f64,
) {
    let pct = |fdm: f64, anal: f64| (fdm - anal) / anal * 100.0;
    println!("\nHammerstad-Jensen Analytical Comparison");
    println!("  {:>10}  {:>12}  {:>12}  {:>8}", "", "FDM", "H-J", "Δ%");
    println!(
        "  {:>10}  {:>12.4}  {:>12.4}  {:>+8.2}%",
        "Z0 (Ω)",
        fdm_z0,
        hj.z0,
        pct(fdm_z0, hj.z0)
    );
    println!(
        "  {:>10}  {:>12.4}  {:>12.4}  {:>+8.2}%",
        "εeff",
        fdm_eps_eff,
        hj.eps_eff,
        pct(fdm_eps_eff, hj.eps_eff)
    );
    println!(
        "  {:>10}  {:>12.6}  {:>12.6}  {:>+8.2}%",
        "C (pF/m)",
        fdm_c * 1e12,
        hj.c * 1e12,
        pct(fdm_c, hj.c)
    );
    println!(
        "  {:>10}  {:>12.6}  {:>12.6}  {:>+8.2}%",
        "L (nH/m)",
        fdm_l * 1e9,
        hj.l * 1e9,
        pct(fdm_l, hj.l)
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::Material;
    use crate::geometry::Geometry;

    fn microstrip_geom(w: f64, h: f64, t: f64, eps_r: f64) -> Geometry {
        Geometry {
            strip_width: w,
            strip_thickness: t,
            strip_material: Material::copper(),
            substrate_thickness: h,
            substrate_material: Material::dielectric(eps_r, 0.0),
            upper_air_gap: 10.0 * h,
            lower_air_gap: 0.0,
            enclosure_width: 20.0 * w,
            enclosure_material: Material::aluminum(),
            strip_plating: vec![],
            enclosure_plating: vec![],
        }
    }

    // Reference values from Hammerstad-Jensen 1980, cross-validated against
    // scikit-rf mline.py, Qucs, and MATLAB implementations.
    // Zero thickness, quasi-static.
    // (w_over_h, eps_r, expected_z0, expected_eps_eff)
    const HJ_REFERENCE: &[(f64, f64, f64, f64)] = &[
        (0.1, 1.0, 262.7584295753, 1.000000000000),
        (0.1, 2.2, 202.6849418189, 1.680623166958),
        (0.1, 4.4, 153.9469535516, 2.913205471332),
        (0.1, 9.6, 108.9442333116, 5.817077117401),
        (0.1, 10.0, 106.9122746612, 6.040295365293),
        (0.1, 12.9, 94.9486220523, 7.658363610864),
        (0.5, 1.0, 166.6997986432, 1.000000000000),
        (0.5, 2.2, 126.7336907043, 1.730158877881),
        (0.5, 4.4, 95.4533702055, 3.049914164464),
        (0.5, 9.6, 67.1805935227, 6.157188898854),
        (0.5, 10.0, 65.9144412894, 6.396008026034),
        (0.5, 12.9, 58.4745864716, 8.127104276750),
        (1.0, 1.0, 126.4238651352, 1.000000000000),
        (1.0, 2.2, 94.9630640093, 1.772346736893),
        (1.0, 4.4, 71.0311136642, 3.167822797750),
        (1.0, 9.6, 49.7685783577, 6.452791863680),
        (1.0, 10.0, 48.8226495563, 6.705257162286),
        (1.0, 12.9, 43.2733952711, 8.535248781243),
        (2.0, 1.0, 89.0289302112, 1.000000000000),
        (2.0, 2.2, 65.7273203065, 1.834722794508),
        (2.0, 4.4, 48.6857681331, 3.343938310019),
        (2.0, 9.6, 33.8999290793, 6.897071534855),
        (2.0, 10.0, 33.2481107054, 7.170152056712),
        (2.0, 12.9, 29.4327301689, 9.149581116253),
        (5.0, 1.0, 49.3679067359, 1.000000000000),
        (5.0, 2.2, 35.4700212889, 1.937164615827),
        (5.0, 4.4, 25.8880407329, 3.636562528315),
        (5.0, 9.6, 17.8600753028, 7.640518904223),
        (5.0, 10.0, 17.5108662351, 7.948298430066),
        (5.0, 12.9, 15.4733783869, 10.179328598891),
        (10.0, 1.0, 29.0207354934, 1.000000000000),
        (10.0, 2.2, 20.4392155237, 2.015990046076),
        (10.0, 4.4, 14.7637196305, 3.863894424671),
        (10.0, 9.6, 10.1212426605, 8.221463916839),
        (10.0, 10.0, 9.9211187514, 8.556487767380),
        (10.0, 12.9, 8.7560080992, 10.985112793108),
    ];

    #[test]
    fn hj_reference_table() {
        // H-J claims 0.01% for W/h<=1, 0.03% for W/h<=1000.
        // These are closed-form f64 evaluations of the same formulas,
        // so we should match to ~1e-10 relative error.
        let tol = 1e-8;
        for &(u, eps_r, z0_ref, eps_eff_ref) in HJ_REFERENCE {
            let geom = microstrip_geom(u * 1e-3, 1e-3, 0.0, eps_r);
            let hj = hammerstad_jensen(&geom).unwrap();
            let z0_err = (hj.z0 - z0_ref).abs() / z0_ref;
            let ee_err = if eps_eff_ref == 1.0 {
                (hj.eps_eff - 1.0).abs()
            } else {
                (hj.eps_eff - eps_eff_ref).abs() / eps_eff_ref
            };
            assert!(
                z0_err < tol,
                "Z0 mismatch at u={}, eps_r={}: got {:.12}, ref {:.12} (err {:.2e})",
                u,
                eps_r,
                hj.z0,
                z0_ref,
                z0_err
            );
            assert!(
                ee_err < tol,
                "eps_eff mismatch at u={}, eps_r={}: got {:.12}, ref {:.12} (err {:.2e})",
                u,
                eps_r,
                hj.eps_eff,
                eps_eff_ref,
                ee_err
            );
        }
    }

    #[test]
    fn hj_eps_r_1_identity() {
        // eps_r=1 must give eps_eff=1 exactly and Z0=Z_L
        for u in [0.1, 0.5, 1.0, 2.0, 5.0, 10.0] {
            let geom = microstrip_geom(u * 1e-3, 1e-3, 0.0, 1.0);
            let hj = hammerstad_jensen(&geom).unwrap();
            assert!(
                (hj.eps_eff - 1.0).abs() < 1e-14,
                "eps_eff should be 1.0 for eps_r=1, got {} at u={}",
                hj.eps_eff,
                u
            );
        }
    }

    #[test]
    fn hj_monotonicity() {
        // Z0 decreases with W/h, eps_eff increases with W/h
        let eps_r = 4.4;
        let us = [0.1, 0.5, 1.0, 2.0, 5.0, 10.0];
        let results: Vec<_> = us
            .iter()
            .map(|&u| {
                let geom = microstrip_geom(u * 1e-3, 1e-3, 0.0, eps_r);
                hammerstad_jensen(&geom).unwrap()
            })
            .collect();
        for i in 1..results.len() {
            assert!(
                results[i].z0 < results[i - 1].z0,
                "Z0 not decreasing: u={} Z0={} >= u={} Z0={}",
                us[i],
                results[i].z0,
                us[i - 1],
                results[i - 1].z0
            );
            assert!(
                results[i].eps_eff > results[i - 1].eps_eff,
                "eps_eff not increasing: u={} ee={} <= u={} ee={}",
                us[i],
                results[i].eps_eff,
                us[i - 1],
                results[i - 1].eps_eff
            );
        }
    }

    #[test]
    fn hj_thickness_reduces_z0() {
        // Finite thickness increases effective width, lowering Z0
        let geom0 = microstrip_geom(1e-3, 1e-3, 0.0, 4.4);
        let geom_t = microstrip_geom(1e-3, 1e-3, 0.07e-3, 4.4);
        let hj0 = hammerstad_jensen(&geom0).unwrap();
        let hj_t = hammerstad_jensen(&geom_t).unwrap();
        assert!(hj_t.z0 < hj0.z0, "Thickness should reduce Z0");
    }

    #[test]
    fn hj_not_microstrip() {
        let mut geom = microstrip_geom(1e-3, 1e-3, 0.0, 10.0);
        geom.lower_air_gap = 7e-3;
        assert!(hammerstad_jensen(&geom).is_none());
    }

    #[test]
    fn hj_consistency_lc_z0() {
        // L/C = Z0^2, L*C = eps_eff/c0^2
        let geom = microstrip_geom(1e-3, 1e-3, 35e-6, 2.2);
        let hj = hammerstad_jensen(&geom).unwrap();
        let z0_from_lc = (hj.l / hj.c).sqrt();
        assert!(
            (z0_from_lc - hj.z0).abs() / hj.z0 < 1e-14,
            "Z0 consistency: {} vs {}",
            z0_from_lc,
            hj.z0
        );
        let eps_eff_from_lc = hj.l * hj.c * C_0 * C_0;
        assert!(
            (eps_eff_from_lc - hj.eps_eff).abs() / hj.eps_eff < 1e-14,
            "eps_eff consistency: {} vs {}",
            eps_eff_from_lc,
            hj.eps_eff
        );
    }
}
