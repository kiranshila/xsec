mod analytical;
mod cli;
mod config;
mod geometry;
mod grid;
mod postprocess;
mod solver;
mod vtk;

use crate::{geometry::Geometry, grid::Grid, postprocess::*};
use anyhow::Result;
use clap::Parser;
use cli::Cli;
use config::SweepPoint;
use indicatif::{ProgressBar, ProgressStyle};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::time::Instant;

struct Results {
    c: f64,
    c0: f64,
    l: f64,
    g: f64,
    r: f64,
    z0: f64,
    final_min_cells: usize,
    r_delta: f64,
    converged: bool,
}

/// Converged grid pair with precomputed frequency-independent factors.
/// All Laplace solves are done; per-frequency postprocessing is just arithmetic.
struct ConvergedGrids {
    grid: Grid,
    geom: Geometry,
    c: f64,
    c0: f64,
    l: f64,
    resistance: ResistanceFactors,
    g_factor: ConductanceFactor,
    final_min_cells: usize,
    r_delta: f64,
    converged: bool,
}

impl ConvergedGrids {
    /// Cheap per-frequency postprocessing — no Laplace solves.
    fn postprocess(&self, freq: f64) -> Results {
        let (r_strip, r_wall) = self.resistance.resistance(&self.geom, freq);
        let r = r_strip + r_wall;
        let g = self.g_factor.conductance(freq);
        Results {
            c: self.c,
            c0: self.c0,
            l: self.l,
            g,
            r,
            z0: (self.l / self.c).sqrt(),
            final_min_cells: self.final_min_cells,
            r_delta: self.r_delta,
            converged: self.converged,
        }
    }
}

/// Solver config with all scalar fields, used by the actual solver.
#[derive(Clone)]
struct SolverParams {
    frequency: f64,
    min_cells: usize,
    r_tol: f64,
    max_refinements: usize,
}

fn solve(geom: &Geometry, min_cells: usize) -> Result<Grid> {
    let mut grid = Grid::from_geometry(geom, min_cells);
    let solution = solver::solve(&mut grid)?;
    grid.phi = solution.phi;
    Ok(grid)
}

fn solve_vacuum(grid: &Grid) -> Result<Grid> {
    let mut vac = grid.vacuum_fill();
    let solution = solver::solve(&mut vac)?;
    vac.phi = solution.phi;
    Ok(vac)
}

fn solve_grids(geom: &Geometry, min_cells: usize) -> Result<(Grid, Grid)> {
    let grid = solve(geom, min_cells)?;
    let vac_grid = solve_vacuum(&grid)?;
    Ok((grid, vac_grid))
}

/// Solve grids with adaptive refinement until R converges,
/// then precompute all frequency-independent factors.
///
/// Convergence is based on the Richardson-extrapolated R estimate, not the
/// raw values. This makes r_tol a meaningful accuracy target despite the
/// slow O(h^1/3) convergence from the corner singularity. Strip and wall
/// factors are extrapolated independently (different convergence rates).
fn converge_grids(geom: &Geometry, params: &SolverParams) -> Result<ConvergedGrids> {
    let mut min_cells = params.min_cells;
    let (mut grid, vac_grid) = solve_grids(geom, min_cells)?;
    let mut c0 = extract_capacitance(&vac_grid);
    let mut rf = extract_resistance_factors(&vac_grid, c0);

    let mut strip_history = vec![rf.strip_factor];
    let mut wall_history = vec![rf.wall_factor];

    // Initial R estimate (raw — no Richardson yet)
    let (rs0, rw0) = rf.resistance(geom, params.frequency);
    let mut r_prev = rs0 + rw0;
    let mut r_delta = 0.0;
    let mut converged = true;

    for step in 0..params.max_refinements {
        min_cells *= 2;
        let (g, v) = solve_grids(geom, min_cells)?;
        c0 = extract_capacitance(&v);
        rf = extract_resistance_factors(&v, c0);
        strip_history.push(rf.strip_factor);
        wall_history.push(rf.wall_factor);
        grid = g;

        // Best estimate: Richardson-extrapolated if available, raw otherwise
        let sf_est = richardson_extrapolate(&strip_history)
            .map(|(v, _)| v)
            .unwrap_or(rf.strip_factor);
        let wf_est = richardson_extrapolate(&wall_history)
            .map(|(v, _)| v)
            .unwrap_or(rf.wall_factor);
        let rs_strip =
            surface_resistance(&geom.strip_material, &geom.strip_plating, params.frequency);
        let rs_wall = surface_resistance(
            &geom.enclosure_material,
            &geom.enclosure_plating,
            params.frequency,
        );
        let r_cur = rs_strip * sf_est + rs_wall * wf_est;

        r_delta = (r_cur - r_prev).abs() / r_prev.abs();
        r_prev = r_cur;

        if r_delta < params.r_tol {
            converged = true;
            rf.strip_factor = sf_est;
            rf.wall_factor = wf_est;
            break;
        }
        if step == params.max_refinements - 1 {
            converged = false;
            rf.strip_factor = sf_est;
            rf.wall_factor = wf_est;
        }
    }

    // Compute remaining frequency-independent factors at final resolution
    let c = extract_capacitance(&grid);
    let l = extract_inductance(c0);
    let g_factor = extract_conductance_factor(&grid)?;

    Ok(ConvergedGrids {
        grid,
        geom: geom.clone(),
        c,
        c0,
        l,
        resistance: rf,
        g_factor,
        final_min_cells: min_cells,
        r_delta,
        converged,
    })
}

fn print_results(label: &str, res: &Results) {
    println!("\n{}", label);
    println!("  R  = {:.6} Ohm/m", res.r);
    println!("  L  = {:.6} μH/m", res.l * 1e6);
    println!("  G  = {:.6} μS/m", res.g * 1e6);
    println!("  C  = {:.6} pF/m", res.c * 1e12);
    println!("  Z0 = {:.3} Ω", res.z0);
    let eps_eff = res.c / res.c0;
    println!("  εe = {:.4}", eps_eff);
    let alpha = res.r / (2.0 * res.z0);
    println!("  α  = {:.4} Np/m  ({:.4} dB/m)", alpha, alpha * 8.686);
}

fn write_csv(writer: &mut dyn Write, points: &[(SweepPoint, Results)]) -> Result<()> {
    writeln!(
        writer,
        "strip_width,strip_thickness,substrate_thickness,substrate_material,\
         upper_air_gap,lower_air_gap,enclosure_width,enclosure_material,\
         strip_material,frequency,R,L,G,C,Z0,eps_eff,alpha_dB_m,\
         final_min_cells,r_delta,converged"
    )?;
    for (pt, res) in points {
        let eps_eff = res.c / res.c0;
        let alpha_db = res.r / (2.0 * res.z0) * 8.686;
        writeln!(
            writer,
            "{:.6e},{:.6e},{:.6e},{},{:.6e},{:.6e},{:.6e},{},{},{:.6e},\
             {:.6e},{:.6e},{:.6e},{:.6e},{:.4},{:.4},{:.4},{},{:.6e},{}",
            pt.strip_width,
            pt.strip_thickness,
            pt.substrate_thickness,
            pt.substrate_material_ref.name(),
            pt.upper_air_gap,
            pt.lower_air_gap,
            pt.enclosure_width,
            pt.enclosure_material_ref.name(),
            pt.strip_material_ref.name(),
            pt.frequency,
            res.r,
            res.l,
            res.g,
            res.c,
            res.z0,
            eps_eff,
            alpha_db,
            res.final_min_cells,
            res.r_delta,
            res.converged,
        )?;
    }
    Ok(())
}

fn solver_params(config: &config::SolverConfig, freq: f64) -> SolverParams {
    SolverParams {
        frequency: freq,
        min_cells: config.min_cells,
        r_tol: config.r_tol,
        max_refinements: config.max_refinements,
    }
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    let config = config::load(&cli.config)?;

    let sweep_points = config.expand();
    let n_points = sweep_points.len();

    if n_points == 1 {
        // Single-point mode: verbose output with per-step printing
        let pt = &sweep_points[0];
        let geom = geometry::from_sweep_point(pt)?;
        let params = solver_params(&config.solver, pt.frequency);

        println!("Solving (R tol = {:.1}%):", params.r_tol * 100.0);

        let mut min_cells = params.min_cells;
        let t0 = Instant::now();
        let (mut grid, vac_grid) = solve_grids(&geom, min_cells)?;
        let mut c0 = extract_capacitance(&vac_grid);
        let mut rf = extract_resistance_factors(&vac_grid, c0);
        let mut strip_history = vec![rf.strip_factor];
        let mut wall_history = vec![rf.wall_factor];
        let (rs0, rw0) = rf.resistance(&geom, params.frequency);
        let mut r_prev = rs0 + rw0;
        println!(
            "  min_cells={:>3}  R={:.4e} Ohm/m  ({:.3?})",
            min_cells,
            r_prev,
            t0.elapsed()
        );

        // Converge on Richardson-extrapolated R estimate. The raw power-current
        // R converges as O(h^1/3) from below; Richardson extrapolation accelerates
        // this so that r_tol becomes a meaningful accuracy target.
        for step in 0..params.max_refinements {
            min_cells *= 2;
            let t1 = Instant::now();
            let (g, v) = solve_grids(&geom, min_cells)?;
            c0 = extract_capacitance(&v);
            rf = extract_resistance_factors(&v, c0);
            strip_history.push(rf.strip_factor);
            wall_history.push(rf.wall_factor);
            grid = g;

            // Best estimate: Richardson-extrapolated if ≥3 points, raw otherwise
            let sf_est = richardson_extrapolate(&strip_history)
                .map(|(v, _)| v)
                .unwrap_or(rf.strip_factor);
            let wf_est = richardson_extrapolate(&wall_history)
                .map(|(v, _)| v)
                .unwrap_or(rf.wall_factor);
            let rs_strip =
                surface_resistance(&geom.strip_material, &geom.strip_plating, params.frequency);
            let rs_wall = surface_resistance(
                &geom.enclosure_material,
                &geom.enclosure_plating,
                params.frequency,
            );
            let r_cur = rs_strip * sf_est + rs_wall * wf_est;

            let r_raw = rf.resistance(&geom, params.frequency);
            let r_delta = (r_cur - r_prev).abs() / r_prev.abs();
            let has_richardson = strip_history.len() >= 3;

            println!(
                "  min_cells={:>3}  R={:.4e}  R*={:.4e} Ohm/m  Δ*={:.2}%  ({:.3?}){}",
                min_cells,
                r_raw.0 + r_raw.1,
                r_cur,
                r_delta * 100.0,
                t1.elapsed(),
                if !has_richardson {
                    "  (no extrap yet)"
                } else {
                    ""
                },
            );

            r_prev = r_cur;

            if r_delta < params.r_tol {
                rf.strip_factor = sf_est;
                rf.wall_factor = wf_est;
                break;
            }
            if step == params.max_refinements - 1 {
                rf.strip_factor = sf_est;
                rf.wall_factor = wf_est;
            }
        }

        // Build final results using the (possibly extrapolated) resistance factors
        let c = extract_capacitance(&grid);
        let l = extract_inductance(c0);
        let g = extract_conductance_factor(&grid)?.conductance(params.frequency);
        let (r_strip, r_wall) = rf.resistance(&geom, params.frequency);
        let r = r_strip + r_wall;
        let z0 = (l / c).sqrt();
        let results = Results {
            c,
            c0,
            l,
            g,
            r,
            z0,
            final_min_cells: min_cells,
            r_delta: 0.0,
            converged: true,
        };

        print_results("RLGC Results", &results);

        if let Some(hj) = analytical::hammerstad_jensen(&geom) {
            let fdm_eps_eff = results.c / results.c0;
            analytical::print_comparison(&hj, results.z0, fdm_eps_eff, results.c, results.l);
        }

        if let Some(ref vtk_path) = cli.vtk {
            vtk::write(vtk_path, &grid, pt)?;
            println!("\nVTK written to {}", vtk_path.display());
        }
    } else {
        // Multi-point sweep
        let dims = config.sweep_dimensions();
        let dim_str: Vec<String> = dims
            .iter()
            .map(|(name, n)| format!("{}({})", name, n))
            .collect();

        // Deduplicate geometries: Laplace solve is frequency-independent
        let mut unique_geoms: Vec<(String, SweepPoint)> = Vec::new();
        let mut seen_keys = HashSet::new();
        for pt in &sweep_points {
            let key = pt.geometry_key();
            if seen_keys.insert(key.clone()) {
                unique_geoms.push((key, pt.clone()));
            }
        }
        let n_geoms = unique_geoms.len();

        println!(
            "Parameter sweep: {} points, {} unique geometries [{}]",
            n_points,
            n_geoms,
            dim_str.join(" x ")
        );

        // Phase 1: Solve unique geometries in parallel with progress bar
        let pb = ProgressBar::new(n_geoms as u64);
        pb.set_style(
            ProgressStyle::with_template(
                "  Solving [{bar:30}] {pos}/{len} geometries ({elapsed} elapsed, ~{eta} remaining)",
            )
            .unwrap()
            .progress_chars("=> "),
        );

        let t0 = Instant::now();
        let solver_cfg = &config.solver;

        let geom_results: Vec<(String, std::result::Result<ConvergedGrids, anyhow::Error>)> =
            unique_geoms
                .into_par_iter()
                .map(|(key, pt)| {
                    let result = (|| {
                        let geom = geometry::from_sweep_point(&pt)?;
                        let params = solver_params(solver_cfg, pt.frequency);
                        converge_grids(&geom, &params)
                    })();
                    pb.inc(1);
                    (key, result)
                })
                .collect();

        pb.finish_and_clear();

        let mut geom_map: HashMap<String, ConvergedGrids> = HashMap::new();
        for (key, result) in geom_results {
            match result {
                Ok(cg) => {
                    geom_map.insert(key, cg);
                }
                Err(e) => eprintln!("  geometry error: {}", e),
            }
        }

        let n_converged = geom_map.values().filter(|cg| cg.converged).count();
        let n_solved = geom_map.len();
        println!(
            "Solved {}/{} geometries in {:.3?} ({} converged, {} hit max refinements)",
            n_solved,
            n_geoms,
            t0.elapsed(),
            n_converged,
            n_solved - n_converged,
        );

        // Phase 2: Postprocess all sweep points (cheap — just arithmetic)
        let mut solved: Vec<(SweepPoint, Results)> = Vec::with_capacity(n_points);
        for pt in &sweep_points {
            let key = pt.geometry_key();
            if let Some(cg) = geom_map.get(&key) {
                let res = cg.postprocess(pt.frequency);
                solved.push((pt.clone(), res));
            }
        }

        // CSV output
        if let Some(ref csv_path) = cli.csv {
            let mut file = std::fs::File::create(csv_path)?;
            write_csv(&mut file, &solved)?;
            println!("CSV written to {}", csv_path.display());
        } else {
            let mut stdout = std::io::stdout().lock();
            write_csv(&mut stdout, &solved)?;
        }

        // VTK output: one file per unique geometry variant (parallel)
        if let Some(ref vtk_dir) = cli.vtk {
            std::fs::create_dir_all(vtk_dir)?;

            let mut seen = HashSet::new();
            let mut vtk_jobs: Vec<(std::path::PathBuf, &Grid, &SweepPoint)> = Vec::new();

            for (pt, _) in &solved {
                let key = pt.geometry_key();
                if seen.insert(key.clone())
                    && let Some(cg) = geom_map.get(&key)
                {
                    let idx = vtk_jobs.len() + 1;
                    let path = vtk_dir.join(format!("{:03}.vtk", idx));
                    vtk_jobs.push((path, &cg.grid, pt));
                }
            }

            let n_vtk = vtk_jobs.len();
            vtk_jobs
                .into_par_iter()
                .try_for_each(|(path, grid, pt)| vtk::write(&path, grid, pt))?;

            println!("VTK written to {}/ ({} files)", vtk_dir.display(), n_vtk);
        }
    }

    Ok(())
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

    fn suspended_geom() -> Geometry {
        Geometry {
            strip_width: 0.5e-3,
            strip_thickness: 35e-6,
            strip_material: Material::copper(),
            substrate_thickness: 0.504e-3,
            substrate_material: Material::dielectric(2.2, 0.0009),
            upper_air_gap: 10e-3,
            lower_air_gap: 7e-3,
            enclosure_width: 20e-3,
            enclosure_material: Material::aluminum(),
            strip_plating: vec![],
            enclosure_plating: vec![],
        }
    }

    /// With eps_r=1 substrate, dielectric and vacuum solves should give identical C.
    /// Tests that vacuum_fill() works correctly.
    #[test]
    fn vacuum_fill_consistency() {
        let geom = microstrip_geom(1e-3, 1e-3, 35e-6, 1.0);
        let (grid, vac) = solve_grids(&geom, 16).unwrap();
        let c = extract_capacitance(&grid);
        let c0 = extract_capacitance(&vac);
        let rel_err = (c - c0).abs() / c0;
        assert!(
            rel_err < 1e-10,
            "C and C₀ should be identical for eps_r=1, err={:.2e}",
            rel_err
        );
    }

    /// Dielectric substrate must increase C and give 1 < eps_eff < eps_r.
    #[test]
    fn dielectric_increases_capacitance() {
        let geom = microstrip_geom(1e-3, 1e-3, 35e-6, 4.4);
        let (grid, vac) = solve_grids(&geom, 16).unwrap();
        let c = extract_capacitance(&grid);
        let c0 = extract_capacitance(&vac);
        assert!(c > c0, "C={:.6e} should be > C₀={:.6e}", c, c0);
        let eps_eff = c / c0;
        assert!(eps_eff > 1.0, "eps_eff={:.4} should be > 1", eps_eff);
        assert!(
            eps_eff < 4.4,
            "eps_eff={:.4} should be < eps_r=4.4",
            eps_eff
        );
    }

    /// FDM Z₀ should be close to Hammerstad-Jensen for microstrip.
    /// H-J assumes an infinite ground plane; our finite enclosure (20×W) causes
    /// ~1% disagreement, so we check for < 2% at moderate resolution.
    #[test]
    fn microstrip_agrees_with_hj() {
        let geom = microstrip_geom(1e-3, 1e-3, 35e-6, 2.2);
        let hj = analytical::hammerstad_jensen(&geom).unwrap();

        let (grid, vac) = solve_grids(&geom, 32).unwrap();
        let c = extract_capacitance(&grid);
        let c0 = extract_capacitance(&vac);
        let l = extract_inductance(c0);
        let z0 = (l / c).sqrt();
        let eps_eff = c / c0;

        let z0_err = (z0 - hj.z0).abs() / hj.z0;
        let ee_err = (eps_eff - hj.eps_eff).abs() / hj.eps_eff;
        assert!(
            z0_err < 0.02,
            "Z₀ error {:.2}% at min_cells=32, expected < 2%",
            z0_err * 100.0
        );
        assert!(
            ee_err < 0.02,
            "eps_eff error {:.2}% at min_cells=32, expected < 2%",
            ee_err * 100.0
        );
    }

    /// Power-current strip factor should increase monotonically with refinement
    /// (convergence from below due to corner singularity truncation).
    #[test]
    fn strip_factor_monotonic() {
        let geom = microstrip_geom(1e-3, 1e-3, 35e-6, 2.2);
        let mut prev_sf = 0.0;
        for &min_cells in &[8, 16, 32] {
            let (_, vac) = solve_grids(&geom, min_cells).unwrap();
            let c0 = extract_capacitance(&vac);
            let rf = extract_resistance_factors(&vac, c0);
            assert!(
                rf.strip_factor > prev_sf,
                "strip_factor not increasing at min_cells={}",
                min_cells
            );
            prev_sf = rf.strip_factor;
        }
    }

    /// G must be zero when the substrate has tan_delta=0.
    #[test]
    fn g_zero_for_lossless() {
        let geom = microstrip_geom(1e-3, 1e-3, 35e-6, 2.2);
        let (grid, _) = solve_grids(&geom, 8).unwrap();
        let gf = extract_conductance_factor(&grid).unwrap();
        assert_eq!(gf.conductance(2e9), 0.0);
    }

    /// Richardson extrapolation on a known geometric sequence.
    /// f_k = 100 + 10·(0.5)^k converges to f_∞=100 with α=1.
    #[test]
    fn richardson_known_sequence() {
        let values: Vec<f64> = (0..6).map(|k| 100.0 + 10.0 * 0.5_f64.powi(k)).collect();
        // values: 110, 105, 102.5, 101.25, 100.625, 100.3125
        let (f_inf, alpha) = richardson_extrapolate(&values).unwrap();
        assert!(
            (f_inf - 100.0).abs() < 0.01,
            "extrapolated={:.6}, expected 100",
            f_inf
        );
        assert!(
            (alpha - 1.0).abs() < 0.1,
            "alpha={:.4}, expected 1.0",
            alpha
        );
    }

    /// Suspended stripline should give reasonable Z₀ and eps_eff.
    #[test]
    fn suspended_stripline_reasonable() {
        let geom = suspended_geom();
        let (grid, vac) = solve_grids(&geom, 8).unwrap();
        let c = extract_capacitance(&grid);
        let c0 = extract_capacitance(&vac);
        let l = extract_inductance(c0);
        let z0 = (l / c).sqrt();
        let eps_eff = c / c0;

        // Suspended stripline: narrow strip in wide enclosure with large air gaps → high Z₀
        assert!(z0 > 30.0 && z0 < 300.0, "Z₀={:.1} out of range", z0);
        assert!(eps_eff > 1.0, "eps_eff={:.4} should be > 1", eps_eff);
        assert!(
            eps_eff < 2.2,
            "eps_eff={:.4} should be < eps_r=2.2",
            eps_eff
        );
    }

    /// Bare copper via surface_resistance() must match √(πfμ₀/σ) exactly.
    #[test]
    fn surface_resistance_bare_copper() {
        use std::f64::consts::PI;
        let cu = Material::copper();
        let freq = 2e9;
        let expected = (PI * freq * MU_0 * cu.mu_r / cu.sigma).sqrt();
        let got = surface_resistance(&cu, &[], freq);
        let rel_err = (got - expected).abs() / expected;
        assert!(
            rel_err < 1e-12,
            "bare copper Rs={:.6e}, expected {:.6e}, err={:.2e}",
            got,
            expected,
            rel_err
        );
    }

    /// Thick single plating layer (>> skin depth) should approach that layer's bulk Rs.
    #[test]
    fn surface_resistance_thick_plating() {
        use crate::config::PlatingLayer;
        use std::f64::consts::PI;
        let cu = Material::copper();
        let ni = Material::nickel();
        let freq = 2e9;
        // Nickel skin depth at 2 GHz: δ = 1/√(πfμ₀μᵣσ) ≈ 0.3 μm
        // 100 μm >> δ, so Rs should approach nickel's bulk value
        let plating = vec![PlatingLayer {
            material: ni.clone(),
            thickness: 100e-6,
        }];
        let got = surface_resistance(&cu, &plating, freq);
        let ni_bulk = (PI * freq * MU_0 * ni.mu_r / ni.sigma).sqrt();
        let rel_err = (got - ni_bulk).abs() / ni_bulk;
        assert!(
            rel_err < 1e-6,
            "thick Ni plating Rs={:.6e}, expected Ni bulk {:.6e}, err={:.2e}",
            got,
            ni_bulk,
            rel_err
        );
    }

    /// Thin single plating layer (<< skin depth) should approach bulk Rs.
    #[test]
    fn surface_resistance_thin_plating() {
        use crate::config::PlatingLayer;
        use std::f64::consts::PI;
        let cu = Material::copper();
        let au = Material::gold();
        let freq = 1e9;
        // Gold skin depth at 1 GHz: δ = 1/√(πfμ₀σ) ≈ 2.5 μm
        // 1 nm << δ, so Rs should be very close to copper's bulk value
        let plating = vec![PlatingLayer {
            material: au,
            thickness: 1e-9,
        }];
        let got = surface_resistance(&cu, &plating, freq);
        let cu_bulk = (PI * freq * MU_0 * cu.mu_r / cu.sigma).sqrt();
        let rel_err = (got - cu_bulk).abs() / cu_bulk;
        assert!(
            rel_err < 1e-4,
            "thin Au plating Rs={:.6e}, expected Cu bulk {:.6e}, err={:.2e}",
            got,
            cu_bulk,
            rel_err
        );
    }

    /// ENIG plating at 2 GHz: Rs must be between bare copper and bulk nickel.
    ///
    /// 5 μm nickel (~17 skin depths) screens the copper below completely.
    /// The thin gold flash (0.05 μm ≈ 0.03δ_Au) seems negligible, but the
    /// gold-nickel impedance ratio is ~17:1 (η_Ni/η_Au), so even a very thin
    /// low-impedance layer significantly reduces the input impedance. ENIG Rs
    /// ends up ~19% below bulk nickel Rs — this is correct and matches the
    /// transmission-line cascade physics.
    #[test]
    fn surface_resistance_enig() {
        use crate::config::PlatingLayer;
        use std::f64::consts::PI;
        let cu = Material::copper();
        let ni = Material::nickel();
        let freq = 2e9;
        let cu_rs = surface_resistance(&cu, &[], freq);
        let ni_rs = (PI * freq * MU_0 * ni.mu_r / ni.sigma).sqrt();
        let enig = vec![
            PlatingLayer {
                material: Material::nickel(),
                thickness: 5e-6,
            },
            PlatingLayer {
                material: Material::gold(),
                thickness: 0.05e-6,
            },
        ];
        let enig_rs = surface_resistance(&cu, &enig, freq);
        assert!(
            enig_rs > cu_rs * 5.0,
            "ENIG Rs={:.6e} should be >> bare Cu Rs={:.6e}",
            enig_rs,
            cu_rs
        );
        assert!(
            enig_rs < ni_rs,
            "ENIG Rs={:.6e} should be < bulk Ni Rs={:.6e} (gold shunts nickel)",
            enig_rs,
            ni_rs
        );
        // Without the gold, 5μm Ni over Cu should give ≈ bulk Ni Rs
        let ni_only = vec![PlatingLayer {
            material: Material::nickel(),
            thickness: 5e-6,
        }];
        let ni_only_rs = surface_resistance(&cu, &ni_only, freq);
        let ni_err = (ni_only_rs - ni_rs).abs() / ni_rs;
        assert!(
            ni_err < 1e-6,
            "5μm Ni (no Au) Rs={:.6e} should match bulk Ni Rs={:.6e}, err={:.2e}",
            ni_only_rs,
            ni_rs,
            ni_err
        );
    }
}
