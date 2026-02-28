use crate::config::{Material, PlatingLayer};
use crate::geometry::Geometry;
use crate::grid::{Grid, NodeType};
use crate::solver;
use std::f64::consts::PI;

pub const EPSILON_0: f64 = 8.854187817e-12;
pub const MU_0: f64 = 1.2566370614e-6f64;

pub fn extract_capacitance(grid: &Grid) -> f64 {
    let nx = grid.nx;
    let ny = grid.ny;
    let is_free = |nt: NodeType| matches!(nt, NodeType::Interior | NodeType::Neumann);

    let mut top_charge = 0.0f64;
    let mut bottom_charge = 0.0f64;
    let mut right_charge = 0.0f64;

    for j in 0..ny {
        for i in 0..nx {
            let idx = j * nx + i;
            if grid.node_type[idx] != NodeType::DirichletHot {
                continue;
            }

            // Top face — neighbor above
            if j + 1 < ny {
                let nidx = (j + 1) * nx + i;
                if is_free(grid.node_type[nidx]) {
                    let dy = grid.y[j + 1] - grid.y[j];
                    // Conductor epsilon is a placeholder; use the medium's epsilon
                    let eps_avg = grid.material[nidx].epsilon_r;
                    let dphi_dn = (grid.phi[nidx] - grid.phi[idx]) / dy;
                    let dx = cell_width(grid, i);
                    top_charge += -EPSILON_0 * eps_avg * dphi_dn * dx;
                }
            }

            // Bottom face — neighbor below
            if j > 0 {
                let nidx = (j - 1) * nx + i;
                if is_free(grid.node_type[nidx]) {
                    let dy = grid.y[j] - grid.y[j - 1];
                    // Conductor epsilon is a placeholder; use the medium's epsilon
                    let eps_avg = grid.material[nidx].epsilon_r;
                    let dphi_dn = (grid.phi[nidx] - grid.phi[idx]) / dy;
                    let dx = cell_width(grid, i);
                    bottom_charge += -EPSILON_0 * eps_avg * dphi_dn * dx;
                }
            }

            // Right face — neighbor to the right
            if i + 1 < nx {
                let nidx = j * nx + (i + 1);
                if is_free(grid.node_type[nidx]) {
                    let dx = grid.x[i + 1] - grid.x[i];
                    // Conductor epsilon is a placeholder; use the medium's epsilon
                    let eps_avg = grid.material[nidx].epsilon_r;
                    let dphi_dn = (grid.phi[nidx] - grid.phi[idx]) / dx;
                    let dy = cell_height(grid, j);
                    right_charge += -EPSILON_0 * eps_avg * dphi_dn * dy;
                }
            }
        }
    }

    2.0 * (top_charge + bottom_charge + right_charge)
}

fn cell_width(grid: &Grid, i: usize) -> f64 {
    // Half-domain cell width centered on node i.
    // At boundaries (i=0, i=nx-1) the cell only extends inward,
    // so it's half the distance to the neighbor.
    let nx = grid.nx;
    let x = &grid.x;
    match i {
        0 => (x[1] - x[0]) / 2.0,
        i if i == nx - 1 => (x[nx - 1] - x[nx - 2]) / 2.0,
        i => (x[i + 1] - x[i - 1]) / 2.0,
    }
}

fn cell_height(grid: &Grid, j: usize) -> f64 {
    let ny = grid.ny;
    let y = &grid.y;
    match j {
        0 => (y[1] - y[0]) / 2.0,
        j if j == ny - 1 => (y[ny - 1] - y[ny - 2]) / 2.0,
        j => (y[j + 1] - y[j - 1]) / 2.0,
    }
}

/// Frequency-independent conductance geometric factor.
///
/// Returns (tan_delta, eps_r, dc_deps) such that G = ω · tan_δ · ε_r · dC/dε_r.
/// The Laplace solves for the permittivity perturbation are done here; the
/// frequency scaling is deferred to the caller.
pub struct ConductanceFactor {
    pub tan_delta: f64,
    pub eps_r: f64,
    pub dc_deps: f64,
}

impl ConductanceFactor {
    pub fn conductance(&self, freq: f64) -> f64 {
        2.0 * PI * freq * self.tan_delta * self.eps_r * self.dc_deps
    }
}

pub fn extract_conductance_factor(grid: &Grid) -> anyhow::Result<ConductanceFactor> {
    let sub = grid
        .material
        .iter()
        .find(|m| m.is_dielectric() && m.tan_delta > 0.0);
    let (eps_r, tan_delta) = match sub {
        Some(m) => (m.epsilon_r, m.tan_delta),
        None => {
            return Ok(ConductanceFactor {
                tan_delta: 0.0,
                eps_r: 0.0,
                dc_deps: 0.0,
            });
        }
    };

    let d_eps = eps_r * 0.005;
    let c_plus = solve_with_eps_r(grid, eps_r + d_eps)?;
    let c_minus = solve_with_eps_r(grid, eps_r - d_eps)?;
    let dc_deps = (c_plus - c_minus) / (2.0 * d_eps);

    Ok(ConductanceFactor {
        tan_delta,
        eps_r,
        dc_deps,
    })
}

fn solve_with_eps_r(base_grid: &Grid, new_eps_r: f64) -> anyhow::Result<f64> {
    let mut grid = Grid {
        nx: base_grid.nx,
        ny: base_grid.ny,
        x: base_grid.x.clone(),
        y: base_grid.y.clone(),
        phi: base_grid.phi.clone(),
        node_type: base_grid.node_type.clone(),
        material: base_grid
            .material
            .iter()
            .map(|m| {
                if m.is_dielectric() && m.tan_delta > 0.0 {
                    crate::config::Material::dielectric(new_eps_r, m.tan_delta)
                } else {
                    m.clone()
                }
            })
            .collect(),
    };
    let solution = solver::solve(&mut grid)?;
    grid.phi = solution.phi;
    Ok(extract_capacitance(&grid))
}

pub fn extract_inductance(c0: f64) -> f64 {
    // For quasi-TEM mode: L = mu_0 * epsilon_0 / C_0
    // where C_0 is the capacitance with all dielectrics replaced by vacuum.
    // L depends only on the magnetic field geometry, which is unchanged by dielectrics (mu_r=1).
    MU_0 * EPSILON_0 / c0
}

/// Surface resistance for a conductor with optional plating layers.
///
/// For bare conductors (empty plating), returns the classical Rs = sqrt(πfμ₀μᵣ/σ).
/// For plated conductors, cascades through the layer stack using the transmission-line
/// analogy: each layer is a lossy TL section with wave impedance η and propagation
/// constant γ = (1+j)/δ. Starting from the semi-infinite bulk (Z = η_bulk), each
/// plating layer transforms the impedance:
///
///   Z_in = η · (Z_load·cosh(γt) + η·sinh(γt)) / (η·cosh(γt) + Z_load·sinh(γt))
///
/// Returns Re(Z_in) at the outermost surface.
///
/// Note: plating only affects Rs, not the 2D field solve. The conductor Dirichlet
/// block uses strip_width/strip_thickness alone — plating thickness is not added
/// to the conductor geometry (it is negligibly thin for C/L/Z₀ purposes).
pub fn surface_resistance(bulk: &Material, plating: &[PlatingLayer], freq: f64) -> f64 {
    // Complex number operations on (re, im) tuples
    let c_mul = |a: (f64, f64), b: (f64, f64)| -> (f64, f64) {
        (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
    };
    let c_add = |a: (f64, f64), b: (f64, f64)| -> (f64, f64) { (a.0 + b.0, a.1 + b.1) };
    let c_div = |a: (f64, f64), b: (f64, f64)| -> (f64, f64) {
        let d = b.0 * b.0 + b.1 * b.1;
        ((a.0 * b.0 + a.1 * b.1) / d, (a.1 * b.0 - a.0 * b.1) / d)
    };
    // cosh(a+jb) = cosh(a)cos(b) + j·sinh(a)sin(b)
    let c_cosh = |z: (f64, f64)| -> (f64, f64) { (z.0.cosh() * z.1.cos(), z.0.sinh() * z.1.sin()) };
    // sinh(a+jb) = sinh(a)cos(b) + j·cosh(a)sin(b)
    let c_sinh = |z: (f64, f64)| -> (f64, f64) { (z.0.sinh() * z.1.cos(), z.0.cosh() * z.1.sin()) };

    // Wave impedance for a good conductor: η = √(jωμ/σ) = (1+j)·√(πfμ₀μᵣ/σ)
    let eta = |m: &Material| -> (f64, f64) {
        let rs = (PI * freq * MU_0 * m.mu_r / m.sigma).sqrt();
        (rs, rs) // (1+j) · rs
    };
    // Propagation constant: γ = (1+j)/δ where δ = 1/sqrt(πfμ₀μᵣσ)
    let gamma = |m: &Material| -> (f64, f64) {
        let inv_delta = (PI * freq * MU_0 * m.mu_r * m.sigma).sqrt();
        (inv_delta, inv_delta) // (1+j) · 1/δ
    };

    // Start with semi-infinite bulk
    let mut z = eta(bulk);

    // Cascade outward through plating layers (inside-out order)
    for layer in plating {
        let eta_k = eta(&layer.material);
        let gt = c_mul(gamma(&layer.material), (layer.thickness, 0.0));
        let cosh_gt = c_cosh(gt);
        let sinh_gt = c_sinh(gt);

        // Z_in = η_k · (Z_load·cosh + η_k·sinh) / (η_k·cosh + Z_load·sinh)
        let num = c_add(c_mul(z, cosh_gt), c_mul(eta_k, sinh_gt));
        let den = c_add(c_mul(eta_k, cosh_gt), c_mul(z, sinh_gt));
        z = c_mul(eta_k, c_div(num, den));
    }

    z.0 // Re(Z_in) = surface resistance
}

/// Frequency-independent resistance geometric factors (power-current method).
///
/// R_strip = Rs_strip · strip_factor, R_wall = Rs_wall · wall_factor,
/// where Rs = sqrt(π·f·μ₀/σ) is the surface resistance (frequency-dependent).
///
/// # Derivation
///
/// For a TEM line, the surface current Js is dual to the surface charge σ₀
/// from the vacuum electrostatic solve: Js(l)/I = σ₀(l)/Q₀. The conductor
/// loss per unit length is P = ½·Rs·∫|Js|²dl, giving:
///
///   R = Rs · ∫|Js|²dl / I² = Rs · ∫|σ₀|²dl / C₀²
///
/// This correctly captures current crowding at corners via the |σ₀|² weighting,
/// unlike the Wheeler incremental inductance method which uses a finite
/// geometric perturbation δ that introduces oscillatory convergence artifacts.
///
/// # Convergence
///
/// The surface charge has a singularity σ₀ ~ r^(-1/3) at 90° conductor corners.
/// This causes ∫σ₀²dl to converge as O(h^(1/3)) — monotonically from below,
/// since the discrete grid truncates the infinite peak. Richardson extrapolation
/// is applied after the refinement loop to accelerate convergence.
pub struct ResistanceFactors {
    pub strip_factor: f64,
    pub wall_factor: f64,
}

impl ResistanceFactors {
    pub fn resistance(&self, geom: &Geometry, freq: f64) -> (f64, f64) {
        let rs_strip = surface_resistance(&geom.strip_material, &geom.strip_plating, freq);
        let rs_wall = surface_resistance(&geom.enclosure_material, &geom.enclosure_plating, freq);
        (rs_strip * self.strip_factor, rs_wall * self.wall_factor)
    }
}

/// Extract frequency-independent resistance factors from the vacuum solve
/// using the power-current method: R = Rs · 2·∫σ₀²dl / C₀².
///
/// No additional Laplace solves needed — uses the same vacuum grid
/// already computed for C₀ and L.
pub fn extract_resistance_factors(vac_grid: &Grid, c0: f64) -> ResistanceFactors {
    let strip_loss = loss_integral(vac_grid, NodeType::DirichletHot);
    let wall_loss = loss_integral(vac_grid, NodeType::DirichletGnd);
    let c0_sq = c0 * c0;
    // Factor of 2: half-domain integral → full domain (symmetry)
    ResistanceFactors {
        strip_factor: 2.0 * strip_loss / c0_sq,
        wall_factor: 2.0 * wall_loss / c0_sq,
    }
}

/// Richardson extrapolation for a doubling-refinement sequence.
///
/// Given values f(h), f(h/2), f(h/4), … where each step halves the grid spacing,
/// estimates the convergence rate by log-linear regression on the successive
/// differences δ_k = f_k - f_{k-1}. Since f_k = f_∞ + A·r^k (r = 2^{-α}),
/// the differences satisfy log|δ_k| = const + k·log(r), which is linear in k.
///
/// Using ALL differences for the regression (rather than just the last 3) gives
/// a much more stable α estimate, eliminating the oscillation that the 3-point
/// formula produces when α isn't exactly constant across refinement levels.
/// The extrapolation uses the regression-fitted last difference (not the raw
/// value), further smoothing out per-step noise.
///
/// With exactly 3 values (2 differences), the regression is exact and this
/// degenerates to the classical 3-point Richardson formula.
///
/// For the power-current loss integral, the expected α ≈ 1/3 from the corner
/// singularity σ₀ ~ r^(-1/3) at 90° conductor edges.
///
/// Returns `Some((extrapolated, α))` if the sequence is converging monotonically,
/// `None` otherwise (non-monotonic, diverging, or fewer than 3 values).
pub fn richardson_extrapolate(values: &[f64]) -> Option<(f64, f64)> {
    if values.len() < 3 {
        return None;
    }

    let diffs: Vec<f64> = values.windows(2).map(|w| w[1] - w[0]).collect();

    // Determine convergence direction from the last difference
    let last_sign = diffs.last().unwrap().signum();
    if last_sign == 0.0 {
        return None;
    }

    // Use the longest contiguous suffix with consistent sign (monotonic tail).
    // Early coarse-grid values may not follow the asymptotic pattern.
    let start = diffs
        .iter()
        .rposition(|d| d.signum() != last_sign)
        .map(|i| i + 1)
        .unwrap_or(0);
    let usable: Vec<f64> = diffs[start..].iter().map(|d| d * last_sign).collect();

    if usable.len() < 2 {
        return None;
    }

    // Log-linear regression: log(δ_i) = intercept + slope·i
    // slope = log(r) where r = 2^{-α} is the per-step ratio
    let n = usable.len();
    let n_f = n as f64;
    let log_d: Vec<f64> = usable.iter().map(|d| d.ln()).collect();

    let sum_i: f64 = (0..n).map(|i| i as f64).sum();
    let sum_y: f64 = log_d.iter().sum();
    let sum_iy: f64 = log_d.iter().enumerate().map(|(i, &y)| i as f64 * y).sum();
    let sum_ii: f64 = (0..n).map(|i| (i * i) as f64).sum();

    let denom = n_f * sum_ii - sum_i * sum_i;
    if denom.abs() < 1e-30 {
        return None;
    }

    let slope = (n_f * sum_iy - sum_i * sum_y) / denom;
    let intercept = (sum_y - slope * sum_i) / n_f;

    // r = exp(slope) must be in (0, 1) for convergence
    let r = slope.exp();
    if r <= 0.0 || r >= 1.0 {
        return None;
    }

    let alpha = -slope / 2.0_f64.ln();
    if alpha <= 0.0 || alpha > 4.0 {
        return None;
    }

    // Extrapolate using the regression-fitted last difference (not raw) for stability.
    // Remaining error = fitted_δ_last · r/(1-r) = geometric sum of future corrections.
    let fitted_last = (intercept + slope * (n - 1) as f64).exp();
    let f_inf = values.last().unwrap() + last_sign * fitted_last * r / (1.0 - r);

    Some((f_inf, alpha))
}

/// Compute ∫σ²dl over the half-domain for surfaces of a given conductor type.
///
/// Sums (ε₀·ε_r·E_n)²·dl over each face of each conductor node that borders
/// a free (Interior or Neumann) node. For the vacuum grid, ε_r = 1 everywhere.
///
/// The integral is over the half-domain only; the caller multiplies by 2 for symmetry.
fn loss_integral(grid: &Grid, conductor: NodeType) -> f64 {
    let nx = grid.nx;
    let ny = grid.ny;
    let is_free = |nt: NodeType| matches!(nt, NodeType::Interior | NodeType::Neumann);

    let mut sum = 0.0;

    for j in 0..ny {
        for i in 0..nx {
            let idx = j * nx + i;
            if grid.node_type[idx] != conductor {
                continue;
            }

            // Top face
            if j + 1 < ny {
                let nidx = (j + 1) * nx + i;
                if is_free(grid.node_type[nidx]) {
                    let dy = grid.y[j + 1] - grid.y[j];
                    let eps = grid.material[nidx].epsilon_r;
                    let sigma = EPSILON_0 * eps * (grid.phi[nidx] - grid.phi[idx]) / dy;
                    sum += sigma * sigma * cell_width(grid, i);
                }
            }

            // Bottom face
            if j > 0 {
                let nidx = (j - 1) * nx + i;
                if is_free(grid.node_type[nidx]) {
                    let dy = grid.y[j] - grid.y[j - 1];
                    let eps = grid.material[nidx].epsilon_r;
                    let sigma = EPSILON_0 * eps * (grid.phi[nidx] - grid.phi[idx]) / dy;
                    sum += sigma * sigma * cell_width(grid, i);
                }
            }

            // Right face
            if i + 1 < nx {
                let nidx = j * nx + (i + 1);
                if is_free(grid.node_type[nidx]) {
                    let dx = grid.x[i + 1] - grid.x[i];
                    let eps = grid.material[nidx].epsilon_r;
                    let sigma = EPSILON_0 * eps * (grid.phi[nidx] - grid.phi[idx]) / dx;
                    sum += sigma * sigma * cell_height(grid, j);
                }
            }

            // Left face
            if i > 0 {
                let nidx = j * nx + (i - 1);
                if is_free(grid.node_type[nidx]) {
                    let dx = grid.x[i] - grid.x[i - 1];
                    let eps = grid.material[nidx].epsilon_r;
                    let sigma = EPSILON_0 * eps * (grid.phi[nidx] - grid.phi[idx]) / dx;
                    sum += sigma * sigma * cell_height(grid, j);
                }
            }
        }
    }

    sum
}
