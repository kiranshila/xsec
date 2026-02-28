//! Building the material onto a grid so we can solve with FDM
//! We'll want to use an irregular grid here to capture the fine details in the edges and such
//! but not waste resources on the air.
//! We're also going to use the fact that the design is symmetric and try to only solve half.
//! X: from 0 to enclosure_width/2. This will be [0, strip_width/2]

use crate::config::Material;
use crate::geometry::Geometry;

/// Compute number of cells needed for a geometric series
/// from min_cell size at the fine end to cover total length
fn cells_for_segment(length: f64, min_cell: f64, stretch: f64) -> usize {
    // length = h0 * (1 - stretch^n) / (1 - stretch)
    // solve for n: n = log(1 - length*(1-stretch)/h0) / log(stretch)
    let n = (1.0 - length * (1.0 - stretch) / min_cell).log(stretch);
    (n as usize).max(4)
}

fn stretch_lo(a: f64, b: f64, n: usize, stretch: f64) -> Vec<f64> {
    let total = b - a;
    let h0 = total * (1.0 - stretch) / (1.0 - stretch.powi(n as i32));
    let coords: Vec<f64> = (0..=n)
        .map(|i| {
            if i == 0 {
                a // exact
            } else if i == n {
                b // exact
            } else {
                a + h0 * (1.0 - stretch.powi(i as i32)) / (1.0 - stretch)
            }
        })
        .collect();
    coords
}

// Fine cells at high end, coarse at low end
fn stretch_hi(a: f64, b: f64, n: usize, stretch: f64) -> Vec<f64> {
    let mut coords: Vec<f64> = stretch_lo(a, b, n, stretch)
        .iter()
        .map(|&x| a + b - x)
        .collect();
    coords.reverse();
    coords
}

// Fine cells at both ends, coarse in middle
fn stretch_both(a: f64, b: f64, n: usize, stretch: f64) -> Vec<f64> {
    let mid = (a + b) / 2.0;
    let half_n = n.div_ceil(2);
    let mut lo = stretch_lo(a, mid, half_n, stretch); // fine at a
    let hi = stretch_hi(mid, b, half_n, stretch); // fine at b
    lo.extend_from_slice(&hi[1..]);
    lo
}

// Concatenate segments, dropping duplicate junction points
fn concat_segments(segments: Vec<Vec<f64>>) -> Vec<f64> {
    let mut result = Vec::new();
    for (i, seg) in segments.into_iter().enumerate() {
        if i == 0 {
            result.extend_from_slice(&seg);
        } else {
            result.extend_from_slice(&seg[1..]);
        }
    }
    result
}

fn build_x_coords(geom: &Geometry, min_cell: f64, stretch: f64) -> Vec<f64> {
    let half_strip = geom.strip_width / 2.0;
    let half_enc = geom.enclosure_width / 2.0;

    let n_strip = cells_for_segment(half_strip, min_cell, stretch).max(4);
    let n_wall = cells_for_segment(half_enc - half_strip, min_cell, stretch).max(4);

    concat_segments(vec![
        stretch_hi(0.0, half_strip, n_strip, stretch),
        stretch_lo(half_strip, half_enc, n_wall, stretch),
    ])
}

fn build_y_coords(geom: &Geometry, min_cell: f64, stretch: f64) -> Vec<f64> {
    let y1 = geom.lower_air_gap;
    let y2 = y1 + geom.substrate_thickness;
    let y3 = y2 + geom.strip_thickness;
    let y4 = geom.total_height();

    let mut segments: Vec<Vec<f64>> = Vec::new();

    // Lower air gap (skip if zero — microstrip / no lower air gap)
    if geom.lower_air_gap > 0.0 {
        let n_lower_air = cells_for_segment(geom.lower_air_gap, min_cell, stretch).max(4);
        segments.push(stretch_hi(0.0, y1, n_lower_air, stretch));
    }

    // Substrate: fine cells at interfaces with adjacent regions.
    // For stretch_both, compute cell count based on half-length so that each
    // half independently achieves min_cell at the interface.
    // When lower_air_gap=0 the bottom is just a ground wall — no need for
    // fine cells there; use stretch_hi (fine at strip end only).
    if geom.lower_air_gap > 0.0 {
        let n = 2 * cells_for_segment(geom.substrate_thickness / 2.0, min_cell, stretch).max(4);
        segments.push(stretch_both(y1, y2, n, stretch));
    } else {
        let n = cells_for_segment(geom.substrate_thickness, min_cell, stretch).max(4);
        segments.push(stretch_hi(y1, y2, n, stretch));
    }

    // Strip: same logic — if upper_air_gap=0 the top is just a wall.
    if geom.upper_air_gap > 0.0 {
        let n = 2 * cells_for_segment(geom.strip_thickness / 2.0, min_cell, stretch).max(4);
        segments.push(stretch_both(y2, y3, n, stretch));
    } else {
        let n = cells_for_segment(geom.strip_thickness, min_cell, stretch).max(4);
        segments.push(stretch_lo(y2, y3, n, stretch));
    }

    // Upper air gap (skip if zero)
    if geom.upper_air_gap > 0.0 {
        let n_upper_air = cells_for_segment(geom.upper_air_gap, min_cell, stretch).max(4);
        segments.push(stretch_lo(y3, y4, n_upper_air, stretch));
    }

    concat_segments(segments)
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum NodeType {
    /// Interior node, will be solved
    Interior,
    /// Strip conductor, phi = 1.0
    DirichletHot,
    /// Enclosure walls, phi = 0.0
    DirichletGnd,
    /// Symmetry plane, dphi/dx = 0
    Neumann,
}

pub struct Grid {
    pub nx: usize,
    pub ny: usize,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub phi: Vec<f64>,
    pub node_type: Vec<NodeType>,
    pub material: Vec<Material>,
}

impl Grid {
    pub fn from_geometry(geom: &Geometry, min_cells: usize) -> Self {
        let min_cell = geom.strip_thickness / min_cells as f64;
        let stretch = 1.2;

        let x = build_x_coords(geom, min_cell, stretch);
        let y = build_y_coords(geom, min_cell, stretch);

        let nx = x.len();
        let ny = y.len();
        let n = nx * ny;

        let mut node_type = vec![NodeType::Interior; n];
        let mut material = vec![Material::vacuum(); n];
        let mut phi = vec![0.0; n];

        for (j, &py) in y.iter().enumerate() {
            for (i, &px) in x.iter().enumerate() {
                let idx = j * nx + i;
                let nt = classify_node(px, py, i, j, nx, ny, geom);
                phi[idx] = if nt == NodeType::DirichletHot {
                    1.0
                } else {
                    0.0
                };
                node_type[idx] = nt;
                material[idx] = classify_material(px, py, geom);
            }
        }

        Grid {
            nx,
            ny,
            x,
            y,
            phi,
            node_type,
            material,
        }
    }

    /// Create a copy with all dielectric materials replaced by vacuum (ε_r=1).
    /// Used to compute the vacuum-fill capacitance C₀ for inductance extraction.
    pub fn vacuum_fill(&self) -> Self {
        let material = self
            .material
            .iter()
            .map(|m| {
                if m.is_conductor() {
                    m.clone()
                } else {
                    Material::vacuum()
                }
            })
            .collect();
        Grid {
            nx: self.nx,
            ny: self.ny,
            x: self.x.clone(),
            y: self.y.clone(),
            phi: self.phi.clone(),
            node_type: self.node_type.clone(),
            material,
        }
    }
}

fn classify_node(
    px: f64,
    py: f64,
    i: usize,
    j: usize,
    nx: usize,
    ny: usize,
    geom: &Geometry,
) -> NodeType {
    // Enclosure walls — top, bottom, right
    if j == 0 || j == ny - 1 || i == nx - 1 {
        return NodeType::DirichletGnd;
    }
    // Strip conductor — check before Neumann so symmetry-plane strip nodes
    // are properly fixed at phi=1 rather than treated as free variables.
    // Plating thickness is NOT added here; see README "Conductor plating".
    let half_strip = geom.strip_width / 2.0;
    let y_strip_bot = geom.lower_air_gap + geom.substrate_thickness;
    let y_strip_top = y_strip_bot + geom.strip_thickness;
    if px <= half_strip && py >= y_strip_bot && py <= y_strip_top {
        return NodeType::DirichletHot;
    }
    // Symmetry plane — left edge (non-conductor nodes only)
    if i == 0 {
        return NodeType::Neumann;
    }

    NodeType::Interior
}

fn classify_material(px: f64, py: f64, geom: &Geometry) -> Material {
    let half_enc = geom.enclosure_width / 2.0;
    let total_h = geom.total_height();

    // Enclosure walls
    if py <= 0.0 || py >= total_h || px >= half_enc {
        return geom.enclosure_material.clone();
    }

    let y_sub_bot = geom.lower_air_gap;
    let y_sub_top = y_sub_bot + geom.substrate_thickness;
    let y_strip_bot = y_sub_top;
    let y_strip_top = y_strip_bot + geom.strip_thickness;
    let half_strip = geom.strip_width / 2.0;

    // Strip conductor
    if px <= half_strip && py >= y_strip_bot && py <= y_strip_top {
        return geom.strip_material.clone();
    }

    // Substrate
    if py >= y_sub_bot && py <= y_sub_top {
        return geom.substrate_material.clone();
    }

    Material::vacuum()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::{Material, SolverConfig};
    use crate::geometry::Geometry;

    fn test_geometry() -> Geometry {
        Geometry {
            strip_width: 0.2e-3,
            strip_thickness: 35e-6,
            strip_material: Material::copper(),
            substrate_thickness: 0.508e-3,
            substrate_material: Material::ro5880(),
            upper_air_gap: 10e-3,
            lower_air_gap: 7e-3,
            enclosure_width: 20e-3,
            enclosure_material: Material::aluminum(),
            strip_plating: vec![],
            enclosure_plating: vec![],
        }
    }

    #[test]
    fn test_x_coords() {
        let geom = test_geometry();
        let min_cell = geom.strip_thickness / 10.0;
        let x = build_x_coords(&geom, min_cell, 1.2);

        println!("nx = {}", x.len());
        println!("x[0]  = {:.6e} (should be 0.0)", x[0]);
        println!(
            "x[-1] = {:.6e} (should be {:.6e})",
            x.last().unwrap(),
            geom.enclosure_width / 2.0
        );

        // check strip edge is exactly represented
        let half_strip = geom.strip_width / 2.0;
        let strip_edge_idx = x.iter().position(|&v| (v - half_strip).abs() < 1e-15);
        println!("strip edge at x[{:?}] = {:.6e}", strip_edge_idx, half_strip);

        // check monotonically increasing
        for i in 1..x.len() {
            assert!(x[i] > x[i - 1], "x not monotonic at i={}", i);
        }

        // print spacing to see stretching
        println!("\nCell spacings in x:");
        for i in 1..x.len() {
            println!("  dx[{}] = {:.6e}", i, x[i] - x[i - 1]);
        }
    }

    #[test]
    fn test_y_coords() {
        let geom = test_geometry();
        let min_cell = geom.strip_thickness / 10.0;
        let y = build_y_coords(&geom, min_cell, 1.2);

        println!("ny = {}", y.len());
        println!("y[0]  = {:.6e} (should be 0.0)", y[0]);
        println!(
            "y[-1] = {:.6e} (should be {:.6e})",
            y.last().unwrap(),
            geom.total_height()
        );

        // check key interfaces are exactly represented
        let interfaces = [
            (geom.lower_air_gap, "substrate bottom"),
            (
                geom.lower_air_gap + geom.substrate_thickness,
                "strip bottom",
            ),
            (
                geom.lower_air_gap + geom.substrate_thickness + geom.strip_thickness,
                "strip top",
            ),
        ];
        for (y_ref, name) in interfaces {
            let idx = y.iter().position(|&v| (v - y_ref).abs() < 1e-15);
            println!("{} at y[{:?}] = {:.6e}", name, idx, y_ref);
        }

        // check monotonically increasing
        for i in 1..y.len() {
            assert!(y[i] > y[i - 1], "y not monotonic at i={}", i);
        }

        println!("\nCell spacings in y:");
        for i in 1..y.len() {
            println!("  dy[{}] = {:.6e}", i, y[i] - y[i - 1]);
        }
    }

    #[test]
    fn test_classify() {
        let geom = test_geometry();
        let solver = SolverConfig::default();
        let grid = Grid::from_geometry(&geom, solver.min_cells);

        let hot_count = grid
            .node_type
            .iter()
            .filter(|&&t| t == NodeType::DirichletHot)
            .count();
        let gnd_count = grid
            .node_type
            .iter()
            .filter(|&&t| t == NodeType::DirichletGnd)
            .count();
        let neumann_count = grid
            .node_type
            .iter()
            .filter(|&&t| t == NodeType::Neumann)
            .count();
        let interior_count = grid
            .node_type
            .iter()
            .filter(|&&t| t == NodeType::Interior)
            .count();

        println!(
            "Grid: {}x{} = {} nodes",
            grid.nx,
            grid.ny,
            grid.nx * grid.ny
        );
        println!("  DirichletHot: {}", hot_count);
        println!("  DirichletGnd: {}", gnd_count);
        println!("  Neumann:      {}", neumann_count);
        println!("  Interior:     {}", interior_count);

        assert!(hot_count > 0, "no hot nodes");
        assert!(gnd_count > 0, "no ground nodes");
        // Neumann nodes are i=0 non-conductor, non-wall nodes.
        // ny - 2 total i=0 interior rows, minus those that fall within the strip.
        assert!(
            neumann_count < grid.ny - 2,
            "some i=0 strip nodes should be DirichletHot, not Neumann"
        );
        assert!(
            neumann_count > 0,
            "should have Neumann nodes on symmetry plane"
        );
        assert_eq!(
            hot_count + gnd_count + neumann_count + interior_count,
            grid.nx * grid.ny,
            "node counts don't add up"
        );
    }

    fn microstrip_geometry() -> Geometry {
        Geometry {
            strip_width: 0.2e-3,
            strip_thickness: 35e-6,
            strip_material: Material::copper(),
            substrate_thickness: 0.504e-3,
            substrate_material: Material::ro5880(),
            upper_air_gap: 10e-3,
            lower_air_gap: 0.0,
            enclosure_width: 20e-3,
            enclosure_material: Material::aluminum(),
            strip_plating: vec![],
            enclosure_plating: vec![],
        }
    }

    #[test]
    fn test_y_coords_microstrip() {
        let geom = microstrip_geometry();
        let min_cell = geom.strip_thickness / 10.0;
        let y = build_y_coords(&geom, min_cell, 1.2);

        // First coordinate should be 0 (ground plane)
        assert_eq!(y[0], 0.0);
        // Last coordinate should be total height
        assert!(
            (y.last().unwrap() - geom.total_height()).abs() < 1e-15,
            "last y should be total_height"
        );
        // Monotonically increasing (no zero-length cells)
        for i in 1..y.len() {
            assert!(y[i] > y[i - 1], "y not monotonic at i={}", i);
        }
        // Substrate bottom (= ground plane) should be at y=0
        assert!(
            y.iter().any(|&v| v.abs() < 1e-15),
            "y=0 (ground/substrate bottom) should be in coords"
        );
        // Strip bottom at substrate_thickness
        assert!(
            y.iter()
                .any(|&v| (v - geom.substrate_thickness).abs() < 1e-15),
            "strip bottom should be in coords"
        );
    }

    #[test]
    fn test_classify_microstrip() {
        let geom = microstrip_geometry();
        let grid = Grid::from_geometry(&geom, 1);

        let hot_count = grid
            .node_type
            .iter()
            .filter(|&&t| t == NodeType::DirichletHot)
            .count();
        let gnd_count = grid
            .node_type
            .iter()
            .filter(|&&t| t == NodeType::DirichletGnd)
            .count();
        let neumann_count = grid
            .node_type
            .iter()
            .filter(|&&t| t == NodeType::Neumann)
            .count();

        assert!(hot_count > 0, "no hot nodes in microstrip");
        assert!(gnd_count > 0, "no ground nodes in microstrip");
        assert!(neumann_count > 0, "no Neumann nodes in microstrip");
        // Bottom row (j=0) should all be DirichletGnd
        for i in 0..grid.nx {
            assert_eq!(
                grid.node_type[i],
                NodeType::DirichletGnd,
                "bottom row node {} should be ground",
                i
            );
        }
    }
}
