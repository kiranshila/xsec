use anyhow::{Context, Result};
use std::path::Path;
use vtkio::Vtk;
use vtkio::model::*;

use crate::config::SweepPoint;
use crate::grid::{Grid, NodeType};

fn node_type_code(t: NodeType) -> i32 {
    match t {
        NodeType::Interior => 0,
        NodeType::DirichletHot => 1,
        NodeType::DirichletGnd => 2,
        NodeType::Neumann => 3,
    }
}

fn compute_e_field(grid: &Grid) -> Vec<f64> {
    let nx = grid.nx;
    let ny = grid.ny;
    let mut e = Vec::with_capacity(nx * ny * 3);

    for j in 0..ny {
        for i in 0..nx {
            let idx = j * nx + i;

            // E = 0 inside conductors
            if matches!(
                grid.node_type[idx],
                NodeType::DirichletHot | NodeType::DirichletGnd
            ) {
                e.extend_from_slice(&[0.0, 0.0, 0.0]);
                continue;
            }

            // Ex = -dphi/dx
            let ex = if i == 0 {
                // Neumann symmetry plane: Ex = 0 by definition
                0.0
            } else if i == nx - 1 {
                -(grid.phi[idx] - grid.phi[j * nx + (i - 1)]) / (grid.x[i] - grid.x[i - 1])
            } else {
                -(grid.phi[j * nx + (i + 1)] - grid.phi[j * nx + (i - 1)])
                    / (grid.x[i + 1] - grid.x[i - 1])
            };

            // Ey = -dphi/dy
            let ey = if j == 0 {
                -(grid.phi[(j + 1) * nx + i] - grid.phi[idx]) / (grid.y[j + 1] - grid.y[j])
            } else if j == ny - 1 {
                -(grid.phi[idx] - grid.phi[(j - 1) * nx + i]) / (grid.y[j] - grid.y[j - 1])
            } else {
                -(grid.phi[(j + 1) * nx + i] - grid.phi[(j - 1) * nx + i])
                    / (grid.y[j + 1] - grid.y[j - 1])
            };

            e.extend_from_slice(&[ex, ey, 0.0]);
        }
    }
    e
}

struct MirroredDomain {
    x: Vec<f64>,
    phi: Vec<f64>,
    node_type: Vec<i32>,
    epsilon_r: Vec<f64>,
    sigma: Vec<f64>,
    e_field: Vec<f64>,
}

/// Build full-domain arrays by mirroring the half-domain solution about x=0.
fn mirror_domain(grid: &Grid) -> MirroredDomain {
    let nx = grid.nx;
    let ny = grid.ny;
    let nx_full = 2 * nx - 1; // x=0 appears once at the centre
    let n_full = nx_full * ny;

    // x coords: [-x[nx-1], ..., -x[1], x[0]=0, x[1], ..., x[nx-1]]
    let x_full: Vec<f64> = grid.x[1..]
        .iter()
        .rev()
        .map(|&v| -v)
        .chain(grid.x.iter().copied())
        .collect();

    let e_half = compute_e_field(grid);

    let mut phi = Vec::with_capacity(n_full);
    let mut nt: Vec<i32> = Vec::with_capacity(n_full);
    let mut eps = Vec::with_capacity(n_full);
    let mut sigma = Vec::with_capacity(n_full);
    let mut e = Vec::with_capacity(n_full * 3);

    for j in 0..ny {
        // Left (mirrored) half: i_orig runs nx-1 down to 1
        for i_orig in (1..nx).rev() {
            let idx = j * nx + i_orig;
            let e0 = idx * 3;
            phi.push(grid.phi[idx]);
            nt.push(node_type_code(grid.node_type[idx]));
            eps.push(grid.material[idx].epsilon_r);
            sigma.push(grid.material[idx].sigma);
            e.push(-e_half[e0]); // Ex flips sign across symmetry plane
            e.push(e_half[e0 + 1]); // Ey is symmetric
            e.push(0.0);
        }
        // Right (original) half: i_orig = 0..nx-1
        for i_orig in 0..nx {
            let idx = j * nx + i_orig;
            let e0 = idx * 3;
            phi.push(grid.phi[idx]);
            nt.push(node_type_code(grid.node_type[idx]));
            eps.push(grid.material[idx].epsilon_r);
            sigma.push(grid.material[idx].sigma);
            e.push(e_half[e0]);
            e.push(e_half[e0 + 1]);
            e.push(0.0);
        }
    }

    MirroredDomain {
        x: x_full,
        phi,
        node_type: nt,
        epsilon_r: eps,
        sigma,
        e_field: e,
    }
}

/// Format a length in metres as a human-readable string (mm or um).
fn fmt_len(m: f64) -> String {
    let mm = m * 1e3;
    if mm >= 0.1 {
        format!("{:.3}mm", mm)
    } else {
        format!("{:.1}um", m * 1e6)
    }
}

/// Format a frequency in Hz as a human-readable string.
fn fmt_freq(hz: f64) -> String {
    if hz >= 1e9 {
        format!("{:.3}GHz", hz / 1e9)
    } else if hz >= 1e6 {
        format!("{:.3}MHz", hz / 1e6)
    } else {
        format!("{:.3}kHz", hz / 1e3)
    }
}

fn vtk_title(pt: &SweepPoint) -> String {
    format!(
        "xsec: w={} t={} sub={}({}) gap={}/{} enc={} f={}",
        fmt_len(pt.strip_width),
        fmt_len(pt.strip_thickness),
        pt.substrate_material_ref.name(),
        fmt_len(pt.substrate_thickness),
        fmt_len(pt.upper_air_gap),
        fmt_len(pt.lower_air_gap),
        fmt_len(pt.enclosure_width),
        fmt_freq(pt.frequency),
    )
}

pub fn write(path: &Path, grid: &Grid, pt: &SweepPoint) -> Result<()> {
    let md = mirror_domain(grid);
    let nx_full = md.x.len();

    let vtk = Vtk {
        version: Version::new(),
        title: vtk_title(pt),
        byte_order: ByteOrder::LittleEndian,
        file_path: None,
        data: DataSet::inline(RectilinearGridPiece {
            extent: Extent::Dims([nx_full as u32, grid.ny as u32, 1]),
            coords: Coordinates {
                x: IOBuffer::F64(md.x),
                y: IOBuffer::F64(grid.y.clone()),
                z: IOBuffer::F64(vec![0.0]),
            },
            data: Attributes {
                point: vec![
                    Attribute::DataArray(DataArray {
                        name: String::from("phi"),
                        elem: ElementType::Scalars {
                            num_comp: 1,
                            lookup_table: None,
                        },
                        data: IOBuffer::F64(md.phi),
                    }),
                    Attribute::DataArray(DataArray {
                        name: String::from("node_type"),
                        elem: ElementType::Scalars {
                            num_comp: 1,
                            lookup_table: None,
                        },
                        data: IOBuffer::I32(md.node_type),
                    }),
                    Attribute::DataArray(DataArray {
                        name: String::from("epsilon_r"),
                        elem: ElementType::Scalars {
                            num_comp: 1,
                            lookup_table: None,
                        },
                        data: IOBuffer::F64(md.epsilon_r),
                    }),
                    Attribute::DataArray(DataArray {
                        name: String::from("sigma"),
                        elem: ElementType::Scalars {
                            num_comp: 1,
                            lookup_table: None,
                        },
                        data: IOBuffer::F64(md.sigma),
                    }),
                    Attribute::DataArray(DataArray {
                        name: String::from("E"),
                        elem: ElementType::Vectors,
                        data: IOBuffer::F64(md.e_field),
                    }),
                ],
                ..Default::default()
            },
        }),
    };

    vtk.export_ascii(path)
        .with_context(|| format!("failed to write VTK file {}", path.display()))?;

    Ok(())
}
