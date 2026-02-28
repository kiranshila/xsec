use crate::config::{Material, PlatingLayer, SweepPoint};
use anyhow::Result;

#[derive(Clone)]
pub struct Geometry {
    pub strip_width: f64,
    pub strip_thickness: f64,
    pub strip_material: Material,
    pub substrate_thickness: f64,
    pub substrate_material: Material,
    pub upper_air_gap: f64,
    pub lower_air_gap: f64,
    pub enclosure_width: f64,
    pub enclosure_material: Material,
    pub strip_plating: Vec<PlatingLayer>,
    pub enclosure_plating: Vec<PlatingLayer>,
}

impl Geometry {
    pub fn total_height(&self) -> f64 {
        self.lower_air_gap + self.substrate_thickness + self.strip_thickness + self.upper_air_gap
    }
}

pub fn from_sweep_point(pt: &SweepPoint) -> Result<Geometry> {
    let strip_material = pt.strip_material_ref.resolve()?;
    let substrate_material = pt.substrate_material_ref.resolve()?;
    let enclosure_material = pt.enclosure_material_ref.resolve()?;

    anyhow::ensure!(
        pt.enclosure_width > pt.strip_width,
        "enclosure_width ({:.3e}) must be greater than strip_width ({:.3e})",
        pt.enclosure_width,
        pt.strip_width
    );
    anyhow::ensure!(
        strip_material.is_conductor(),
        "strip_material must be a conductor"
    );
    anyhow::ensure!(
        substrate_material.is_dielectric(),
        "substrate_material must be a dielectric"
    );
    anyhow::ensure!(
        enclosure_material.is_conductor(),
        "enclosure_material must be a conductor"
    );

    let resolve_plating =
        |layers: &[crate::config::PlatingLayerConfig], label: &str| -> Result<Vec<PlatingLayer>> {
            layers
                .iter()
                .enumerate()
                .map(|(i, lc)| {
                    let mat = lc.material.resolve()?;
                    anyhow::ensure!(
                        mat.is_conductor(),
                        "{} plating layer {} ({}) must be a conductor",
                        label,
                        i,
                        lc.material.name()
                    );
                    Ok(PlatingLayer {
                        material: mat,
                        thickness: lc.thickness,
                    })
                })
                .collect()
        };

    let strip_plating = resolve_plating(&pt.strip_plating, "strip")?;
    let enclosure_plating = resolve_plating(&pt.enclosure_plating, "enclosure")?;

    Ok(Geometry {
        strip_width: pt.strip_width,
        strip_thickness: pt.strip_thickness,
        strip_material,
        substrate_thickness: pt.substrate_thickness,
        substrate_material,
        upper_air_gap: pt.upper_air_gap,
        lower_air_gap: pt.lower_air_gap,
        enclosure_width: pt.enclosure_width,
        enclosure_material,
        strip_plating,
        enclosure_plating,
    })
}
