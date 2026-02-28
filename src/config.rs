use anyhow::Context;
use anyhow::Result;
use serde::Deserialize;
use std::path::Path;

#[derive(Deserialize)]
pub struct Config {
    pub geometry: GeometryConfig,
    #[serde(default)]
    pub solver: SolverConfig,
}

#[derive(Deserialize, Clone, Debug)]
pub struct Material {
    pub epsilon_r: f64,
    pub mu_r: f64,
    pub sigma: f64,
    pub tan_delta: f64,
}

#[derive(Deserialize, Clone, Debug)]
#[serde(untagged)]
pub enum MaterialRef {
    Named(String),
    Inline(Material),
}

impl MaterialRef {
    pub fn resolve(&self) -> anyhow::Result<Material> {
        match self {
            MaterialRef::Inline(m) => Ok(m.clone()),
            MaterialRef::Named(name) => match name.as_str() {
                "copper" => Ok(Material::copper()),
                "aluminum" => Ok(Material::aluminum()),
                "nickel" => Ok(Material::nickel()),
                "gold" => Ok(Material::gold()),
                "palladium" => Ok(Material::palladium()),
                "ro5880" => Ok(Material::ro5880()),
                "zyf300ca-c" => Ok(Material::zyf300ca_c()),
                "zyf255da" => Ok(Material::zyf255da()),
                "zyf300ca-p" => Ok(Material::zyf300ca_p()),
                "zyf265d" => Ok(Material::zyf265d()),
                "vacuum" => Ok(Material::vacuum()),
                _ => anyhow::bail!("unknown material '{}'", name),
            },
        }
    }

    pub fn name(&self) -> String {
        match self {
            MaterialRef::Named(n) => n.clone(),
            MaterialRef::Inline(m) => {
                if m.is_conductor() {
                    format!("conductor(σ={:.2e})", m.sigma)
                } else {
                    format!("dielectric(εr={:.2},tanδ={:.4})", m.epsilon_r, m.tan_delta)
                }
            }
        }
    }
}

impl Material {
    pub const fn vacuum() -> Self {
        Self {
            epsilon_r: 1.0,
            mu_r: 1.0,
            sigma: 0.0,
            tan_delta: 0.0,
        }
    }

    pub const fn conductor(sigma: f64, mu_r: f64) -> Self {
        Self {
            epsilon_r: 1.0,
            mu_r,
            sigma,
            tan_delta: 0.0,
        }
    }

    pub const fn dielectric(epsilon_r: f64, tan_delta: f64) -> Self {
        Self {
            epsilon_r,
            mu_r: 1.0,
            sigma: 0.0,
            tan_delta,
        }
    }

    pub const fn copper() -> Self {
        Self::conductor(5.8e7, 1.0)
    }

    pub const fn aluminum() -> Self {
        Self::conductor(3.5e7, 1.0)
    }

    pub const fn nickel() -> Self {
        Self::conductor(1.43e7, 100.0)
    }

    pub const fn gold() -> Self {
        Self::conductor(4.1e7, 1.0)
    }

    pub const fn palladium() -> Self {
        Self::conductor(9.5e6, 1.0)
    }

    pub const fn ro5880() -> Self {
        Self::dielectric(2.2, 0.0009)
    }

    // JLCPCB PTFE laminates
    pub const fn zyf300ca_c() -> Self {
        Self::dielectric(2.94, 0.0016)
    }

    pub const fn zyf255da() -> Self {
        Self::dielectric(2.55, 0.0018)
    }

    pub const fn zyf300ca_p() -> Self {
        Self::dielectric(3.0, 0.0018)
    }

    pub const fn zyf265d() -> Self {
        Self::dielectric(2.65, 0.0019)
    }

    // these cannot be const fn — float comparisons not stable in const context
    pub fn is_conductor(&self) -> bool {
        self.sigma > 1e3
    }

    pub fn is_dielectric(&self) -> bool {
        !self.is_conductor()
    }
}

/// A plating layer as specified in the config file (with MaterialRef, needs resolving).
#[derive(Deserialize, Clone, Debug)]
pub struct PlatingLayerConfig {
    pub material: MaterialRef,
    pub thickness: f64,
}

/// A resolved plating layer (with Material).
#[derive(Clone, Debug)]
pub struct PlatingLayer {
    pub material: Material,
    pub thickness: f64,
}

/// A parameter that can be a single value or a list of values for sweeping.
#[derive(Deserialize, Clone, Debug)]
#[serde(untagged)]
pub enum Param<T> {
    Single(T),
    Multiple(Vec<T>),
}

impl<T: Clone> Param<T> {
    pub fn values(&self) -> Vec<T> {
        match self {
            Param::Single(v) => vec![v.clone()],
            Param::Multiple(v) => v.clone(),
        }
    }

    pub fn len(&self) -> usize {
        match self {
            Param::Single(_) => 1,
            Param::Multiple(v) => v.len(),
        }
    }
}

/// A float parameter that can be a single value, a list, or a range with step.
#[derive(Deserialize, Clone, Debug)]
#[serde(untagged)]
pub enum FloatParam {
    Range { start: f64, stop: f64, step: f64 },
    Single(f64),
    Multiple(Vec<f64>),
}

impl FloatParam {
    pub fn values(&self) -> Vec<f64> {
        match self {
            FloatParam::Single(v) => vec![*v],
            FloatParam::Multiple(v) => v.clone(),
            FloatParam::Range { start, stop, step } => {
                let n = ((*stop - *start) / *step).round() as usize;
                (0..=n).map(|i| *start + i as f64 * *step).collect()
            }
        }
    }

    pub fn len(&self) -> usize {
        match self {
            FloatParam::Single(_) => 1,
            FloatParam::Multiple(v) => v.len(),
            FloatParam::Range { start, stop, step } => {
                ((*stop - *start) / *step).round() as usize + 1
            }
        }
    }
}

#[derive(Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum GeometryConfig {
    SuspendedStripline {
        strip_width: FloatParam,
        strip_thickness: FloatParam,
        substrate_thickness: FloatParam,
        substrate_material: Param<MaterialRef>,
        upper_air_gap: FloatParam,
        lower_air_gap: FloatParam,
        enclosure_width: FloatParam,
        enclosure_material: Param<MaterialRef>,
        strip_material: Param<MaterialRef>,
        #[serde(default)]
        strip_plating: Vec<PlatingLayerConfig>,
        #[serde(default)]
        enclosure_plating: Vec<PlatingLayerConfig>,
    },
}

#[derive(Deserialize, Clone)]
pub struct SolverConfig {
    pub frequency: FloatParam,
    pub min_cells: usize,
    pub r_tol: f64,
    pub max_refinements: usize,
}

impl Default for SolverConfig {
    fn default() -> Self {
        Self {
            frequency: FloatParam::Single(2e9),
            min_cells: 1,
            r_tol: 0.001,
            max_refinements: 1000,
        }
    }
}

/// A single point in the parameter sweep — all scalar values.
#[derive(Clone)]
pub struct SweepPoint {
    pub strip_width: f64,
    pub strip_thickness: f64,
    pub substrate_thickness: f64,
    pub substrate_material_ref: MaterialRef,
    pub upper_air_gap: f64,
    pub lower_air_gap: f64,
    pub enclosure_width: f64,
    pub enclosure_material_ref: MaterialRef,
    pub strip_material_ref: MaterialRef,
    pub strip_plating: Vec<PlatingLayerConfig>,
    pub enclosure_plating: Vec<PlatingLayerConfig>,
    pub frequency: f64,
}

impl SweepPoint {
    /// Key that identifies the geometry variant (everything except frequency).
    /// Two sweep points with the same geometry_key produce identical field solutions.
    pub fn geometry_key(&self) -> String {
        format!(
            "{}|{}|{}|{}|{}|{}|{}|{}|{}",
            self.strip_width.to_bits(),
            self.strip_thickness.to_bits(),
            self.substrate_thickness.to_bits(),
            self.substrate_material_ref.name(),
            self.upper_air_gap.to_bits(),
            self.lower_air_gap.to_bits(),
            self.enclosure_width.to_bits(),
            self.enclosure_material_ref.name(),
            self.strip_material_ref.name(),
        )
    }
}

impl Config {
    /// Expand all sweepable parameters into their cartesian product.
    pub fn expand(&self) -> Vec<SweepPoint> {
        match &self.geometry {
            GeometryConfig::SuspendedStripline {
                strip_width,
                strip_thickness,
                substrate_thickness,
                substrate_material,
                upper_air_gap,
                lower_air_gap,
                enclosure_width,
                enclosure_material,
                strip_material,
                strip_plating,
                enclosure_plating,
            } => {
                let sw = strip_width.values();
                let st = strip_thickness.values();
                let subt = substrate_thickness.values();
                let subm = substrate_material.values();
                let uag = upper_air_gap.values();
                let lag = lower_air_gap.values();
                let ew = enclosure_width.values();
                let em = enclosure_material.values();
                let sm = strip_material.values();
                let freq = self.solver.frequency.values();

                let dims = [
                    sw.len(),
                    st.len(),
                    subt.len(),
                    subm.len(),
                    uag.len(),
                    lag.len(),
                    ew.len(),
                    em.len(),
                    sm.len(),
                    freq.len(),
                ];
                let total: usize = dims.iter().product();
                let mut points = Vec::with_capacity(total);

                for flat in 0..total {
                    let mut idx = flat;
                    let fi = idx % dims[9];
                    idx /= dims[9];
                    let smi = idx % dims[8];
                    idx /= dims[8];
                    let emi = idx % dims[7];
                    idx /= dims[7];
                    let ewi = idx % dims[6];
                    idx /= dims[6];
                    let lagi = idx % dims[5];
                    idx /= dims[5];
                    let uagi = idx % dims[4];
                    idx /= dims[4];
                    let subi = idx % dims[3];
                    idx /= dims[3];
                    let subti = idx % dims[2];
                    idx /= dims[2];
                    let sti = idx % dims[1];
                    idx /= dims[1];
                    let swi = idx;

                    points.push(SweepPoint {
                        strip_width: sw[swi],
                        strip_thickness: st[sti],
                        substrate_thickness: subt[subti],
                        substrate_material_ref: subm[subi].clone(),
                        upper_air_gap: uag[uagi],
                        lower_air_gap: lag[lagi],
                        enclosure_width: ew[ewi],
                        enclosure_material_ref: em[emi].clone(),
                        strip_material_ref: sm[smi].clone(),
                        strip_plating: strip_plating.clone(),
                        enclosure_plating: enclosure_plating.clone(),
                        frequency: freq[fi],
                    });
                }
                points
            }
        }
    }

    pub fn sweep_dimensions(&self) -> Vec<(&str, usize)> {
        let mut dims = Vec::new();
        match &self.geometry {
            GeometryConfig::SuspendedStripline {
                strip_width,
                strip_thickness,
                substrate_thickness,
                substrate_material,
                upper_air_gap,
                lower_air_gap,
                enclosure_width,
                enclosure_material,
                strip_material,
                strip_plating: _,
                enclosure_plating: _,
            } => {
                if strip_width.len() > 1 {
                    dims.push(("strip_width", strip_width.len()));
                }
                if strip_thickness.len() > 1 {
                    dims.push(("strip_thickness", strip_thickness.len()));
                }
                if substrate_thickness.len() > 1 {
                    dims.push(("substrate_thickness", substrate_thickness.len()));
                }
                if substrate_material.len() > 1 {
                    dims.push(("substrate_material", substrate_material.len()));
                }
                if upper_air_gap.len() > 1 {
                    dims.push(("upper_air_gap", upper_air_gap.len()));
                }
                if lower_air_gap.len() > 1 {
                    dims.push(("lower_air_gap", lower_air_gap.len()));
                }
                if enclosure_width.len() > 1 {
                    dims.push(("enclosure_width", enclosure_width.len()));
                }
                if enclosure_material.len() > 1 {
                    dims.push(("enclosure_material", enclosure_material.len()));
                }
                if strip_material.len() > 1 {
                    dims.push(("strip_material", strip_material.len()));
                }
                if self.solver.frequency.len() > 1 {
                    dims.push(("frequency", self.solver.frequency.len()));
                }
            }
        }
        dims
    }
}

pub fn load(path: &Path) -> Result<Config> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("failed to read config file {}", path.display()))?;
    toml::from_str(&text).with_context(|| format!("failed to parse config file {}", path.display()))
}
