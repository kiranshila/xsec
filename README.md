# xsec

2D cross-section field solver for transmission lines. Computes RLGC parameters, characteristic impedance, and attenuation for suspended stripline geometries by solving Laplace's equation $\nabla \cdot (\varepsilon \nabla \varphi) = 0$ on an adaptive finite-difference grid.

## What it does

Given a suspended stripline cross-section (strip conductor, dielectric substrate, metallic enclosure), xsec:

1. Solves the 2D Laplace equation on an irregular rectilinear grid with geometric cell stretching
2. Extracts per-unit-length RLGC parameters:
   - $C$ from Gauss's law surface charge integration
   - $L = \mu_0 \varepsilon_0 / C_0$ from the vacuum-fill capacitance
   - $R$ via the power-current method using vacuum surface charge density
   - $G$ via incremental permittivity perturbation (avoids $E$-field discontinuity artifacts)
3. Reports $Z_0$, effective permittivity, and attenuation
4. For microstrip geometries, compares against Hammerstad-Jensen 1980 closed-form formulas

The solver exploits the cross-section's bilateral symmetry, solving only the right half-domain (x ≥ 0) with a Neumann boundary at the symmetry plane.

## Building

### With Nix (recommended)

The project includes a Nix flake with reproducible builds and a dev shell:

```sh
nix build          # build the binary
nix develop        # enter dev shell (includes ParaView for VTK visualization)
nix flake check    # run clippy, fmt, toml-fmt, and cargo-audit
```

### With Cargo

Requires Rust 1.85+ (2024 edition):

```sh
cargo build --release
```

## Usage

```
xsec <config.toml> [--csv <path>] [--vtk <path>]
```

- `config.toml` — TOML configuration file describing the geometry and solver settings
- `--csv <path>` — write results to a CSV file (sweep mode; defaults to stdout if omitted)
- `--vtk <path>` — write field solution to VTK file (single point) or directory of VTK files (sweep)

### Single-point mode

When the config file defines a single geometry and frequency, xsec runs in verbose mode with per-refinement-step output:

```
$ xsec single.toml --vtk out.vtk
Solving (R tol = 0.1%):
  min_cells= 16  R=1.6318e0 Ohm/m  (5.476s)
  min_cells= 32  R=1.6327e0 Ohm/m  Δ=0.06%  (8.150s)

RLGC Results
  R  = 1.632740 Ohm/m
  L  = 0.137750 μH/m
  G  = 197.264296 μS/m
  C  = 91.731013 pF/m
  Z0 = 38.751 Ω
  εe = 1.1357
  α  = 0.0211 Np/m  (0.1830 dB/m)

VTK written to out.vtk
```

### Sweep mode

When any parameter is a list, xsec expands the full cartesian product and solves in parallel. Since the Laplace solve is frequency-independent, each unique geometry is solved only once — frequency variants share the converged grid and only recompute the (cheap) frequency-dependent R and G scaling.

```
$ xsec sweep.toml --csv results.csv --vtk vtk_out/
Parameter sweep: 48 points, 6 unique geometries [strip_width(2) x substrate_thickness(3) x frequency(8)]
  Solving [==============================] 6/6 geometries (34s elapsed, ~0s remaining)
Solved 6/6 geometries in 34.544s (6 converged, 0 hit max refinements)
CSV written to results.csv
VTK written to vtk_out/ (6 files)
```

The CSV includes convergence diagnostics (`final_min_cells`, `r_delta`, `converged`) alongside RLGC results. VTK files are written per unique geometry (one per file), not per frequency.

## Configuration

Configuration is a TOML file with `[geometry]` and `[solver]` sections. Numeric parameters can be a scalar, a list, or a range for sweeping.

```toml
[geometry]
type = "suspended_stripline"

# Strip conductor
strip_width = 18e-3           # scalar, list, or range (see below)
strip_thickness = 35e-6
strip_material = "copper"

# Dielectric substrate
substrate_thickness = 0.503e-3
substrate_material = "ro5880"

# Air gaps above and below the substrate
upper_air_gap = 10e-3
lower_air_gap = 7e-3

# Metallic enclosure
enclosure_width = 20e-3       # must be > strip_width
enclosure_material = "aluminum"

[solver]
frequency = 2e9               # Hz (scalar, list, or range)
min_cells = 16                # minimum cells across strip thickness (initial grid)
r_tol = 0.001                 # relative R convergence tolerance (0.1%)
max_refinements = 5           # max grid doublings for convergence
```

### Parameter formats

Numeric parameters (`strip_width`, `frequency`, etc.) accept three formats:

```toml
strip_width = 18e-3                                        # single value
strip_width = [0.2e-3, 5e-3, 10e-3, 15e-3]                # explicit list
strip_width = { start = 0.2e-3, stop = 15e-3, step = 0.1e-3 }  # inclusive range
```

Ranges generate values from `start` to `stop` (inclusive) stepping by `step`.

### Built-in materials

| Name | Type | Properties |
|------|------|-----------|
| `copper` | conductor | $\sigma = 5.8 \times 10^7$ S/m |
| `aluminum` | conductor | $\sigma = 3.5 \times 10^7$ S/m |
| `nickel` | conductor | $\sigma = 1.43 \times 10^7$ S/m, $\mu_r = 100$ |
| `gold` | conductor | $\sigma = 4.1 \times 10^7$ S/m |
| `palladium` | conductor | $\sigma = 9.5 \times 10^6$ S/m |
| `ro5880` | dielectric | $\varepsilon_r = 2.20$, $\tan\delta = 0.0009$ |
| `zyf300ca-c` | dielectric | $\varepsilon_r = 2.94$, $\tan\delta = 0.0016$ |
| `zyf255da` | dielectric | $\varepsilon_r = 2.55$, $\tan\delta = 0.0018$ |
| `zyf300ca-p` | dielectric | $\varepsilon_r = 3.00$, $\tan\delta = 0.0018$ |
| `zyf265d` | dielectric | $\varepsilon_r = 2.65$, $\tan\delta = 0.0019$ |
| `vacuum` | dielectric | $\varepsilon_r = 1.00$, $\tan\delta = 0$ |

Custom materials can be specified inline:

```toml
substrate_material = { epsilon_r = 3.5, mu_r = 1.0, sigma = 0.0, tan_delta = 0.002 }
```

### Conductor plating

Optional plating layers can be applied to the strip and/or enclosure conductors. Layers are listed inside-out, from the bulk conductor toward the surface. Omitting the plating fields gives bare-conductor behavior.

```toml
# ENIG finish on strip
strip_plating = [
    { material = "nickel", thickness = 5e-6 },
    { material = "gold", thickness = 0.05e-6 },
]

# EPENIG finish on strip
strip_plating = [
    { material = "nickel", thickness = 5e-6 },
    { material = "palladium", thickness = 0.1e-6 },
    { material = "gold", thickness = 0.05e-6 },
]
```

Plating affects only the surface resistance $R_s$, not the 2D field solve — conductors are Dirichlet boundaries regardless of their surface finish. Different plating stacks on the same geometry share the same converged grid.

Note: the conductor cross-section in the field solve is determined by `strip_width` and `strip_thickness` alone. The plating thickness is **not** added to the Dirichlet block dimensions. This is intentional — plating layers (typically a few μm) are thin compared to the strip dimensions and their geometric effect on $C$, $L$, and $Z_0$ is negligible. Their dominant effect is on $R_s$, which is handled by the transmission-line cascade. If you need to account for the geometric effect, include the plating thickness in `strip_thickness`.

## VTK output

VTK files contain the full (mirrored) domain with:

- **Point data**: `phi` (potential), `E` (electric field vector), `epsilon_r`, `sigma`, `node_type`
- **Title**: human-readable geometry summary, e.g. `xsec: w=18.000mm t=35.0um sub=ro5880(0.503mm) gap=10.000mm/7.000mm enc=20.000mm f=2.000GHz`

Open in [ParaView](https://www.paraview.org/) for visualization. The title appears directly in the ParaView pipeline browser.

## Method

### Grid

An irregular rectilinear grid with geometric cell stretching (ratio 1.2) places fine cells near conductor edges and dielectric interfaces, coarse cells in open air regions. The grid is built for the right half-domain only (x ≥ 0), exploiting bilateral symmetry.

### Solver

The discretised Laplace equation $\nabla \cdot (\varepsilon \nabla \varphi) = 0$ is assembled into a sparse linear system and solved via sparse LU factorisation ([faer](https://github.com/sarah-ek/faer-rs)). Boundary conditions:

- **Dirichlet**: $\varphi = 1$ on the strip, $\varphi = 0$ on enclosure walls
- **Neumann**: $\partial\varphi/\partial x = 0$ at the symmetry plane ($x = 0$)

### Adaptive refinement with Richardson extrapolation

The grid is successively doubled (`min_cells` $\times 2$ each step) until $R$ converges. Since $R$ converges slowest (due to the corner singularity in surface charge density, $\sigma_0 \sim r^{-1/3}$ at 90° corners), it gates the refinement loop.

Raw successive differences can be noisy, so convergence is assessed on the Richardson-extrapolated $R^*$ rather than the raw $R_k$. The extrapolation fits the convergence order $\alpha$ via log-linear regression on all successive differences $\delta_k = R_k - R_{k-1}$, then extrapolates:

$$R^* = R_k + \frac{\hat\delta_k}{2^\alpha - 1}$$

where $\hat\delta_k$ is the fitted (smoothed) last difference. Strip and wall resistance factors are extrapolated independently since they may have different convergence rates.

### RLGC extraction

- **$C$**: Gauss's law — integrate $\varepsilon \, \partial\varphi/\partial n$ over the strip surface, multiply by 2 for the full domain.
- **$L$**: $L = \mu_0 \varepsilon_0 / C_0$, where $C_0$ is the capacitance with all dielectrics replaced by vacuum.
- **$R$**: Power-current method. For a TEM mode, $J_s / I = \sigma_0 / Q_0$ exactly, so the loss integral becomes:

$$R = R_s \cdot \frac{\oint |J_s|^2 \, dl}{I^2} = R_s \cdot \frac{2 \int_\text{half} \sigma_0^2 \, dl}{C_0^2}$$

  where $\sigma_0 = \varepsilon_0 E_n$ is the vacuum surface charge density. This reuses the vacuum solve already computed for $C_0$ and $L$, requiring no additional Laplace solves. Convergence is monotonic from below with order $O(h^{1/3})$ due to the $\sigma_0 \sim r^{-1/3}$ singularity at strip corners.

  For plated conductors (ENIG, EPENIG, etc.), $R_s$ is computed via a transmission-line cascade through the layer stack. Each conductor layer $k$ has wave impedance $\eta_k = (1+j)\sqrt{\pi f \mu_0 \mu_{r,k} / \sigma_k}$ and propagation constant $\gamma_k = (1+j)/\delta_k$. Starting from the semi-infinite bulk ($Z = \eta_\text{bulk}$), each plating layer transforms the impedance:

$$Z_\text{in} = \eta_k \frac{Z_\text{load} \cosh(\gamma_k t_k) + \eta_k \sinh(\gamma_k t_k)}{\eta_k \cosh(\gamma_k t_k) + Z_\text{load} \sinh(\gamma_k t_k)}$$

  The surface resistance is $R_s = \text{Re}(Z_\text{in})$ at the outermost surface. For bare conductors this reduces to the classical $R_s = \sqrt{\pi f \mu_0 / \sigma}$.
- **$G$**: Incremental permittivity — $G = \omega \tan\delta \cdot \varepsilon_r \, \partial C / \partial\varepsilon_r$, computed via central-difference perturbation of $\varepsilon_r$. This avoids integrating $|E|^2$ across the dielectric interface where $E_n$ is discontinuous.

The $R$ and $G$ factors are frequency-independent geometric quantities. Only the final $R_s \propto \sqrt{f}$ and $\omega \tan\delta$ scaling depend on frequency, making multi-frequency sweeps essentially free after the geometry is solved.

### Analytical comparison

For microstrip geometries, xsec prints Hammerstad-Jensen (1980) closed-form estimates of $Z_0$ and $\varepsilon_\text{eff}$ alongside the numerical results. These serve as a quick sanity check — the H-J formulas are accurate to ~0.2% for standard microstrip but do not account for enclosure proximity or finite strip thickness.

## License

MIT
