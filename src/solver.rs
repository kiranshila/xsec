use crate::grid::{Grid, NodeType};
use anyhow::Result;
use faer::prelude::*;
use faer::sparse::{SparseColMat, Triplet};

pub struct Solution {
    pub phi: Vec<f64>,
}

pub fn solve(grid: &mut Grid) -> Result<Solution> {
    let nx = grid.nx;
    let ny = grid.ny;

    // Build free node index mapping
    let mut free_idx: Vec<i32> = vec![-1; nx * ny];
    let mut n_free = 0usize;
    for j in 0..ny {
        for i in 0..nx {
            let idx = j * nx + i;
            match grid.node_type[idx] {
                NodeType::Interior | NodeType::Neumann => {
                    free_idx[idx] = n_free as i32;
                    n_free += 1;
                }
                _ => {}
            }
        }
    }

    let mut triplets: Vec<Triplet<usize, usize, f64>> = Vec::with_capacity(5 * n_free);
    let mut b = vec![0.0f64; n_free];

    for j in 1..ny - 1 {
        for i in 0..nx - 1 {
            let idx = j * nx + i;
            let row = free_idx[idx];
            if row < 0 {
                continue;
            }
            let row = row as usize;

            let dx_e = grid.x[i + 1] - grid.x[i];
            let dx_w = if i > 0 {
                grid.x[i] - grid.x[i - 1]
            } else {
                dx_e
            };
            let dy_n = grid.y[j + 1] - grid.y[j];
            let dy_s = grid.y[j] - grid.y[j - 1];

            let eps = |ii: usize, jj: usize| grid.material[jj * nx + ii].epsilon_r;
            let is_conductor = |ii: usize, jj: usize| {
                matches!(
                    grid.node_type[jj * nx + ii],
                    NodeType::DirichletHot | NodeType::DirichletGnd
                )
            };

            // At conductor-dielectric interfaces, the field exists only in the
            // dielectric. Use the medium (center node) epsilon, not the average
            // with the conductor's placeholder epsilon_r=1.
            let eps_c = eps(i, j);
            let eps_face = |ii: usize, jj: usize| {
                if is_conductor(ii, jj) {
                    eps_c
                } else {
                    (eps_c + eps(ii, jj)) / 2.0
                }
            };
            let eps_e = eps_face(i + 1, j);
            let eps_w = eps_face(if i > 0 { i - 1 } else { 0 }, j);
            let eps_n = eps_face(i, j + 1);
            let eps_s = eps_face(i, j - 1);

            let mut a_e = eps_e / (dx_e * (dx_w + dx_e) / 2.0);
            let a_w = if i == 0 {
                0.0
            } else {
                eps_w / (dx_w * (dx_w + dx_e) / 2.0)
            };
            if i == 0 {
                a_e *= 2.0;
            } // Neumann mirror
            let a_n = eps_n / (dy_n * (dy_s + dy_n) / 2.0);
            let a_s = eps_s / (dy_s * (dy_s + dy_n) / 2.0);
            let a_c = -(a_e + a_w + a_n + a_s);

            triplets.push(Triplet::new(row, row, a_c));

            let neighbors: &[(f64, usize, usize)] = &[
                (a_e, i + 1, j),
                (a_w, i.wrapping_sub(1), j),
                (a_n, i, j + 1),
                (a_s, i, j - 1),
            ];

            for &(a, ni, nj) in neighbors {
                // skip ghost west node for Neumann
                if i == 0 && ni == usize::MAX {
                    continue;
                }
                let nidx = nj * nx + ni;
                let ncol = free_idx[nidx];
                if ncol >= 0 {
                    triplets.push(Triplet::new(row, ncol as usize, a));
                } else {
                    b[row] -= a * grid.phi[nidx];
                }
            }
        }
    }

    // Assemble sparse matrix
    let a_mat = SparseColMat::<usize, f64>::try_new_from_triplets(n_free, n_free, &triplets)?;

    // Sparse LU: matrix is symmetric but not SPD due to Neumann rows
    let rhs = faer::col::Col::from_fn(n_free, |i| b[i]);
    let lu = a_mat.sp_lu()?;
    let x = lu.solve(&rhs);

    // Scatter solution back into phi
    let mut phi = grid.phi.clone();
    for j in 0..ny {
        for i in 0..nx {
            let idx = j * nx + i;
            let fi = free_idx[idx];
            if fi >= 0 {
                phi[idx] = x[fi as usize];
            }
        }
    }

    Ok(Solution { phi })
}
