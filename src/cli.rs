use clap::Parser;
use std::path::PathBuf;

#[derive(Parser)]
#[command(name = "xsec", about = "2D transmission line field solver")]
pub struct Cli {
    /// Path to TOML config file
    pub config: PathBuf,
    /// Output CSV file path
    #[arg(long)]
    pub csv: Option<PathBuf>,
    /// Output VTK file (single point) or directory (sweep)
    #[arg(long)]
    pub vtk: Option<PathBuf>,
}
