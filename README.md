# Nearly-Free-Electron Model: 1D and 2D Band Structure

A single MATLAB function, `nfe_intermediate`, that solves the nearly-free-electron (plane-wave) model for a periodic potential in one and two dimensions. It computes band structures, densities of states, effective masses, Bloch oscillations, Fermi surfaces and metal/insulator filling analysis, and writes the results to CSV files and two figures.

## Features

**1D**
- Band structure in the reduced zone
- Density of states
- Group velocity and effective mass for bands 1 and 2
- Wavefunctions and probability density, plotted against the potential
- Semiclassical Bloch oscillation under a constant field
- Plane-wave convergence test
- Gap report at the zone boundary and zone centre

**2D**
- Band structure along Γ → X → M → Γ
- Density of states
- Fermi surface compared with the free-electron circle
- Gap and band-edge report at X and M

**Both**
- Electron filling scan: Fermi energy, gap, and metal/insulator classification for 0.1 to 8 (1D) or 0.1 to 6 (2D) electrons per cell

## Requirements

- MATLAB (base installation, no toolboxes needed beyond standard functions)
- Uses `writetable`, `array2table`, `histcounts`, `contourc` and `lines`, so R2014b or newer is recommended
- Not tested on GNU Octave; `histcounts` and `array2table` may be unavailable there

## Usage

```matlab
nfe_intermediate(ptype, v0, nel, ng1, custom)
```

All arguments are optional. Defaults are `ptype = 0`, `v0 = 0.5`, `nel = 2`, `ng1 = 7`, `custom = []`.

| Argument | Meaning |
|---|---|
| `ptype` | Potential type: `0` cosine, `1` square well/barrier, `2` Gaussian, `3` custom list |
| `v0` | Potential strength |
| `nel` | Electrons per unit cell (spin-degenerate filling) |
| `ng1` | Plane-wave cutoff for 1D: uses `2*ng1 + 1` plane waves (clamped to 1–30) |
| `custom` | Fourier coefficients for `ptype = 3` (see below) |

The 2D calculation uses a fixed cutoff of `ng2 = 3`, giving 49 plane waves.

### Examples

```matlab
nfe_intermediate                        % defaults: cosine potential, V0 = 0.5, 2 electrons/cell
nfe_intermediate(1, 0.8, 1)             % square well/barrier, 1 electron per cell
nfe_intermediate(2, 1.0, 2, 10)         % Gaussian potential, 21 plane waves in 1D
nfe_intermediate(3, 0, 2, 7, [0.4 0.2 0.1])   % custom Fourier components
```

## Model and units

The Hamiltonian is set up in a plane-wave basis with ħ²/2m = 1 and lattice constant a = 1. The free-electron bands are therefore E = (k + 2πn)², and wavevectors are reported in units of π.

The potential is specified through its Fourier components V_G, with the G = 0 component set to zero.

| `ptype` | Potential | 1D V_d | 2D V_(m,n) |
|---|---|---|---|
| 0 | Cosine | `v0` for \|d\| = 1, otherwise 0 | `v0` for \|m\| + \|n\| = 1, otherwise 0 |
| 1 | Square well/barrier (width 0.5) | `v0 sin(dπw)/(dπ)` | product of the 1D-style sinc factors in m and n |
| 2 | Gaussian (σ = 0.1) | `v0 σ √(2π) exp(-2π²d²σ²)` | `v0 2πσ² exp(-2π²σ²(m² + n²))` |
| 3 | Custom list | `custom(\|d\|)` | `custom(\|m\| + \|n\|)` |

For the custom list, entries beyond the length of `custom` are zero. In 2D the list is indexed by the Manhattan distance |m| + |n|.

## Output files

All files are written to the current working directory.

| File | Contents |
|---|---|
| `bands1d.csv` | 1D bands E1–E6 versus k/π over [−1, 1] |
| `dos1d.csv` | 1D density of states per spin per cell |
| `filling1d.csv` | 1D filling scan: E_F, band edges, gap, insulator flag |
| `effmass1d.csv` | Energy, group velocity and effective mass ratio for bands 1 and 2 |
| `wavefunction1d.csv` | Potential, Re/Im ψ and \|ψ\|² for bands 1 and 2 at k = 0.9π |
| `bloch_oscillation.csv` | Time, k/π, position and velocity for the lowest band |
| `convergence1d.csv` | Energies at k = π and k = 0.3π versus plane-wave count |
| `bands2d_path.csv` | 2D bands E1–E6 along Γ → X → M → Γ |
| `dos2d.csv` | 2D density of states per spin per cell |
| `fermi_grid2d.csv` | Energies E1–E4 on a full-zone k-grid |
| `filling2d.csv` | 2D filling scan |
| `fermi_surface_points.csv` | Fermi contour points per band (only if the filling is valid) |
| `fermi_free_circle.csv` | Free-electron Fermi circle for the same electron density |

## Figures

- **Figure 1** (1D): bands, density of states, group velocity, wavefunction densities with scaled potential, Bloch oscillation, convergence
- **Figure 2** (2D): bands along Γ–X–M–Γ, Fermi surface versus free-electron circle, density of states

## Console output

The script prints the settings used, then the gaps at the zone boundary and centre (1D), the gap at X and the lowest band energy at M (2D), and a metal/insulator verdict for the chosen filling. A system is classed as an insulator when the gap at the Fermi level exceeds `gaptol = 0.05`. In 2D this is the full gap between the highest occupied and lowest empty states; a smaller value is reported as metal or semimetal.

## Numerical parameters

These are set at the top of the function and can be edited directly:

| Parameter | Default | Description |
|---|---|---|
| `ng2` | 3 | 2D plane-wave cutoff |
| `nq` | 40 | 2D k-grid points per direction (in the irreducible quadrant) |
| `nb1`, `nb2` | 6, 8 | Number of 1D / 2D bands kept |
| `gaptol` | 0.05 | Gap threshold for the insulator classification |
| `nk1` | 4000 | 1D k-points for the density of states |

Bloch oscillation uses a field of 0.5 with a time step of 0.02 over three Bloch periods, using a semiclassical model (dk/dt = F, dx/dt = dE/dk) on band 1.

## Notes

- `ptype` must be 0, 1, 2 or 3.
- Effective mass is reported as m*/m, computed from finite differences of the band energy.
- Filling assumes two electrons (spin up and down) per k-point per band.

## License

Add your preferred license here (e.g. MIT).
