# All-electron RI-RS for GW and RPA with k-points in CP2K: all atomic orbitals on the real-space grid

Inputs, outputs and scripts for the CP2K pull request that removes the separate treatment of steep atomic orbitals (keyword `SEPARATE_CORE_VALENCE_BASIS`) in all-electron GW and RPA calculations with k-points. "Current master" is CP2K master commit 62a33f001, "this pull request" the same commit with the changes. Both versions ran with identical inputs, with the default settings for the RI basis and the RI-RS grid.

| Folder | Content |
|---|---|
| `G0W0_band_gaps` | G₀W₀@PBE of AlP, BN, C, LiF, LiH, MgO, MgS, NaCl, NaF and Si, k-point meshes `4x4x4` to `10x10x10` (MgO also `3x3x3`, 12 processes with 2 threads), one node of Noctua 2 (128 cores, 32 MPI processes with 4 threads each); `pyscf`: gaps of LiF, LiH and MgO from PySCF (`g0w0.py`, for LiH at X `g0w0_X.py`; the value with finite-size correction is in the figure) |
| `more_time_points` | G₀W₀@PBE of LiH, MgS, NaCl and Si (`4x4x4`, this pull request) with 28 and 34 instead of 24 time and frequency points. The warning about the time transform comes from the empty bands of the steep atomic orbitals up to 10⁵ eV; the band gaps change by at most 6 meV |
| `RPA_correlation_energy` | RPA correlation energy of BN, C, LiF, LiH, MgO and Si with a `3x3x3` mesh from CP2K and from PySCF (`rpa.py`, Gaussian density fitting with the def2-TZVP RI basis set). Only the correlation energy is compared. All use the same atomic orbitals, and the same lowest core bands are left out of the density response |
| `RPA_energy_against_volume` | Hartree-Fock plus RPA total energy for 94 % to 106 % of the volume, `4x4x4` mesh, 32 cores per calculation. `this_pull_request_tabulated_grid`: with `GRID_SELECT 1` (about 10 instead of 30 grid points per atomic orbital, 24 cores): the exchange energy then scatters by up to 140 meV |
| `grid_point_limit` | The limit below which grid points are left out. `AlP_20_points_per_AO`: G₀W₀@PBE gap of AlP (`4x4x4`) with the limit relative to the largest value and with the new limit (the same input, two versions of the program; indirect gap 5.23 and 4.80 eV). `reference_value`: gaps of AlP, LiF, MgO and MgS for reference values of 1, 100, 1000 and 10000 bohr⁻³; they agree within 1 meV |
| `forces_and_stress` | Analytical forces and stress of the RPA energy of LiH against finite differences (`RUN_TYPE DEBUG`), with the default grid (30 points per atomic orbital) and with the tabulated grid; they agree within 1E-6 atomic units |
| `HSE06` | All-electron HSE06 of AlP, MgO and Si (`4x4x4`), which uses the same limit: with the default grid both versions agree; `20_points_per_AO`: the indirect gaps change by up to 0.09 eV, the direct gaps by up to 0.12 eV |
| `current_master_stops_for_pob-TZVP` | Error message of the current master for GaAs, LiF, MgO, Si and ZnO with pob-TZVP |

The figure of the gaps shows the smallest direct gap at L, Γ and X, which are points of every even mesh (LiH: X, Si: L, others: Γ; MgO also `3x3x3`, only Γ). The band path in the outputs also contains points between the mesh points; there the bands of the current master are wrong by several eV (cp2k/cp2k#7542), and so are the gaps that it prints. With this pull request, the bands between the mesh points still deviate by up to about 0.1 eV (MgO, `4x4x4`), which decreases with a finer mesh. With the same mesh, PySCF is 0.10 (LiH) to 0.21 eV (MgO) below this pull request.

`python3 gaps_at_L_Gamma_X.py > table.txt` collects the gaps, run times and memory from the outputs. `figures.py` draws the figures from `table.txt` (crystal, before or after the change, k-point mesh, smallest direct gap at L, Γ and X in eV, run time in s, memory per MPI process in MiB), `correlation_energy.txt` (crystal, RPA correlation energy per cell in hartree from PySCF, the current master and this pull request) and `rpa_cost.txt` (crystal, run time in s and memory per MPI process in MiB of the current master, then of this pull request; from the runs at 100 % of the volume).

![Correlation energy](correlation_energy.png)
![Band gaps](gaps.png)
![Run time and memory of G₀W₀](run_time_and_memory.png)
![Run time and memory of RPA](rpa_run_time_and_memory.png)
