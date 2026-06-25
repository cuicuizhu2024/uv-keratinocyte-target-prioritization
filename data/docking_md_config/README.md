# SI configuration files — docking & molecular dynamics

Configuration attachments supporting the Methods ("Molecular docking and molecular
dynamics") of the manuscript. The parameter values are authoritative (extracted
verbatim from the upstream production scripts/configs, recorded in
`methods_docking_md_params.md`). The `.conf` and `.mdp` files here are
**parameter-faithful reconstructions** of those values, each carrying a header that
names its byte-original upstream source; they are provided so the configuration is
self-contained for review and reuse. For a formal archival deposit, the byte-original
files from the upstream `CJ_dock_MD` repository may be substituted in place of these
reconstructions.

| File | Purpose | Byte-original upstream source |
|------|---------|-------------------------------|
| `methods_docking_md_params.md` | Verbatim parameter record (authoritative) | upstream production scripts/configs |
| `vina_6F7R.conf` | AutoDock Vina config — AKR1B1 (6F7R) | box_definitions.json + stg04__run_vina.py |
| `vina_1A9U.conf` | AutoDock Vina config — MAPK14 (1A9U) | box_definitions.json + stg04__run_vina.py |
| `em_steep.mdp` | Energy minimization | stg08B_md_minimization/scripts/em_steep.mdp |
| `nvt.mdp` | NVT equilibration (100 ps) | stg08C_md_equilibration/scripts/nvt.mdp |
| `npt.mdp` | NPT equilibration (500 ps) | stg08C_md_equilibration/scripts/npt.mdp |
| `md_production.mdp` | Production MD (100 ns) | stg08D_md_production/scripts/stg08D__md_production.mdp |
| `replicate_seeds.tsv` | stg08G N=3 velocity-reassignment seeds | stg08G_replicate_md__optional/scripts/repN/nvt_repN.mdp |

Engine/force field: AutoDock Vina 1.2.5; GROMACS 2024.3 with AMBER ff14SB (protein),
GAFF2/AM1-BCC (ligand), TIP3P water, 0.15 M NaCl. End-state energetics: gmx_MMPBSA 1.6.4
(Poisson-Boltzmann; external dielectric 80; internal dielectric 1 primary / 4 sensitivity;
0.15 M salt; mbondi3 radii; 298.15 K; 248 frames over 1-100 ns).
