# Methods — Docking & MD configuration values (CJ_dock_MD)

Verbatim configuration values for the Methods / SI, extracted from the upstream production
scripts and configs. Paper targets: **6F7R (AKR1B1)** and **1A9U (MAPK14)**; 1M17 (EGFR) is
deferred (DM-19) and omitted here.

Engine/force-field summary: AutoDock Vina 1.2.5 (docking); GROMACS 2024 (MD) with AMBER ff14SB
(protein) + GAFF2/AM1-BCC (ligand) + TIP3P water + 0.15 M NaCl.

---

## A. AutoDock Vina docking

### A.1 Search box
Source: `stg03_pocket_define/output/store/box_definitions.json`

| Receptor | center_x | center_y | center_z | size_x/y/z (Å) | Box reference strategy |
|----------|---------:|---------:|---------:|:--------------:|------------------------|
| 6F7R (AKR1B1) | 32.877 | 5.987 | 10.020 | 22 / 22 / 22 | anion + specificity sub-pockets + NADP⁺ nicotinamide (113-atom composite reference) |
| 1A9U (MAPK14) | 2.714 | 14.686 | 28.524 | 22 / 22 / 22 | cocrystal SB203580 (SB2), 27 atoms |

Grid spacing: Vina default (no AutoGrid `.gpf` on the main path).

### A.2 Vina runtime parameters
Source: `stg04_docking_vina/scripts/stg04__run_vina.py` (§4.7 verbatim)

```
exhaustiveness = 8
num_modes      = 9
seed           = 42        # single fixed seed for all 9 receptor×ligand runs (deterministic
                           # reproducibility) — NOT a multi-seed sampling set
cpu            = 1
energy_range   = not set   # Vina default (3 kcal/mol)
```

6F7R/1A9U use Vina's default-ranked top-1 pose. The DM-6 γ→α→β winner-mode re-rank fires only
for 1M17/EGFR and does **not** apply to 6F7R or 1A9U.

### A.3 Preparation toolchain + versions
Container-pinned versions (`stg04_docking_vina/scripts/stg04__main.py`): AutoDock Vina 1.2.5,
OpenBabel 3.1.0, RDKit 2024.03.6, ADFRsuite 1.0 (`/opt/ADFRsuite/bin`).

**Receptor** (`stg03B__prepare_receptors.py`):
```
prepare_receptor4.py -A 'hydrogens' -U 'nphs_lps_waters'  ->  receptor PDBQT (Gasteiger charges)
```
Before invocation, the alt-loc column (col-17) is blanked (DM-1 mitigation; avoids the
prepare_receptor4 atom-name-field overflow bug on alt-loc + multi-H polar groups).

**Ligand — the −2-state-preserving path** (`stg04_docking_vina/scripts/stg04__prepare_ligands.py`):
```
RDKit 3D (inherited from stg02A/stg01A)
  -> RDKit programmatic alpha-to-lactone phenol deprotonation for ellagic acid
     (drop 2 phenol H, set fc=-1 on each O -> net formal charge -2)
  -> L1.1 hard-gate: RDKit GetFormalCharge == expected (Quercetin 0 / Kaempferol 0 / Ellagic acid -2);
     FAIL otherwise
  -> prepare_ligand4.py -A hydrogens (cwd=mol2.parent)  ->  ligand PDBQT (Gasteiger)
  -> Gasteiger charge sum within ±0.05 of formal charge (informational)
```
Meeko/mk_prepare is NOT used; ligands go through ADFRsuite `prepare_ligand4` + Gasteiger. The −2
state is preserved by RDKit programmatic deprotonation (obabel `phmodel.txt` has no generic phenol
entry, so obabel protonation is avoided) — the core correction motivating the project restart.

---

## B. GROMACS .mdp parameters (em / NVT / NPT / production)

Sources: `stg08B_md_minimization/scripts/em_steep.mdp`, `stg08C_md_equilibration/scripts/nvt.mdp`,
`stg08C_md_equilibration/scripts/npt.mdp`, `stg08D_md_production/scripts/stg08D__md_production.mdp`.

| Parameter | em | NVT | NPT | Production |
|-----------|----|-----|-----|-----------|
| integrator | steep | md (leap-frog) | md | md |
| emtol / emstep | 1000 kJ/mol/nm / 0.01 nm | — | — | — |
| nsteps | 50000 (cap) | 50000 | 250000 | 50000000 |
| dt (ps) | — | 0.002 | 0.002 | 0.002 |
| **duration** | to convergence | **100 ps** | **500 ps** | **100 ns** |
| continuation | — | no | yes | yes |
| constraints | none | h-bonds | h-bonds | h-bonds |
| constraint_algorithm | — | LINCS (iter 1, order 4) | LINCS (1, 4) | LINCS (1, 4) |
| cutoff-scheme | Verlet | Verlet | Verlet | Verlet |
| nstlist | 10 | 10 | 10 | 10 |
| coulombtype | PME | PME | PME | PME |
| rcoulomb (nm) | 1.0 | 1.0 | 1.0 | 1.0 |
| pme_order | 4 | 4 | 4 | 4 |
| fourierspacing (nm) | 0.12 | 0.12 | 0.12 | 0.12 |
| vdwtype / rvdw (nm) | Cut-off / 1.0 | Cut-off / 1.0 | Cut-off / 1.0 | Cut-off / 1.0 |
| DispCorr | EnerPres | EnerPres | EnerPres | EnerPres |
| tcoupl | — | V-rescale | V-rescale | V-rescale |
| tc-grps | — | Protein / Non-Protein | Protein / Non-Protein | Protein / Non-Protein |
| tau_t (ps) | — | 1.0 1.0 | 1.0 1.0 | 1.0 1.0 |
| **ref_t (K)** | — | **310 310** | 310 310 | 310 310 |
| pcoupl | no | no | **C-rescale** (isotropic) | **Parrinello-Rahman** (isotropic) |
| tau_p (ps) | — | — | 5.0 | 2.0 |
| ref_p (bar) | — | — | 1.0 | 1.0 |
| compressibility (bar⁻¹) | — | — | 4.5e-5 | 4.5e-5 |
| refcoord_scaling | — | — | com (required for POSRES+NPT) | — |
| POSRES (`define`) | none | `-DPOSRES -DPOSRES_LIG -DPOSRES_COFACTOR` | same as NVT | none (unrestrained) |
| gen_vel / gen_temp / gen_seed | — | yes / 310 / −1 (canonical: random) | no | no |
| nstxout-compressed | 1000 | — | — | **5000 (every 10 ps → 10000 frames / 100 ns)** |
| nstenergy | 100 | 100 (every 0.2 ps) | 500 | 500 (every 1 ps) |

Notes:
- POSRES = heavy-atom position restraints, force constant 1000 kJ/mol/nm² isotropic; cofactor
  block (`POSRES_COFACTOR`) is populated for 6F7R only (NADP⁺), empty for 1A9U.
- Time conversions: production `nsteps 50,000,000 × dt 0.002 ps = 100 ns`; NVT 100 ps, NPT 500 ps
  (plus a 1 ns NPT extension to the density plateau, used as the production start state).
- **Two distinct temperatures** — MD runs at **310 K** (physiological / NHEK context; V-rescale /
  Bussi thermostat). The MM-PBSA interaction-entropy is evaluated at **298.15 K** (an analysis
  parameter, not the MD temperature).

### B.1 stg08G replicate velocity-reassignment design
The canonical production run is `gen_vel=no`, N=1. Each stg08G replicate re-runs the full
NVT→NPT→production chain from the em-relaxed state; the only difference is the NVT Maxwell velocity
seed. Source: `stg08G_replicate_md__optional/scripts/repN/nvt_repN.mdp`.

| Replicate | NVT gen_seed (with gen_vel=yes, gen_temp=310) |
|-----------|-----------------------------------------------|
| rep1 | 10001 |
| rep2 | 20002 |
| rep3 | 30003 |

The replicate production mdp itself is `gen_vel=no, continuation=yes` (Parrinello-Rahman,
tau_p=2.0; identical to stg08D) — the independent velocities originate at each replicate's NVT, not
at the production stage.
