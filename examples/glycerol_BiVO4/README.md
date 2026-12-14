# Example: glycerol on a BiVO₄ slab (UFF)

Conformational and adsorption-mode search of glycerol (C₃H₈O₃) on an O-terminated
BiVO₄ slab, using only the UFF engine (no xtb, UMA or pseudopotentials needed).

| file | content |
|---|---|
| `BiVO4_slab.in` | the clean slab as a `pw.x` input (Bi₃₂V₃₂O₁₂₈, 192 atoms) |
| `glycerol_BiVO4_uff.in` | slab + glycerol (206 atoms) with the `&CONFORMATIONAL` namelist |
| `reference/` | results of the run below: `.energies.dat`, `.summary.dat`, best configuration (`.xyz`, `.xsf`) and the output (progress-bar lines removed) |

## System

- Triclinic cell (`ibrav = 14`): a = b = 16.10 Å, c = 33.57 Å; the surface normal
  (a₁ × a₂) is z.
- Slab 10.1 Å thick (z = 10.0–20.1 Å), about 20 Å of vacuum, O-terminated top layer
  (16 O, with 8 Bi and 8 V 0.43 Å below).
- The bottom half of the slab (96 atoms) is fixed with `0 0 0` flags. With
  `fix_substrate = .true.`, the whole slab is frozen during the search.
- Glycerol is atoms 193–206, given with `adsorbate_start`/`adsorbate_end`. Selecting
  it by species does not work here, because the slab also has O.
- Initial geometry: glycerol about 2.5 Å above the centre of the top face.

## Running

```bash
mpirun -np 1 conformational.x -i glycerol_BiVO4_uff.in > glycerol_BiVO4_uff.out
conf_status glycerol_BiVO4_uff.out -w        # from another terminal
```

UFF runs on one process; neither `pseudo/` nor the pseudopotentials are needed. The
reference run took 3 min 21 s on one core of an Intel i3-3217U (Intel oneAPI build).

## Reference results

- 21 initial structures, 80 metadynamics snapshots (4 runs of 1 ps), 20
  genetic-crossing children and 300 Monte Carlo steps, then 194 tight
  re-optimizations: 615 optimizations (none failed, no topology change) and
  50 622 UFF evaluations.
- UFF types: glycerol `O_3`, `C_3`, `H_`; slab `O_3`, `V_3+5`, `Bi3+3`.
- **126 conformers** within the 0.30 eV window; the most stable one has a Boltzmann
  weight of only 12.7 %.
- **E_ads ≈ −0.26 eV** (E of the free molecule = 0.222 eV, slab = 0 because it is
  frozen).
- In the five best conformers, glycerol lies **flat** (C–C–C axis tilted 1–15°,
  carbons 2.4–3.5 Å above the top O layer). There are no OH···O(surface) hydrogen
  bonds (shortest H···O 3.0 Å) and no O–Bi/V coordination (shortest O–V 2.8 Å).
- MC acceptance was 72 %, and the best conformer was found only twice.

Searches are reproducible for the same `seed`, engine and compiler. Between compilers
(gfortran × ifx), rounding differences make the trajectories diverge after a few
hundred steps. The statistics stay the same, but the individual conformers may change.

## How to read these results

UFF has no atomic charges and no hydrogen-bond term. On an oxide surface it only
sees dispersion (Lennard-Jones), so:

- the energy surface is very flat (high MC acceptance, low `found` counts, many
  conformers in a narrow window), and the ranking is **not** converged;
- the adsorption modes that are likely important on BiVO₄, OH···O hydrogen bonds to
  surface oxygens and coordination of hydroxyl O to surface Bi/V, **cannot**
  appear.

Use this example as a quick installation check and as a source of diverse starting
geometries. For physically meaningful adsorption modes and energies, refine the best
conformers with a method that has electrostatics and polarization. GFN1-xTB has Bi
and V parameters: `refine_engine = 'xtb'`, or run a new search with `engine = 'xtb'`
reading this ensemble through `ensemble_input`. DFT refinement uses the
`conf_NNN.pwi` inputs, after setting `pseudo_dir` to a folder with
`O/V/Bi/C/H` PAW potentials (pslibrary 1.0.0 names are used in the input).

To view the structures:

```bash
xcrysden --xsf results_uff/gly_bivo4_uff.all_configurations.xsf
ase gui results_uff/gly_bivo4_uff.all_configurations.xyz
```
