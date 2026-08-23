# ACE2–RBD energy analysis

Energy decomposition and interface analysis of the SARS-CoV-2 Spike RBD bound to the human
ACE2 receptor (PDB [6M0J](https://www.rcsb.org/structure/6M0J)).

Course project for Biophysics (UPC), autumn 2025, 3rd year Bioinformatics.

The RBD–ACE2 interaction is the first step of SARS-CoV-2 infection, which makes it a target
for both vaccines and antivirals. This project asks two questions: **which residues actually
hold the complex together**, and **what do the variants of concern do to that binding**.

Everything is computed from scratch — Coulomb electrostatics, Lennard-Jones van der Waals and
an ASA-based solvation term — and then checked against FoldX as an independent method.

![Alanine scanning hotspots](results/plots/ala_scan_barplot.png)

*In silico alanine scanning: each interface residue mutated to alanine and the binding energy
recomputed. A positive ΔΔG means the mutation weakens binding, so the original residue was
holding the complex together.*

## What we found

**Binding is dominated by van der Waals packing, not electrostatics.** For the wild-type
complex:

| Term | kcal/mol |
|---|---|
| Electrostatic | −3.50 |
| Van der Waals | **−89.49** |
| Solvation | −6.40 |
| **Total ΔG** | **−99.38** |

Van der Waals accounts for ~90% of the stabilization. Contact classification agrees: the
interface is overwhelmingly hydrophobic and van der Waals contacts, with far fewer hydrogen
bonds, salt bridges and aromatic stacking — those are rarer but drive specificity.

**A 7 Å interface captures almost all the binding energy.** Interface residues alone give
−86.65 kcal/mol, or **87% of the full-complex value**, which validates the distance-based
definition. Cutoffs of 6.0, 6.5, 7.0 and 8.0 Å were tested; 7 Å was the best trade-off.

**Binding energy is concentrated in a few hotspots, but not only there.** Residues above a
0.5 kcal/mol per-residue threshold capture more than 80% of the interaction energy, dropping
below 40% at a 3 kcal/mol threshold. So there are strong hotspots, but a long tail of
moderately contributing residues matters too — strict energy cutoffs throw away real signal.

The top hotspots are aromatic: **F486, Y505 and Y489** on the RBD, and **Y41, Y83 and Y27** on
ACE2, consistent with van der Waals dominance.

**Comparing energy-based and distance-based interfaces** shows a precision/recall trade-off:
high energy thresholds pick residues that are almost always at the geometric interface
(precision → 1.0) but miss many of them (recall drops). Geometric proximity and energetic
relevance are related but not the same thing.

### Variants of concern

Four RBD mutations, recomputed with the same protocol:

| Variant | ΔG total (kcal/mol) | ΔΔG vs WT | FoldX ΔΔG | Interface fraction |
|---|---|---|---|---|
| WT | −99.38 | — | — | 0.87 |
| E484K | −99.83 | **−0.45** (stabilizing) | −0.58 | 0.82 |
| L452R | −95.38 | +4.00 | −0.14 | 0.84 |
| T478K | −95.23 | +4.15 | 0.00 | 0.84 |
| N501Y | −91.17 | **+8.21** (destabilizing) | +6.66 | 0.86 |

**The two methods agree on the extremes.** E484K comes out slightly stabilizing in both — it
swaps a negative glutamate for a positive lysine and the electrostatic term responds
accordingly. N501Y comes out clearly destabilizing in both, which is the interesting result:
N501 sits in a known hotspot, and replacing asparagine with the bulkier tyrosine disrupts the
local network in a way neither energy model compensates for.

The two methods disagree on L452R and T478K — moderately destabilizing in our model, close to
neutral in FoldX. This is expected: FoldX includes empirical corrections and entropic terms
we do not, and our model keeps the backbone rigid. **These numbers are relative trends within
a simplified model, not binding free energies.**

Note that N501Y is known experimentally to *increase* ACE2 affinity, while both energy models
here predict destabilization. This is a real limitation of rigid-backbone calculations, not a
result to read past.

<p align="center">
  <img src="results/pymol_images/fig4_top3_chain_hotspots_stabilizing.png" width="45%">
  <img src="results/pymol_images/fig5_mutant_N501Y.png" width="45%">
</p>

*Left: the strongest stabilizing hotspots on each chain. Right: N501Y in structural context.*

## Method

1. **Structure preparation** — 6M0J cleaned with `biobb_structure_checking`: keep chains A
   (ACE2) and E (RBD), strip heteroatoms (Zn²⁺, Cl⁻, NAG glycans, waters), pick
   highest-occupancy conformers, fix amides, add hydrogens and terminal OXT atoms. Converted
   to PDBQT for partial charges.
2. **Interface definition** — a residue is at the interface if any heavy atom lies within the
   cutoff of any atom of the opposite chain.
3. **Interaction energy** — ΔG = ΔG_elec + ΔG_vdw + ΔG_solv(AB) − ΔG_solv(A) − ΔG_solv(B).
   Electrostatics via Coulomb with the Mehler–Solmajer distance-dependent dielectric, van der
   Waals via Lennard-Jones with AutoDock parameters, solvation from NACCESS surface areas
   times atom-type solvation parameters.
4. **Contact classification** — inter-chain atom pairs within 7 Å classified as hydrogen
   bonds, salt bridges, aromatic stacking or van der Waals/hydrophobic.
5. **Alanine scanning** — side chains truncated at Cβ, energy recomputed, ΔΔG = ΔG_mut − ΔG_WT.
   Glycines excluded.
6. **Variants** — side chain replaced with the backbone fixed, same protocol re-run.
7. **FoldX** — `RepairPDB` then `AnalyseComplex`, 5 repaired models per mutant.

### Assumptions

No conformational change between bound and unbound states, no covalent bonds across the
interface, heteroatoms neglected, ASA-based solvation, and no explicit entropy.

## Repository layout

```
scripts/            the pipeline, numbered by step
  energy_utils.py                       shared energy functions
  forcefield.py                         vdW and solvation parameters
  step1_*                               preprocessing, chain splitting, interface definition
  step2_*                               interaction energy, contact detection, threshold analysis
  step3_ala_scan_interface.py           alanine scanning
data/               structures: 6M0J plus the four mutants, with NACCESS .asa/.rsa outputs
results/
  Energies/           wild-type interaction energy, per-residue decomposition
  Interface_residues/ interface residue lists at 6.0, 7.0, 7.5 and 8.0 Å
  Interface_energy/   energy-based interface and its overlap with the distance-based one
  Interactions/       classified inter-chain contacts
  AlaScan/            alanine scanning ΔΔG per residue
  Variants_energies/  energy decomposition for each variant
  foldx/              FoldX AnalyseComplex outputs and repaired models
  plots/              all figures from the report
  pymol_images/       structural renders
report/             the full write-up (PDF and LaTeX source)
```

Steps 1–3 are scripted end to end. The variant structures and the FoldX comparison were
produced by running FoldX from the command line rather than through a script in this
repository; the inputs and all outputs are in `results/foldx/`.

## Requirements

```
Python 3
BioPython
biobb_structure_checking
```

Two external tools are needed to regenerate results from scratch, and **neither is included
here** — both require their own licence:

- **NACCESS** for solvent accessible surface areas. The `.asa` and `.rsa` files it produced
  are committed under `data/`, so the energy scripts run without it.
- **FoldX 5.1** for the independent comparison. Its outputs are committed under
  `results/foldx/`.

## Running it

```bash
python scripts/step1_preprocess_structure.py
python scripts/step1_split_chains.py
python scripts/step1_pdb_to_pdbqt.py
python scripts/step1_interface_residues_6m0j.py
python scripts/step2_compute_interaction_energy.py
python scripts/step2_detect_interactions.py
python scripts/step3_ala_scan_interface.py
```

The `step2_optional_*` scripts produce the energy-based interface comparison and its plots.

## Authors

Luis Carlos Ospina · Joseph Nosa · Nicolás Costa

## References

- Lan, J. et al. Structure of the SARS-CoV-2 spike receptor-binding domain bound to the ACE2 receptor. *Nature*, 2020.
- Mehler, E. L. & Solmajer, T. Electrostatic effects in proteins. *Protein Engineering*, 1991.
- Schymkowitz, J. et al. The FoldX web server. *Nucleic Acids Research*, 2005.
- Hubbard, S. J. & Thornton, J. M. NACCESS. University College London, 1993.
