# EBOV GP Mutation Simulation

A stochastic MATLAB simulation of how Ebola virus (EBOV) glycoprotein (GP) mutations accumulate under increasing concentrations of the GP-targeting nanobody Nanosota-EB1 (IC₅₀ = 110 ng/mL; Bu et al., 2024), and how those mutations affect NPC1 receptor-binding fitness.

> Project write-up: [`docs/GCD_writeup.pdf`](docs/GCD_writeup.pdf)

## Background

EBOV GP mediates viral entry. Its GP1 subunit binds the host receptor NPC1, and GP2 drives membrane fusion. Neutralizing antibodies and nanobodies can block entry by binding GP, but EBOV's error-prone RNA-dependent RNA polymerase produces frequent point mutations, so GP changes can reduce antibody recognition, alter receptor binding, or both.

Studying this directly requires BSL-4 containment, which makes experiments slow and costly. This project uses a computational model to ask: **under increasing nanobody pressure, how does the mutation burden and spectrum of GP change, and does the receptor-binding region stay constrained?**

## Summary of findings

These are results from the simulation as parameterized, not experimental conclusions.

- **Mutation burden rises with nanobody concentration.** The per-site mutation rate scales with concentration, so cumulative mutations grow faster at higher doses.
- **Substitutions are strongly biased toward transitions.** Because the substitution matrix favors A→G, C→T, T→C and G→A, these four types make up roughly three quarters of accepted mutations (Figure 2).
- **The NPC1 window accumulates fewer mutations.** Most mutations there are modeled as deleterious, so selection removes them. This follows directly from the parameters (see Limitations).
- **NPC1 binding fitness declines** as concentration rises, and a small fraction of mutations in the region are beneficial, standing in for escape variants that keep receptor binding.

## How the model works

For each of 12 nanobody concentrations (0–110 ng/mL), the simulation runs 100 independent replicates of 50 replication cycles. In every cycle, every nucleotide position is visited once:

1. **Mutation occurs** with probability `mu = base_mut_rate × (1 + alpha × concentration)`. With the defaults, `mu` ranges from 1×10⁻⁵ at 0 ng/mL to about 1.1×10⁻³ at 110 ng/mL.
2. **A new base is chosen** from the substitution matrix row for the current base.
3. **An effect is assigned.** Outside the NPC1 window the mutation is neutral (s = 0). Inside it, the mutation is deleterious (s = −0.5, 80%), neutral (s = 0, 15%), or beneficial (s = +0.1, 5%).
4. **Selection is applied.** The mutation is accepted with probability `exp(s)`.
5. **Accepted mutations update the record:** the sequence, the substitution spectrum, per-site counts, the cumulative total, and relative NPC1 binding fitness (the running product of `exp(s)` over accepted mutations). Deleterious, neutral and beneficial counts include accepted mutations only.

Results are averaged across the 100 replicates for each concentration.

### Parameters

| Parameter | Value | Meaning |
|---|---|---|
| `rep_cycles` | 50 | Replication cycles per simulation |
| `n_reps` | 100 | Replicates per concentration |
| `nano_conc` | 0:10:110 ng/mL | Nanobody concentrations |
| `base_mut_rate` | 1×10⁻⁵ | Baseline mutations per site per cycle |
| `alpha` | 1 | Scaling of nanobody effect on mutation rate |
| `NPC1_start`, `NPC1_end` | 1290, 1800 | Region window (nt positions in the sequence) |
| `s_binding` | −0.5 | Selection coefficient, deleterious |
| `s_neutral` | 0.0 | Selection coefficient, neutral |
| `s_benefit` | +0.1 | Selection coefficient, beneficial |
| `p_deleterious`, `p_neutral` | 0.8, 0.15 | Effect-class probabilities in the window (5% beneficial) |

Substitution matrix (rows = original base, columns = new base):

| From \ To | A | C | G | T |
|---|---|---|---|---|
| **A** | 0.00 | 0.15 | 0.70 | 0.15 |
| **C** | 0.10 | 0.00 | 0.05 | 0.85 |
| **G** | 0.70 | 0.10 | 0.00 | 0.20 |
| **T** | 0.15 | 0.70 | 0.15 | 0.00 |

The matrix encodes transition bias (G→A, A→G, T→C) and a strong C→T bias, in the spirit of polymerase error and APOBEC/ADAR-like editing. The values are illustrative, not fitted to data.

## Outputs

Running the script writes figures to `results/figures/` and numeric results to `results/simulation_results.mat`.

| Figure | File | What it shows |
|---|---|---|
| 1 | `fig1_mutation_accumulation.png` | Cumulative mutations over the 50 cycles, one line per concentration |
| 2 | `fig2_mutation_spectrum.png` | Share of accepted mutations by substitution type (e.g. G->A, C->T, T->C) at 0 vs 110 ng/mL |
| 3 | `fig3_site_heatmap.png` | Mutation count per nucleotide position (x) by concentration (y) |
| 4 | `fig4_npc1_binding_fitness.png` | Relative NPC1 binding fitness at cycle 50 vs concentration |
| 5 | `fig5_npc1_mutation_types.png` | Mean accepted deleterious / neutral / beneficial mutations in the window |
| S1 | `figS1_mutation_burden.png` | Mean mutations per genome (± SD) vs concentration |

The saved `.mat` file contains `nano_conc`, `mean_mutations`, `std_mutations`, `mutation_spectrum` (concentration × 4 × 4), `site_freq` (concentration × sequence length), `time_series` and `binding_fitness` (concentration × cycles), and the mean deleterious, neutral and beneficial counts.

## Results

![Mutation accumulation over replication cycles](results/figures/fig1_mutation_accumulation.png)

**Figure 1. Mutations accumulate steadily over replication cycles, and faster at higher nanobody concentrations.** Each line is the mean cumulative number of accepted mutations per genome across 100 replicates. By cycle 50 the 0 ng/mL condition has about 1 mutation per genome, while 110 ng/mL has about 125.

![Mutation burden vs nanobody concentration](results/figures/figS1_mutation_burden.png)

**Figure S1. Mutation burden rises roughly linearly with nanobody concentration.** Points are the mean number of mutations per genome at cycle 50, and error bars are the standard deviation across 100 replicates. This follows from the model's rate scaling, `mu = 1×10⁻⁵ × (1 + concentration)`.

![Mutation spectrum at 0 and 110 ng/mL](results/figures/fig2_mutation_spectrum.png)

**Figure 2. Transitions dominate the mutation spectrum.** Bars show the percentage of accepted mutations of each substitution type at 0 and 110 ng/mL. A→G, C→T, T→C and G→A together make up roughly three quarters of mutations at both concentrations, reflecting the bias in the substitution matrix. The 0 ng/mL group comes from far fewer mutations (about 120 in total), so its bars are noisier.

![Mutation frequency by site and concentration](results/figures/fig3_site_heatmap.png)

**Figure 3. Mutations are scattered across the whole sequence and become more frequent as concentration increases.** Each row is a nanobody concentration and each column a nucleotide position; color is the number of accepted mutations at that site summed over 100 replicates. The NPC1-binding region (nucleotides 1290–1800) shows fewer mutations than the rest of the sequence, because most mutations there are deleterious and are removed by selection.

![NPC1 binding fitness vs nanobody concentration](results/figures/fig4_npc1_binding_fitness.png)

**Figure 4. NPC1 binding fitness falls steeply as concentration rises.** Relative fitness at cycle 50 drops from about 0.98 with no nanobody to about 0.4 at 20 ng/mL and close to 0 at 110 ng/mL. Higher mutation rates mean more accepted deleterious mutations in the window, and each one multiplies fitness by e<sup>−0.5</sup> ≈ 0.61.

![Deleterious, neutral and beneficial mutations in the NPC1 region](results/figures/fig5_npc1_mutation_types.png)

**Figure 5. Deleterious mutations make up most of the accepted mutations in the NPC1 region.** At 110 ng/mL there are about 20 accepted mutations per genome in the window: roughly 14–15 deleterious, 4 neutral and 1–2 beneficial. The small beneficial fraction stands in for possible escape variants that keep receptor binding.

## How to run

**Requirements:** MATLAB R2020a or later (for `exportgraphics`) and the Statistics and Machine Learning Toolbox (`randsample`).

1. Clone or download this repository.
2. Open `src/run_simulation.m` in MATLAB and click **Run**. It works from any folder.
3. Progress prints to the command window as each concentration finishes. Figures and results are saved automatically.

The random seed is fixed (`rng(1)`), so the same MATLAB version gives the same results on repeat runs. A full run (12 concentrations × 100 replicates × 50 cycles over 2,406 sites) uses nested loops and can take a while. For a quick test, lower `n_reps` (for example to 10) near the top of `run_simulation.m`.

## Repository layout

```
├── src/
│   ├── run_simulation.m        main script: parameters, simulation loops, figures
│   └── simulate_mutations.m    function that simulates one replicate
├── data/NC_002549.1_GP.fasta   EBOV GP sequence (NCBI NC_002549.1), 2,406 nt
├── results/figures/            generated figures
└── docs/GCD_writeup.pdf        project write-up with full references
```

## Limitations

- **Conservation in the NPC1 window is partly built in.** With s = −0.5 and 80% of window mutations deleterious, fewer accepted mutations there follows from the parameters. It is not an independent finding.
- **The window is a modeling choice.** It is nucleotides 1290–1800 of the loaded sequence (amino acids 430–600 × 3), not coordinates relative to the coding sequence. It should be checked against the structural definition of the NPC1-binding site (Wang et al., 2016).
- **The nanobody acts only as a mutation-rate multiplier.** There is no explicit nanobody-escape fitness term.
- **No population or host dynamics.** The model mimics in vitro passaging and omits immune selection, transmission bottlenecks and host variability.
- **Parameters are illustrative.** Selection coefficients, effect-class probabilities and the substitution matrix are not fitted to experimental data.

## Future work

Incorporate wet-lab passaging data, experimentally measured fitness effects of GP mutations, empirical mutation spectra, and an explicit nanobody-escape term.

## References

- Bu, F. et al. (2024). Discovery of Nanosota-EB1 and -EB2 as Novel Nanobody Inhibitors Against Ebola Virus Infection. *PLOS Pathogens*, 20(12), e1012817. https://doi.org/10.1371/journal.ppat.1012817
- Wang, H. et al. (2016). Ebola Viral Glycoprotein Bound to Its Endosomal Receptor Niemann-Pick C1. *Cell*, 164(1), 258–268. https://doi.org/10.1016/j.cell.2015.12.044
- Hoenen, T. et al. (2015). Mutation rate and genotype variation of Ebola virus from Mali case sequences. *Science*, 348(6230), 117–119. https://doi.org/10.1126/science.aaa5646
- Sanjuán, R., & Domingo-Calap, P. (2016). Mechanisms of viral mutation. *Cellular and Molecular Life Sciences*, 73(23), 4433–4448. https://doi.org/10.1007/s00018-016-2299-6

The full reference list is in the write-up.

## Author

Rishika Sahoo. Released under the MIT License (see `LICENSE`).
