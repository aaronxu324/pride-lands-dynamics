# The Circle of Life

Aaron Xu (CID 02615744). Modelling and Simulation coursework, Dyson School of Design Engineering, Imperial College London, autumn 2026.

A ladder of predator-prey models for the Pride Lands, each stage adding one mechanism to an earlier one. Models 03 and 04 both build on 02, and 05 builds on 04.

| Notebook | Model | What it shows |
|---|---|---|
| `00_Solvers` | Euler, RK4, RKF45 | Accuracy, order of convergence and cost, tested on a problem with an exact conserved quantity |
| `01_LotkaVolterra` | herds and lions | Neutral cycles, conserved quantity, structural instability |
| `02_RosenzweigMacArthur` | + carrying capacity, lion satiation | Transcritical and Hopf bifurcations, paradox of enrichment, parameter ensembles |
| `03_FoodChainChaos` | + grass (Hastings-Powell food chain) | Period doubling, strange attractor, Lyapunov exponent, loss of predictability |
| `04_HyenaCatastrophe` | + Scar's hyenas | Fold bifurcations, cusp, hysteresis, basins of attraction, interventions, rate-induced tipping, early warning |
| `05_SeasonsDroughts` | + seasons and droughts (on the hyena model) | Frequency response, averaging, drought tipping maps, drought-triggered hyena control |

## Animations

| Twenty nearby starts spreading over the M3 attractor | Herds and lions as hyena pressure rises and falls |
|---|---|
| ![Ensemble spreading on the strange attractor](animations/hp_ensemble_spreading.gif) | ![Hysteresis loop under changing hyena pressure](animations/hyena_hysteresis.gif) |

## How to run

1. Open each notebook in Mathematica or Wolfram 15 and choose *Evaluation > Evaluate Notebook*, in order 00 to 05. Only the `.nb` files need evaluating.
2. Every notebook loads `common.wl` (folders, colours, figure style) and `solvers.wl` (the hand-written integrators from notebook 00) from its own folder. The interactive `Manipulate` panels carry their own definitions, so they also respond in a notebook that has not been evaluated.
3. Figures are written to `figures/` as PDF (for the report) and PNG (for quick viewing on GitHub). Animations go to `animations/`. The notebooks switch themselves to light mode when run, so PNG and GIF exports match the PDFs even on a machine set to dark mode.
4. Approximate run times on a laptop: 00 to 02 under a minute each, 03 a few minutes (bifurcation sweep, Lyapunov exponents, animation), 04 about a minute, 05 a few minutes (240 drought simulations).

The `.wl` files are plain-text copies of the same notebooks. They open in Mathematica as packages and are readable directly on GitHub.

## Repository layout

```
notebooks/   00 to 05 notebooks (.nb and .wl), common.wl, solvers.wl
figures/     exported figures (created when the notebooks run)
animations/  hp_ensemble_spreading.gif, hyena_hysteresis.gif
report/      LaTeX source of the report (main.tex, references.bib). Upload to Overleaf or run pdflatex, bibtex, pdflatex twice.
             The compiled report is submitted on Blackboard.
```

## Figures produced by each notebook

| Figure file | Notebook |
|---|---|
| `fig00_solver_phase`, `fig00_solver_drift`, `fig00_solver_order`, `fig00_solver_cost` | 00 |
| `fig01_lv_phase`, `fig01_lv_timeseries`, `fig01_lv_period`, `fig01_lv_ensemble` | 01 |
| `fig02_rm_regimes`, `fig02_rm_bif_herds`, `fig02_rm_bif_lions`, `fig02_rm_minherd`, `fig02_rm_ensemble`, `fig02_rm_ensemble_scatter`, `fig02_rm_ics` | 02 |
| `fig03_hp_timeseries`, `fig03_hp_attractor`, `fig03_hp_bifurcation`, `fig03_hp_returnmap`, `fig03_hp_lyap_convergence`, `fig03_hp_lyap_b1`, `fig03_hp_divergence` | 03 |
| `fig04_hy_scurve`, `fig04_hy_cusp`, `fig04_hy_hysteresis`, `fig04_hy_basins`, `fig04_hy_scenarios`, `fig04_hy_rate`, `fig04_hy_warning`, `fig04_hy_thresholds` | 04 |
| `fig05_resonance`, `fig05_hup_seasons`, `fig05_drought_h15`, `fig05_drought_h22`, `fig05_drought_control` | 05 |

## Key references

- Hastings, A. and Powell, T. (1991) Chaos in a three-species food chain. *Ecology* 72, 896-903.
- Rosenzweig, M. L. (1971) Paradox of enrichment. *Science* 171, 385-387.
- Fryxell, J. M., Mosser, A., Sinclair, A. R. E. and Packer, C. (2007) Group formation stabilizes predator-prey dynamics. *Nature* 449, 1041-1043.
- Ludwig, D., Jones, D. D. and Holling, C. S. (1978) Qualitative analysis of insect outbreak systems. *Journal of Animal Ecology* 47, 315-332.
- Scheffer, M. et al. (2009) Early-warning signals for critical transitions. *Nature* 461, 53-59.
- Strogatz, S. H. (2015) *Nonlinear Dynamics and Chaos*, 2nd edn. Westview Press.
