# Cosmological Parameter Inference from the Void Size Function: Validation with Simulated Catalogs, Bayesian Estimation, and an Audit of Overlap-Based Degeneracy Breaking
### Benchmarking Dynamical Reconstruction (BitVF) against Voronoi Watershed (REVOLVER) on Aletheia Simulations

[![Python](https://img.shields.io/badge/Python-3.10%2B-blue.svg)](https://www.python.org/)
[![C++](https://img.shields.io/badge/C%2B%2B-17-green.svg)](https://isocpp.org/)
[![CosmoBolognaLib](https://img.shields.io/badge/CosmoBolognaLib-V5-orange.svg)](https://github.com/federicomarulli/CosmoBolognaLib)
[![Thesis Draft](https://img.shields.io/badge/Thesis%20Draft-Available%20on%20GDrive-success?logo=google-drive)](https://drive.google.com/file/d/1qJ5QTqqFXnOCT577oWLXmqD7AS9d0Y1T/view?usp=sharing)


**Author:** [Arun Mitra Kommireddy](https://github.com/stardust2443) (MSc Physics, BITS Pilani)  
**Supervisors:** Prof. Federico Marulli (Univ. of Bologna), Dr. Simone Sartori, Prof. Sashideep Gutti (BITS Pilani)     
**Thesis summary:** With the same void cleaning, the dynamical finder `BitVF` and the Voronoi watershed finder `REVOLVER` gave linear void-barrier slopes that agree within errors ($B_{\mathrm{slope}} \approx 0.91 \pm 0.04$ for both, $0.07\sigma$ apart) across four halo samples of one simulation.

> [!IMPORTANT]
> **This is the frozen MSc thesis version.** It records the analysis as submitted and is not maintained. Its numbers use the **Planck 2018** fiducial ($\Omega_m = 0.315$, $\sigma_8 = 0.811$), but Aletheia Model 0 was run with $\Omega_m = 0.3186$, $\sigma_8 = 0.828$, $n_s = 0.96$; several inputs have changed since (seeded BitVF runs, 50 reconstructions, a new bias parameterisation, new binning and covariance). Do not quote the numbers below as current.
>
> The work continues in **[`stardust2443/Void_Finders_BitVF`](https://github.com/stardust2443/Void_Finders_BitVF)**. Its page [What changed since the MSc thesis](https://github.com/stardust2443/Void_Finders_BitVF/blob/main/docs/from_thesis.md) says which thesis results still stand, which were replaced and why.

---

## 1. Executive Summary & Research Scope

Cosmic voids are underdense regions spanning tens of megaparsecs across the cosmic web. They offer an exceptionally clean cosmological probe. Due to their low-density interiors, voids preserve linear and mildly non-linear gravitational physics and are minimally contaminated by complex baryonic processes, making them sensitive indicators of dark energy, neutrino masses, and modified gravity models.

This repository encapsulates the full end-to-end research pipeline for confronting theoretical **Void Size Function (VSF)** excursion-set models with high-resolution cosmological simulations. Specifically, this work benchmarks:
1. **The Back-In-Time Void Finder (BitVF)**: A dynamical void finder by Sartori et al., distributed in CosmoBolognaLib, using Optimal Transport (OT) displacement field reconstruction to identify Lagrangian underdensities in the initial conditions.
2. **REVOLVER (ZOBOV Voronoi Watershed)**: The established geometric Voronoi watershed tessellation algorithm widely applied to galaxy redshift surveys (BOSS, DESI, eBOSS).
3. **Jennings et al. (2013) Theoretical Model ($V_{\mathrm{dn}}$)**: A volume-conserving excursion-set formulation implemented within **CosmoBolognaLib (CBL)**.
4. **Contarini et al. (2019, 2021) Linear Void Barrier Framework**: Parameterizing the response of cosmic voids to biased matter tracers:
   $$\delta_{v,\mathrm{eff}} = B_{\mathrm{slope}}\,b_{\mathrm{eff}} + B_{\mathrm{offset}}$$

---

## 2. Key Thesis Results (as submitted)

### A. Same Linear Void Barrier Slope for BitVF and REVOLVER ($B_{\mathrm{slope}} \sim 0.91$)
Across four halo mass threshold cuts ($100P, 75P, 50P, 30P$) on the $1000\,h^{-1}\mathrm{Mpc}$ Aletheia simulation box under identical 64-subvolume spatial Jackknife covariances with Hartlap corrections:
* **BitVF Linear Fit:** $b_{\mathrm{void}} = (0.914 \pm 0.043)\,b_{\mathrm{eff}} + (0.589 \pm 0.040)$ [$R^2 = 0.995$]
* **REVOLVER Linear Fit:** $b_{\mathrm{void}} = (0.910 \pm 0.046)\,b_{\mathrm{eff}} + (0.582 \pm 0.042)$ [$R^2 = 0.995$]
* **Slope Concordance:** $\Delta B_{\mathrm{slope}} = -0.005 \pm 0.063$ (**$0.07\sigma$** difference).
* **Interpretation:** With identical cleaning, the linear response of the void barrier to tracer bias came out the same for these two finders. This was tested on one simulation and two finders only, so it is not evidence of universality across finders.
* **Status now:** the numbers are superseded (Planck 2018 fiducial, unseeded BitVF runs, old binning). The qualitative agreement between BitVF and REVOLVER still holds at one BitVF reconstruction in the follow-up project, but other finders (VERSUS, VIDE 2.0) need a different calibration, so the slope is not universal ([details](https://github.com/stardust2443/Void_Finders_BitVF/blob/main/docs/from_thesis.md)).

### B. Cosmological Parameter Recovery (withdrawn)
* The thesis reported $\sigma_8 = 0.8208 \pm 0.009$ (1.2 %), within $1.09\sigma$ of $\sigma_8 = 0.811$.
* **This result is withdrawn.** It was compared with the wrong truth (Aletheia has $\sigma_8 = 0.828$), and the void-bias prior was calibrated at the true cosmology on the same catalogue, so the precision reflects that calibration rather than the data. Freeing the bias parameter widens $\sigma_8$ by about 18 times ([details](https://github.com/stardust2443/Void_Finders_BitVF/blob/main/docs/from_thesis.md)).

### C. Theoretical Model-Finder Compatibility Diagnosis
In the thesis setup, fits of the Jennings $V_{\mathrm{dn}}$ model to the two finders' cleaned catalogues gave:
* **BitVF:** good fits ($\chi^2/\nu \approx 0.90 - 1.67$) with no clear trend in the residual pulls.
* **REVOLVER:** poorer fits ($\chi^2/\nu \approx 3.14 - 8.12$) with an S-shaped residual trend, which the thesis attributed to unmerged watershed basins splitting large voids. In unconstrained MCMC this moved the posteriors along the $\Omega_m - \sigma_8$ degeneracy.
* **Status now:** softened. With the follow-up binning and scale-cut rule, cleaned REVOLVER passes for the 100P sample and marginally for 75P and 50P; 30P still fails. BitVF fits more samples, but "incompatible" was too strong ([details](https://github.com/stardust2443/Void_Finders_BitVF/blob/main/docs/from_thesis.md)).

---

## 3. Key Results Visual Showcase
| Universality of Linear Void Barrier (B_slope ≈ 0.91) | Model Compatibility & Residual Pull Grid |
| :---: | :---: |
| ![Barrier Universality](void_analysis/main_thesis_docs/figures/barrier_universality_bitvf_vs_revolver.png) | ![Residual Grid](void_analysis/main_thesis_docs/figures/calibration_vsf_residuals_grid.png) |
| *Linear void barrier b_void vs. halo bias b_eff for BitVF (blue) and REVOLVER (red); the slopes agree within 0.07σ (thesis numbers, Planck 2018 fiducial).* | *VSF model fits and standardized residuals (y_obs − y_model) / σ across 4 halo samples. BitVF stays within ±1.5σ; REVOLVER shows an S-shaped trend (thesis setup).* |

---

## 4. Methodological Framework & Numerical Architecture

> ### 1. Simulation Suite & Tracer Subsamples (Aletheia)
> * **Cosmology used in the thesis:** Flat $\Lambda\mathrm{CDM}$ at the Planck 2018 values ($\Omega_m = 0.315$, $\sigma_8 = 0.811$, $h = 0.6736$), $L_{\mathrm{box}} = 1000\,h^{-1}\mathrm{Mpc}$. Aletheia Model 0 itself has $\Omega_m = 0.3186$, $\sigma_8 = 0.828$ (see the banner above).
> * **Tracers:** 4 halo mass cuts ($100P, 75P, 50P, 30P$) spanning effective bias $b_{\mathrm{eff}} \in [0.86, 1.02]$
>
>
> ### 2. Void Finding Paradigms
> * **BitVF:** Optimal Transport (OT) displacement inversion to Lagrangian initial field
> * **REVOLVER:** 3D Voronoi watershed tessellation on Eulerian tracer field
>
>
> ### 3. Overlap Geometry & Catalog Cleaning
> * **Isolated Sphere Packing:** Strict `TOUCH` condition ($|\mathbf{x}_i - \mathbf{x}_j| \ge R_i + R_j$)
> * **Volume Conservation:** $\mathrm{OV} = 0.0$ rejects overlapping volume, satisfying Jennings excursion-set criteria
>
>
> ### 4. Theoretical VSF Modeling (CosmoBolognaLib)
> * **Theory:** Jennings et al. (2013) volume-conserving excursion-set model ($V_{\mathrm{dn}}$)
> * **Bias Relation:** Contarini et al. linear barrier $b_{\mathrm{void}} = B_{\mathrm{slope}}\,b_{\mathrm{eff}} + B_{\mathrm{offset}}$
>
>
> ### 5. Bayesian MCMC Cosmological Inference
> * **Covariances:** 64-subvolume spatial Jackknife matrices with Hartlap scaling factor
> * **Sampling Engine:** Native C++ CBL sampler (`cbl_sampler_shim`)
> * **Prior Calibration:** Informative Gaussian priors ($\Delta\chi^2 = 1.0$) from fiducial mock cosmology

### Detailed Methodological Specifications:
1. **Isolated Sphere Cleaning (`TOUCH` vs `CENTER`)**:  
   Theoretical excursion-set models assume non-overlapping spherical top-hat underdensities. We enforce strict sphere isolation (`TOUCH` condition: mutual distance $\ge R_1 + R_2$), removing double-counting of underdense volume without distorting the peak radius scale.
2. **Covariance Matrix Estimation**:  
   To avoid artificial underestimation of sample variance, spatial covariances $C_{ij}$ are derived via a 64-region spatial Jackknife resampling ($4 \times 4 \times 4$ subvolumes) with the Hartlap et al. (2007) correction:
   $$\mathbf{\Psi} = \frac{N_{\mathrm{sub}} - p - 2}{N_{\mathrm{sub}} - 1}\,\mathbf{C}^{-1} \quad (N_{\mathrm{sub}} = 64)$$
3. **Model Compatibility Diagnosis**:  
   We evaluate the reduced goodness-of-fit $\chi^2/\nu$ and inspect standardized residual pulls ($[y_{\mathrm{obs}} - y_{\mathrm{model}}] / \sigma$) to separate physical cosmology from finder-specific boundary systematics.

---

## 5. Thesis Chapter & Code Mapping Table
| Thesis Chapter | Focus & Physical Concept | Key Production Scripts | Scientific Deliverables & Figures |
| :--- | :--- | :--- | :--- |
| **Chapter 1** | **Cosmological Foundations & VSF Theory** | `scripts/vsf_model.py` | Excursion-set theory, 2-barrier problem, Jennings $V_{\mathrm{dn}}$ formulation |
| **Chapter 2** | **Simulations & Void Catalog Generation** | `scripts/clean_voids_halo.py`<br>`scripts/bin_voids_halo.py` | Aletheia $N$-body suite ($1000\,h^{-1}\mathrm{Mpc}$), halo mass cuts, `TOUCH` catalogs |
| **Chapter 3** | **Void Cleaning Algorithms & Overlap Audit** | `scripts/explore_cleaning.py`<br>`scripts/figure_compare_ov00_ov05.py` | Proof of volume conservation; elimination of unphysical radius shifts |
| **Chapter 4** | **Jackknife Covariances & Bayesian Inference** | `scripts/jackknife_64_cov.py`<br>`scripts/cbl_sampler_shim.cpp` | 64-JK covariance matrices, Hartlap factors, native C++ CBL MCMC sampler |
| **Chapter 5** | **Finder Universality & Theoretical Compatibility** | `scripts/compare_barrier_universality.py`<br>`scripts/audit_bitvf_model_robustness.py` | $B_{\mathrm{slope}} \sim 0.91$ for both finders ($0.07\sigma$), REVOLVER residual-trend diagnosis |

---

## 6. Computational Environment & Reproducibility
### Dependencies & Requirements:
* **Operating System:** macOS (Apple Silicon M-series optimized via `cbl_sampler_shim.so`) or Linux (Ubuntu 22.04+)
* **Languages & Compilers:** Python $\ge 3.10$, Clang / GCC $\ge 11$ (C++17)
* **Core Libraries:** `CosmoBolognaLib V5`, `numpy`, `scipy`, `matplotlib`, `getdist`

### Quick Reproduction:
```bash
# 1. Clone repository
git clone https://github.com/stardust2443/cosmology_thesis
cd cosmology_thesis
# 2. Run isolated sphere cleaning on halo catalogs
python void_analysis/scripts/clean_voids_halo.py --sample 100P --overlap 0.0
# 3. Compute 64-region Jackknife covariance matrix
python void_analysis/scripts/jackknife_64_cov.py --sample 100P
# 4. Reproduce the barrier-slope and model-comparison figures
python void_analysis/scripts/compare_barrier_universality.py
python void_analysis/scripts/plot_mcmc_finder_comparison.py
```

---

## 7. Contact & Academic Profile

* **Email:** [arunmitra777@gmail.com](mailto:arunmitra777@gmail.com)
* **GitHub:** [stardust2443](https://github.com/stardust2443)
* **LinkedIn:** [Arun Mitra](https://www.linkedin.com/in/arun7mitra)
