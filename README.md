# IRT-GENIE

**From Structural Validity to Continuum Precision in Generative Psychometrics: Network-Constrained In-Silico Item Response Theory and Optimal Scale Assembly**

This repository contains the open-source R package `irtgenie` (v0.1.0), reproducible R and Python pipelines for Studies 1–4, publication figures, and manuscript sources prepared for *Behavior Research Methods*.

> **Note:** Keep this repository **private** during double-blind peer review. An anonymized peer-review supplement (`paper/irtgenie_blind_supplement.tar.gz`) is included for blind submission.

## Repository Structure

- `pkg/irtgenie/` — Documented R package (`irtgenie` v0.1.0; `20/20` `testthat` checks passing; `R CMD check`: 0 errors, 0 warnings, 0 notes).
- `scripts/` — End-to-end reproduction scripts for:
  - **Study 1:** Empirical GRM & repaired-$N$ EGA audit of AI-GENIE Big Five datasets ($N = 4{,}979$, $K = 156$) vs. `psych::bfi` ($N = 2{,}794$).
  - **Study 2:** 5-fold Leave-One-LLM-Out Cross-Validation (LOSO-CV) in-silico GRM calibration (BGE-768, MiniLM-384, lexical cues, optional local Ollama judges) and held-out Prolific short-form MILP assembly.
  - **Study 3:** 100-replication Monte Carlo simulation across Unstratified Skewed vs. Continuum-Stratified pools (plus realistic within-trait shrinkage sensitivity checks).
  - **Study 4:** Live local `Llama 3.1 8B` generation ($K = 432$ items across Big Five and AI Anxiety) and cross-architecture (`MiniLM-384`) split-surrogate evaluation.
  - **Figures & Word Export:** Publication figure generator (`06_make_publication_figures.R`) and LaTeX-to-DOCX pipeline (`13_export_word_docs.py`, `14_render_word_docs.R`).
- `results/` — Verified CSV outputs for Studies 1–4 and Round 2 sensitivity checks.
- `data/` — Precomputed sentence embeddings, local LLM judgments, and live-generated candidate item pools.
- `paper/` — Blind and full LaTeX manuscripts, `references.bib` (41 verified references), cover letter, vector/300-DPI figures, and compiled PDF/DOCX deliverables.

## Installing the `irtgenie` R Package

Requires the GNU Linear Programming Kit (`GLPK`) for `Rglpk` (e.g., `brew install glpk` on macOS or `sudo apt-get install libglpk-dev` on Ubuntu/Debian):

```r
# Local install from source
remotes::install_local("pkg/irtgenie")

# Run package tests
testthat::test_local("pkg/irtgenie")
```
