# Independent 5-Reviewer Simulated Peer Review & Revision Log (*Behavior Research Methods*)

**Manuscript:** *From Structural Validity to Continuum Precision in Generative Psychometrics: Network-Constrained In-Silico Item Response Theory and Optimal Scale Assembly (IRT-GENIE)*  
**Target Journal:** *Behavior Research Methods* (Psychonomic Society / Springer)  
**Review Date:** 2026-12-03

---

## Part I: Summary of 5-Reviewer Panel Audit

1. **Co-Editor-in-Chief (Journal-Fit, Software Usability, & Open Practices):**
   - Endorsed strong fit with *Behavior Research Methods* as a methodological and open-source follow-up to Russell-Lasalandra et al. (2026).
   - Identified three desk blockers: (a) Listing 1 in Section 7 used out-of-sync argument names (`k_select`, `stability`, `objective`, `lambda`) that fail against `pkg/irtgenie/R/irt_genie.R`; (b) R package scope needed explicit separation from upstream Python transformer/Ollama scripts and the system `GLPK` dependency; and (c) Abstract (~440 words) exceeded *BRM* conciseness norms, with no Open Practices / anonymized artifact availability section.
2. **Reviewer 1 (IRT & Mixed-Integer Optimal Test Assembly Specialist):**
   - Verified Fisher information agreement (`< 1e-12` vs. `mirt::iteminfo()`).
   - Flagged Eq. (1) subscript/prose wording (`category k` vs. `category m + 1`), logistic scaling constant $D = 1.702$ in Section 2.2, undocumented training floors/clamping bounds (`[0.35, 4.50]`, `[0.15, 3.00]`) in Section 2.3, Mixtral 3-vs.-4 boundary handling (`0.85`-logit `b_mean` shift between Study 1 and Study 2), `lambda_maximin = 0.70` default vs. `0.75` benchmark setting, `w_obj`/floor windows, dual MILP feasibility fallbacks, and Human-BFI 6-point vs. 5-point response category difference.
3. **Reviewer 2 (Network Psychometrics / EGA / UVA Specialist):**
   - Flagged a **critical internal-consistency gap in Study 1**: `scripts/01_irt_audit.R` loaded empirical EGA loadings and `bootEGA` item stabilities from OSF's pre-bug `boot_*.RData` ($N = 4{,}964$), whereas GRM parameters used the repaired $N = 4{,}979$ datasets after restoring $10{,}755$ `"Strongly Disagree"` responses.
   - Requested clarity on where the case-sensitivity bug occurred (empirical validation `.Rmd` scripts, not AI-GENIE's in-silico selection code), unequal retained item counts explaining Gemma-2 vs. GPT-4o reliability coverage, Study 4's `pool_ega_ari`, facet drift under $T = 0.8$ generation, post-selection EGA checks, and why Study 1's in-silico `bootEGA` equaled `1.000` (pre-filtered survivors).
4. **Reviewer 3 (NLP, Sentence Embeddings, & LLM Judge Specialist):**
   - Verified low cue multicollinearity in M4 (`max VIF = 2.07`), requested VIF verification for M3 MiniLM cues and M5 judge cues.
   - Flagged the **M5 vs. M4 disconnect** (M5 highlighted in Study 2A, M4 run in Study 2B and Study 4; $+0.013$ difference in $r_{\bar{b}}$).
   - Audited `results/study4_all_items_calibrated.csv` and uncovered **severe Ridge shrinkage & tier compression** on Study 4 live items (Big Five tier mean $\hat{\bar{b}}_j$: `-0.857`, `-0.710`, `-0.868`; AI Anxiety: `-0.647`, `-0.663`, `-0.600`), plus judge batching/model-family/quantization caveats in `07_ollama_judge_and_generation.py`.
5. **Reviewer 4 (Devil's Advocate & Statistical Fact-Checker):**
   - Audited all manuscript numbers against `results/*.csv` and flagged: Human-BFI $N = 2{,}800$ vs. analytic $N = 2{,}794$; Table 1 column header `min b_1` vs. 5-LLM subscale `Mean b_min`; M5 $r_{b_4} = 0.522$ vs. exact `0.521` (`0.52147`); Study 3 Broadband $\mathrm{SD} = 0.26$ vs. exact `0.25` (`0.25468`); surrogate optimism bias ("optimizer's curse") and cross-construct extrapolation in Study 4; omitted unstable-item/opposite-tail trade-offs in Study 3; and promotional phrasing/em-dash overuse.

---

## Part II: Point-by-Point Revisions Implemented

### Major Revisions
- **M1 (Recomputed Study 1 Empirical EGA/`bootEGA` on Repaired $N = 4{,}979$ Data):**
  - Created and executed `scripts/11_reviewer_revisions_checks.R`, running `EGAnet::bootEGA(..., type = "resampling", iter = 500, seed = 42)` on all five repaired $N = 4{,}979$ datasets (matching each survey's original `louvain`/`walktrap` specification).
  - Updated `results/irt_item_parameters.csv`, `results/study1_items_with_emb_netload.csv`, `results/study1_network_vs_irt_correlations.csv`, Table 2, Figure 2 (`06_make_publication_figures.R`), Abstract, Introduction, Study 1, and Discussion:
    - OSF ($N = 4{,}964$) vs. Repaired ($N = 4{,}979$) agreement: `r = 0.9435` for network loadings (mean `0.4393` vs. `0.4313`), and `r = 0.5034` (`max |diff| = 0.836`) for `bootEGA` item stabilities.
    - Repaired $N = 4{,}979$ empirical EGA correlations with GRM: $r_a = +0.816$ (previously $+0.800$), $r_{\bar{b}} = +0.311$ (previously $+0.258$), $r_{\text{span}} = -0.589$ (previously $-0.564$); `bootEGA` stability $r_a = +0.317$, $r_{\bar{b}} = +0.159$, $r_{\text{span}} = -0.256$.
  - Clarified that the `"Strongly Disagree"` bug occurred strictly in OSF's empirical validation `.Rmd` scripts and noted why Study 1's in-silico `bootEGA` stability is $1.000$ across all 156 pre-screened survivors.

- **M2 (Study 4 Ridge Shrinkage Disclosure, Surrogate Optimism Framing, & Post-Selection EGA):**
  - Computed `results/study4_tier_calibration_means.csv` and `results/study4_reviewer_diagnostics.csv`.
  - Explicitly reported in Section 6.2 and Section 8.1 that $L_2$ ridge shrinkage pulled Study 4's $\hat{\bar{b}}_j$ toward the Study 1 negative mean and compressed/inverted tier averages (Big Five: `-0.857` low, `-0.710` mid, `-0.868` high; AI Anxiety: `-0.647`, `-0.663`, `-0.600`), explaining that Study 4 MILP gains stem from selecting higher-$\hat{a}_j$ items and avoiding mild negative items ($\hat{\bar{b}}_j < -0.50$) rather than placing items at $+1.5$.
  - Hedged all Study 4 TIF claims in Abstract, Table 6, Figure 6, Section 6.2, and Discussion as *in-silico surrogate predictions* subject to optimizer's curse and unvalidated cross-construct extrapolation on AI Anxiety, cleanly separating them from the *calibrator-free* network attenuation finding ($\ell^{\text{emb}}_j$ dropping to `1.14` on Big Five and `1.29` on AI Anxiety `high_theta` items).
  - Added unpruned `pool_ega_ari` (`0.429 -> 0.298` Big Five; `0.350 -> 0.173` AI Anxiety), facet-drift examples at $T = 0.8$, and post-selection $K_c = 5$ EGA community recovery diagnostics (`0.427`/`0.471` vs. `0.286` on stratified Big Five; `0.810` NMI / `0.702` ARI on unstratified Broadband Big Five; facet merging to 1--3 clusters across AI Anxiety).

- **M3 (Software Reproducibility, Listing 1 Fix, & Section 2 Mathematical Specifications):**
  - Updated Listing 1 in Section 7 to use exact executable arguments (`target_k = 5L`, `stability_vec = net$stability`, `mode = "maximin_broadband"`, `lambda_maximin = 0.75`) and smoke-tested Listing 1 cleanly against `library(irtgenie)` (`status = 0L`, selected 5 indices).
  - Clarified `lambda_maximin = 0.70` package default vs. `0.75` benchmark usage, documented exact out-of-window objective weights (`0.15` broadband; `0.05` outside target cutoff window with minimax floor over `[1.2, 2.4]`/`[-2.4, -1.2]`), training floors (`a_emp >= 0.10`, `Delta >= 0.05`), prediction clamping (`[0.35, 4.50]`, `[0.15, 3.00]`), stability/wTO feasibility fallbacks, system `GLPK` requirement, and separation between the R package and companion Python transformer/Ollama scripts.

- **M4 (Reconciled M5 vs. M4 Usage & LLM Judge Caveats):**
  - Ran `results/study2_m5_assembly_check.csv` evaluating `M5` LOSO-CV predictions directly in Study 2B alongside `M4`: empirical short-form outcomes were virtually indistinguishable (`K_c = 4` Tail-Targeted: identical `1.73` minimax and `0.261` redundancy pairs; `K_c = 3` Tail-Targeted: `1.30` vs. `1.28`, `0.240` vs. `0.200` redundancy pairs), justifying deterministic `M4` as the default judge-free assembly calibrator.
  - Documented M2b/M5 6-item `(model, trait)` batch judging, single-item fallback, `Llama 3.1`/`Llama-3` family lineage overlap, and Ollama build/quantization caveats in Section 4.1.

- **M5 (Open Practices & Anonymized Supplement Archive):**
  - Added a blinded **Open Practices and Code Availability** section to the blind manuscript (`irt_genie_manuscript.tex`), full Springer **Declarations** (Open Practices, Data/Code Availability, Funding, Competing Interests, Ethics, Generative AI Disclosure) to `irt_genie_manuscript_full.tex`, and built a stripped peer-review tarball `paper/irtgenie_blind_supplement.tar.gz` removing identifying metadata.

### Minor Revisions
- **m1:** Corrected `Human-BFI` sample count from `2,800` to analytic **`N = 2,794`** (out of `2,800` records with $\ge 20$ completed items) across Abstract, Intro, Study 1, Table 1, and Figure 1; added 6-point vs. 5-point category-support note.
- **m2:** Renamed Table 1 column 5 header from `min b_1` to **`Mean b_min`** (updating Study 1 prose and Table 1 note with true extreme minima `-8.467` and `-7.570`); added subscale-length context (`K_c = 5` on Gemma-2 A/C/N/O vs. `K_c = 7-8` on GPT-4o and `85.6%`/`58.7%` `r_xx >= 0.70` coverage).
- **m3:** Documented Mixtral 3-boundary averaging in Study 1 (`b_span = b_3 - b_1`) vs. 4-boundary imputation in Study 2 (`0.85`-logit `b_mean` shift).
- **m4:** Fixed exact CSV roundings: M5 $r_{b_4} = \mathbf{0.521}$ (from `0.52147`) in Table 3 & Section 4.2, and Study 3 Unstratified Broadband $\mathrm{SD}(\bar{I}_{[1.25, 2.50]}) = \mathbf{0.25}$ (from `0.25468`) in Table 5.
- **m5:** Fixed Eq. (1) prose (`category m + 1 or higher`), added explicit $D = 1.702$ in Section 2.2, and added VIF audits for M3 (`max VIF = 2.24`) and M5 (`max VIF = 2.71`).
- **m6:** Explicitly reported Study 3's unstable-item trade-off (`0.28`/`0.48` vs. `0.12` in Unstratified Skewed) and High-Cutoff lower-tail error (`RMSE_low = 0.726`, minimax `1.18`).
- **m7:** Compressed Abstract to ~235 words; removed promotional phrasing (*"surged"*, *"Multiplicative Synergy"*, *"zero collinearity distortion"*, *"sharp separation"*) and reduced em-dash clutter; verified zero AI-slop terms via `grep`.

---

## Part III: Round 2 External Technical Review & Point-by-Point Upgrades

### A. Software & Open-Source Package Upgrades (`irtgenie` v0.1.0)
- **Block-Weighted Ridge & Variance Restoration (`R/irt_genie.R`, `pkg/irtgenie/`, `man/`):**
  - Added optional `cue_cols = NULL, cue_penalty = 0.08` to `fit_insilico_irt()` to allow differential $L_2$ penalization between dense embeddings and compact lexical/judge cue blocks.
  - Added optional `subscale_vec = NULL, target_within_sd = NULL` (stretch factor capped at `3.0`) to `predict_insilico_irt()` to enable within-subscale threshold dispersion restoration.
  - Regenerated documentation (`fit_insilico_irt.Rd`, `predict_insilico_irt.Rd`), expanded unit tests to **20/20 PASS** (`FAIL 0 | WARN 0 | SKIP 0`), ran `R CMD build`, passed `_R_CHECK_FORCE_SUGGESTS_=false R CMD check --no-manual` (`0 errors | 0 warnings | 0 notes`), and reinstalled `irtgenie`.
- **Self-Contained Listing 1 (Section 7):** Updated Listing 1 to compute `cues <- extract_lexical_intensity_cues(candidate_texts)` and assemble `X_candidates <- cbind(t(emb_matrix), as.matrix(cues), net_loading = net$net_loading)` explicitly prior to `predict_insilico_irt()`.

### B. Mathematical, Notation, & Theoretical Framing Fixes
- **Section 2.2 (Property 1):** Distinguished respondent-response matrices $\mathbf{R} \in \mathbb{R}^{N \times P}$ from transposed embedding-dimension matrices $\mathbf{E}^\top \in \mathbb{R}^{D \times P}$, stated explicitly whether Study 2 networks ran per subscale (Part 2B) or pooled ($K = 156$), and showed how EGA community-indexed loadings $\ell_{jc}$ collapse to $\ell_j^{\text{emb}} = \max_c |\ell_{jc}|$.
- **Section 2.3 (Cue Anchors & Equation Checks):** Listed exact `extract_lexical_intensity_cues()` lexicon sizes (`17`, `13`, `24`, `21`) + anchor projection formula $\mathbf{e}_j^\top(\mathbf{e}_{\text{hi}} - \mathbf{e}_{\text{lo}}) / \|\mathbf{e}_{\text{hi}} - \mathbf{e}_{\text{lo}}\|_2$, corrected ridge penalty dimensionality ratio (`768` vs. `9` cues $\approx 85\times$), and updated Eq. (4) calibration prose explicitly documenting empirical reference anchoring $\bar{b}_j$.
- **Section 2.4 (MILP Formulation & Constraints):** Fixed $\lambda_{\text{maximin}} \in [0, 1]$ weight interpretation alongside $\bar{I}(\mathcal{Q}_{\text{obj}})$, separated broadband vs. cutoff-targeted floor windows ($\mathcal{Q}_{\text{w}}$ vs. $\mathcal{Q}_{\text{act}}$), stated $Q = 61$ quadrature points on $[-3, +3]$, separated MILP defaults ($\tau_{\text{stab}} = 0.75, \tau_{\text{wTO}} = 0.20$) from empirical evaluation threshold ($\mathrm{wTO}_{\text{emp}} \ge 0.25$), and clarified sequential `+0.05` relaxation rules under joint feasibility.

### C. Empirical, Simulation, & Live-Pool Upgrades (`scripts/12_round2_deep_upgrades.R` & `08_embed_study4_items.py`)
- **Study 1 (`results/study1_round2_*.csv`):**
  - Added 5-item length-standardized $\mathrm{SE}_5(\theta)$ and `$r_{xx} \ge 0.80$` coverage (`Gemma-2 = 37.9%` vs. `GPT-4o = 56.3%` vs. `Human-BFI = 44.8%`), proving Gemma-2's lower unstandardized coverage stems from shorter `K_c = 5` subscales alongside Agreeableness/Conscientiousness extreme skew.
  - Audited `psych::bfi` reverse-keyed (`-1`: mean $a = 1.71, \bar{b} = -0.643$) vs. positively keyed (`+1`: mean $a = 1.52, \bar{b} = -1.224$) subsets; confirmed $K = 154$ correlations match within `<= 0.038`; clarified Table 1 `Human-BFI` sample vs. trait totals (`N = 2,794`) and Table 2 empirical vs. `BGE-768` scope.
- **Study 2 (`results/study2_round2_*.csv`):**
  - Conducted imputation-free **$K = 154$** sensitivity (`M4 r_b = 0.756, r_b_within = 0.343; M5 r_b = 0.769, r_b_within = 0.372`, honestly disclosing Mixtral pre-split `mean_gap12` imputation on those 2 items).
  - Evaluated lineage-free `Mistral 7B` judge alone on held-out `Llama-3` fold (`r_b = 0.529` vs. dual `0.466`), `M4-BW`/`M5-BW` (`cue_penalty = 0.08`, documenting variance compression $\mathrm{SD} = 0.353$--$0.354$ and within-trait drop $r_{\bar{b},\text{within}} = 0.153$--$0.207$), and **MILP-NetLoad (No GRM)** ablation (`0.120` / `0.217` redundancy pairs at $K_c = 3, 4$, isolating graph redundancy cuts from GRM minimax gains `1.22 -> 1.28`, `1.66 -> 1.73`).
  - Named the two excluded $P_c = 4$ subscales (`GPT-3.5` Conscientiousness, `Mixtral` Neuroticism), reported `44` active $\mathrm{wTO}_{\text{BGE}} \ge 0.20$ edges across 25 subscales and `2/48` broadband MILP relaxations, reported between-subscale SEs (`0.11`--`0.17` minimax), and explained why `Tail-Targeted` trailed `Standard AI-GENIE` slightly on $\bar{I}_{\text{def}}$.
- **Study 3 (`results/study3_round2_*.csv`):**
  - Specified exact synthetic embedding ($\mathbf{U}_{\text{fac}}, \mathbf{u}_{\text{int}}, \mathbf{u}_{\text{dbl}}$, $\lambda_{\text{fac}, j}$, orthogonal $\boldsymbol{\theta}$) and synthetic predictor equations ($\hat{a}_j, \hat{\bar{b}}_j, \widehat{\Delta}_{jm}$; extremity attenuation correlation `r = -0.426`), plus $5$- vs. $3$-tier design rationale and why cross-loading items overtook clean extreme items (`1.037` vs. `1.083`).
  - Filled SDs across all 8 columns of Table 5 and added the $R = 50$ realistic within-trait (`r_a ~ 0.25, r_b ~ 0.38`) + Ridge shrinkage (`70%`) sensitivity simulation (`target_within_sd = 0.65`).
- **Study 4 (`results/study4_round2_*.csv`, `08_embed_study4_items.py`):**
  - Listed exact facet descriptor tuples for all 9 subscales, documented full-domain pool estimation (`240`/`192`) prior to subscale MILP slicing without facet-margin gating, and reported zero-shot `bge_facet_margin > 0` pass rates (`78.3%/73.3%` Big Five; `66.7%/59.4%` AI Anxiety).
  - Decomposed unstratified MILP lift (`2.05 -> 3.20`, `2.07 -> 2.88`) vs. prompt-stratification incremental lift (`-> 3.43`, `-> 3.04`), explained `High-Cutoff` compression overlap, and validated `BGE-768` selections on an independent cross-architecture **`MiniLM-384` (M3)** split surrogate (`~10%-12%` cross-calibrator lift).

### D. Figures, Literature Positioning, & Citation Verification
- **Publication Figures (`06_make_publication_figures.R`):** Corrected Fig. 1 y-axis label (`I(theta) / K`), Fig. 3B axis/annotation (`hat(bar(b))[j]`, `rho[bar(b)]`), and Fig. 6 (`hat(I)(theta)`, distinct legend entries across all 5 prompt-selector protocols, honest M4 surrogate subtitle).
- **Verified Bibliography (`references.bib`):** Fixed `wulff2025nhb` (*Nature Human Behaviour*, 9(5), 944--954) and `gotz2023algorithm` (*Psychological Methods*, 29(3), 494--518); added 8 web-verified references (`russell2026prompt`, `hommel2023desirability`, `hommel2025correlations`, `ulitzsch2025using`, `alkhuzaey2024review`, `leite2008aco`, `olaru2015methods`, `jung2025shortform`) integrating recent pseudo-discrimination/factor, ML difficulty, adaptive prompting, metaheuristic abbreviation, and OpenPsychometrics `IPIP-50` literature.
- **Explicit Publisher Verification Note on `wang2022aias`:** External review flagged `wang2022aias` as possibly having transposed first/second authors. Verification against the Taylor & Francis publisher record (*Interactive Learning Environments*, 30(4), 619--634; `DOI: 10.1080/10494820.2019.1674887`) confirmed **Yu-Yin Wang** IS first author and **Yi-Shun Wang** is second author; the citation entry was therefore kept intact without alteration.
