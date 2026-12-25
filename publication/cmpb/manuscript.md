---
title: "A counterfactual digital twin of the carotid artery from routine clinical data: structural causal model, verified reduced-order haemodynamics and uncertainty quantification"
bibliography: refs.json
csl: elsevier-with-titles.csl
link-citations: true
---

**David Hareva**

Department of Informatics, Universitas Pelita Harapan, Tangerang, Indonesia

Corresponding author: David Hareva ([email])

# Highlights

- A carotid digital twin answers "what if" risk-factor questions from routine data.
- Pearl's abduction, action and prediction keep each patient's latent factors.
- A 1D model with a CFD-trained stenosis surrogate gives effects in physical units.
- Monte Carlo and Sobol analysis show which assumptions drive each effect.
- Credibility is assessed against published data following ASME V&V 40.

# Abstract

**Background and objective:** Patient-specific carotid haemodynamics usually requires three-dimensional imaging and hours of computation per case, and models that use routine risk factors predict risk scores rather than flow. Questions such as "what would this patient's carotid flow be without hypertension?" are counterfactual and need a causal model, but carotid digital twins have not combined causal reasoning, verified flow physics and uncertainty. This study builds and assesses such a twin from routine clinical data.

**Methods:** A structural causal model links age, sex, body mass index, smoking, hypertension, diabetes, kidney function and lipids to wall thickness, blood viscosity, blood pressure, wall stiffness, carotid flow, lumen diameter and plaque. Individual counterfactuals follow abduction, action and prediction, keeping each patient's latent factors. The physiological state drives a pulsatile one-dimensional model of the common, internal and external carotid arteries with cerebral autoregulation, a collateral pathway and a stenosis element whose loss coefficients are interpolated from axisymmetric turbulence-model simulations checked against large-eddy simulations. Missing data were multiply imputed. Each counterfactual effect was propagated through 250 Monte Carlo draws per patient over imputations, latent factors and eleven model assumptions, and variance-based sensitivity indices were computed. The pipeline was applied to 694 patients of a public cohort, compared with four baselines that each remove one component, and validated at the component and population level against published flow waveforms, ultrasound velocity criteria and flow measurements.

**Results:** The one-dimensional solver matched a published benchmark to 0.02% in pressure. The stenosis surrogate predicted all held-out simulations within 1 mmHg plus 5% of the pressure loss, and the turbulence model was within 1.3% to 5.4% of large-eddy simulation. Removing hypertension lowered mean arterial pressure by a median of 5.9 mmHg, whereas the change in internal carotid flow depended almost entirely on the assumed autoregulation. Effects of body mass index and diabetes were driven by assumed effect sizes without published estimates. Skipping abduction changed the effects of blood pressure and smoking, and a single nominal run ranked patients poorly for the combined intervention. The internal carotid waveform indices lay within one population standard deviation of published values, and the velocity criteria for at least 50% stenosis classified 89% to 97% of simulated lesions correctly.

**Conclusions:** A causal, physics-based carotid twin can be built from routine data and validated at the component and population level against established physiological benchmarks. As a proof of concept, its main value is to show, for each patient and effect, how large the effect is, how uncertain it is and which unmeasured assumption it depends on.

**Keywords:** digital twin; carotid artery; counterfactual; structural causal model; one-dimensional blood flow; uncertainty quantification

# 1. Introduction

Digital twins in cardiovascular medicine are envisaged as patient-specific models that combine mechanistic and statistical knowledge to support individual decisions [@corral2020; @coorey2022; @sel2024]. Most current twins are built case by case, and moving them from bespoke to scalable use remains a central challenge [@niederer2021]. For the carotid artery, the most accurate haemodynamic models are patient-specific computational fluid dynamics (CFD) or fluid-structure interaction based on CT or MRI geometry [@kamada2022]. They take hours per case, and even deep-learning surrogates for carotid stenosis are trained on hundreds of segmented angiograms [@wang2023]. Results are also sensitive to the inflow and outflow boundary conditions chosen by the modeller [@valensendstad2018]. Twins that integrate clinical, morphological and haemodynamic data have begun to appear for stroke risk [@saizvivo2025], but they need imaging.

At the same time, the questions that patients and clinicians ask about risk factors are counterfactual: what would this person's carotid pressure, flow and wall shear stress be if the hypertension were treated, the smoking stopped or the body mass index lower? Predictive models are often misused to answer such questions, even though a prediction of an outcome under the observed distribution is not the outcome under an intervention [@prosperi2020; @sanchez2022]. Pearl's structural causal models (SCMs) give individual counterfactuals by abduction (inferring the patient's latent factors from what is observed), action (changing the intervened variables) and prediction (recomputing the downstream variables with the same latent factors) [@pearl2009]. To our knowledge this framework has not been coupled to a haemodynamic model of the carotid artery.

A counterfactual answer is only useful if its uncertainty is known. Uncertainty quantification and sensitivity analysis are established in cardiovascular modelling [@eck2016], and global sensitivity indices have been computed for vascular haemodynamics with respect to wall and geometric parameters [@schafer2024]. In a twin driven by routine data, however, the largest uncertainties are often structural: how a risk factor maps to a physiological parameter, how cerebral autoregulation behaves, or how large a lesion is. These assumptions are rarely varied jointly. Regulators and method developers ask for verification, validation and uncertainty quantification proportional to the model's intended use [@viceconti2021; @asme2018], and machine-learning components are expected to augment rather than replace physics [@arzani2022]. Reduced-order models of stenotic pressure loss in the Young and Tsai form [@young1973] are fast but can be inaccurate outside the conditions they were derived for [@lyras2021].

This study develops a counterfactual digital twin of the carotid artery from routine clinical data and assesses how far its answers can be trusted. The contributions are:

1. an SCM from routine risk factors to the inputs of a haemodynamic model, with per-patient abduction and two time horizons;
2. a pulsatile one-dimensional (1D) model of the carotid bifurcation with cerebral autoregulation, a collateral pathway and a stenosis element trained on CFD and checked against large-eddy simulation (LES);
3. propagation of imputation, latent-factor and model-assumption uncertainty to every counterfactual effect, with variance-based sensitivity indices and four ablation baselines; and
4. a credibility assessment following ASME V&V 40 [@asme2018], with validation against published physiological data only.

The pipeline is applied to the 694 patients of the Cyprus cohort of the public Carotid Ultrasound Boundary Study (CUBS) [@meiburger2021].

# 2. Methods

## 2.1. Overview

The pipeline has six stages (Fig. 1). S1 reads and multiply imputes the clinical records. S2 is the SCM that maps risk factors to physiological mediators. S3 is the 1D model of the common (CCA), internal (ICA) and external carotid arteries (ECA). S4 provides the stenosis loss from CFD. S5 propagates uncertainty through counterfactual Monte Carlo simulation and computes sensitivity indices. S6 validates the model against published data. Each stage had a pre-specified gate that its output had to pass before it was used downstream (Table 1).

![Pipeline of the counterfactual carotid twin. Each patient record is imputed (S1), mapped to physiological mediators by the structural causal model (S2) and simulated by the one-dimensional carotid model (S3) with a CFD-trained stenosis element (S4). Counterfactuals keep the patient's abducted latent factors. S5 repeats factual and counterfactual runs over Monte Carlo draws with common random numbers; S6 compares outputs with published data.](figures/fig1_pipeline.png){#fig:pipeline width=100%}

: Stage gates and outcomes. {#tbl:gates}

| Stage | Gate | Outcome |
|---|---|---|
| S1 imputation | Imputed distributions consistent with observed ones | Passed; standardised differences reported per variable |
| S2 causal model | Plaque and stenosis prevalence within published ranges by age and sex | Passed; hold-out 26.5% vs 21.1% (13.2–31.5%) |
| S3 1D model | Benchmark of Boileau et al. [@boileau2015]: RMS error < 1% | Passed; 0.02% pressure, 0.07–0.24% flow |
| S4 stenosis CFD | GCI < 5%; surrogate error ≤ 1 mmHg + 5% for ≥ 95% of held-out cases; RANS within 10% of LES | Passed; GCI < 0.6%, 100%, −1.3% to −5.4% |
| S5 Monte Carlo | Cohort effects stable across seeds and imputation halves | Passed |
| S6 validation | Waveform indices within one SD of Hoi et al. [@hoi2010]; velocity criteria for stenosis | See Section 3.6 |

## 2.2. Data and imputation (S1)

CUBS provides, for 694 patients from Cyprus, the carotid intima-media thickness (cIMT) measured by experts on B-mode images together with age, sex, body mass index (BMI), smoking status and pack-years, hypertension, diabetes, symptoms of cardiovascular disease and laboratory values (glucose, cholesterol fractions, triglycerides, creatinine, apolipoproteins A1 and B) [@meiburger2021]. The estimated glomerular filtration rate (eGFR) was computed with the race-free CKD-EPI 2021 creatinine equation [@inker2021]. The data are public and de-identified, and no new data were collected.

Twenty-nine patients had at least one missing value; 21 lacked only the laboratory block and two lacked nearly all clinical variables. Missing values were imputed by multivariate imputation by chained equations with predictive mean matching [@vanbuuren2011] (m = 20 imputed sets, 10 iterations, five donors). Regression estimates were pooled by Rubin's rules [@rubin1987]. The imputation set was treated as one of the uncertain factors in S5, so that imputation uncertainty reaches every effect. A sensitivity analysis left out the two sparse records.

## 2.3. Structural causal model (S2)

The SCM has nine exogenous inputs (age, sex, BMI, smoking, pack-years, hypertension, diabetes, eGFR and the ratio ApoB/ApoA1) and the mediators that the haemodynamic model needs (Table 2). Each mediator has its own standard normal noise term $U$. The structural equations are:

- log cIMT is linear in age, sex, hypertension, diabetes, smoking, ApoB/ApoA1 and eGFR, with residual standard deviation $\sigma$ = 0.201. It was fitted to CUBS by least squares on each imputed set and pooled.
- Haematocrit depends on sex [@piesanen2023] and smoking [@eisenga2018]. The high-shear viscosity is the plasma viscosity [@kesmarky2008] times the large-tube limit of the relative viscosity of Pries et al. [@pries1992], times $\exp(\theta_\mathrm{dm} \cdot \mathrm{diabetes})$.
- Systolic and diastolic pressure are drawn at the same percentile of the published distributions for normotensive or treated hypertensive adults [@wright2011], joined by a Gaussian copula ($\rho$ = 0.6). Mean arterial pressure (MAP) is DBP + (SBP − DBP)/3.
- The wall's Young's modulus is $E = E_\mathrm{ref} \exp[a_\mathrm{age}(\mathrm{age} - 60)/10 + a_\mathrm{MAP}(\mathrm{MAP} - 103) + s_E U_E]$, with $a_\mathrm{age}$ = 0.20 per decade from published carotid stiffness data [@uejima2020; @niu2013; @pewowaruk2022].
- CCA mean flow is 6.48 ± 1.23 mL/s, with an ICA fraction of 0.63 [@hoi2010], times $\exp[\theta_\mathrm{BMI}(\mathrm{BMI} - 27)]$. The CCA diameter depends on age and sex [@yin2024].
- Plaque and stenosis follow a probit liability $L = a_0 + a_\mathrm{age}\,\mathrm{age} + a_\mathrm{male} + b\,U_\mathrm{IMT} + \sqrt{1-b^2}\,U_p$. Plaque is present when $L > 0$, and its NASCET degree is $\min(0.95, \kappa L)$. The coefficient $b$ links plaque to the patient's own cIMT residual [@tschiderer2023]. The intercept, age and sex terms and $\kappa$ were calibrated to pooled plaque prevalence by age [@johri2026] and to the prevalence of stenosis of at least 50% by age and sex [@deweerd2010].

: Structural causal model: mediators, parents, parameter status and sources. Status: *estimated*, fitted to CUBS; *sourced*, taken from published data; *calibrated*, fitted to published prevalence; **ASSUMED** (shaded), no published effect size, fixed at zero in the nominal model and varied over a plausible range in S5 (Table 3). {#tbl:scm}

| Mediator | Parents (link) | Status | Source |
|---|---|---|---|
| cIMT | age, sex, HT, DM, smoking, ApoB/ApoA1, eGFR | estimated | CUBS [@meiburger2021] |
| Haematocrit | sex, smoking | sourced | [@piesanen2023; @eisenga2018] |
| Viscosity | haematocrit | sourced | [@kesmarky2008; @pries1992] |
| Viscosity | diabetes | **ASSUMED** | none found |
| SBP, DBP, MAP | HT | sourced | [@wright2011] |
| Young's modulus | age, MAP | sourced | [@uejima2020; @niu2013] |
| CCA flow | baseline and ICA fraction | sourced | [@hoi2010] |
| CCA flow | BMI | **ASSUMED** | none found |
| CCA diameter | age, sex | sourced | [@yin2024] |
| Plaque, stenosis | age, sex, cIMT residual | calibrated | [@johri2026; @deweerd2010]; hold-out [@song2020] |

**Counterfactuals.** cIMT is the only observed mediator, so abduction fixes $U_\mathrm{IMT}$ exactly by inverting its equation. The other noise terms have no observed descendant and keep their prior. Each intervention replaces exogenous inputs (action) and recomputes the mediators with the same $U$ (prediction). Two horizons were defined. The acute horizon keeps cIMT, plaque and stenosis at their factual values. The long horizon lets cIMT follow the intervened inputs, and the wall thickness of the 1D model follows cIMT. Because plaque depends on age, sex and the cIMT residual only, no risk-factor intervention moves a lesion. do(plaque = 0) is the only lesion intervention.

Seven interventions were studied: do(hypertension = 0), with SBP and DBP moved to the same percentile of the normotensive distribution; do(BMI ≤ 25); do(diabetes = 0); do(eGFR ≥ 90); do(smoking = 0); all five together; and do(plaque = 0). A guideline-directed contrast, treating hypertensive patients to an SBP of at most 130 mmHg and a DBP of at most 80 mmHg [@mancia2023], acts on the mediators directly.

## 2.4. One-dimensional carotid model (S3)

The CCA–ICA–ECA bifurcation is modelled by the 1D equations of mass and momentum for a compliant tube with a power-law velocity profile of exponent $\gamma$ and a linear elastic tube law referenced to the end-diastolic state. Following Boileau et al. [@boileau2015], the lumen radius and wall thickness are given at the diastolic pressure. The equations are solved by a two-step Lax–Wendroff scheme with characteristic treatment of the inlet, the junction and three-element Windkessel outlets [@alastruey2008]. The inflow is the characteristic CCA waveform of older adults reported by Hoi et al. [@hoi2010], scaled to the patient's CCA flow. ICA and ECA diameters follow published ratios [@krejza2006], and the wall thickness is the cIMT.

Each outlet has a proximal resistance equal to its characteristic impedance and a distal resistance that gives the target mean flow. The total compliance is calibrated per patient so that the simulated CCA pulse pressure equals the brachial pulse pressure divided by an amplification factor (nominal 1.1, range 1.0–1.25 [@segers2009]). By default compliance is shared in proportion to mean flow. When the target pulse pressure lies outside what the model can reach, the nearer bound is used and the draw is flagged. A compiled implementation runs one cardiac cycle in about 0.05 s, and the per-patient calibration takes about 1 s.

**Cerebral autoregulation and collateral flow.** The ICA bed keeps its factual flow while the distal mean pressure stays within an autoregulation range, and its flow follows pressure outside that range. The range is a structural uncertainty: the classic plateau of 60–150 mmHg [@paulson2024], a narrow plateau of 80–100 mmHg [@wangpayne2024; @brassard2021] or no autoregulation. Stenosis affects dynamic autoregulation [@tong2023], but only static behaviour is modelled here. The ipsilateral bed also receives a collateral flow $q_c = (\mathrm{MAP} - p_d)/R_c$, where $p_d$ is the distal ICA pressure. $R_c$ is set from the carotid stump index SI, the ratio of stump pressure to MAP (54.9 ± 22.6% in 709 endarterectomies [@mccarthy1996]; 0.55 in [@wang2016]), so that an occluded ICA leaves the bed at SI·MAP. A counterfactual keeps the factual reference geometry, compliance and collateral resistance.

## 2.5. Stenosis surrogate from CFD (S4)

A lesion of NASCET degree $s$ and length $L_s$ in an ICA of diameter $D$ enters the 1D model as a lumped element between two ICA segments [@stergiopulos1992]:

$$\Delta p = \frac{K_v \mu}{A_0 D} Q + \frac{K_t \rho}{2 A_0^2}\left(\frac{A_0}{A_1}-1\right)^2 Q|Q| + \frac{K_u \rho L_s}{A_0}\frac{dQ}{dt},$$ {#eq:stenosis}

where $A_0$ and $A_1$ are the lumen area outside and inside the lesion. The coefficients were obtained from CFD instead of the Young–Tsai values [@young1973]. Steady simulations of a cosine-shaped axisymmetric lesion in a 5.2 mm vessel were run in OpenFOAM v2412 [@weller1998] with the k-ω SST model in its low-Reynolds form [@menter1994] ($y^+$ < 0.4). Forty geometries, NASCET 0.30–0.92 and $L_s/D$ = 1–4, were each run at three or more flows from $\mathrm{Re}_D$ ≈ 2 to 1200, 230 runs in total. The excess loss is the pressure drop minus that of the unobstructed tube. For each geometry $K_v$ and $K_t$ were fitted by weighted least squares and then interpolated over (ln $A_0/A_1$, $L_s/D$) by a cubic radial basis function. The peak jet velocity, the model's counterpart of the peak systolic velocity (PSV), was fitted as a function of the throat Reynolds number and the degree of stenosis.

Verification used the grid convergence index (GCI) [@celik2008] at refinement ratios 1, 1.5 and 2.25 on three cases. Five reference cases (50% at Re 500 and 1000, 70% at Re 300 and 600, 85% at Re 150) were rerun as three-dimensional LES with the WALE subgrid model [@nicoud1999] (1.26 million cells, throat offset 0.05 D following [@varghese2007]). The inertance coefficient $K_u$ came from four-cycle pulsatile URANS simulations with a Womersley inflow on eight geometries, fitted to the cycle-resolved excess loss.

The surrogate gate required an absolute error of at most 133 Pa (1 mmHg) plus 5% of the loss for at least 95% of leave-one-geometry-out predictions, each geometry being predicted from the other 39. The 1 mmHg term is the resolution in which clinical pressures are reported; the 5% term is above the discretisation error and close to the RANS–LES difference. Draws whose lesion fell outside the convex hull of the training geometries or above the trained Reynolds number were counted.

## 2.6. Counterfactual Monte Carlo and uncertainty (S5)

One draw for one patient fixes an imputation set, a sample of the latent noise $U$ (with $U_\mathrm{IMT}$ abducted) and one value of each of the eleven model assumptions in Table 3. The factual state and every intervention at both horizons are then simulated with these values held fixed (common random numbers), so that the effect, counterfactual minus factual, is paired within the draw. A lesion enters the 1D model when the SCM gives a NASCET degree of at least 30%. Below that degree the coupled model gives a mean loss of 0.3 mmHg or less. Each of the 694 patients received 250 draws, with the assumptions sampled by Latin hypercube [@mckay1979]. The outputs were MAP, ICA flow, the flow reaching the ICA territory (ICA plus collateral), the time-averaged wall shear stress (TAWSS) in the CCA and ICA from the 1D profile, the mean translesional pressure drop and the distal ICA pressure.

: Model assumptions varied in S5. Status as in Table 2; *derived*, obtained from the CFD of this study or from a published association. **ASSUMED** factors (shaded) have no published value. {#tbl:theta}

| Factor | Distribution (nominal) | Status | Source |
|---|---|---|---|
| Autoregulation | classic / narrow / none, equal weight (classic) | sourced, contested | [@paulson2024; @wangpayne2024] |
| Pulse pressure amplification | U(1.0, 1.25) (1.1) | sourced | [@segers2009] |
| Velocity profile $\gamma$ | 2 or 9 (9) | sourced | [@boileau2015] |
| Stump index | N(0.55, 0.226) on [0, 0.95] | sourced | [@mccarthy1996] |
| Stiffness per decade | U(0.15, 0.25) (0.20) | sourced | [@uejima2020; @niu2013; @pewowaruk2022] |
| Surrogate error | lognormal, σ = 0.052 (1) | derived | held-out P90 error (S4) |
| Inertance $K_u$ | U(0, 2) (0.69) | derived | pulsatile CFD (S4) |
| cIMT–plaque link $b$ | U(0.2, 0.5) (0.2) | derived | [@tschiderer2023] |
| Lesion length $L_s/D$ | U(1, 4) (2) | **ASSUMED** | CFD training range |
| Diabetes viscosity log-ratio | U(0, 0.1) (0) | **ASSUMED** | none found |
| CCA flow per BMI unit (log) | U(−0.015, 0) (0) | **ASSUMED** | none found |
| Imputation set | 1 of 20, uniform | data | S1 |

For each patient and output, the effect was summarised by its median and 90% interval over the draws (E4). The cohort result (E3) is the median and interquartile range of the per-patient medians over the patients on whom the intervention acts, that is, whose effect is non-zero in at least one draw. Stability was required between two independent seeds, with each cohort median within max(absolute tolerance, 10% of its value), and between the draws from imputation sets 1–10 and 11–20. Their differences were compared with those of 200 random half-splits of the same draws. The number of differences above the 95th percentile of the random splits was tested against a rate of 5% (one-sided binomial test; approximate, because the comparisons share draws).

## 2.7. Ablation baselines

Four baselines each remove one component on the same draws:

- **B1, prescribed inflow:** flow is imposed regardless of pressure (no autoregulation, no collateral), with the Young–Tsai loss.
- **B2, no CFD loss:** the full model with the literature Young–Tsai loss instead of the CFD surrogate.
- **B3, no abduction:** interventions as parameter substitution. Every mediator that the intervention changes takes its population value for the intervened record (all $U$ = 0).
- **B4, no uncertainty propagation:** one imputation and nominal assumptions, with the latent noise at its prior mean except for the abducted cIMT residual.

B1–B3 reused the first 50 draws of the main run, so that each draw is paired, and were compared with the full model by Wilcoxon signed-rank tests on the per-patient median effects. The p-values were adjusted by the Holm method over all 300 tests [@holm1979]. B4 was compared with the full median, including the ranking of patients by effect (Kendall's τ).

## 2.8. Global sensitivity (E5)

Total-order Sobol indices $S_T$ [@sobol2001] of the eleven assumptions and the imputation set were estimated with the Saltelli design [@saltelli2010] as implemented in SciPy [@virtanen2020]. The design used n = 128 base samples, 57,344 patient runs, on 32 patients with fixed latent noise, enriched with eight patients carrying a lesion. The outputs were the cohort-mean effects of do(hypertension = 0), the combined intervention and do(plaque = 0), plus two factual outputs. Ninety percent confidence intervals were obtained by bootstrap. An index $S_T$ ≥ 0.1 was taken to mark an assumption worth measuring.

## 2.9. Validation and credibility (S6)

The question of interest is how a modifiable risk factor changes an individual's carotid haemodynamics, and the context of use is research and hypothesis generation, not clinical decision-making. Following ASME V&V 40 [@asme2018], model influence was rated high (the model is the only source of the answer) and decision consequence low, giving a moderate model risk. Validation used published data only:

- flow waveform indices (mean, peak, peak-to-mean ratio, pulsatility index PI and resistance index RI) of the CCA, ICA and ECA in 94 older adults measured by phase-contrast MRI [@hoi2010], on 193 lesion-free cohort patients at nominal assumptions;
- CCA TAWSS against the in vivo range of 1.1–1.3 Pa [@reneman2008];
- PSV of lesions imposed on 30 lesion-free patients against the ultrasound consensus bands [@grant2003] and the Intersocietal Accreditation Commission criteria for stenosis of at least 50% NASCET [@gornik2021], which were derived against catheter angiography;
- ICA flow relative to the same patient without a lesion against phase-contrast MRI measurements by stenosis degree [@neff2005].

The ECA waveform was additionally examined with an ECA-specific compliance weight $w$, the ECA compliance per unit flow relative to the ICA bed.

## 2.10. Implementation

The pipeline is written in Python. The 1D solver is compiled with Numba [@lam2015], and sampling, statistics and Sobol indices use SciPy [@virtanen2020]. CFD ran in OpenFOAM v2412 in a container on a 28-core workstation. The full S5 run, 694 patients × 250 draws × 15 conditions (2.95 million 1D simulations including calibration), took about 12 h per seed on 20 cores, or about 0.3 core-seconds per simulation.

# 3. Results

## 3.1. Imputation and causal model

Imputed and observed distributions agreed for the variables with more than four missing values (|standardised difference| ≤ 0.09). Larger differences occurred only for variables missing in two to four patients, where they rest on those few records. The pooled cIMT equation gave 4.3% thicker walls per decade, 4.5% for current smoking and 10.6% per unit of ApoB/ApoA1 above 0.85. The coefficient of hypertension was slightly negative (−1.5%), which is likely confounded by treatment. The plaque model reproduced its calibration targets (5.2% vs 6.2% at 18–45 years; 30.3% vs 27.3% at 50–65 years; stenosis of at least 50% in 7.5% vs 8.2% of men over 80). On a hold-out global estimate it gave 26.5%, against 21.1% (95% CI 13.2–31.5%) [@song2020].

## 3.2. Verification of the 1D model and the stenosis surrogate

On the CCA and aortic-bifurcation benchmarks of Boileau et al. [@boileau2015], the RMS pressure error against the mean of the six published 1D schemes was 0.02%, smaller than the spread among those schemes (0.04–0.05%). The flow error was 0.07–0.24%. Referencing the tube law to the diastolic rather than the zero-pressure state was necessary: with the zero-pressure reference the error was 0.14% and 1.37%. Mass was conserved to the table precision, and the observed order of grid convergence was 1.3, limited by the first-order characteristic boundaries.

The GCI of the excess loss was below 0.6% in all three cases. The per-geometry surrogate met the gate for 100% of the leave-one-geometry-out predictions, with a median absolute error of 8 Pa, a 90th percentile of 138 Pa and a worst case at 0.67 of the tolerance. A single global Young–Tsai-form fit did not (87.4%). The literature Young–Tsai coefficients overpredicted the CFD loss by a median of 138%. In the viscous limit the CFD matched lubrication theory, with a ratio of 1.03 at the gentlest taper, so the difference lies in the coefficients. Against LES, k-ω SST underpredicted the excess loss by 1.3% to 5.4% in all five cases (Fig. 2). Laminar simulations were 12% to 23% low at Re 300–1000; at 85% and Re 150, where the flow remained steady, the shortfall was 3.5%. All eight pulsatile runs converged by cycle 4. The inertance coefficient ranged from −0.56 to 2.81 (pooled median 0.69, against 1.2 for Young and Tsai), and the inertial term contributed at most 5% of the loss.

![Excess pressure loss of steady RANS (k-ω SST) and laminar simulations relative to LES (WALE) for the five reference cases; grey band, ±10% gate.](figures/fig_s4_les.png){#fig:les width=70%}

## 3.3. Cohort counterfactual effects (E3)

The full run had 19 failed simulations out of 2.95 million. The compliance calibration reached the pulse-pressure target in 86.4% of draws. Table 4 and Fig. 3 give the cohort effects. do(hypertension = 0), acting on 244 patients, lowered MAP by a median of 5.9 mmHg (IQR 5.7–6.1) and CCA TAWSS by 0.024 Pa. ICA flow fell by only 0.008 mL/s, because autoregulation absorbed most of the pressure change. Treating hypertension to 130/80 mmHg lowered MAP by 1.2 mmHg. do(BMI ≤ 25) raised ICA flow by 0.11 mL/s (IQR 0.05–0.19) in 516 patients. do(diabetes = 0) and do(smoking = 0) changed TAWSS only (−0.04 to −0.06 Pa in the ICA), through viscosity. The eGFR intervention had a negligible effect, and the long horizon differed little from the acute one. The combined intervention had a bimodal effect on MAP, depending on whether the patient was hypertensive. do(plaque = 0) had no effect on most patients, because a lesion of at least 30% NASCET occurred in only 5.9% of draws (median NASCET 0.39, median translesional loss 0.44 mmHg). All of these lesions fell inside the surrogate's range.

: Cohort counterfactual effects, acute horizon: median [IQR] of the per-patient median effect over the patients each intervention acts on (n). {#tbl:e3}

| Intervention | n | MAP (mmHg) | ICA flow (mL/s) | CCA TAWSS (Pa) | ICA TAWSS (Pa) |
|---|---|---|---|---|---|
| do(hypertension = 0) | 244 | −5.90 [−6.11, −5.69] | −0.008 [−0.026, −0.003] | −0.024 [−0.026, −0.022] | 0.002 [−0.001, 0.003] |
| BP to 130/80 mmHg | 244 | −1.18 [−1.57, −0.86] | −0.000 | −0.003 [−0.004, −0.002] | 0.000 |
| do(BMI ≤ 25) | 516 | 0.02 [0.01, 0.04] | 0.109 [0.054, 0.194] | 0.025 [0.012, 0.044] | 0.034 [0.016, 0.060] |
| do(diabetes = 0) | 93 | −0.04 [−0.04, −0.03] | −0.000 | −0.042 [−0.046, −0.037] | −0.058 [−0.063, −0.051] |
| do(smoking = 0) | 262 | −0.03 [−0.03, −0.02] | −0.000 | −0.030 [−0.033, −0.027] | −0.042 [−0.045, −0.038] |
| All five | 608 | −0.03 [−5.79, 0.01] | 0.060 [0.011, 0.137] | −0.004 [−0.027, 0.019] | 0.005 [−0.030, 0.030] |
| do(plaque = 0) | 650 | 0.00 | 0.000 | 0.000 | 0.000 |

![Cohort counterfactual effects. Dot, cohort median of the per-patient median effect over 250 draws; bar, IQR over the patients the intervention acts on; acute and long horizons.](figures/fig_s5_e3.png){#fig:e3 width=100%}

## 3.4. What each component contributes (ablations)

Each component changed some effects significantly after Holm adjustment (Table 5).

- **B1, prescribed inflow:** removed the effect of blood pressure on ICA flow (−0.014 to −0.000 mL/s) and reversed the sign of its effect on CCA TAWSS (−0.024 to +0.008 Pa). It also raised the ICA flow effect of the combined intervention by half.
- **B2, Young–Tsai loss:** nearly identical to the full model at the cohort level. The lesions in this cohort are mild, so the overprediction of the Young–Tsai loss has little room to act.
- **B3, no abduction:** shrank the ICA flow effect of blood pressure from −0.014 to −0.001 mL/s, and changed the smoking effects on MAP and TAWSS by about 20%. Replacing the patient's own noise by its population value changes the counterfactual.
- **B4, single nominal run:** lost the BMI and diabetes effects entirely, because their nominal effect sizes are zero. It also halved the guideline-target effect on MAP (−1.18 to −0.50 mmHg). Its ranking of patients agreed with the full median for blood pressure (τ = 0.80–0.90) but hardly for the ICA flow effect of the combined intervention (τ = 0.08).

: Ablations: cohort median effect, full model → baseline; * Holm-adjusted p < 0.05. {#tbl:abl}

| Baseline | Intervention, output | Full → baseline |
|---|---|---|
| B1 prescribed inflow | do(HT = 0), ICA flow (mL/s) | −0.014 → −0.000* |
| B1 | do(HT = 0), CCA TAWSS (Pa) | −0.024 → +0.008* |
| B1 | all five, ICA flow (mL/s) | 0.060 → 0.091* |
| B2 Young–Tsai loss | do(HT = 0), ICA flow (mL/s) | −0.014 → −0.015 |
| B3 no abduction | do(HT = 0), ICA flow (mL/s) | −0.014 → −0.001* |
| B3 | do(smoking = 0), MAP (mmHg) | −0.026 → −0.021* |
| B4 nominal run | do(BMI ≤ 25), ICA flow (mL/s) | 0.109 → 0.000* |
| B4 | BP to 130/80, MAP (mmHg) | −1.18 → −0.50* |

## 3.5. Per-patient uncertainty and sensitivity

Per-patient 90% intervals were wide relative to the median effects (Table 6). For do(hypertension = 0) the interval of the MAP effect had a median width of 14.5 mmHg, but it excluded zero in 99% of patients. For the ICA flow effects of diabetes and smoking, the interval excluded zero in only 41% and 66% of patients. For the combined intervention it excluded zero in 64% (ICA flow) and 59% (CCA TAWSS) of patients.

: Per-patient uncertainty, acute horizon: median width of the 90% interval and share of patients whose interval excludes zero. {#tbl:e4}

| Intervention | Output | Median width | Excludes 0 |
|---|---|---|---|
| do(hypertension = 0) | MAP (mmHg) | 14.5 | 99% |
| do(hypertension = 0) | ICA flow (mL/s) | 0.50 | 99% |
| do(BMI ≤ 25) | ICA flow (mL/s) | 0.22 | 100% |
| do(diabetes = 0) | CCA TAWSS (Pa) | 0.17 | 98% |
| do(smoking = 0) | ICA flow (mL/s) | 0.000 | 66% |
| All five | ICA flow (mL/s) | 0.39 | 64% |
| All five | CCA TAWSS (Pa) | 0.15 | 59% |

The Sobol indices (Fig. 4) separate the assumptions into three groups:

- **Dominant for some effects.** The autoregulation mode dominated the blood-pressure effects on ICA flow and on the translesional loss ($S_T$ ≈ 1). Without autoregulation the ICA flow effect of do(hypertension = 0) was −0.25 mL/s, against −0.001 mL/s with the classic plateau. The velocity profile dominated every TAWSS output. The stump index dominated factual ICA flow and the effects of do(plaque = 0).
- **Effects that exist only through an assumption.** The assumed BMI and diabetes effect sizes had $S_T$ of 0.3–0.6 for the combined intervention: those effects exist only through the assumptions.
- **Uninfluential.** The inertance and the pulse pressure amplification had $S_T$ ≈ 0.

The imputation set carried almost all of the variance of the MAP effects ($S_T$ ≈ 0.97), because none of the assumptions acts on MAP; $S_T$ is relative to each output's own variance. It also contributed to the translesional loss ($S_T$ 0.15–0.38). A few indices slightly exceeded 1 (up to 1.08), which reflects estimator noise at n = 128.

![Total-order Sobol indices of the model assumptions and the imputation set for cohort-mean effects and factual outputs (Saltelli design, n = 128, 32 patients); bold, $S_T$ ≥ 0.1.](figures/fig_s5_sobol.png){#fig:sobol width=100%}

Both stability gates passed. Between seeds, none of the 112 cohort medians differed by more than the tolerance; about 76 draws per patient would have sufficed. Between the imputation halves, 7 of 105 differences exceeded the random-split 95th percentile, against 5.2 expected (p = 0.27); the flagged differences concerned the diabetes effects on TAWSS. Leaving out flagged calibration draws changed the cohort medians by at most 0.09 mmHg. Leaving out the two sparse records changed them by at most 0.01.

## 3.6. Validation

**Flow waveforms.** In the lesion-free patients (Fig. 5), the ICA mean flow, peak flow, peak-to-mean ratio, PI and RI all lay within one SD of Hoi et al. [@hoi2010] (|z| = 0.03–0.66). The CCA rows reproduce the prescribed inflow and are not an independent check. The ECA mean and peak flow agreed, but the ECA waveform was too damped: PI 1.26 vs 2.60 ± 0.73 and RI 0.69 vs 0.89 ± 0.07. Increasing the ECA compliance weight raised the ECA pulsatility, because the outlet flow pulsatility of a three-element Windkessel rises with its RC time. At $w$ = 8 all four ICA and ECA PI and RI indices were within one SD. With that weight the ECA becomes a calibration target, but the S5 outputs changed by less than 0.1% (ICA mean flow +0.01%, CCA TAWSS −0.08%).

**Wall shear stress.** The CCA TAWSS was 1.67 Pa with the blunt profile and 0.61 Pa with the parabolic one, bracketing the in vivo 1.1–1.3 Pa [@reneman2008]. Ultrasound itself under-reads wall shear stress relative to echo particle image velocimetry [@gates2018].

![Lesion-free flow waveform indices of the model against Hoi et al. (2010): z = (model mean − reference mean)/reference SD; shaded band, ±1 SD.](figures/fig_s6_waveforms.png){#fig:wave width=80%}

**Stenosis.** With the classic plateau and the mean stump index (Fig. 6), the simulated PSV fell in the ultrasound consensus band of the imposed degree in 82% of lesions below 50%, 62% at 50–69% and 97% at 70% or more. Agreement was weakest near the 50% and 70% boundaries. For the criteria for stenosis of at least 50% [@gornik2021], PSV ≥ 180 cm/s classified 89% of the simulated lesions correctly over the severity grid. PSV ≥ 125 cm/s with an ICA/CCA PSV ratio ≥ 2.0 classified 94% correctly with the blunt profile and 97% with the parabolic one. Against angiography, Gornik et al. reported accuracies of 85.2% and 87.4% for these criteria. The 1D model's CCA PSV is low (36–58 cm/s, depending on the profile), so the ratio depends on $\gamma$. The ICA flow relative to the lesion-free state was 0.81, 0.53 and 0.15 at 70%, 80% and 90% NASCET, against 0.91 ± 0.13, 0.74 ± 0.22 and 0.34 ± 0.17 measured by phase-contrast MRI [@neff2005]. The model lay within one SD at 70% and 80% and outside it at 90%. That study graded stenosis by local cross-section, which reads higher than NASCET, so the model curve is expected to sit to the left.

Table 7 summarises the credibility evidence by V&V 40 factor.

![Stenosis validation on 30 lesion-free patients with imposed lesions. Left, peak systolic velocity against the ultrasound consensus bands; right, ICA flow relative to the lesion-free state against phase-contrast MRI (mean ± SD).](figures/fig_s6_stenosis.png){#fig:sten width=100%}

: Credibility summary following ASME V&V 40 (model risk moderate). {#tbl:vv40}

| Credibility factor | Evidence | Assessment |
|---|---|---|
| Code verification | Benchmark 0.02% (pressure); conservation and wave tests | Passed |
| Calculation verification | GCI < 0.6%; periodic state; LES statistics converged | Passed |
| Model form | RANS vs LES −1.3% to −5.4%; surrogate 100% within tolerance; ablations B1–B3 | Passed; axisymmetric lesion only |
| Model inputs | SCM priors: 16 sourced, 2 derived, 2 assumed; S5 adds lesion length (assumed) and two CFD-derived factors; all varied | Assumed effects flagged by Sobol |
| Output comparison | ICA waveform within 1 SD; PSV criteria 89–97%; flow ratio 2 of 3 | Partly passed; ECA calibrated |
| Applicability | Factual state validated; counterfactual relies on the SCM | Indirect |

# 4. Discussion

## 4.1. Principal findings

The study shows that a counterfactual carotid twin can be assembled from routine clinical data, with a verified 1D model and a CFD-trained stenosis element, at a cost of a fraction of a core-second per simulation. The more important result concerns what such a twin can and cannot say.

First, the size of a counterfactual flow effect is often decided by a structural assumption, not by the data. Removing hypertension lowers MAP by about 6 mmHg, a robust result. Whether ICA flow falls depends on the autoregulation plateau, which is debated in the physiological literature [@paulson2024; @wangpayne2024; @brassard2021]. The Sobol index of the autoregulation mode for that effect is close to 1. A twin that fixes one autoregulation curve would report an answer with false confidence.

Second, some effects exist only because they were assumed. No pooled effect size was found for the effect of BMI on carotid flow or of diabetes on blood viscosity. Varying them over plausible ranges gives non-zero effects, but their Sobol indices show that these effects are assumptions and should not be reported as findings until the parameters are measured. The parameters behind them are marked as assumed in Tables 2 and 3. The analysis is meant to make this epistemic uncertainty visible, not to hide it behind a nominal value. A deterministic twin (B4) hides both points: it returns zero for these effects and ranks patients for the combined intervention almost at random relative to the full analysis.

Third, abduction matters. Treating an intervention as a substitution of population values (B3) changed the effects of blood pressure and smoking significantly. The latent factors inferred from the patient's own cIMT are part of the counterfactual, as the SCM framework requires [@pearl2009]. Conversely, the CFD surrogate changed little at the cohort level (B2), because SCM-implied lesions in this cohort are mostly mild. Its value lies in severe lesions, where the Young–Tsai coefficients overpredict the loss by more than 100%, in line with earlier reports [@lyras2021].

## 4.2. Relation to previous work

Patient-specific carotid CFD [@kamada2022] and imaging-based digital twins [@saizvivo2025] resolve local haemodynamics that a 1D model cannot, such as the wall shear stress at the plaque. Deep-learning surrogates [@wang2023] reduce their cost but still need segmented images. The present twin trades local detail for scale and causal structure: it runs on records without imaging, and its counterfactuals are defined by an explicit causal model rather than by association. Causal machine learning in healthcare usually estimates average effects on clinical outcomes [@sanchez2022]. Here the outcome is a mechanistic quantity in physical units, and the effect is individual. Global sensitivity analyses of vascular models have focused on wall and geometric parameters [@schafer2024; @eck2016]. Including the structural assumptions of the risk-factor mapping showed that these, not the haemodynamic parameters, dominate several effects. Inflow and outflow choices also dominate patient-specific CFD [@valensendstad2018], and the autoregulation result is a counterpart of that observation for a reduced-order model.

## 4.3. Limitations

- **Lesions.** In CUBS only cIMT is observed. Plaque and stenosis are latent variables implied by the SCM, so the lesion results describe the model, not measured lesions. Plaque depends on age, sex and the cIMT residual only, so the risk-factor interventions cannot slow plaque growth (Section 4.5).
- **Lesion geometry.** The stenosis is axisymmetric with a cosine profile. Eccentric and patient-specific lesions are not represented, and wall shear stress is a 1D profile estimate, not the local value at the plaque.
- **Haemodynamic simplifications.** The ECA waveform is reproduced only through a fitted compliance share. The collateral pathway is a single effective resistance without time-dependent recruitment, and autoregulation is static.
- **Validation data.** The twin was validated at the component and population level against published physiological data, not against paired in vivo measurements in the same patients. An individual counterfactual cannot be observed directly; validating it would require longitudinal measurements of carotid haemodynamics in the same patients before and after a change in a risk factor, and no such data set is publicly available. No external data exist for the size of a risk-factor effect on carotid haemodynamics either, so the counterfactual itself is validated only indirectly, through its components. The study is therefore a proof of concept of the causal framework, and patient-specific validation of its counterfactuals is the next step. Carotid distension was not compared with age-specific reference values [@engelen2015].
- **Cohort and priors.** The cohort is from a single country, and three model inputs have no published value: the effects of BMI on carotid flow and of diabetes on viscosity, and the lesion length (Tables 2 and 3).

The context of use is therefore research and hypothesis generation.

## 4.4. Implications

The results suggest priorities for measurement rather than for model refinement. The individual autoregulation range, the collateral capacity, the velocity profile, and the effects of BMI on carotid flow and of diabetes on viscosity each carry more uncertainty than the CFD surrogate, the inertance or the pulse-pressure amplification. Measuring them in a cohort with Doppler or phase-contrast MRI would turn the assumption-driven effects into estimates. The same pipeline can then be rerun without structural changes, because every assumption is a named, sourced and versioned parameter.

## 4.5. Towards long-horizon counterfactuals

The current SCM decouples the short-term haemodynamic response to a risk-factor change from long-term plaque progression. The long horizon lets wall thickness follow the intervened risk factors, but plaque and stenosis depend only on age, sex and the patient's cIMT residual, so no risk-factor intervention moves a lesion. The twin can therefore answer how a patient's pressure, flow and wall shear stress would differ under a changed risk profile, but not whether that change would prevent or slow a stenosis, which is the long-term question of greatest clinical interest. A natural extension is a longitudinal plaque growth sub-model driven by cumulative risk-factor exposure, for example pack-years and years of uncontrolled blood pressure, and possibly by the simulated wall shear stress, calibrated on cohorts with serial plaque imaging. Because the SCM is modular, such a sub-model would replace the plaque equation without changes to the haemodynamic stages, and the S5 analysis would then report how uncertain its long-horizon effects are and which of its parameters they depend on.

# 5. Conclusions

A counterfactual digital twin of the carotid artery was built from routine clinical data by coupling a structural causal model to a verified 1D haemodynamic model with a CFD-trained stenosis element, and by propagating imputation, latent-factor and assumption uncertainty to every effect. Applied to 694 patients and validated at the component and population level against established physiological benchmarks, it gives individual effects in physical units with intervals, and its sensitivity analysis shows which effects are robust (the pressure effect of removing hypertension) and which depend on unmeasured assumptions (the flow effects that depend on autoregulation, BMI and diabetes). Reporting this distinction is, in our view, the main contribution a counterfactual twin can make before its causal links are measured. The present work is a proof of concept for the causal framework; patient-specific validation of the counterfactuals and long-horizon effects on plaque require longitudinal data that are not yet publicly available.

# CRediT authorship contribution statement

**David Hareva:** Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, Data curation, Writing – original draft, Writing – review & editing, Visualization.

# Declaration of competing interest

The author declares no competing interests.

# Funding

[To be completed.]

# Data and code availability

The CUBS data are publicly available [@meiburger2021]. The code, configuration files with the source of every prior, and aggregate results will be made available upon publication [repository to be added].

# Declaration of generative AI and AI-assisted technologies in the manuscript preparation process

[To be completed by the author according to the journal's policy.]

# References

::: {#refs}
:::
