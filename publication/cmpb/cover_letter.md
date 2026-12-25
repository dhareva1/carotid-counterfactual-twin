David Hareva\
Department of Informatics, Universitas Pelita Harapan\
Tangerang, Indonesia\
[email]

[date]

The Editor-in-Chief\
*Computer Methods and Programs in Biomedicine*

Dear Editor,

I am pleased to submit the manuscript "A counterfactual digital twin of the carotid artery from routine clinical data: structural causal model, verified reduced-order haemodynamics and uncertainty quantification" for consideration as a Research Article in *Computer Methods and Programs in Biomedicine*.

Carotid digital twins are usually built from three-dimensional imaging, one patient at a time, and models that use routine risk factors predict risk scores rather than flow. The questions that patients and clinicians ask about risk factors are counterfactual: what would this patient's carotid pressure, flow and wall shear stress be if their hypertension were treated or they stopped smoking? The manuscript presents a computational pipeline that answers such questions from routine clinical data. It makes three contributions.

1. **From prediction to counterfactual causal inference.** A structural causal model maps routine risk factors to the inputs of a haemodynamic model. Individual counterfactuals follow Pearl's abduction, action and prediction, so that each patient keeps the latent factors inferred from their own carotid intima-media thickness. An ablation shows that omitting abduction changes the effects of blood pressure and smoking significantly.

2. **A verified CFD-to-1D surrogate.** A pulsatile one-dimensional model of the carotid bifurcation, with cerebral autoregulation and a collateral pathway, matches a published benchmark to 0.02%. Its stenosis element is trained on 230 axisymmetric k-ω SST simulations with grid convergence indices below 0.6%, and the turbulence model lies within 1.3% to 5.4% of large-eddy simulation. The surrogate predicts every held-out geometry within 1 mmHg plus 5% of the loss, whereas the classical Young–Tsai coefficients overpredict the loss by a median of 138%.

3. **Full transparency about uncertainty.** Imputation, latent-factor and model-assumption uncertainty are propagated to every effect by Monte Carlo simulation with common random numbers (694 patients × 250 draws), and total-order Sobol indices identify which assumption drives each effect. The analysis separates robust results (removing hypertension lowers mean arterial pressure by a median of 5.9 mmHg) from effects that depend on unmeasured assumptions, such as cerebral autoregulation, and the effects of body mass index and diabetes. Credibility is assessed following ASME V&V 40, with validation at the component and population level against published physiological benchmarks.

The work fits the journal's scope in computational methods for biomedicine. It combines causal inference, numerical haemodynamics, surrogate modelling and uncertainty quantification in one reproducible pipeline, which runs at about 0.3 core-seconds per simulation. The limitations are stated openly: validation is indirect, and lesion progression is not yet coupled to risk factors.

The manuscript is original, has not been published previously, and is not under consideration elsewhere. The study used only a public, de-identified data set (the Carotid Ultrasound Boundary Study) and published data, so no ethical approval was required. I am the sole author and declare no competing interests. The code and configuration files will be made available upon publication.

Thank you for considering this submission.

Yours sincerely,

David Hareva
