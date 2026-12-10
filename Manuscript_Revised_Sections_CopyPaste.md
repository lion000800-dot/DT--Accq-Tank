# Revised Manuscript Text Blocks (Copy-Paste Ready with LaTeX Equations)

**Target Manuscript:** `Manuscript_DAS (2).docx`  
**How to Use:** Open `Manuscript_DAS (2).docx` with **Track Changes** enabled, navigate to each section heading below, and replace or insert the corresponding revised text, LaTeX equations, tables, and figure callouts. Every numerical value matches `Digital Twin Acq4.py`, `surrogate_analysis_2_4.py`, `Author_Response_to_Reviewers_Revised.docx`, and `Supplementary_Material_DAS.docx`.

---

## Revised Title

**A Sensor-Connected, Steady-State Surrogate and Open-Source Online Digital Twin Interface for Real-Time Aquarium Water Quality Monitoring**

---

## Revised Abstract

This study presents an open-source, Python-based online Digital Twin (Digital Shadow) interface developed for real-time water quality monitoring and steady-state surrogate modeling in bench-scale aquaculture. The framework connects low-cost physical sensors (temperature, volumetric flow rate, and pH) to virtual surrogate models via an asynchronous serial data connector operating at 500 ms intervals. Offline Full-Order Models (FOMs) generated in ANSYS Fluent (42 steady-state cases across $24\text{--}30\ ^\circ\text{C}$ and $0\text{--}5\text{ L/min}$) and 84 steady-state laboratory dissolved oxygen (DO) measurements across two calibration probe locations are combined to reconstruct 3D hydrodynamics, thermal fields, and empirical DO distributions across an 87,573-node aquarium mesh. A direct Proper Orthogonal Decomposition with scaled multiquadric Radial Basis Function interpolation (PODI-RBF, $r_T = 8$, $r_U = 5$, $\epsilon = 2.50$ on $[0, 1]^2$) achieves volume-weighted global velocity errors below $0.35\%$ across the validated $2\text{--}5\text{ L/min}$ operating window and reconstructs full 3D fields in $6.11 \pm 1.43\text{ ms}$ ($69.73 \pm 7.04\text{ ms}$ including full-mesh DO evaluation). Coupled with a domain-clamped, shape-preserving 2D PCHIP DO surrogate bounded by the Benson–Krause freshwater equilibrium ceiling, independent physical validation under clean-water, steady-state conditions **without active biological loads** across four unseen 3D spatial locations ($N = 20$) yields $\text{MAE} = 0.1371\text{ mg/L}$ (95% CI $[0.083, 0.197]\text{ mg/L}$), $\text{RMSE} = 0.1889\text{ mg/L}$, and $2.99\%$ global relative error—reducing MAE by nearly twofold relative to non-CFD flow–temperature ($0.2619\text{ mg/L}$, $p = 0.022$) and temperature-only ($0.2739\text{ mg/L}$, $p = 0.011$) baselines. Because the DO estimator operates as an **open-loop steady-state proxy without continuous physical DO sensor feedback**, the framework is positioned as a reproducible, low-cost bench-scale decision-support and visualization prototype incorporating explicit out-of-domain clipping, stale-telemetry detection, and rule-based threshold alerting.

---

## Section 1 — Introduction (Revised Novelty & Scope Paragraph)

> *Replace the final two paragraphs of Section 1 (removing the unsupported \$130,000 licensing claim and unrelated references [32–34]):*

Commercial digital twin environments such as ANSYS Twin Builder facilitate physics-based reduced-order modeling, but their proprietary online runtime licensing and infrastructure complexity limit adoption in small-scale research and ornamental aquaculture settings. While individual numerical techniques—including Proper Orthogonal Decomposition (POD), Radial Basis Function (RBF) interpolation, and piecewise polynomial interpolation—are well-established individually, their lightweight, MIT-licensed integration into a single real-time Python desktop framework that bridges offline CFD physics, microcontroller telemetry, stale-data fault detection, and interactive 3D spatial probing remains underrepresented.

Accordingly, the primary contribution of this study is **open-source engineering integration** rather than novel standalone model-order reduction algorithms. Specifically, this work demonstrates: (1) a clear offline–online separation in which proprietary ANSYS Fluent is required solely for offline FOM snapshot generation, whereas the entire online surrogate, 3D visualization, and alerting platform runs in open-source Python; (2) a scaled PODI-RBF hydrodynamic/thermal surrogate coupled with a bounded, shape-preserving empirical DO proxy that adds statistically significant spatial predictive accuracy over non-CFD empirical models—particularly in low-velocity wall zones prone to localized oxygen depletion; (3) real-time microcontroller telemetry handling with strict validated-domain clamping, raw-telemetry threshold alerting, and stale-link/disconnection diagnostics; and (4) a reproducible bench-scale proof-of-concept archive containing full code, calibration data, independent validation measurements, and automated verification tests. Throughout this study, the deployed system is classified explicitly as an **open-loop Digital Twin (Digital Shadow)**, as it performs unidirectional physical-to-virtual state reconstruction and operator decision support without autonomous closed-loop pump or aerator actuation.

---

## Section 2.1 — System Architecture & Operational Boundaries (Insert in §2.1 and §2.1.4)

> *Insert at the end of Section 2.1.3 to delineate measured, inferred, and controlled quantities:*

To maintain strict transparency between physical telemetry and virtual estimation, the system architecture separates all quantities into three categories: (i) **measured physical telemetry** acquired directly from hardware sensors ($T_{\text{sensor}}$, $Q_{\text{sensor}}$, and $\text{pH}_{\text{sensor}}$); (ii) **inferred virtual fields** reconstructed open-loop by the surrogate models (3D temperature $T(\mathbf{x})$, 3D velocity $\mathbf{u}(\mathbf{x})$, and local dissolved oxygen proxy $\widehat{\text{DO}}(\mathbf{x})$); and (iii) **operator decision-support outputs** (visual alarms and status banners). No autonomous closed-loop actuator control is implemented in the current prototype.

> *Insert before Table 1 in Section 2.1.4:*

The threshold limits summarized in Table 1 ($Q \in [2, 5]\text{ L/min}$, $T \in [24, 30]\ ^\circ\text{C}$, $\text{pH} \in [7.0, 8.0]$, $\text{DO} \ge 5.0\text{ mg/L}$) serve as **illustrative, user-configurable benchmark limits** representative of warm-water freshwater species (such as Nile tilapia and common tropical ornamental fish) rather than universal biological bounds across all aquatic taxa.

---

## Section 2.2.2 — Continuity & Cross-Sectional Geometry (Replaces Bernoulli Explanation)

> *Replace the Bernoulli sentence in Section 2.2.2 with the following:*

As illustrated in Figure 5a, water enters through the inlet boundary at a uniform nominal velocity of $0.25\text{ m/s}$ and reaches a localized discharge speed of approximately $0.29\text{ m/s}$ at the outlet. For steady, incompressible flow of constant density $\rho$, global mass conservation between the inlet cross-sectional area $A_{\text{in}}$ and outlet cross-sectional area $A_{\text{out}}$ requires:

$$\dot{m} = \rho A_{\text{in}} \bar{V}_{\text{in}} = \rho A_{\text{out}} \bar{V}_{\text{out}} \implies \bar{V}_{\text{out}} = \bar{V}_{\text{in}} \frac{A_{\text{in}}}{A_{\text{out}}}$$

The elevated peak velocity at the outlet therefore arises from continuity across the reduced effective discharge cross-section and local velocity-profile non-uniformity (vena-contracta acceleration at the exit orifice), rather than potential-to-kinetic Bernoulli head conversion. All simulations converged to scaled continuity and momentum residuals below $10^{-4}$ and energy residuals below $10^{-6}$, with net inlet–outlet mass imbalance below $0.1\%$. Mesh independence across six polyhedral grids (maximum cell size $0.4\text{--}1.5\text{ cm}$) verified discretization stability at 21,590 polyhedral cells (87,573 nodes), noting that mesh convergence establishes numerical consistency of the FOM rather than direct experimental validation of the internal 3D velocity field.

---

## Section 2.3 — Empirical DO Characterization (Clarification on 84 Cases & BLE-9100 Probe)

> *Replace the reference sensor description paragraph in Section 2.3 with:*

Reference measurements were acquired using a YIERYI BLE-9100 dissolved oxygen and temperature detector (polarographic membrane/electrode DO probe, measurement range $0\text{--}30\text{ mg/L}$, resolution $0.1\text{ mg/L}$, manufacturer-specified accuracy $\pm 1.5\%$ full scale, corresponding to approximately $\pm 0.45\text{ mg/L}$), a YIERYI 9901 pH meter, and an IMARI CF2 ultrasonic flow meter. All reference instruments were calibrated prior to testing according to manufacturer procedures. Steady-state measurements were recorded in triplicate after thermal and hydrodynamic equilibration across **84 experimental conditions**, specifically **42 flow–temperature combinations** ($Q \in \{0, 1, 2, 3, 4, 5\}\text{ L/min} \times T \in \{24, 25, 26, 27, 28, 29, 30\}\ ^\circ\text{C}$) measured at **two spatial calibration locations**: a low-velocity wall/recirculation site (`Point 1`, $(0.205, 0.149, -0.032)\text{ m}$, $V \in [0, 0.01593]\text{ m/s}$) and a high-velocity flow-path site (`Point 2`, $(0.016, 0.028, -0.005)\text{ m}$, $V \in [0.04315, 0.21883]\text{ m/s}$). Replicate repeatability across triplicates remained tight (typical $\text{SD} = 0.01\text{--}0.06\text{ mg/L}$, maximum $\text{SD} = 0.11\text{ mg/L}$). Because the BLE-9100 full-scale accuracy specification ($\pm 0.45\text{ mg/L}$) exceeds the surrogate's mean absolute residual ($0.137\text{ mg/L}$), validation agreement is interpreted conservatively as consistency with the reference detector within its precision envelope rather than absolute traceable accuracy below $0.45\text{ mg/L}$.

---

## Section 2.4.1 — Surrogate Formulations, POD Spectrum, RBF Scaling, Bounded DO Grid & Corrected Algorithm 2

> *Insert the following equations, text, Table, and Figure R1 in Section 2.4.1:*

### Direct POD Singular-Value Spectrum and Mode Truncation
Let $\mathbf{S}_T \in \mathbb{R}^{N \times M}$ and $\mathbf{S}_U = [\mathbf{S}_u^\top, \mathbf{S}_v^\top, \mathbf{S}_w^\top]^\top \in \mathbb{R}^{3N \times M}$ denote the compiled temperature and 3-component velocity snapshot matrices ($N = 87{,}573$ nodes, $M = 42$ snapshots). Economy Singular Value Decomposition (SVD) yields:

$$\mathbf{S}_q = \mathbf{U}_q \mathbf{\Sigma}_q \mathbf{V}_q^\top, \qquad q \in \{T, U\}$$

with cumulative retained energy fraction and truncation energy deficit for $r$ modes defined as:

$$E_r^{(q)} = \frac{\sum_{i=1}^{r} \left(\sigma_i^{(q)}\right)^2}{\sum_{i=1}^{M} \left(\sigma_i^{(q)}\right)^2}, \qquad 1 - E_r^{(q)} = \frac{\sum_{i=r+1}^{M} \left(\sigma_i^{(q)}\right)^2}{\sum_{i=1}^{M} \left(\sigma_i^{(q)}\right)^2}$$

As shown in Figure R1 (and tabulated in Supplementary Table S5), the singular-value spectra decay rapidly for both fields. For temperature, retaining **$r_T = 8$** modes captures $E_8^{(T)} > 99.9999\%$ of total snapshot energy (energy deficit $6.28 \times 10^{-8}\%$). For velocity, because constant water properties decouple momentum from temperature across $24\text{--}30\ ^\circ\text{C}$ and $Q = 0$ is quiescent, $\mathbf{S}_U$ exhibits **exact numerical rank $r_U = 5$** ($\sigma_5^{(U)} = 0.1643$, $\sigma_6^{(U)} = 6.57 \times 10^{-13}$, $E_5^{(U)} = 100.000\%$). Setting $r_U = 5$ avoids interpolating three machine-zero velocity modes while preserving full hydrodynamic fidelity.

![Figure R1: POD Singular-Value Spectra and Retained Energy](results_2_4/fig1_svd_spectrum_energy.png)
*Figure R1. Direct POD singular-value spectra and energy deficits $(1 - E_r)$ across the 42 CFD training snapshots for (a, c) temperature ($r_T = 8$) and (b, d) velocity ($r_U = 5$ exact numerical rank).*

### Parameter Scaling and Multiquadric RBF Hyperparameter Selection
Prior to RBF fitting and online evaluation, operating parameters are min–max normalized across the offline training domain ($T \in [24, 30]\ ^\circ\text{C}$, $Q \in [0, 5]\text{ L/min}$) onto the isotropic unit square $[0, 1]^2$:

$$\hat{T} = \frac{T - 24.0}{30.0 - 24.0}, \qquad \hat{Q} = \frac{Q - 0.0}{5.0 - 0.0}$$

Each modal coefficient $a_k(\hat{\boldsymbol{\mu}})$ is interpolated by a multiquadric RBF network:

$$a_k(\hat{\boldsymbol{\mu}}) = \sum_{m=1}^{M} w_{k,m}\, \phi\!\left(\|\hat{\boldsymbol{\mu}} - \hat{\boldsymbol{\mu}}_m\|_2\right), \qquad \phi(r) = \sqrt{1 + (\epsilon r)^2} \equiv \sqrt{\left(\frac{r}{\varepsilon_{\text{scipy}}}\right)^2 + 1}$$

where $\epsilon = 1 / \varepsilon_{\text{scipy}}$ links the textbook shape parameter $\epsilon$ to SciPy's `Rbf` parameter $\varepsilon_{\text{scipy}}$. Sweeping $\varepsilon_{\text{scipy}} \in [0.05, 1.50]$ via interior Leave-One-Out Cross-Validation (LOOCV, $n = 20$ interior snapshots) under the conditioning constraint $\kappa(\mathbf{A}) < 10^7$ (Supplementary Figure S1 and Table S1) selected **$\varepsilon_{\text{scipy}} = 0.40$** (**$\epsilon = 2.50$**, $\kappa(\mathbf{A}) = 5.38 \times 10^5$), reducing interior LOOCV temperature RMSE from $0.0648$ to $0.0354\ ^\circ\text{C}$ and interior velocity relative $L_2$ error from $0.9855\%$ to $0.1175\%$.

### Static DO Closure Scope, Interpolation Grid, and Bounded PCHIP Formulation
Physically, dissolved oxygen concentration $C(\mathbf{x})$ obeys the steady advection–diffusion–reaction equation $\mathbf{u} \cdot \nabla C = \nabla \cdot (D_{\text{eff}} \nabla C) + S_{\text{aer}} - R_{\text{bio}}$. Because equal local speed and temperature do not uniquely determine $C$ when boundary aeration supply, transport history, or biological consumption vary, the empirical mapping $\widehat{\text{DO}} = f(T, \|\mathbf{u}\|_2)$ is formulated explicitly as a **quasi-steady, clean-water ($R_{\text{bio}} = 0$), fixed-geometry closure** valid only within the calibrated operating envelope rather than a universal physical law.

The empirical calibration matrix (`DOexp.csv`) forms a $7 \times 11$ Cartesian grid over $T \in \{24, \dots, 30\}\ ^\circ\text{C}$ and 11 non-uniform speeds formed by concatenating `Point 1` ($0\text{--}0.01593\text{ m/s}$) and `Point 2` ($0.04315\text{--}0.21883\text{ m/s}$). Diagnostic auditing (Supplementary Section S2, Figure S2) revealed two important behaviors: (i) a small non-monotonic seam drop ($-0.01$ to $-0.16\text{ mg/L}$) between `(Point 1, Q = 5)` and `(Point 2, Q = 1)` caused by global flow-supply differences, and (ii) severe polynomial blow-up (down to $-96.30\text{ mg/L}$) when unbounded cubic splines are extrapolated above $V_{\max,\text{cal}} = 0.21883\text{ m/s}$ in the high-speed inlet jet ($3.83\%$ of mesh nodes at $Q = 5\text{ L/min}$). To guarantee physical boundedness across the entire 3D mesh, the revised deployment employs a vectorized, **domain-clamped shape-preserving 2D tensor-product PCHIP interpolator** (`M1`) bounded by the Benson–Krause (1984) freshwater saturation ceiling $\text{DO}_{\text{sat}}(T)$:

$$T_c(\mathbf{x}) = \text{clip}\!\left(T(\mathbf{x}),\, 24.0,\, 30.0\right), \qquad V_c(\mathbf{x}) = \text{clip}\!\left(\|\mathbf{u}(\mathbf{x})\|_2,\, 0.0,\, 0.21883\right)$$

$$\widehat{\text{DO}}(\mathbf{x}) = \text{clip}\!\left(\mathcal{I}_{\text{PCHIP}}\!\left(T_c(\mathbf{x}), V_c(\mathbf{x})\right),\, 0.0,\, \text{DO}_{\text{sat}}\!\left(T_c(\mathbf{x})\right)\right)$$

$$\ln \text{DO}_{\text{sat}}(T_K) = -139.34411 + \frac{1.575701 \times 10^5}{T_K} - \frac{6.642308 \times 10^7}{T_K^2} + \frac{1.243800 \times 10^{10}}{T_K^3} - \frac{8.621949 \times 10^{11}}{T_K^4}$$

with $T_K = T_c + 273.15\text{ K}$. An alternative supply-aware formulation $\widehat{\text{DO}} = f(T, Q, V)$ (`M2`) is also evaluated alongside `M1` in Section 3.4.

### Corrected Table 4 — Algorithm 2 (Online Phase: Coupled Real-Time Prediction)

| Step | Operation | Mathematical / Algorithmic Specification |
| :--- | :--- | :--- |
| **Input** | Live Telemetry & Probe | Raw sensor packet $(T_{\text{sensor}}, Q_{\text{sensor}}, \text{pH}_{\text{sensor}})$ at 500 ms interval; probe coordinate $\mathbf{x}_p = (x_p, y_p, z_p)$. |
| **Step 1** | Telemetry Health & Domain Clipping | Update arrival timestamp; raise `STALE TELEMETRY` if $\Delta t > 2.5\text{ s}$ or `SENSOR DISCONNECTED` on serial fault. Retain **raw** $(T_{\text{sensor}}, Q_{\text{sensor}}, \text{pH}_{\text{sensor}})$ for Algorithm 3 alarms. Compute out-of-domain flag $\mathbb{I}_{\text{OOD}} = \mathbb{I}[(T_{\text{sensor}} \notin [24, 30]) \lor (Q_{\text{sensor}} \notin [2, 5])]$ and operational clipped inputs: $\tilde{T} = \text{clip}(T_{\text{sensor}}, 24.0, 30.0)$, $\tilde{Q} = \text{clip}(Q_{\text{sensor}}, 2.0, 5.0)$. |
| **Step 2** | Parameter Scaling & POD-RBF Reconstruction | Normalize $\hat{T} = (\tilde{T} - 24)/6$, $\hat{Q} = \tilde{Q}/5$. Evaluate RBF modal vectors $\mathbf{a}_T \in \mathbb{R}^8$, $\mathbf{a}_U \in \mathbb{R}^5$ ($\varepsilon_{\text{scipy}} = 0.40$, $\epsilon = 2.50$). Reconstruct $\mathbf{T}^* = \mathbf{\Phi}_T \mathbf{a}_T$, $\mathbf{U}^* = \mathbf{\Phi}_U \mathbf{a}_U$, and $V_i^* = \|\mathbf{u}_i^*\|_2$ for $i = 1, \dots, N$. |
| **Step 3** | Bounded Vectorized DO Evaluation | Evaluate $\widehat{\text{DO}}_i = \text{clip}(\mathcal{I}_{\text{PCHIP}}(T_{c,i}, V_{c,i}), 0, \text{DO}_{\text{sat}}(T_{c,i}))$ across all $N$ nodes (0 negative jet nodes). |
| **Step 4** | Probe Query, Uncertainty Tagging & Alerts | Query `KDTree` for nearest node $i_p$ to $\mathbf{x}_p$. Mark `Est. DO` as uncertain (`*`) and display warning/error banner if $\mathbb{I}_{\text{OOD}} = 1$, telemetry is stale, or serial link fails. Execute Algorithm 3 threshold checks on raw telemetry and render via PyVista. |

---

## Section 3.1 — Operational Interface Reliability (Insert in §3.1)

> *Add the following paragraph to Section 3.1:*

To verify operational robustness beyond static dashboard rendering, the Python interface (`Digital Twin Acq4.py`) implements explicit telemetry-health safeguards verified by an automated headless test suite (`test_digital_twin.py`, 4/4 tests passing): (1) **visual separation of measured vs. inferred quantities**, labeling physical sensor readouts as `Temp [°C] (Meas.)`, `Flow Rate [L/min] (Meas.)`, and `pH (Meas.)` while displaying the open-loop surrogate readout as `Est. DO [mg/L]` in a distinct teal panel; (2) **out-of-domain flagging**, where inputs outside $[24, 30]\ ^\circ\text{C} \times [2, 5]\text{ L/min}$ retain raw values for Algorithm 3 alarms while clamping surrogate inputs to the validated boundary, appending `*` to the DO display, and raising an amber warning banner; and (3) **stale-data and serial-disconnection detection**, where packet gaps exceeding $2.5\text{ s}$ or USB serial exceptions (`SerialException`) trigger a red fault banner and mark DO predictions uncertain. It is emphasized that the 500 ms dashboard refresh sequentially evaluates quasi-steady surrogate states and does not represent transient fluid or aeration tracking.

---

## Section 3.3 — Hydrodynamic and Thermal CFD ROM Performance (Revised Quantitative Analysis)

> *Replace Section 3.3.2 with the following:*

Agreement between the PODI-RBF surrogate and ANSYS Fluent verifies mathematical surrogate fidelity relative to the parent FOM rather than independent physical validation of internal tank velocities. To assess accuracy rigorously across boundaries, corners, and unstructured polyhedral cell densities, both unweighted and local volume-weighted field errors ($w_i \propto d_{6,i}^3 / \sum_j d_{6,j}^3$) were evaluated across all four Table 6 test cases:

$$\text{MAE}_w = \sum_{i=1}^{N} w_i |\hat{y}_i - y_i|, \qquad \text{RMSE}_w = \sqrt{\sum_{i=1}^{N} w_i (\hat{y}_i - y_i)^2}, \qquad \varepsilon_{L_2,w} = \frac{\text{RMSE}_w}{\sqrt{\sum_{i=1}^{N} w_i y_i^2}} \times 100\%$$

With $[0, 1]^2$ parameter scaling, exact velocity rank $r_U = 5$, and calibrated $\epsilon = 2.50$ ($\varepsilon_{\text{scipy}} = 0.40$), **the low-flow transitional case `Test 1` ($0.500\text{ L/min}$, outside the $2\text{--}5\text{ L/min}$ operating window) improved threefold**, reducing unweighted global relative velocity error from $11.51\%$ (original unscaled model) to **$3.85\%$** (volume-weighted $7.00\%$, absolute volume-weighted $\text{MAE}_w = 1.65 \times 10^{-4}\text{ m/s}$). Across all three in-range cases (`Test 2`–`Test 4`), full-domain and boundary/corner volume-weighted velocity errors remain strictly below $0.45\%$ (complete 24-row zone breakdown in Supplementary Table S4):

| Test Case (Table 6) | Full-Domain $T$ $\text{MAE}_w$ ($^\circ\text{C}$) | Full-Domain $T$ $\text{RMSE}_w$ ($^\circ\text{C}$) | Full-Domain $|\mathbf{u}|$ $\text{MAE}_w$ (m/s) | Unweighted $|\mathbf{u}|$ Rel. $L_2$ (%) | Vol-Weighted $|\mathbf{u}|$ Rel. $L_2$ (%) | Corner ($\le 2.5\text{ cm}$) $|\mathbf{u}|$ Rel. $L_2$ (%) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Test 1** ($24.4\ ^\circ\text{C}, 0.500\text{ L/min}$) | 0.0590 | 0.0647 | 0.000165 | **3.85%** | 7.00% | 6.56% |
| **Test 2** ($25.7\ ^\circ\text{C}, 2.600\text{ L/min}$) | 0.0046 | 0.0048 | 0.000031 | **0.32%** | **0.35%** | 0.26% |
| **Test 3** ($26.4\ ^\circ\text{C}, 3.583\text{ L/min}$) | 0.0314 | 0.0346 | 0.000034 | **0.14%** | **0.20%** | 0.18% |
| **Test 4** ($28.8\ ^\circ\text{C}, 4.379\text{ L/min}$) | 0.0246 | 0.0323 | 0.000047 | **0.14%** | **0.25%** | 0.24% |

Furthermore, benchmarking POD-RBF against simpler interpolation and regression baselines (Supplementary Figure S3 and Table S3) demonstrates that POD-RBF requires only **$15.4\text{ MB}$** online RAM (**$7.3\times$ memory compression** vs. $112.2\text{ MB}$ for direct full-mesh bilinear interpolation), runs **$2.9\times$ faster** ($4.3\text{ ms}$ vs. $12.3\text{ ms}$), achieves the lowest operating-window velocity error ($0.202\%$ vs. $0.275\%$ bilinear and $0.637\%$ quadratic regression), and—unlike regular-grid splines—generalizes directly to scattered parameter sampling.

---

## Section 3.4 — Independent DO Validation, Baselines, Spatial Transfer & Error Propagation

> *Replace Section 3.4 and replace existing Figure 22 with **Figure R4** (and add **Figure R5**):*

Independent steady-state clean-water validation was performed across **$N = 20$ measurements** spanning **four unseen 3D spatial locations** (`Loc 1`–`Loc 4`, situated $6.6\text{--}25.6\text{ cm}$ from the two calibration probe sites) under varying inlet flow rates ($2.24\text{--}4.99\text{ L/min}$) and temperatures ($24.3\text{--}29.5\ ^\circ\text{C}$). Table 7 reports the full coordinate-resolved predictions, signed residuals, and propagated 95% uncertainty intervals.

To establish whether 3D CFD local velocity adds predictive value beyond simpler empirical models, the revised bounded PCHIP surrogate (`M1`) was compared against the original cubic surrogate (`M0`), a supply-aware $f(T, Q, V)$ formulation (`M2`), a direct flow–temperature no-CFD baseline $f(T, Q)$ (`M3`), a temperature-only baseline $f(T)$ (`M4`), and the Benson–Krause freshwater saturation curve $\text{DO}_{\text{sat}}(T)$ (`M5`):

| Model | MAE (mg/L) [95% CI] | RMSE (mg/L) | Bias (mg/L) | 95% LoA (mg/L) | Rel. $L_2$ (%) | Within $\pm 0.45$ mg/L | Paired $t$ / Wilcoxon $p$ vs. `M1` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`M1` Bounded PCHIP $f(T, V)$ (CFD)** | **0.1371** [0.083, 0.197] | **0.1889** | −0.119 | [−0.41, +0.18] | **2.99%** | **100%** | *(reference)* |
| `M0` Original Cubic $f(T, V)$ (CFD) | 0.1414 [0.085, 0.207] | 0.1985 | −0.125 | [−0.43, +0.18] | 3.14% | 95% | $p = 0.660$ / $0.927$ *(jet failure)* |
| `M2` Supply-Aware $f(T, Q, V)$ (CFD) | 0.1628 [0.114, 0.214] | 0.1999 | −0.112 | [−0.45, +0.22] | 3.17% | 100% | $p = 0.314$ / $0.312$ |
| `M3` Flow–Temp $f(T, Q)$ (no CFD) | 0.2619 [0.186, 0.344] | 0.3181 | +0.084 | [−0.53, +0.70] | 5.04% | 85% | **$p = 0.0224$ / $0.0266$** |
| `M4` Temp-Only $f(T)$ (no CFD) | 0.2739 [0.182, 0.374] | 0.3529 | −0.054 | [−0.75, +0.65] | 5.59% | 80% | **$p = 0.0113$ / $0.0192$** |
| `M5` Equilibrium $\text{DO}_{\text{sat}}(T)$ | 1.6810 [1.520, 1.847] | 1.7208 | +1.681 | [+0.94, +2.42] | 27.26% | 0% | $p < 10^{-5}$ |

Coupling CFD-predicted local velocity yields a **statistically significant ~2× reduction in MAE** relative to both no-CFD baselines (`M1` vs. `M3`: $p = 0.022$; `M1` vs. `M4`: $p = 0.011$) and places **100% of all 20 validation points** within the BLE-9100 $\pm 0.45\text{ mg/L}$ accuracy band (maximum absolute error $0.4365\text{ mg/L}$). Spatial transfer across the four unseen locations (Figure R4c) reveals why CFD adds value: in the low-velocity side-wall zone **`Loc 4`** ($\bar{V} = 0.0087\text{ m/s}$, measured DO $5.69\text{--}6.19\text{ mg/L}$), no-CFD $f(T, Q)$ overpredicts DO by $0.443\text{ mg/L}$, whereas CFD-coupled `M1` reduces MAE **6× to $0.075\text{ mg/L}$**. Conversely, at the upstream inlet-adjacent centerline **`Loc 2`** ($\bar{V} = 0.0975\text{ m/s}$), `M1` exhibits a systematic negative bias of $-0.257\text{ mg/L}$ (reduced to $-0.155\text{ mg/L}$ by supply-aware `M2`), quantitatively bounding the transport-history/inlet-proximity discrepancy of the local-speed closure. All 20 clean-water measurements span **$[5.69, 6.96]\text{ mg/L}$** ($+0.69\text{ mg/L}$ above the $5.0\text{ mg/L}$ alarm threshold), yielding **0 false alarms**; true-hypoxia sensitivity below $5.0\text{ mg/L}$ requires future depletion/recovery experiments.

![Figure R4: Independent Experimental DO Validation Across Four Tank Locations](results_2_4/fig4_external_do_validation.png)
*Figure 22 (Revised / Figure R4). Independent experimental DO validation ($N = 20$, four unseen locations): (a) overall MAE (95% bootstrap CI) and RMSE vs. non-CFD baselines and BLE-9100 specification ($\pm 0.45\text{ mg/L}$), (b) parity plot with 95% propagated uncertainty bars, (c) per-location spatial transfer MAE, and (d) signed residuals vs. local flow speed.*

### Pipeline Error Propagation Analysis
To quantify how physical sensor tolerances and ROM reconstruction errors accumulate through the coupled pipeline, a Monte Carlo propagation analysis ($N_{\text{MC}} = 2{,}000$ draws per point) was executed using ISO GUM Type B rectangular distributions for the sensor datasheets ($\delta T_s \sim \mathcal{U}[-0.5, +0.5]\ ^\circ\text{C}$, $\delta Q_s \sim \mathcal{U}[-0.02 Q, +0.02 Q]$) and Gaussian distributions for operating-window POD-RBF errors ($\delta T_r \sim \mathcal{N}(0, 0.035^2)$, $\delta V_r \sim \mathcal{N}(0, (0.002 V)^2)$):

$$\sigma_{\text{DO}, i} = \text{SD}\!\left(\widehat{\text{DO}}\!\left(T_{\text{loc}, i} + \frac{\partial T}{\partial T_{\text{in}}}\delta T_s + \delta T_r,\; V_{\text{loc}, i} + \frac{\partial V}{\partial Q_{\text{in}}}\delta Q_s + \delta V_r\right)\right)$$

As shown in Figure R5, POD-RBF reconstruction contributes only $0.004\text{ mg/L}$ ($1\sigma$), sensor datasheet tolerances contribute $0.031\text{ mg/L}$, and combined input+ROM propagation yields **$0.032\text{ mg/L}$** (maximum $0.049\text{ mg/L}$ at `Loc 4`). Thus, empirical spatial DO-mapping discrepancy ($\text{RMSE} = 0.189\text{ mg/L}$) dominates over upstream sensor and ROM propagation by more than fivefold while remaining well below the $\pm 0.45\text{ mg/L}$ BLE-9100 accuracy specification.

![Figure R5: Uncertainty Propagation Through the Digital Twin Pipeline](results_2_4/fig5_uncertainty_propagation.png)
*Figure 23 (New / Figure R5). Pipeline uncertainty propagation ($N_{\text{MC}} = 2{,}000$/point): (a) contribution of POD-RBF error, sensor tolerances ($\pm 0.5\ ^\circ\text{C}$, $\pm 2\%\ Q$), combined Monte Carlo $1\sigma$, measured DO RMSE, and BLE-9100 accuracy; (b) propagated uncertainty vs. measured MAE across `Loc 1`–`Loc 4`.*

---

## Section 3.5 — Computational Performance & Separated Timing Distributions

> *Replace Section 3.5 (and remove "sub-millisecond" full-field claims in §2.4.2):*

To separate offline generation, initialization, and online inference costs transparently, repeated wall-clock benchmarks ($n = 30$ repeats) were conducted on a standard desktop workstation (Intel Core i5-13400F, 32 GB RAM):

| Pipeline Stage | Phase | Mean ± SD | Median | 95th Percentile | Max |
| :--- | :---: | :---: | :---: | :---: | :---: |
| 42 ANSYS Fluent FOM simulations | Offline | ~10 min total | — | — | — |
| Snapshot CSV loading (42 × 87,573 nodes) | Startup | 8.62 s | — | — | — |
| KDTree + 5 STL boundary mappings | Startup | 0.19 s | — | — | — |
| POD-RBF 3D field reconstruction (87,573 nodes) | Online | **6.11 ± 1.43 ms** | 5.69 ms | 9.35 ms | 10.37 ms |
| Single virtual probe DO + KDTree query | Online | **0.60 ± 0.27 ms** | 0.50 ms | 1.14 ms | 1.44 ms |
| Full-mesh 3D DO evaluation (`M1`, 87,573 nodes) | Online | **63.62 ± 6.17 ms** | 63.68 ms | 75.27 ms | 76.73 ms |
| End-to-end full-field compute (ROM + 3D DO) | Online | **69.73 ± 7.04 ms** | 69.36 ms | 82.39 ms | 84.23 ms |
| Arduino serial telemetry sampling interval | Online | **500.0 ms** (2 Hz) | — | — | — |

Sub-millisecond latency applies exclusively to single-point virtual probe queries ($0.60\text{ ms}$), whereas full-mesh 3D POD-RBF reconstruction requires $6.11\text{ ms}$ and end-to-end full-field compute (including 87,573-node DO evaluation) averages $69.73\text{ ms}$ (p95 $82.39\text{ ms}$)—comfortably within the $500\text{ ms}$ telemetry cadence. Importantly, computational latency reflects numerical refresh speed rather than physical thermal or oxygen equilibration time inside the tank.

---

## Section 3.6 — Limitations and Future Research Directions

> *Replace Section 3.6 with this balanced, honest Limitations section:*

Several physical and methodological limitations bound the present bench-scale demonstration and guide future extensions:

1. **Absence of biological oxygen demand (clean-water baseline):** All calibration and validation experiments used clean tap water without fish, feed, or microbial biofilms ($R_{\text{bio}} = 0$). In live-stocked aquaculture systems, biological respiration and organic waste decay introduce spatially distributed oxygen sinks that lower true DO relative to clean-water predictions. Deploying this framework in stocked tanks requires coupling a bioenergetic respiration sink model and/or closed-loop physical DO sensor assimilation.
2. **Steady-state open-loop Digital Shadow scope:** The PODI-RBF and static PCHIP DO surrogates assume quasi-steady hydrodynamic and aeration equilibrium and operate open-loop without autonomous pump/aerator actuation. Sudden flow step-changes, pump failure, or transient reaeration events temporarily decouple the static mapping until equilibrium is restored; unsteady snapshot ROMs and step-change transient experiments are planned for the next research phase.
3. **Static local-speed DO closure and calibration coverage:** Training the empirical DO lookup at two probe sites bounds the bulk hydrodynamic extremes, and independent transfer across four unseen sites (`Loc 1`–`Loc 4`) confirmed strong accuracy ($\text{MAE} = 0.137\text{ mg/L}$). Nonetheless, the small `DOexp.csv` seam drop ($-0.01$ to $-0.16\text{ mg/L}$) and upstream inlet-adjacent bias at `Loc 2` ($-0.257\text{ mg/L}$) confirm that local speed and temperature alone do not capture full transport history. Expanding calibration to denser multi-probe arrays across stagnant corners will further reduce spatial bias.
4. **Indirect physical flow validation and turbulence modeling:** Agreement between POD-RBF and ANSYS Fluent establishes surrogate-to-FOM fidelity rather than direct experimental velocity-field validation (e.g., PIV/LDV), and standard $k\text{--}\varepsilon$ limitations in low-Reynolds recirculation zones remain unquantified against direct velocimetry. Future work will incorporate optical velocimetry and turbulence-model sensitivity ($k\text{--}\omega$ SST / realizable $k\text{--}\varepsilon$).
5. **Hypoxia-threshold testing below $5.0\text{ mg/L}$:** Clean-water validation concentrations spanned $5.69\text{--}6.96\text{ mg/L}$ (zero false alarms). Controlled deoxygenation/recovery trials crossing below $5.0\text{ mg/L}$ are needed to quantify true missed-alarm rates under hypoxic disturbances.
6. **Out-of-domain extrapolation:** Strict Algorithm 2 clamping ($[24, 30]\ ^\circ\text{C}$, $[2, 5]\text{ L/min}$) prevents numerical blow-up during out-of-range anomalies, but clamped boundary predictions are flagged as uncertain; physics-informed learning cannot automatically recover unmeasured biological demand or guarantee valid extrapolation outside calibrated regimes.

---

## Section 4 — Conclusions

> *Replace Section 4 with:*

This study demonstrated a sensor-connected, steady-state surrogate and open-source online Digital Twin (Digital Shadow) desktop interface for bench-scale aquarium water quality monitoring. While offline Full-Order Model (FOM) snapshots were generated using proprietary ANSYS Fluent, the complete online reduced-order surrogate, 3D PyVista visualization, virtual probe querying, and rule-based alerting software operates in MIT-licensed Python. Using direct POD ($r_T = 8$, $r_U = 5$) with $[0, 1]^2$ parameter scaling and LOOCV-calibrated multiquadric RBF interpolation ($\epsilon = 2.50$), full-field 3D hydrodynamic and thermal reconstruction achieved volume-weighted velocity errors of $0.20\text{--}0.35\%$ across the validated $2\text{--}5\text{ L/min}$ operating envelope in $6.11 \pm 1.43\text{ ms}$ ($69.73 \pm 7.04\text{ ms}$ end-to-end including 87,573-node bounded PCHIP DO evaluation). Independent clean-water physical validation across four unseen tank locations ($N = 20$) yielded $\text{MAE} = 0.1371\text{ mg/L}$ ($\text{RMSE} = 0.1889\text{ mg/L}$, 100% within the BLE-9100 $\pm 0.45\text{ mg/L}$ specification), significantly outperforming non-CFD flow–temperature ($0.2619\text{ mg/L}$, $p = 0.022$) and temperature-only ($0.2739\text{ mg/L}$, $p = 0.011$) baselines, particularly in low-velocity wall zones. Explicit operational safeguards—validated-domain clipping, raw-telemetry alerting, stale-data watchdogs, and an automated unit test suite—establish a reproducible bench-scale proof of concept. Future work will incorporate biological respiration kinetics, transient step-change dynamics, direct optical velocimetry, and hypoxia depletion trials to extend the framework toward live-stocked aquaculture systems.

---

## Declarations & Data/Code Availability Statement (Required by Editor & Reviewer #3 #12)

### Declarations
1. **Ethical approval:** Not applicable. This study was conducted using clean tap water in a laboratory acrylic tank and did not involve human participants or live animal subjects.
2. **Consent to participate:** Not applicable.
3. **Consent to publish:** Not applicable.

### Data and Code Availability Statement
The open-source online Python application (`Digital Twin Acq4.py`), reproducible Section 2.4/3.3/3.4/3.5 analysis suite (`surrogate_analysis_2_4.py`), automated headless test suite (`test_digital_twin.py`), empirical DO calibration grid (`DOexp.csv`), and 20-point independent experimental validation dataset (`Do_Validation_DataSet.csv`) are publicly archived under the MIT License at https://github.com/lion000800-dot/DT--Accq-Tank. Offline CFD FOM snapshot generation requires a commercial license for ANSYS Fluent.
