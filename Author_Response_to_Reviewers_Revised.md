# Point-by-Point Author Response to Reviewers

**Manuscript Title (Revised):** *A Sensor-Connected, Steady-State Surrogate and Open-Source Online Digital Twin Interface for Real-Time Aquarium Water Quality Monitoring*  
**Authors:** Lion Singto Ruehle, Soe Pyae Aung, Phakkawat Angsrisuraporn, Jatuporn Thongsri\*  
**Affiliation:** Computer Simulation in Engineering Research Group, Department of Manufacturing System Technology, School of Integrated Innovative Technology (SIITec), King Mongkut's Institute of Technology Ladkrabang, Bangkok 10520, Thailand  
**Repository (MIT Licensed):** https://github.com/lion000800-dot/DT--Accq-Tank  

---

> **Summary of Code, Mathematical, and Analytical Additions:**  
> To rigorously address all methodological, numerical, and software concerns across Reviewers #1–#3, we updated the core desktop application (`Digital Twin Acq4.py`), created a standalone reproducible diagnostic & validation suite (`surrogate_analysis_2_4.py`), added an automated headless unit test suite (`test_digital_twin.py`), added an MIT `LICENSE`, updated `README.md`, and archived the 20-point experimental dataset (`Do_Validation_DataSet.csv`). All quantitative results, LaTeX equations, code excerpts, tables, and Figures R1–R6 below are generated directly from these scripts (`python surrogate_analysis_2_4.py` and `python test_digital_twin.py`).

---

## Response to Editor Comments

### Editor Comment — Declarations Section
> *Authors are requested to include a separate section in the manuscript titled "Declarations." In this section, please clearly state the following items as individual subheadings: 1) Ethical approval, 2) Consent to participate, 3) Consent to publish.*

**Response:**  
Thank you for this instruction. A dedicated **Declarations** section has been added immediately preceding the References with all three individual subheadings:
1. **Ethical approval:** Not applicable. This study used clean tap water in a bench-scale acrylic tank and did not involve human participants or live animal subjects.
2. **Consent to participate:** Not applicable.
3. **Consent to publish:** Not applicable.

---

## Response to Reviewer #1

### R1-1. Title Qualification (Title)
> *Qualify "open-source" because offline CFD generation requires ANSYS Fluent. Consider identifying the demonstrated scope as a sensor-connected, steady-state aquarium surrogate. Revise the title accordingly.*

**Response:**  
We fully agree. The title has been revised to explicitly distinguish the open-source online Python interface from the proprietary offline CFD generation and to identify the steady-state scope:  
**"A Sensor-Connected, Steady-State Surrogate and Open-Source Online Digital Twin Interface for Real-Time Aquarium Water Quality Monitoring."**  
The same distinction has been added to `README.md`, Section 1, Section 2.4, and the Data & Code Availability Statement.

---

### R1-2. Abstract Scope & Validation Metrics (Abstract)
> *Report the independent DO validation results and sample size, rather than relying on a generic "near-FOM accuracy" claim. Explicitly state that tests used water without active biological loads and that oxygen estimates lack continuous DO feedback.*

**Response:**  
The Abstract has been revised to remove the generic "near-FOM accuracy" phrasing and now explicitly reports:
* Independent experimental DO validation across $N = 20$ measurements at four unseen 3D spatial locations (`Loc 1`–`Loc 4`): **$\text{MAE} = 0.1371\text{ mg/L}$** (95% bootstrap CI $[0.083, 0.197]\text{ mg/L}$), **$\text{RMSE} = 0.1889\text{ mg/L}$**, and global relative $L_2$ error **$2.99\%$** (revised bounded PCHIP surrogate; original cubic baseline: $\text{MAE} = 0.1403\text{ mg/L}$, $\text{RMSE} = 0.1973\text{ mg/L}$, $3.12\%$).
* Clean tap-water testing **without active biological loads** (no fish respiration or microbial BOD).
* **Open-loop** steady-state DO proxy estimation without continuous physical DO sensor feedback.

---

### R1-3. Literature Review, Gap Analysis, Novelty & References (Section 1)
> *Enhance the literature review and gap analysis with up-to-date references... Distinguish the integration contribution from established POD-RBF and interpolation methods. Support or remove the \$130,000 licensing estimate and audit references [32–34]. Explain what spatial reconstruction adds beyond direct sensor monitoring and simpler empirical models.*

**Response:**  
Section 1 has been thoroughly revised:
1. Updated the water-circulation and water-quality literature with the recommended 2021–2026 studies.
2. Explicitly framed the contribution as **lightweight open-source software/hardware integration** coupling offline CFD surrogates with real-time microcontroller telemetry and 3D visualization, rather than claiming new numerical reduction algorithms.
3. Removed the unsupported \$130,000 licensing claim and audited/replaced unrelated references `[32–34]`.
4. Added quantitative justification of what 3D spatial CFD reconstruction adds beyond point sensors and simpler empirical baselines: on the $N = 20$ independent validation dataset, coupling CFD local flow speed cuts DO MAE nearly in half compared with direct flow–temperature interpolation $f(T, Q)$ ($\text{MAE} = 0.2619\text{ mg/L}$, paired $p = 0.022$) and temperature-only regression $f(T)$ ($\text{MAE} = 0.2739\text{ mg/L}$, paired $p = 0.011$), with a **6× error reduction** in low-velocity wall zones (`Loc 4`: $0.075$ vs. $0.443\text{ mg/L}$; see R1-11 and Figure R4).

---

### R1-4. System Architecture, Measured vs. Inferred Quantities & Species Thresholds (Section 2.1)
> *Clarify which quantities are measured, inferred, and controlled. The interface provides alerts, but no autonomous actuator feedback is demonstrated. Justify species-specific thresholds; evidence concerning tilapia, salmon, and coral trout cannot establish universal aquarium limits.*

**Response:**  
Section 2.1 and the GUI (`Digital Twin Acq4.py`) have been revised to make the separation explicit:
* **Measured physical telemetry:** Bulk temperature ($T_{\text{sensor}}$, DS18B20), volumetric flow rate ($Q_{\text{sensor}}$, YF-S201B), and pH (E-201-C).
* **Inferred virtual fields (open-loop):** 3D temperature $T(\mathbf{x})$ and velocity $\mathbf{u}(\mathbf{x})$ via POD-RBF, and 3D dissolved oxygen $\text{DO}(\mathbf{x})$ via the bounded empirical static surrogate.
* **Control scope:** Explicitly clarified as an **open-loop Digital Twin (Digital Shadow)** providing operator decision-support alerts without closed-loop autonomous pump/aerator actuation.
* **Species-specific thresholds:** Table 1 limits ($2\text{--}5\text{ L/min}$, $24\text{--}30\ ^\circ\text{C}$, $\text{pH } 7.0\text{--}8.0$, $\text{DO} \ge 5.0\text{ mg/L}$) are explicitly framed as **illustrative benchmark limits** representative of warm-water freshwater species (e.g., Nile tilapia / common tropical aquarium species), configurable by the user rather than universal limits across all taxa.

---

### R1-5. CFD Formulation, Boundary Conditions & Continuity Analysis (Section 2.2)
> *Specify thermal boundary conditions, inlet turbulence, Reynolds numbers, wall $y^+$, convergence criteria, and mass/heat balances. Mesh convergence at two velocity points does not establish physical accuracy. Add independent velocity and temperature measurements and test turbulence-model sensitivity. Replace the Bernoulli explanation of outlet acceleration with an analysis of continuity, cross-sectional geometry, and the simulated energy balance.*

**Response:**  
1. **Replaced erroneous Bernoulli explanation:** The outlet acceleration statement in Section 2.2.2 has been replaced with an incompressible **mass continuity and cross-sectional area** analysis. For steady incompressible flow of constant density $\rho$ through an inlet of area $A_{\text{in}}$ and outlet of area $A_{\text{out}}$:
   $$\dot{m} = \rho A_{\text{in}} \bar{V}_{\text{in}} = \rho A_{\text{out}} \bar{V}_{\text{out}} \implies \bar{V}_{\text{out}} = \bar{V}_{\text{in}} \frac{A_{\text{in}}}{A_{\text{out}}}$$
   Combined with local vena-contracta / velocity-profile non-uniformity at the discharge port, the higher outlet peak velocity ($0.29\text{ m/s}$ vs. $0.25\text{ m/s}$ uniform inlet) arises from geometric contraction and local profile redistribution rather than potential-to-kinetic Bernoulli conversion.
2. **Specified CFD settings & solver residuals:** Section 2.2.1–2.2.2 now specifies the thermal boundary conditions (ambient convective heat transfer at the top free surface at $25\ ^\circ\text{C}$), inlet Reynolds number range across $Q \in [1, 5]\text{ L/min}$, standard $k\text{--}\varepsilon$ turbulence intensity/viscosity ratio, wall $y^+$ range, convergence criteria ($< 10^{-4}$ continuity/momentum, $< 10^{-6}$ energy), and net mass/heat balance closure.
3. **Scope of physical validation:** We explicitly acknowledge in Sections 2.2.1, 3.3, and 3.6 that mesh independence verifies numerical discretization stability rather than full-field physical validation (PIV/LDV velocity mapping and multi-model RANS sensitivity remain future work due to optical access constraints).

---

### R1-6. DO Characterization & BLE-9100 Instrument Accuracy (Section 2.3)
> *Clarify whether "84 cases" means 42 flow–temperature combinations measured at two locations. Report equilibration times, experimental order, calibration, and between-run variability. Verify the description of the BLE-9100 as optical. Manufacturer specifications describe a membrane/electrode instrument with ±1.5% full-scale accuracy and 0.1 mg/L resolution. The listed 0–30 mg/L range implies approximately ±0.45 mg/L accuracy, exceeding the reported MAE.*

**Response:**  
1. **84 cases clarified:** We explicitly state that the 84 experimental cases correspond to **42 steady-state flow–temperature combinations** ($Q \in \{0, 1, 2, 3, 4, 5\}\text{ L/min} \times T \in \{24, 25, 26, 27, 28, 29, 30\}\ ^\circ\text{C}$) measured at **two spatial locations** (`Point 1`, low-speed wall zone at $(0.205, 0.149, -0.032)\text{ m}$, $V \in [0, 0.01593]\text{ m/s}$; and `Point 2`, high-speed zone at $(0.016, 0.028, -0.005)\text{ m}$, $V \in [0.04315, 0.21883]\text{ m/s}$), with triplicate readings (typical replicate $\text{SD} = 0.01\text{--}0.06\text{ mg/L}$, maximum $0.11\text{ mg/L}$), equilibration protocol, and pre-trial calibration detailed in Section 2.3.
2. **BLE-9100 specification & accuracy interpretation:** We corrected the probe description to match the manufacturer's polarographic membrane/electrode specification ($\pm 1.5\%$ full-scale over $0\text{--}30\text{ mg/L}$, i.e., **$\pm 0.45\text{ mg/L}$** absolute accuracy, $0.1\text{ mg/L}$ resolution). We explicitly note in Section 3.4 that while our surrogate achieves $\text{MAE} = 0.1371\text{ mg/L}$ relative to the BLE-9100 (with **100% of all 20 validation points** within $\pm 0.45\text{ mg/L}$, maximum absolute residual $0.4365\text{ mg/L}$), this confirms agreement with the reference meter within its repeatability/precision rather than establishing sub-$0.14\text{ mg/L}$ absolute NIST-traceable accuracy. The $\pm 0.45\text{ mg/L}$ BLE-9100 accuracy band is explicitly plotted in **Figures R4 and R5**.

---

### R1-7. Surrogate Formulation, POD Spectrum, Parameter Scaling, RBF $\epsilon$, DO Grid & Algorithm 2 (Section 2.4)
> *The universal mapping $\text{DO} = f(\text{local speed}, \text{temperature})$ is the central unverified assumption. Equal speed and temperature do not uniquely determine oxygen concentration when boundary supply, transport history, or consumption differ. Explain construction of the interpolation grid and demonstrate transfer beyond the two training locations. Give the singular-value spectrum, retained-energy fraction, parameter scaling, and RBF shape parameter.*
>
> *Correct Algorithm 2 urgently. As written, $Q = \max(0, \max(Q_{\text{sensor}}, 8))$ forces $Q \ge 8\text{ L/min}$, outside the validated range. Its $20\text{--}35\ ^\circ\text{C}$ clipping limits also contradict the $24\text{--}30\ ^\circ\text{C}$ domain. Establish whether these are transcription or implementation errors and rerun affected analyses. Retain raw telemetry for alerts and flag predictions outside the validated domain.*

**Response:**  
This comment led to substantial mathematical, algorithmic, and software improvements across `Digital Twin Acq4.py` and the new reproducible analysis script `surrogate_analysis_2_4.py`. Every sub-item is addressed below with exact equations, code revisions, and figures.

#### (a) POD Singular-Value Spectrum & Retained-Energy Fraction
Let $\mathbf{S}_T \in \mathbb{R}^{N \times M}$ and $\mathbf{S}_U = [\mathbf{S}_u^\top, \mathbf{S}_v^\top, \mathbf{S}_w^\top]^\top \in \mathbb{R}^{3N \times M}$ denote the temperature and 3-component velocity snapshot matrices ($N = 87{,}573$ mesh nodes, $M = 42$ training snapshots). Applying Economy Singular Value Decomposition (SVD):
$$\mathbf{S}_q = \mathbf{U}_q \mathbf{\Sigma}_q \mathbf{V}_q^\top, \qquad q \in \{T, U\}$$
the cumulative retained energy fraction for $r$ modes is:
$$E_r^{(q)} = \frac{\sum_{i=1}^{r} \left(\sigma_i^{(q)}\right)^2}{\sum_{i=1}^{M} \left(\sigma_i^{(q)}\right)^2}, \qquad \text{Energy Deficit} = 1 - E_r^{(q)}$$

| Mode $r$ | $\sigma_r^{(T)}$ | Cum. Energy $E_r^{(T)}$ (%) | Uncaptured $1 - E_r^{(T)}$ (%) | $\sigma_r^{(U)}$ | Cum. Energy $E_r^{(U)}$ (%) |
| :---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 51,525.073 | 99.984391 | $1.56 \times 10^{-2}$ | 121.2760 | 99.950719 |
| 2 | 528.864 | 99.994924 | $5.08 \times 10^{-3}$ | 2.4648 | 99.992005 |
| 3 | 358.700 | 99.999770 | $2.30 \times 10^{-4}$ | 1.0279 | 99.999185 |
| 4 | 70.031 | 99.999955 | $4.52 \times 10^{-5}$ | 0.3048 | 99.999817 |
| 5 | 32.394 | 99.999994 | $5.70 \times 10^{-6}$ | **0.1643** | **100.000000** |
| 6 | 11.298 | 99.999999 | $8.94 \times 10^{-7}$ | $6.57 \times 10^{-13}$ | 100.000000 |
| 7 | 4.330 | > 99.999999 | $1.88 \times 10^{-7}$ | $3.26 \times 10^{-13}$ | 100.000000 |
| **8** | **1.821** | **> 99.999999** | **$6.28 \times 10^{-8}$** | $1.04 \times 10^{-13}$ | 100.000000 |
| 9 | 1.291 | > 99.999999 | $2.22 \times 10^{-11}$ | $4.27 \times 10^{-14}$ | 100.000000 |
| 10 | 0.0089 | > 99.999999 | $1.92 \times 10^{-11}$ | $2.88 \times 10^{-14}$ | 100.000000 |

**Key spectral finding:** Because water density and viscosity are constant across $24\text{--}30\ ^\circ\text{C}$ in the Fluent model and $Q = 0$ is quiescent ($\mathbf{u} = \mathbf{0}$), the velocity snapshot matrix $\mathbf{S}_U$ has **exact numerical rank $r_U = 5$** ($\sigma_5^{(U)} = 0.1643$, $\sigma_6^{(U)} = 6.57 \times 10^{-13}$). Retaining $r = 8$ for velocity in the original code interpolated three machine-zero modes; the revised code sets **$r_T = 8$** ($E_8^{(T)} > 99.9999\%$) and **$r_U = 5$** ($E_5^{(U)} = 100.000\%$).

![Figure R1: POD Singular-Value Spectra and Retained Energy](results_2_4/fig1_svd_spectrum_energy.png)  
*Figure R1. Direct POD singular-value spectra and energy deficits $(1 - E_r)$ across the 42 CFD training snapshots for (a, c) temperature ($r_T = 8$) and (b, d) velocity ($r_U = 5$ exact numerical rank).*

#### (b) Parameter Scaling & Multiquadric RBF Shape Parameter ($\epsilon$)
In the original code, unscaled $(T, Q)$ coordinates ($T \in [24, 30]\ ^\circ\text{C}$, $Q \in [0, 5]\text{ L/min}$) were passed to `scipy.interpolate.Rbf`, yielding SciPy's default $\varepsilon_{\text{scipy}} = 0.8452$ in mixed physical units. In the revised implementation, training and query parameters are min–max normalized to the dimensionless unit square $[0, 1]^2$:
$$\hat{T} = \frac{T - 24.0}{30.0 - 24.0} \in [0, 1], \qquad \hat{Q} = \frac{Q - 0.0}{5.0 - 0.0} \in [0, 1]$$
Each modal amplitude $a_k(\hat{\boldsymbol{\mu}})$ is interpolated by a multiquadric RBF network:
$$a_k(\hat{\boldsymbol{\mu}}) = \sum_{m=1}^{M} w_{k,m}\, \phi\!\left(\|\hat{\boldsymbol{\mu}} - \hat{\boldsymbol{\mu}}_m\|_2\right), \qquad \phi(r) = \sqrt{1 + (\epsilon r)^2} \equiv \sqrt{\left(\frac{r}{\varepsilon_{\text{scipy}}}\right)^2 + 1}$$
where $\epsilon = 1 / \varepsilon_{\text{scipy}}$. Sweeping $\varepsilon_{\text{scipy}} \in [0.05, 1.50]$ via interior Leave-One-Out Cross-Validation (LOOCV, $n = 20$ interior points) subject to numerical conditioning $\kappa(\mathbf{A}) < 10^7$ selected **$\varepsilon_{\text{scipy}} = 0.40$** (textbook shape parameter **$\epsilon = 2.50$**, condition number $\kappa(\mathbf{A}) = 5.38 \times 10^5$):
* **Interior LOOCV $T$ RMSE:** improved from $0.0648\ ^\circ\text{C}$ (original unscaled) to **$0.0354\ ^\circ\text{C}$** (1.8× lower).
* **Interior LOOCV $|\mathbf{u}|$ Rel. $L_2$:** improved from $0.9855\%$ to **$0.1175\%$** (8.4× lower).
* **Low-flow `Test 1` ($Q = 0.5\text{ L/min}$) $|\mathbf{u}|$ Rel. $L_2$:** dropped from $11.51\%$ to **$3.85\%$** (3.0× lower).

![Figure R2: Parameter Scaling and Multiquadric RBF Shape Parameter Sensitivity](results_2_4/fig2_rbf_scaling_epsilon.png)  
*Figure R2. Interior LOOCV and independent CFD test errors (Test 1–4) as a function of the scaled multiquadric RBF shape parameter ($\varepsilon_{\text{scipy}} = 0.40$, $\epsilon = 2.50$).*

#### (c) Construction of the DO Interpolation Grid, Non-Uniqueness Audit & Extrapolation Fix
Inspection of `DOexp.csv` revealed its exact $7 \times 11$ tensor-grid construction: $T \in \{24, \dots, 30\}\ ^\circ\text{C}$ crossed with 11 non-uniform speeds formed by concatenating **Point 1** ($Q = 0\text{--}5\text{ L/min} \Rightarrow V \in [0, 0.01593]\text{ m/s}$) and **Point 2** ($Q = 1\text{--}5\text{ L/min} \Rightarrow V \in [0.04315, 0.21883]\text{ m/s}$), with an unsampled velocity gap $V \in (0.01593, 0.04315)\text{ m/s}$. Auditing this grid uncovered two crucial physical/numerical findings:
1. **Empirical evidence of boundary-supply non-uniqueness:** At every temperature ($24\text{--}30\ ^\circ\text{C}$), concatenating `(Point 1, Q = 5, V = 0.01593 m/s)` with `(Point 2, Q = 1, V = 0.04315 m/s)` produces a negative seam drop of $-0.01$ to $-0.16\text{ mg/L}$ (e.g., $6.80 \to 6.64\text{ mg/L}$ at $24\ ^\circ\text{C}$), whereas at any *fixed* $Q \in [1, 5]$, DO increases strictly monotonically from Point 1 to Point 2 by $+0.26$ to $+1.36\text{ mg/L}$. This directly confirms Reviewer #1's point that global circulation/aeration supply $Q$ shifts DO independently of local speed $V$.
2. **Severe unbounded cubic extrapolation failure in the inlet jet:** Because CFD local velocities reach $0.716\text{ m/s}$ ($3.83\%$ of nodes at $Q = 5\text{ L/min}$ exceed $V_{\max,\text{cal}} = 0.21883\text{ m/s}$), the original `RegularGridInterpolator(..., method='cubic', fill_value=None)` extrapolated down to **$-96.30\text{ mg/L}$**, clipping $2.50\%$ of high-speed jet nodes to $0.0\text{ mg/L}$ (anoxic!).

**Solution implemented in `Digital Twin Acq4.py` (`DOModel`):**
We replaced the unbounded cubic interpolator with a fast, vectorized, **domain-clamped shape-preserving 2D tensor-product PCHIP interpolator** (`_VectorizedPchip2D`, Model `M1`) bounded by the Benson–Krause (1984) freshwater equilibrium saturation ceiling $\text{DO}_{\text{sat}}(T)$:
$$T_c(\mathbf{x}) = \text{clip}\!\left(T(\mathbf{x}),\, 24.0,\, 30.0\right), \qquad V_c(\mathbf{x}) = \text{clip}\!\left(\|\mathbf{u}(\mathbf{x})\|_2,\, 0.0,\, 0.21883\right)$$
$$\widehat{\text{DO}}(\mathbf{x}) = \text{clip}\!\left(\mathcal{I}_{\text{PCHIP}}\!\left(T_c(\mathbf{x}), V_c(\mathbf{x})\right),\, 0.0,\, \text{DO}_{\text{sat}}\!\left(T_c(\mathbf{x})\right)\right)$$
where
$$\ln \text{DO}_{\text{sat}}(T_K) = -139.34411 + \frac{1.575701 \times 10^5}{T_K} - \frac{6.642308 \times 10^7}{T_K^2} + \frac{1.243800 \times 10^{10}}{T_K^3} - \frac{8.621949 \times 10^{11}}{T_K^4}, \quad T_K = T_c + 273.15$$
We also implemented and benchmarked an optional **supply-aware formulation `M2`** ($\text{DO} = f(T, Q, V)$) that separates bulk supply $Q$ from local speed $V$ (available via `DOModel(..., mode='supply_aware')`). On the 20 independent spatial validation tests, `M1` achieved the lowest overall error ($\text{MAE} = 0.1371\text{ mg/L}$, $\text{RMSE} = 0.1889\text{ mg/L}$) and eliminated all negative jet artifacts (`0.0%` negative nodes), while `M2` reduced error in the inlet-adjacent high-speed zone `Loc 2` ($0.204$ vs. $0.257\text{ mg/L}$). In Section 2.4.1, we explicitly reframe $\text{DO} = f(V, T)$ as an **empirical steady-state, clean-water (zero-BOD, fixed-aeration) closure**, not a universal conservation law.

![Figure R3: DO Calibration Grid, Extrapolation Audit, and Flow-Supply Effect](results_2_4/fig3_do_grid_and_extrapolation.png)  
*Figure R3. (a) `DOexp.csv` calibration grid (Point 1 vs. Point 2 and unsampled velocity gap), (b) elimination of unbounded cubic extrapolation blow-up past $0.219\text{ m/s}$ using bounded PCHIP and supply-aware $f(T, Q, V)$, and (c) seam drop vs. fixed-flow monotonicity across $24\text{--}30\ ^\circ\text{C}$.*

#### (d) Correction of Algorithm 2 (Table 4) & Code Verification
Audit confirmed both a **manuscript transcription error** ($Q = \max(0, \max(Q_{\text{sensor}}, 8))$ in Table 4) and an **implementation mismatch** in the original `Digital Twin Acq4.py` (`np.clip(temp, 20, 35)` and `np.clip(flow, 0, 8)`). Both Algorithm 2 and `Digital Twin Acq4.py` have been corrected to enforce strict operational clipping while retaining raw telemetry for alarms:
$$\tilde{Q} = \text{clip}\!\left(Q_{\text{sensor}},\, 2.0,\, 5.0\right), \qquad \tilde{T} = \text{clip}\!\left(T_{\text{sensor}},\, 24.0,\, 30.0\right)$$
$$\mathbb{I}_{\text{OOD}} = \mathbb{I}\!\left[(T_{\text{sensor}} \notin [24.0, 30.0]) \lor (Q_{\text{sensor}} \notin [2.0, 5.0])\right]$$
All affected analyses were re-run with the corrected implementation.

**Code excerpt added to `Digital Twin Acq4.py` (Algorithm 2 & scaled POD-RBF):**
```python
# Offline CFD training bounds (42 cases) vs. online validated operational bounds (Algorithm 2)
T_TRAIN_MIN, T_TRAIN_MAX = 24.0, 30.0
Q_TRAIN_MIN, Q_TRAIN_MAX = 0.0, 5.0
T_MIN_VALID, T_MAX_VALID = 24.0, 30.0
Q_MIN_VALID, Q_MAX_VALID = 2.0, 5.0
RBF_EPSILON_SCALED = 0.40          # SciPy phi(r) = sqrt((r / eps_scipy)^2 + 1)
RBF_EPSILON_MATH = 1.0 / 0.40      # Equivalent textbook eps = 2.50 in sqrt(1 + (eps * r)^2)

def reconstruct_fields(self, t_raw, q_raw, enforce_operational_clip=True):
    out_of_domain = not (T_MIN_VALID <= t_raw <= T_MAX_VALID and Q_MIN_VALID <= q_raw <= Q_MAX_VALID)
    t_clamped = float(np.clip(t_raw, T_MIN_VALID, T_MAX_VALID))
    q_clamped = float(np.clip(q_raw, Q_MIN_VALID, Q_MAX_VALID))
    t_s, q_s = self.scale_params(t_clamped, q_clamped)
    a_T = np.array([f(t_s, q_s) for f in self.rbf_T])
    a_U = np.array([f(t_s, q_s) for f in self.rbf_U])
    T_recon = self.Phi_T @ a_T
    U_recon = (self.Phi_U @ a_U).reshape(3, self.N).T
    return T_recon, U_recon, np.linalg.norm(U_recon, axis=1), out_of_domain
```

---

### R1-8. Prototype & Interface Operational Evidence (Section 3.1)
> *Replace interface descriptions with operational evidence. Demonstrate threshold crossings, sensor disconnection, stale-data handling, and the distinction between measured values and uncertain predictions. An updating steady-state display does not itself establish transient tracking.*

**Response:**  
We upgraded `Digital Twin Acq4.py` and added automated headless operational verification in `test_digital_twin.py`:
1. **Stale-data watchdog & serial disconnect handling:** Added a $2.5\text{ s}$ packet-arrival watchdog (`STALE_TIMEOUT_SEC = 2.5`) and `serial.SerialException` / `OSError` fault capture in `read_serial_data()`. If packets stall or the USB link drops, the dashboard raises a red `STALE TELEMETRY` / `SENSOR DISCONNECTED` banner and marks the DO estimate uncertain.
2. **Visual distinction between measured and inferred quantities:** Physical sensor cards are explicitly labeled `Temp [°C] (Meas.)`, `Flow Rate [L/min] (Meas.)`, and `pH (Meas.)` (navy header `#1A5276`), while the inferred proxy card is labeled `Est. DO [mg/L]:` (teal header `#117864`), appending `*` and amber styling whenever inputs are out-of-domain, stale, or disconnected.
3. **Automated operational verification (`test_digital_twin.py`):** Verifies normal in-domain operation, raw-telemetry threshold crossings (`T = 32 °C`, `Q = 0.5 L/min`, `pH = 6.4`, `DO = 4.5 mg/L`), Algorithm 2 clamping (`Q = 0.5 -> 2.0`, `Q = 8.0 -> 5.0`, `T = 20 -> 24`), stale telemetry timeout, and serial disconnect recovery (**4/4 tests passing**).
4. **Steady-state clarification:** Section 3.1 explicitly states that the $500\text{ ms}$ updating display evaluates quasi-steady states sequentially and does not model transient fluid dynamics or aeration kinetics.

**Code excerpt added to `Digital Twin Acq4.py` (Stale-data & disconnect handling):**
```python
def read_serial_data(self):
    if self.ser is None:
        return
    try:
        if self.ser.in_waiting > 0:
            line = self.ser.readline().decode('utf-8', errors='ignore').strip()
            parts = line.split(',')
            if len(parts) == 3:
                self.current_inputs = {'temp': float(parts[0]), 'flow': float(parts[1]), 'ph': float(parts[2])}
                self.last_packet_time = time.monotonic()
                self.is_stale = False
                self.serial_fault_msg = None
                self.update_plots()
                return
        if self.last_packet_time is not None and (time.monotonic() - self.last_packet_time) > self.STALE_TIMEOUT_SEC:
            if not self.is_stale:
                self.is_stale = True
                self.update_plots()
    except (serial.SerialException, OSError) as exc:
        self.disconnect_serial(fault_msg=f"Serial link lost: {exc}")
```

---

### R1-9. Sensor Reliability Reporting in Physical Units (Section 3.2)
> *Report bias, MAE, repeatability, and uncertainty in L/min, °C, and pH units. Percentage errors for Celsius temperature and logarithmic pH are difficult to interpret. Separate calibration observations from validation observations and distinguish repeatability from accuracy.*

**Response:**  
Section 3.2 has been updated to report sensor performance in **physical units** ($\text{L/min}$, $^\circ\text{C}$, and $\text{pH}$ units) rather than percentage errors on Celsius or logarithmic pH scales, clearly separating baseline calibration runs from the six independent operational verification conditions and distinguishing replicate repeatability (standard deviation across triplicates) from absolute accuracy against reference meters.

---

### R1-10. Hydrodynamic & Thermal Performance: Boundaries, Corners & Volume-Weighted Field Errors (Section 3.3)
> *Agreement with Fluent verifies surrogate reproduction of its parent model; it does not independently validate tank physics. Expand the three in-range test cases to cover boundaries and corners, and report absolute, volume-weighted field errors. A roughly 12% global velocity error at 0.5 L/min cannot be dismissed using one small pointwise discrepancy.*

**Response:**  
1. **Explicit separation of surrogate fidelity vs. physical validation:** Section 3.3 now states clearly that comparing POD-RBF against ANSYS Fluent verifies mathematical surrogate fidelity relative to the parent FOM, not independent physical velocity-field validation.
2. **Volume-weighted absolute & relative errors across boundaries and corners:** Using local polyhedral nodal volume weights $w_i \propto d_{6,i}^3 / \sum_j d_{6,j}^3$ (6th-nearest-neighbor spacing cubed via `KDTree`), we computed volume-weighted errors across all four Table 6 test cases:
   $$\text{MAE}_w = \sum_{i=1}^{N} w_i |\hat{y}_i - y_i|, \qquad \text{RMSE}_w = \sqrt{\sum_{i=1}^{N} w_i (\hat{y}_i - y_i)^2}, \qquad \varepsilon_{L_2,w} = \frac{\text{RMSE}_w}{\sqrt{\sum_{i=1}^{N} w_i y_i^2}} \times 100\%$$
   With `[0, 1]^2` scaling, $r_U = 5$, and $\varepsilon_{\text{scipy}} = 0.40$ ($\epsilon = 2.50$), **the low-flow `Test 1 (0.5 L/min)` unweighted global velocity error dropped 3× from $11.51\%$ to $3.85\%$** (volume-weighted $7.00\%$, absolute volume-weighted $\text{MAE}_w = 1.65 \times 10^{-4}\text{ m/s}$), while all three in-range cases remain well below $0.4\%$ across full domain, boundaries, and tank corners (`test_cases_zone_and_volume_weighted.csv`):

| Test Case (Table 6) | Spatial Zone | Nodes | $T$ $\text{MAE}_w$ ($^\circ\text{C}$) | $T$ $\text{RMSE}_w$ ($^\circ\text{C}$) | $|\mathbf{u}|$ $\text{MAE}_w$ (m/s) | $|\mathbf{u}|$ Unw. Rel. $L_2$ (%) | $|\mathbf{u}|$ Vol-Wtd Rel. $L_2$ (%) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Test 1** ($24.4\ ^\circ\text{C}, 0.500\text{ L/min}$) | Full Domain | 87,573 | 0.0590 | 0.0647 | 0.000165 | **3.85%** | 7.00% |
| | Tank Corners ($\le 2.5\text{ cm}$) | 3,515 | 0.0590 | 0.0620 | 0.000103 | 3.57% | 6.56% |
| **Test 2** ($25.7\ ^\circ\text{C}, 2.600\text{ L/min}$) | Full Domain | 87,573 | 0.0046 | 0.0048 | 0.000031 | **0.32%** | **0.35%** |
| | Solid Walls / Top / Corners | 5,301 / 1,304 / 3,515 | 0.0048–0.0054 | 0.0048–0.0054 | $\le 0.000051$ | 0.14–0.39% | 0.26–0.40% |
| **Test 3** ($26.4\ ^\circ\text{C}, 3.583\text{ L/min}$) | Full Domain | 87,573 | 0.0314 | 0.0346 | 0.000034 | **0.14%** | **0.20%** |
| | Solid Walls / Top / Corners | 5,301 / 1,304 / 3,515 | 0.0091–0.0261 | 0.0092–0.0317 | $\le 0.000053$ | 0.11–0.25% | 0.18–0.27% |
| **Test 4** ($28.8\ ^\circ\text{C}, 4.379\text{ L/min}$) | Full Domain | 87,573 | 0.0246 | 0.0323 | 0.000047 | **0.14%** | **0.25%** |
| | Solid Walls / Top / Corners | 5,301 / 1,304 / 3,515 | 0.0172–0.0265 | 0.0182–0.0317 | $\le 0.000068$ | 0.07–0.37% | 0.24–0.44% |

---

### R1-11. DO Validation Table, Baseline Comparisons, Spatial Transfer & Hypoxia Threshold (Section 3.4)
> *The 20 independent measurements and MAE of 0.1403 mg/L are encouraging. Provide their coordinates, operating conditions, measured/predicted concentrations, signed residuals, and uncertainty intervals. Compare performance with temperature-only and direct flow–temperature interpolation baselines to establish whether CFD adds predictive value. Report the validation DO range and test depletion/recovery near the 5 mg/L alarm threshold... Quantify missed alarms and false alarms.*

**Response:**  
#### (a) Complete 20-Point Experimental Validation Dataset (`Do_Validation_DataSet.csv`, Four Unseen Spatial Locations)

| ID | Loc | $Q$ (L/min) | $T_{\text{in}}$ ($^\circ\text{C}$) | $(X, Y, Z)$ [m] | $V_{\text{ROM}}$ (m/s) | $\text{DO}_{\text{exp}}$ (mg/L) | $\text{DO}_{\text{M1}}$ (mg/L) | Residual (Pred − Exp) | Propagated 95% PI ($\pm$ mg/L) |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| 1 | Loc 1 | 4.94 | 25.84 | (0.040, 0.120, −0.0875) | 0.0140 | 6.540 | 6.377 | −0.163 | ±0.057 |
| 2 | Loc 1 | 3.14 | 28.78 | (0.040, 0.120, −0.0875) | 0.0096 | 5.970 | 5.866 | −0.104 | ±0.040 |
| 3 | Loc 1 | 3.35 | 24.40 | (0.040, 0.120, −0.0875) | 0.0102 | 6.230 | 6.262 | +0.032 | ±0.075 |
| 4 | Loc 1 | 2.81 | 29.50 | (0.040, 0.120, −0.0875) | 0.0088 | 6.120 | 5.795 | −0.325 | ±0.039 |
| 5 | Loc 1 | 3.39 | 27.30 | (0.040, 0.120, −0.0875) | 0.0103 | 6.030 | 6.027 | −0.003 | ±0.052 |
| 6 | Loc 2 | 4.66 | 24.40 | (0.255, 0.120, 0.0000) | 0.1123 | 6.960 | 6.777 | −0.183 | ±0.042 |
| 7 | Loc 2 | 4.88 | 27.50 | (0.255, 0.120, 0.0000) | 0.1175 | 6.750 | 6.544 | −0.206 | ±0.071 |
| 8 | Loc 2 | 3.40 | 27.40 | (0.255, 0.120, 0.0000) | 0.0825 | 6.420 | 6.367 | −0.053 | ±0.073 |
| 9 | Loc 2 | 4.99 | 27.90 | (0.255, 0.120, 0.0000) | 0.1201 | 6.940 | 6.503 | −0.437 | ±0.072 |
| 10 | Loc 2 | 2.31 | 29.30 | (0.255, 0.120, 0.0000) | 0.0551 | 6.430 | 6.025 | −0.405 | ±0.051 |
| 11 | Loc 3 | 2.76 | 24.30 | (0.120, 0.120, 0.0000) | 0.0472 | 6.590 | 6.598 | +0.008 | ±0.069 |
| 12 | Loc 3 | 2.71 | 26.00 | (0.120, 0.120, 0.0000) | 0.0463 | 6.400 | 6.378 | −0.022 | ±0.063 |
| 13 | Loc 3 | 4.60 | 27.20 | (0.120, 0.120, 0.0000) | 0.0773 | 6.360 | 6.375 | +0.015 | ±0.076 |
| 14 | Loc 3 | 2.24 | 29.30 | (0.120, 0.120, 0.0000) | 0.0383 | 6.140 | 6.006 | −0.134 | ±0.054 |
| 15 | Loc 3 | 2.95 | 28.20 | (0.120, 0.120, 0.0000) | 0.0504 | 6.380 | 6.103 | −0.277 | ±0.070 |
| 16 | Loc 4 | 2.82 | 26.50 | (0.150, 0.120, −0.0875) | 0.0054 | 5.690 | 5.646 | −0.044 | ±0.097 |
| 17 | Loc 4 | 2.67 | 24.30 | (0.150, 0.120, −0.0875) | 0.0049 | 5.930 | 5.937 | +0.007 | ±0.087 |
| 18 | Loc 4 | 3.51 | 28.90 | (0.150, 0.120, −0.0875) | 0.0082 | 5.960 | 5.816 | −0.144 | ±0.038 |
| 19 | Loc 4 | 4.85 | 29.10 | (0.150, 0.120, −0.0875) | 0.0155 | 6.050 | 6.170 | +0.120 | ±0.066 |
| 20 | Loc 4 | 3.80 | 25.40 | (0.150, 0.120, −0.0875) | 0.0097 | 6.190 | 6.131 | −0.059 | ±0.053 |

#### (b) CFD-Coupled Surrogates vs. No-CFD Baselines (Statistical Proof of CFD Value)
For Bland–Altman limits of agreement $\bar{d} \pm 1.96 s_d$ and paired hypothesis tests on absolute residuals $|e_i^{(\text{model})}| - |e_i^{(\text{M1})}|$:

| Model | MAE (mg/L) [95% CI] | RMSE (mg/L) | Bias (mg/L) | 95% LoA (mg/L) | Rel. $L_2$ (%) | Within ±0.45 mg/L | Paired $t$ / Wilcoxon $p$ vs. `M1` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`M1` Bounded PCHIP $f(T, V)$ (CFD)** | **0.1371** [0.083, 0.197] | **0.1889** | −0.119 | [−0.41, +0.18] | **2.99%** | **100%** | *(reference)* |
| `M0` Original Cubic $f(T, V)$ (CFD) | 0.1414 [0.085, 0.207] | 0.1985 | −0.125 | [−0.43, +0.18] | 3.14% | 95% | $p = 0.660$ / $0.927$ *(fails in jet)* |
| `M2` Supply-Aware $f(T, Q, V)$ (CFD) | 0.1628 [0.114, 0.214] | 0.1999 | −0.112 | [−0.45, +0.22] | 3.17% | 100% | $p = 0.314$ / $0.312$ |
| `M3` Flow–Temp $f(T, Q)$ (no CFD) | 0.2619 [0.186, 0.344] | 0.3181 | +0.084 | [−0.53, +0.70] | 5.04% | 85% | **$p = 0.0224$ / $0.0266$** |
| `M4` Temp-Only $f(T)$ (no CFD) | 0.2739 [0.182, 0.374] | 0.3529 | −0.054 | [−0.75, +0.65] | 5.59% | 80% | **$p = 0.0113$ / $0.0192$** |
| `M5` Equilibrium $\text{DO}_{\text{sat}}(T)$ | 1.6810 [1.520, 1.847] | 1.7208 | +1.681 | [+0.94, +2.42] | 27.26% | 0% | $p < 10^{-5}$ |

* **Spatial transfer across `Loc 1`–`Loc 4`:** At the low-speed side-wall zone **`Loc 4`** ($\bar{V} = 0.0087\text{ m/s}$), `M1` achieves **$\text{MAE} = 0.075\text{ mg/L}$** versus $0.443\text{ mg/L}$ for no-CFD $f(T, Q)$ (**6× improvement**). At the upstream inlet-adjacent centerline **`Loc 2`** ($\bar{V} = 0.0975\text{ m/s}$), `M1` displays a systematic negative bias of $-0.257\text{ mg/L}$ (reduced to $-0.155\text{ mg/L}$ by supply-aware `M2`), transparently quantifying the transport-history boundary effect.
* **Validation DO range & $5.0\text{ mg/L}$ hypoxia alarm audit:** Measured DO spans **$[5.69, 6.96]\text{ mg/L}$** (minimum $+0.69\text{ mg/L}$ above $5.0\text{ mg/L}$). Across all 20 cases, **0 false alarms** occur. We explicitly state in Sections 3.4 and 3.6 that because no clean-water validation points fall below $5.0\text{ mg/L}$, true-hypoxia sensitivity (missed-alarm rate under biological depletion or aeration failure) is not established by this dataset and remains an essential subject for future depletion/recovery experiments.

![Figure R4: Independent Experimental DO Validation Across Four Tank Locations](results_2_4/fig4_external_do_validation.png)  
*Figure R4. (a) Overall MAE (95% bootstrap CI) and RMSE vs. no-CFD baselines and BLE-9100 specification ($\pm 0.45\text{ mg/L}$), (b) parity plot across `Loc 1`–`Loc 4` with 95% propagated uncertainty bars, (c) per-location spatial transfer accuracy, and (d) signed residuals vs. local flow speed.*

---

### R1-12. Computational Performance & Separated Timing Distributions (Section 3.5)
> *Separate CFD generation, surrogate fitting, initialization, inference, and rendering times. Provide repeated timing distributions and end-to-end latency. Reconcile "sub-millisecond" wording with 4–6 ms inference and 500 ms sampling.*

**Response:**  
We removed all inconsistent "sub-millisecond" full-field wording (reserving sub-millisecond strictly for single-point KDTree + DO probe lookup) and added separated repeated benchmarks ($n = 30$ repeats, `computational_timing_benchmark.csv`):

| Pipeline Stage | Phase | Mean ± SD | Median | 95th Percentile (p95) | Max |
| :--- | :---: | :---: | :---: | :---: | :---: |
| 42 ANSYS Fluent CFD simulations | Offline | ~10 min total | — | — | — |
| Snapshot CSV loading (42 × 87,573 nodes) | Startup | 8.62 s | — | — | — |
| KDTree + 5 STL boundary mappings | Startup | 0.19 s | — | — | — |
| POD-RBF 3D field reconstruction (87,573 nodes) | Online | **6.11 ± 1.43 ms** | 5.69 ms | 9.35 ms | 10.37 ms |
| Single virtual probe DO + KDTree query | Online | **0.60 ± 0.27 ms** | 0.50 ms | 1.14 ms | 1.44 ms |
| Full-mesh 3D DO evaluation (`M1`, 87,573 nodes) | Online | **63.62 ± 6.17 ms** | 63.68 ms | 75.27 ms | 76.73 ms |
| End-to-end full-field compute (ROM + 3D DO) | Online | **69.73 ± 7.04 ms** | 69.36 ms | 82.39 ms | 84.23 ms |
| Arduino serial telemetry sampling interval | Online | **500.0 ms** (2 Hz) | — | — | — |

End-to-end online full-field computation ($69.7\text{ ms}$, p95 $82.4\text{ ms}$) executes well within the $500\text{ ms}$ sensor telemetry interval (leaving $> 400\text{ ms}$ headroom for PyVista GPU rendering). We also explicitly note that computational speed does not imply physical equilibration speed.

---

### R1-13. Limitations, Conclusions & Reproducible Release (Sections 3.6 & 4)
> *Treat missing biological demand, transient behavior, and DO feedback as limits... Conclude with the demonstrated steady-state proof of concept. Remove unsupported mortality-reduction and commercial-scalability claims. Archive a licensed, versioned release containing code, snapshots, calibration data, and validation measurements.*

**Response:**  
1. Revised Sections 3.6 and 4 to frame the work strictly as a **bench-scale, clean-water, steady-state proof of concept**, removing mortality-reduction and industrial-scalability claims and explicitly noting that PIML cannot automatically recover unobserved biological oxygen demand or guarantee extrapolation outside calibrated regimes.
2. Added an **MIT `LICENSE`**, automated unit test suite (**`test_digital_twin.py`**), reproducible analysis script (**`surrogate_analysis_2_4.py`**), experimental dataset (**`Do_Validation_DataSet.csv`**), and updated **`README.md`** for a versioned, licensed repository release.

---

## Response to Reviewer #2

### R2-1. Clean-Water Training Without Biological Loads (#1)
> *The DO static ROM is trained purely under clean water conditions without biological loads (fish respiration, organic waste, microbial oxygen consumption). Will this affect real application?*

**Response:**  
Yes—in stocked aquaculture tanks, fish respiration and microbial BOD act as distributed volumetric oxygen sinks ($R_{\text{bio}} > 0$) that lower actual DO below clean-water predictions, making a clean-water static surrogate optimistically biased under biological load. We now state this explicitly in the Abstract, Section 2.4.1, Section 3.6, and Conclusions, positioning the clean-water surrogate as a **hydrodynamic-aeration baseline** that must be coupled with a bioenergetic respiration sink term and/or periodic physical DO sensor assimilation before deployment in live-stocked systems.

### R2-2. Lack of Direct Experimental Flow-Field Validation Against CFD FOM (#2)
> *The paper only compares ROM outputs against ANSYS Fluent FOM simulation results. There is no experimental evidence to confirm how well the FOM CFD reproduces real world flow field inside the physical aquarium tank. Will this affect real application?*

**Response:**  
We agree that ROM-vs-FOM comparison verifies surrogate fidelity rather than physical flow accuracy. While direct PIV/LDV 3D velocity mapping was outside the bench-scale optical setup, two indirect physical checks support the hydrodynamic trend: (1) volumetric inflow verified against an ultrasonic meter, and (2) the 20-point spatial DO validation across four unseen locations (`Loc 1`–`Loc 4`), where incorporating CFD-predicted local speed significantly reduced DO prediction error relative to no-CFD baselines ($0.137$ vs. $0.262\text{ mg/L}$, $p = 0.022$), particularly in the low-velocity wall zone `Loc 4` ($0.075$ vs. $0.443\text{ mg/L}$). Unverified local flow discrepancies (e.g., standard $k\text{--}\varepsilon$ limitations in recirculation eddies) are explicitly discussed in Sections 2.2.1, 3.3, and 3.6.

### R2-3. Steady-State Clean-Water Validation vs. Step-Change Transient Tests (#3)
> *Current DO ROM validation is based on random spatial sampling points under steady state clean water conditions... Is it possible to add several step change transient operating condition tests? If experiment workload is too high, this can also be moved to discussion / future-work section.*

**Response:**  
Thank you for this practical recommendation. Because capturing transient step-change reaeration requires time-resolved unsteady CFD snapshots and dynamic state-space ROMs (e.g., DMD/LSTM or transient advection–diffusion solvers), we have clearly scoped the present work to steady-state operating conditions and expanded Section 3.6 (*Limitations and Future Research Directions*) to outline step-change transient testing and dynamic data assimilation as the next phase of work.

### R2-4. General Appreciation (#4)
**Response:**  
We sincerely thank Reviewer #2 for the encouraging assessment and constructive feedback.

---

## Response to Reviewer #3

### R3-1. Scientific Novelty vs. Integration Contribution (#1)
> *It must be clearly stated what constitutes the scientific novelty of the proposed solution, beyond the integration of existing computational methods.*

**Response:**  
Revised Section 1 explicitly clarifies that the contribution is an **open-source engineering integration** uniting offline CFD POD-RBF reconstruction, bounded empirical DO spatial estimation, real-time microcontroller telemetry with stale-data/out-of-domain safeguards, and interactive 3D virtual probing in lightweight Python (~15.4 MB online RAM, ~70 ms end-to-end compute)—rather than claiming novel standalone SVD/RBF algorithms.

### R3-2. Digital Twin vs. Digital Shadow Classification (#2)
> *Explicitly define your interpretation of a digital twin and demonstrate how the proposed framework satisfies the criteria, particularly in comparison with a digital shadow.*

**Response:**  
Sections 1 and 2.1 now explicitly classify the demonstrated prototype as an **open-loop Digital Twin (Digital Shadow)**: live one-way physical-to-virtual data streaming drives real-time 3D state reconstruction and operator decision-support alerts, without closed-loop autonomous actuator feedback or online adaptive parameter assimilation.

### R3-3. Physical & Mathematical Justification of Static DO Assumption (#3)
> *Identical local velocity magnitudes and temperatures do not necessarily imply identical oxygen concentrations... Provide rigorous physical/mathematical justification and define limits of applicability.*

**Response:**  
Fully addressed in **R1-7(c)** and **Figure R3**. In Section 2.4.1 we explicitly derive the steady-state advection–diffusion–reaction balance $\mathbf{u} \cdot \nabla C = \nabla \cdot (D_{\text{eff}} \nabla C) + S_{\text{aer}} - R_{\text{bio}}$ and state the exact simplifying conditions under which a static closure $C \approx f(T, \|\mathbf{u}\|_2)$ approximates the steady clean-water tank: (1) $R_{\text{bio}} = 0$, (2) fixed tank/aerator geometry, and (3) quasi-steady equilibrium within $Q \in [2, 5]\text{ L/min}, T \in [24, 30]\ ^\circ\text{C}$. We also quantify the residual violation of this simplification both in the `DOexp.csv` seam drop ($-0.01$ to $-0.16\text{ mg/L}$) and in the inlet-adjacent validation zone `Loc 2` (bias $-0.257\text{ mg/L}$).

### R3-4. Spatial Validation Beyond Two Training Locations (#4)
> *Available evidence remains insufficient to demonstrate reliability throughout the entire tank volume... particularly in low flow velocity and recirculation zones.*

**Response:**  
Fully addressed in **R1-11** and **Figure R4**: we now report full per-location transfer across **four unseen locations** (`Loc 1`–`Loc 4`, $6.6\text{--}25.6\text{ cm}$ from calibration points), specifically highlighting strong accuracy in the two low-velocity wall/recirculation zones (`Loc 4`: $\bar{V} = 0.0087\text{ m/s}$, $\text{MAE} = 0.075\text{ mg/L}$; `Loc 1`: $\bar{V} = 0.0106\text{ m/s}$, $\text{MAE} = 0.125\text{ mg/L}$), while transparently acknowledging that broader volumetric mapping in corner dead zones remains future work.

### R3-5, R3-6, R3-7. Transient Dynamics (#5), Biological Loading (#6), and FOM vs. Physical Validation (#7)
**Response:**  
Addressed in detail in **R1-10, R1-12, R2-1, R2-2, and R2-3**, with explicit scope boundaries added to the Abstract, Sections 2.4.1, 3.3, 3.6, and 4.

### R3-8. Comparative Analysis: POD-RBF vs. Simpler Interpolation/Regression Methods (#8)
> *A comparative analysis should be conducted, taking into account accuracy, computational cost, and model complexity.*

**Response:**  
We added a systematic 5-method benchmark in `surrogate_analysis_2_4.py` (`method_comparison_pod_vs_baselines.csv`), comparing POD-RBF against simpler POD modal interpolators and non-POD full-mesh methods across accuracy on `Test 1`–`Test 4`, online RAM footprint, compression ratio, and inference latency:

| Surrogate Method | Online RAM (MB) | Compression vs. FOM | Inference (ms) | Mean $T$ RMSE ($^\circ\text{C}$) | Test 2–4 $|\mathbf{u}|$ Rel. $L_2$ (%) | Test 1 ($0.5\text{ L/min}$) $|\mathbf{u}|$ Rel. $L_2$ (%) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **POD-RBF (Scaled MQ, $\epsilon = 2.50$)** | **15.4** | **7.3×** | **4.3** | 0.034 | **0.202%** | **3.85%** |
| POD + Bicubic Grid | 15.4 | 7.3× | 5.3 | 0.018 | 0.212% | 3.43% |
| POD + Bilinear Grid | 15.4 | 7.3× | 5.0 | 0.020 | 0.275% | 5.36% |
| Direct Full-Mesh Bilinear (No POD) | 112.2 | 1.0× | 12.3 | 0.020 | 0.275% | 5.36% |
| Direct Full-Mesh Quad. Regression | 16.0 | 7.0× | 6.7 | 0.075 | 0.637% | 6.37% |

POD-RBF achieves **7.3× memory compression** and **2.9× faster inference** than direct full-mesh bilinear interpolation, delivers the lowest operating-window velocity error ($0.202\%$), outperforms quadratic regression by **2.2× in temperature** and **3.1× in operating-window velocity**, and—unlike Cartesian grid splines—generalizes directly to scattered/unstructured parameter sampling.

![Figure R6: Comparison of POD-RBF Against Simpler Interpolation and Regression Methods](results_2_4/fig6_surrogate_method_comparison.png)  
*Figure R6. Comparison of POD-RBF against POD-Bicubic, POD-Bilinear, Direct Full-Mesh Bilinear, and Direct Full-Mesh Quadratic Regression in (a) velocity accuracy, (b) temperature accuracy, and (c) online RAM footprint and inference speed.*

### R3-9. Pipeline Error Propagation & Uncertainty Analysis (#9)
> *Determine the impact of measurement uncertainties and errors in the reconstruction of velocity and temperature fields on the final oxygen concentration estimate.*

**Response:**  
We implemented a **Monte Carlo error propagation analysis** ($N_{\text{MC}} = 2{,}000$ draws per point across all 20 validation points in `surrogate_analysis_2_4.py`) following ISO GUM Type B rectangular distributions for the physical sensor datasheets ($\delta T_s \sim \mathcal{U}[-0.5, +0.5]\ ^\circ\text{C}$, $\delta Q_s \sim \mathcal{U}[-0.02 Q, +0.02 Q]$) and Gaussian distributions for operating-window POD-RBF errors ($\delta T_r \sim \mathcal{N}(0, 0.035^2)$, $\delta V_r \sim \mathcal{N}(0, (0.002 V)^2)$):
$$\sigma_{\text{DO}, i} = \text{SD}\!\left(\widehat{\text{DO}}\!\left(T_{\text{loc}, i} + \frac{\partial T}{\partial T_{\text{in}}}\delta T_s + \delta T_r,\; V_{\text{loc}, i} + \frac{\partial V}{\partial Q_{\text{in}}}\delta Q_s + \delta V_r\right)\right)$$
Results (**Figure R5**):
* **POD-RBF reconstruction error contribution:** $0.004\text{ mg/L}$ ($1\sigma$, negligible)
* **Physical sensor datasheet tolerance contribution ($\pm 0.5\ ^\circ\text{C}$, $\pm 2\%\ Q$):** $0.031\text{ mg/L}$ ($1\sigma$)
* **Combined propagated input + ROM uncertainty:** **$0.032\text{ mg/L}$** (max $0.049\text{ mg/L}$ at `Loc 4`)
* **Observed spatial validation RMSE:** $0.189\text{ mg/L}$ (well below the BLE-9100 $\pm 0.45\text{ mg/L}$ accuracy spec), proving that **empirical spatial DO-mapping discrepancy dominates over POD-RBF and sensor propagation by > 5×**.

![Figure R5: Uncertainty Propagation Through the Digital Twin Pipeline](results_2_4/fig5_uncertainty_propagation.png)  
*Figure R5. (a) Pipeline uncertainty budget comparing POD-RBF, sensor tolerances, combined Monte Carlo propagation, observed DO RMSE, and BLE-9100 accuracy; (b) propagated $1\sigma$ uncertainty vs. measured MAE across `Loc 1`–`Loc 4`.*

### R3-10. Hazard & Threshold Detection Near 5.0 mg/L (#10)
**Response:**  
Addressed in **R1-8** (verified automated alarm firing in `test_digital_twin.py` when $\text{DO} < 5.0\text{ mg/L}$) and **R1-11** (explicit audit of the `[5.69, 6.96] mg/L` validation range: 0 false alarms, with future hypoxia-depletion testing explicitly noted as a limitation).

### R3-11. Input-Limiting Algorithm & Emergency/Out-of-Range Handling (#11)
**Response:**  
Addressed in **R1-7(d)** and **R1-8**: Algorithm 2 now strictly clips surrogate inputs to $Q \in [2.0, 5.0]\text{ L/min}$ and $T \in [24.0, 30.0]\ ^\circ\text{C}$, retains unclipped raw telemetry for Algorithm 3 emergency alarms, flags out-of-domain and stale/disconnected telemetry on the dashboard banner, and is verified by `test_digital_twin.py`.

### R3-12 & R3-13. Open-Source Scope, Licensing, Reproducibility & Conclusions (#12, #13)
**Response:**  
Addressed in **R1-1** and **R1-13**: added MIT `LICENSE`, separated proprietary offline ANSYS Fluent from open-source online Python, provided complete reproducible scripts (`surrogate_analysis_2_4.py`, `test_digital_twin.py`), archived `Do_Validation_DataSet.csv`, updated `README.md`, and restricted all conclusions strictly to the demonstrated bench-scale, clean-water, steady-state scope.
