# Supplementary Material

**Manuscript Title:** *A Sensor-Connected, Steady-State Surrogate and Open-Source Online Digital Twin Interface for Real-Time Aquarium Water Quality Monitoring*
**Authors:** Lion Singto Ruehle, Soe Pyae Aung, Phakkawat Angsrisuraporn, Jatuporn Thongsri\*
**Repository (MIT Licensed):** https://github.com/lion000800-dot/DT--Accq-Tank

> All tables and 300-DPI figures in this Supplementary Material are reproducibly generated from the archived ANSYS Fluent snapshots, `DOexp.csv`, and `Do_Validation_DataSet.csv` by executing `python surrogate_analysis_2_4.py` and verified via `python test_digital_twin.py`.

---

## Section S1. Parameter Scaling, RBF Shape Parameter Calibration, and Kernel Sensitivity

Input parameters $(T, Q)$ spanning the 42-case offline training domain ($T \in [24, 30]\ ^\circ\text{C}$, $Q \in [0, 5]\text{ L/min}$) are min–max normalized to the dimensionless unit square $[0, 1]^2$:

$$\hat{T} = \frac{T - 24.0}{6.0}, \qquad \hat{Q} = \frac{Q}{5.0}$$

Multiquadric Radial Basis Function (RBF) networks are evaluated using SciPy's parameterization $\phi(r) = \sqrt{(r/\varepsilon_{\text{scipy}})^2 + 1}$, which is algebraically identical to the textbook multiquadric form $\phi(r) = \sqrt{1 + (\epsilon r)^2}$ with $\epsilon = 1 / \varepsilon_{\text{scipy}}$. Selecting $\varepsilon_{\text{scipy}} = 0.40$ ($\epsilon = 2.50$) minimizes combined interior Leave-One-Out Cross-Validation (LOOCV, $n = 20$ interior points) error while preserving well-conditioned linear systems ($\kappa(\mathbf{A}) = 5.38 \times 10^5 < 10^7$).

![Figure S1: Sensitivity to Parameter Scaling and Multiquadric RBF Shape Parameter](results_2_4/fig2_rbf_scaling_epsilon.png)
*Figure S1. Interior LOOCV and independent CFD test errors (Test 1–4) as a function of the scaled multiquadric RBF shape parameter on $[0, 1]^2$ ($\varepsilon_{\text{scipy}} = 0.40$, $\epsilon = 2.50$).*

**Table S1.** Comparison of unscaled vs. $[0, 1]^2$-scaled RBF configurations, multiquadric shape parameter sweep, and alternative kernels ($r_T = 8$, $r_U = 5$).

| Configuration | Scaled | $\varepsilon_{\text{scipy}}$ | $\epsilon = 1/\varepsilon_{\text{scipy}}$ | $\kappa(\mathbf{A})$ | LOOCV $T$ RMSE ($^\circ\text{C}$) | LOOCV $|\mathbf{u}|$ Rel. $L_2$ (%) | Test 1 ($0.5$) $|\mathbf{u}|$ (%) | Mean Test 1–4 $|\mathbf{u}|$ (%) |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original (unscaled, r=8, MQ default) | No | 0.845 | 1.18 | 4.00e+03 | 0.0648 | 0.9855 | 11.51 | 3.06 |
| Scaled [0,1]^2 (r_T=8, r_U=5, MQ default) | Yes | 0.154 | 6.48 | 4.18e+03 | 0.0594 | 0.7204 | 11.49 | 3.06 |
| Scaled MQ (eps=0.05) | Yes | 0.050 | 20.00 | 6.85e+02 | 0.1427 | 1.5994 | 15.05 | 3.97 |
| Scaled MQ (eps=0.10) | Yes | 0.100 | 10.00 | 1.56e+03 | 0.0956 | 1.1362 | 14.12 | 3.73 |
| Scaled MQ (eps=0.15) | Yes | 0.150 | 6.67 | 3.86e+03 | 0.0626 | 0.7601 | 11.71 | 3.12 |
| Scaled MQ (eps=0.20) | Yes | 0.200 | 5.00 | 1.00e+04 | 0.0419 | 0.4792 | 9.20 | 2.48 |
| Scaled MQ (eps=0.30) | Yes | 0.300 | 3.33 | 7.24e+04 | 0.0286 | 0.1629 | 5.54 | 1.54 |
| Scaled MQ (eps=0.40) | Yes | 0.400 | 2.50 | 5.38e+05 | 0.0354 | 0.1175 | 3.85 | 1.11 |
| Scaled MQ (eps=0.50) | Yes | 0.500 | 2.00 | 3.92e+06 | 0.0441 | 0.1021 | 3.34 | 0.99 |
| Scaled MQ (eps=0.75) | Yes | 0.750 | 1.33 | 4.38e+08 | 0.0581 | 0.0389 | 3.32 | 0.99 |
| Scaled MQ (eps=1.00) | Yes | 1.000 | 1.00 | 3.04e+10 | 0.0636 | 0.0129 | 3.40 | 1.02 |
| Scaled MQ (eps=1.50) | Yes | 1.500 | 0.67 | 3.56e+13 | 0.0666 | 0.0020 | 3.49 | 1.05 |
| Scaled thin_plate | Yes | 0.154 | 6.48 | 4.54e+02 | 0.1511 | 1.6720 | 30.28 | 7.79 |
| Scaled cubic | Yes | 0.154 | 6.48 | 2.09e+04 | 0.0264 | 0.2174 | 7.36 | 1.99 |
| Scaled linear | Yes | 0.154 | 6.48 | 3.36e+02 | 0.2138 | 2.1329 | 12.31 | 3.30 |
| Scaled quintic | Yes | 0.154 | 6.48 | 4.80e+05 | 0.0424 | 0.2182 | 3.42 | 1.01 |

## Section S2. DO Calibration Grid Audit, Flow-Supply Non-Uniqueness, and Extrapolation Fix

The experimental calibration file `DOexp.csv` forms a $7 \times 11$ tensor grid across $T \in \{24, \dots, 30\}\ ^\circ\text{C}$ and 11 non-uniform speeds formed by concatenating **Point 1** ($Q = 0\text{--}5\text{ L/min}$, $V \in [0, 0.01593]\text{ m/s}$, low-speed wall zone) and **Point 2** ($Q = 1\text{--}5\text{ L/min}$, $V \in [0.04315, 0.21883]\text{ m/s}$, high-speed zone), leaving an unsampled interval $(0.01593, 0.04315)\text{ m/s}$. Two critical properties were identified and resolved:

1. **Boundary-supply seam drop (Table S2a):** Moving from `(Point 1, Q = 5 L/min)` to `(Point 2, Q = 1 L/min)` yields a negative DO drop ($-0.01$ to $-0.16\text{ mg/L}$) at every temperature despite a 2.7× increase in local speed, confirming that bulk aeration supply $Q$ shifts DO independently of local speed. At fixed $Q$, however, DO increases strictly monotonically from Point 1 to Point 2 ($+0.26$ to $+1.36\text{ mg/L}$).
2. **High-speed cubic extrapolation blow-up (Table S2b):** Up to $3.83\%$ of CFD mesh nodes at $Q = 5\text{ L/min}$ exceed $V_{\max,\text{cal}} = 0.21883\text{ m/s}$ (reaching $0.716\text{ m/s}$ in the inlet jet). Unbounded cubic extrapolation (`M0`) drops to $-96.30\text{ mg/L}$ ($2.50\%$ of nodes clipped to $0.0\text{ mg/L}$). Domain-clamped monotone 2D PCHIP (`M1`) bounded by $[0, \text{DO}_{\text{sat}}(T)]$ eliminates all unphysical extrapolation artifacts.

![Figure S2: DO Interpolation Grid Structure, Extrapolation Audit, and Flow-Supply Effect](results_2_4/fig3_do_grid_and_extrapolation.png)
*Figure S2. (a) `DOexp.csv` calibration grid for Point 1 and Point 2, (b) elimination of unbounded cubic extrapolation past $0.219\text{ m/s}$ using bounded PCHIP (`M1`) and supply-aware $f(T, Q, V)$ (`M2`), and (c) seam drop vs. fixed-flow monotonicity across $24\text{--}30\ ^\circ\text{C}$.*

**Table S2a.** Point 1 ($Q=5$) to Point 2 ($Q=1$) seam drop vs. fixed-$Q$ monotonicity across $24\text{--}30\ ^\circ\text{C}$.

| $T$ ($^\circ\text{C}$) | Point 1 ($Q=5$, $V=0.0159$) | Point 2 ($Q=1$, $V=0.0432$) | Seam $\Delta\text{DO}$ (mg/L) | Min Fixed-$Q$ Gain (mg/L) | Max Fixed-$Q$ Gain (mg/L) | $\text{DO}_{\text{sat}}(T)$ (mg/L) |
| :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 6.80 | 6.64 | -0.16 | +0.26 | +0.73 | 8.42 |
| 25 | 6.54 | 6.50 | -0.04 | +0.39 | +0.77 | 8.26 |
| 26 | 6.48 | 6.37 | -0.11 | +0.40 | +0.87 | 8.11 |
| 27 | 6.33 | 6.27 | -0.06 | +0.39 | +1.00 | 7.97 |
| 28 | 6.25 | 6.10 | -0.15 | +0.35 | +1.11 | 7.83 |
| 29 | 6.13 | 6.00 | -0.13 | +0.37 | +1.23 | 7.69 |
| 30 | 5.92 | 5.91 | -0.01 | +0.46 | +1.36 | 7.56 |

**Table S2b.** High-velocity jet extrapolation audit at $T = 27\ ^\circ\text{C}$ across $Q = 0\text{--}5\text{ L/min}$ ($N = 87{,}573$ nodes).

| $Q$ (L/min) | CFD $V_{\max}$ (m/s) | Nodes $> V_{\max,\text{cal}}$ (%) | `M0` Raw $< 0$ (%) | `M0` Raw Min (mg/L) | `M1` Bounded Range (mg/L) | `M2` Supply-Aware Range (mg/L) |
| :---: | ---: | ---: | ---: | ---: | :---: | :---: |
| 0 | 0.0000 | 0.00% | 0.00% | 3.91 | [3.91, 4.19] | [3.91, 4.19] |
| 1 | 0.1531 | 0.00% | 0.00% | 3.91 | [3.91, 6.76] | [3.91, 6.29] |
| 2 | 0.2949 | 1.66% | 0.00% | 3.91 | [3.91, 6.79] | [3.91, 6.51] |
| 3 | 0.4359 | 2.58% | 0.51% | -6.23 | [3.91, 6.79] | [3.91, 6.66] |
| 4 | 0.5755 | 3.22% | 2.00% | -36.83 | [3.91, 6.79] | [3.91, 6.79] |
| 5 | 0.7163 | 3.83% | 2.50% | -96.30 | [3.91, 6.79] | [3.91, 6.83] |

## Section S3. Comparative Benchmark: POD-RBF vs. Simpler Interpolation and Regression Methods

To evaluate whether POD-RBF provides concrete advantages over simpler interpolation or regression baselines (Reviewer #3, Comment #8), five full-3D field reconstruction methods were benchmarked on `Test 1`–`Test 4` for accuracy, memory footprint, compression ratio, and online inference speed.

![Figure S3: Comparison of POD-RBF Against Simpler Interpolation and Regression Methods](results_2_4/fig6_surrogate_method_comparison.png)
*Figure S3. Comparison of POD-RBF against POD-Bicubic, POD-Bilinear, Direct Full-Mesh Bilinear, and Direct Full-Mesh Quadratic Regression in (a) velocity error, (b) temperature RMSE, and (c) online RAM footprint and inference time.*

**Table S3.** Quantitative comparison of POD-RBF against simpler modal and non-POD full-mesh surrogates.

| Method | Online RAM (MB) | Compression | Inference (ms) | Mean $T$ RMSE ($^\circ\text{C}$) | Test 2–4 $|\mathbf{u}|$ Rel. $L_2$ (%) | Test 1 ($0.5$) $|\mathbf{u}|$ Rel. $L_2$ (%) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| POD-RBF (Scaled MQ) | 15.4 | 7.3× | 4.3 | 0.0341 | 0.202 | 3.85 |
| POD + Bicubic Grid | 15.4 | 7.3× | 5.3 | 0.0183 | 0.212 | 3.43 |
| POD + Bilinear Grid | 15.4 | 7.3× | 5.0 | 0.0195 | 0.275 | 5.36 |
| Direct Full-Mesh Bilinear | 112.2 | 1.0× | 12.3 | 0.0195 | 0.275 | 5.36 |
| Direct Full-Mesh Quad. Reg. | 16.0 | 7.0× | 6.7 | 0.0751 | 0.637 | 6.37 |

## Section S4. Boundary, Corner, and Volume-Weighted Field Errors Across All CFD Test Cases

Local polyhedral nodal volume weights were approximated as $w_i \propto d_{6,i}^3 / \sum_j d_{6,j}^3$ using the 6th-nearest-neighbor distance in `KDTree(coords)` to compute volume-weighted MAE, RMSE, and relative $L_2$ error across the full domain, STL boundaries, and tank corners ($\le 2.5\text{ cm}$ from bounding-box vertices).

**Table S4.** Complete unweighted and volume-weighted CFD ROM errors across all four Table 6 test cases and six spatial zones.

| Test Case | Zone | Nodes | $T$ $\text{MAE}_w$ ($^\circ\text{C}$) | $T$ $\text{RMSE}_w$ ($^\circ\text{C}$) | $|\mathbf{u}|$ $\text{MAE}_w$ (m/s) | $|\mathbf{u}|$ Unw. $L_2$ (%) | $|\mathbf{u}|$ Vol-Wtd $L_2$ (%) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| test1 (24.4°C, 0.5) | Full Domain | 87573 | 0.0590 | 0.0647 | 0.000165 | 3.85 | 7.00 |
| test1 (24.4°C, 0.5) | Inlet Boundary | 74 | 0.0621 | 0.0621 | 0.001301 | 2.46 | 2.46 |
| test1 (24.4°C, 0.5) | Outlet Boundary | 80 | 0.0870 | 0.0876 | 0.001746 | 3.39 | 3.65 |
| test1 (24.4°C, 0.5) | Solid Walls | 5301 | 0.0619 | 0.0619 | 0.000002 | 4.21 | 14.05 |
| test1 (24.4°C, 0.5) | Top Free Surface | 1304 | 0.0453 | 0.0463 | 0.000231 | 7.84 | 7.19 |
| test1 (24.4°C, 0.5) | Tank Corners (<=2.5 cm) | 3515 | 0.0590 | 0.0620 | 0.000103 | 3.57 | 6.56 |
| test2 (25.7°C, 2.6) | Full Domain | 87573 | 0.0046 | 0.0048 | 0.000031 | 0.32 | 0.35 |
| test2 (25.7°C, 2.6) | Inlet Boundary | 74 | 0.0048 | 0.0048 | 0.000365 | 0.13 | 0.13 |
| test2 (25.7°C, 2.6) | Outlet Boundary | 80 | 0.0038 | 0.0039 | 0.000400 | 0.15 | 0.16 |
| test2 (25.7°C, 2.6) | Solid Walls | 5301 | 0.0048 | 0.0048 | 0.000001 | 0.15 | 0.35 |
| test2 (25.7°C, 2.6) | Top Free Surface | 1304 | 0.0054 | 0.0054 | 0.000051 | 0.39 | 0.40 |
| test2 (25.7°C, 2.6) | Tank Corners (<=2.5 cm) | 3515 | 0.0048 | 0.0050 | 0.000024 | 0.14 | 0.26 |
| test3 (26.4°C, 3.58) | Full Domain | 87573 | 0.0314 | 0.0346 | 0.000034 | 0.14 | 0.20 |
| test3 (26.4°C, 3.58) | Inlet Boundary | 74 | 0.0089 | 0.0089 | 0.000157 | 0.04 | 0.04 |
| test3 (26.4°C, 3.58) | Outlet Boundary | 80 | 0.0345 | 0.0354 | 0.000263 | 0.10 | 0.09 |
| test3 (26.4°C, 3.58) | Solid Walls | 5301 | 0.0091 | 0.0092 | 0.000001 | 0.14 | 0.27 |
| test3 (26.4°C, 3.58) | Top Free Surface | 1304 | 0.0101 | 0.0110 | 0.000053 | 0.25 | 0.25 |
| test3 (26.4°C, 3.58) | Tank Corners (<=2.5 cm) | 3515 | 0.0261 | 0.0317 | 0.000024 | 0.11 | 0.18 |
| test4 (28.8°C, 4.38) | Full Domain | 87573 | 0.0246 | 0.0323 | 0.000047 | 0.14 | 0.25 |
| test4 (28.8°C, 4.38) | Inlet Boundary | 74 | 0.0183 | 0.0183 | 0.000068 | 0.02 | 0.02 |
| test4 (28.8°C, 4.38) | Outlet Boundary | 80 | 0.0088 | 0.0137 | 0.000240 | 0.06 | 0.06 |
| test4 (28.8°C, 4.38) | Solid Walls | 5301 | 0.0181 | 0.0182 | 0.000001 | 0.07 | 0.44 |
| test4 (28.8°C, 4.38) | Top Free Surface | 1304 | 0.0172 | 0.0182 | 0.000068 | 0.37 | 0.34 |
| test4 (28.8°C, 4.38) | Tank Corners (<=2.5 cm) | 3515 | 0.0265 | 0.0317 | 0.000033 | 0.15 | 0.24 |

## Section S5. Direct POD Singular-Value Spectrum and Retained Energy (Modes 1–15)

**Table S5.** Direct SVD singular values and cumulative energy fractions for Temperature ($\mathbf{S}_T$) and Velocity ($\mathbf{S}_U$) across the 42 training snapshots.

| Mode $r$ | $\sigma_r^{(T)}$ | Cum. Energy $E_r^{(T)}$ (%) | Uncaptured $1-E_r^{(T)}$ (%) | $\sigma_r^{(U)}$ | Cum. Energy $E_r^{(U)}$ (%) |
| :---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 51525.0731 | 99.984391 | 1.56e-02 | 1.2128e+02 | 99.950719 |
| 2 | 528.8639 | 99.994924 | 5.08e-03 | 2.4648e+00 | 99.992005 |
| 3 | 358.6998 | 99.999770 | 2.30e-04 | 1.0279e+00 | 99.999185 |
| 4 | 70.0314 | 99.999955 | 4.52e-05 | 3.0477e-01 | 99.999817 |
| 5 | 32.3945 | 99.999994 | 5.70e-06 | 1.6427e-01 | 100.000000 |
| 6 | 11.2982 | 99.999999 | 8.94e-07 | 6.5713e-13 | 100.000000 |
| 7 | 4.3300 | 100.000000 | 1.88e-07 | 3.2612e-13 | 100.000000 |
| 8 | 1.8207 | 100.000000 | 6.28e-08 | 1.0417e-13 | 100.000000 |
| 9 | 1.2909 | 100.000000 | 2.22e-11 | 4.2699e-14 | 100.000000 |
| 10 | 0.0089 | 100.000000 | 1.92e-11 | 2.8823e-14 | 100.000000 |
| 11 | 0.0047 | 100.000000 | 1.84e-11 | 1.0019e-14 | 100.000000 |
| 12 | 0.0046 | 100.000000 | 1.76e-11 | 1.0019e-14 | 100.000000 |
| 13 | 0.0046 | 100.000000 | 1.68e-11 | 1.0019e-14 | 100.000000 |
| 14 | 0.0045 | 100.000000 | 1.60e-11 | 1.0019e-14 | 100.000000 |
| 15 | 0.0045 | 100.000000 | 1.53e-11 | 1.0019e-14 | 100.000000 |

## Section S6. Software Reproducibility and Automated Verification Suite

All online Python code is distributed under the MIT License (`LICENSE`). After installing dependencies (`pip install -r requirements.txt`), reviewers can reproduce all diagnostic tables, figures, and automated operational checks without physical sensor hardware:

```powershell
# 1. Reproduce all Section 2.4, 3.3, 3.4, and 3.5 CSV tables and 300-DPI figures
python surrogate_analysis_2_4.py

# 2. Run automated headless unit tests (Algorithm 2 clipping, Algorithm 3 alarms,
#    stale-data timeout, serial disconnect fault, bounded DO, 20-point dataset)
python test_digital_twin.py

# 3. Launch the interactive PyQt5 / PyVista Digital Twin dashboard
python "Digital Twin Acq4.py"
```
