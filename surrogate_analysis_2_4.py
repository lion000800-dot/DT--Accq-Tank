"""
Section 2.4 Surrogate Formulation & Algorithm Diagnostics
=========================================================
Addresses Reviewer #1 comments on Section 2.4 of the Aquarium Digital Twin manuscript:
  1. POD singular-value spectrum & retained-energy fractions (raw and mean-centered)
     for Temperature (S_T) and Velocity (S_U).
  2. Parameter scaling (raw vs. [0, 1]^2 min-max normalization) and RBF shape parameter
     (epsilon) / kernel sensitivity via Leave-One-Out Cross-Validation (LOOCV) and
     independent ANSYS Fluent test snapshots (test1.csv - test4.csv).
  3. Construction and numerical audit of the DOexp.csv interpolation grid, including:
     - Point 1 vs. Point 2 concatenation structure and unsampled velocity gap,
     - Non-monotonic seam between (Point 1, Q=5) and (Point 2, Q=1) proving why
       global aeration supply Q shifts DO independently of local speed V,
     - Severe cubic-extrapolation failure above V_max = 0.21883 m/s (jet region).
  4. Comparison of DO surrogate formulations & baselines:
     - M0: Original unbounded cubic RegularGridInterpolator DO = f(T, V) + max(0, .)
     - M1: Domain-clamped monotone PCHIP DO = f(T, V)
     - M2: Supply-aware bounded DO = f(T, Q, V) (separating bulk Q supply from local V)
     - M3: Flow-temperature baseline DO = f(T, Q) (no CFD velocity)
     - M4: Temperature-only baseline DO = f(T) + Benson-Krause saturation reference
     Includes leave-one-location-out transfer test (Point 1 <-> Point 2) and optional
     independent experimental validation via --val-csv / --val-xlsx.

Usage:
    python surrogate_analysis_2_4.py
    python surrogate_analysis_2_4.py --val-csv DO_Validation_Results.csv
    python surrogate_analysis_2_4.py --val-xlsx DO_Validation_Results.xlsx
"""

import argparse
import json
import os
import time
from itertools import product

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator, Rbf, RegularGridInterpolator
from scipy.linalg import svd
from scipy.spatial import KDTree
from scipy import stats


# ---------------------------------------------------------------------------
# 1. DATA LOADING UTILITIES
# ---------------------------------------------------------------------------
def load_ansys_csv(path, cols):
    """Load an ANSYS Fluent CSV export starting from the 'Node Number' header."""
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()
    start = next(i for i, line in enumerate(lines) if "Node" in line)
    df = pd.read_csv(path, skiprows=start)
    df.columns = [c.strip() for c in df.columns]
    return df[cols].apply(pd.to_numeric, errors="coerce").dropna()


def load_training_snapshots(base_dir="."):
    """Load geometry and all 42 training snapshots (T in 24..30 C, Q in 0..5 L/min)."""
    t_axis = np.linspace(24.0, 30.0, 7)
    q_axis = np.linspace(0.0, 5.0, 6)
    params_train = np.array(list(product(t_axis, q_axis)), dtype=float)

    df_geo = load_ansys_csv(
        os.path.join(base_dir, "exportgeometry.csv"),
        ["Node Number", "X [ m ]", "Y [ m ]", "Z [ m ]"],
    ).sort_values("Node Number")
    coords = df_geo[["X [ m ]", "Y [ m ]", "Z [ m ]"]].values

    cols = [
        "Node Number",
        "Temperature [ C ]",
        "Velocity u [ m s^-1 ]",
        "Velocity v [ m s^-1 ]",
        "Velocity w [ m s^-1 ]",
    ]
    snaps = {"T": [], "u": [], "v": [], "w": []}
    for i in range(1, 43):
        df_p = load_ansys_csv(os.path.join(base_dir, f"export{i}.csv"), cols)
        merged = pd.merge(df_geo, df_p, on="Node Number").sort_values("Node Number")
        snaps["T"].append(merged["Temperature [ C ]"].values)
        snaps["u"].append(merged["Velocity u [ m s^-1 ]"].values)
        snaps["v"].append(merged["Velocity v [ m s^-1 ]"].values)
        snaps["w"].append(merged["Velocity w [ m s^-1 ]"].values)

    S_T = np.array(snaps["T"]).T  # (N, 42)
    S_U = np.vstack([
        np.array(snaps["u"]).T,
        np.array(snaps["v"]).T,
        np.array(snaps["w"]).T,
    ])  # (3N, 42)
    return coords, df_geo, params_train, S_T, S_U


def load_test_snapshots(df_geo, S_U_train, base_dir="."):
    """Load test1.csv..test4.csv and infer their exact (T_in, Q_in) parameters."""
    # Infer Q using the mean velocity magnitude across the domain compared to Q=0..5
    N = len(df_geo)
    ref_vmeans = []
    for q in range(6):
        u = S_U_train[:N, q]
        v = S_U_train[N:2 * N, q]
        w = S_U_train[2 * N:, q]
        ref_vmeans.append(float(np.mean(np.sqrt(u**2 + v**2 + w**2))))
    ref_qs = np.arange(6, dtype=float)

    # Also infer exact inlet T from the extreme temperature away from ambient 25 C
    cols = [
        "Node Number",
        "Temperature [ C ]",
        "Velocity u [ m s^-1 ]",
        "Velocity v [ m s^-1 ]",
        "Velocity w [ m s^-1 ]",
    ]
    # Known exact ANSYS test parameters from Table 6 of Manuscript_DAS (2).docx:
    # test1: T=24.4 C, Q=0.5 L/min; test2: T=25.7 C, Q=2.6 L/min;
    # test3: T=26.4 C, Q=3.583 L/min; test4: T=28.8 C, Q=4.379 L/min
    known_params = {
        "test1.csv": (24.4, 0.5),
        "test2.csv": (25.7, 2.6),
        "test3.csv": (26.4, 3.583),
        "test4.csv": (28.8, 4.379),
    }

    tests = []
    for fname in ["test1.csv", "test2.csv", "test3.csv", "test4.csv"]:
        fpath = os.path.join(base_dir, fname)
        if not os.path.exists(fpath):
            continue
        df_p = load_ansys_csv(fpath, cols)
        merged = pd.merge(df_geo, df_p, on="Node Number").sort_values("Node Number")
        T_true = merged["Temperature [ C ]"].values
        U_true = np.column_stack([
            merged["Velocity u [ m s^-1 ]"].values,
            merged["Velocity v [ m s^-1 ]"].values,
            merged["Velocity w [ m s^-1 ]"].values,
        ])
        Vmag_true = np.linalg.norm(U_true, axis=1)
        q_inferred = float(np.interp(np.mean(Vmag_true), ref_vmeans, ref_qs))
        t_param, q_param = known_params[fname]
        tests.append({
            "name": fname,
            "T_param": t_param,
            "Q_param": q_param,
            "Q_inferred_from_Vmean": q_inferred,
            "T_true": T_true,
            "U_true": U_true,
            "Vmag_true": Vmag_true,
        })
    return tests


def load_do_table(csv_path="DOexp.csv"):
    """Parse DOexp.csv and separate Point 1 (Q=0..5) and Point 2 (Q=1..5) measurements."""
    df = pd.read_csv(csv_path, header=None)
    v_vals = df.iloc[1, 2:].astype(float).values  # length 11
    t_vals = df.iloc[2:, 1].astype(float).values  # length 7 (24..30)
    z_data = df.iloc[2:, 2:].astype(float).values  # shape (7, 11)

    # Columns 0..5 of z_data -> Point 1 at Q = [0, 1, 2, 3, 4, 5]
    # Columns 6..10 of z_data -> Point 2 at Q = [1, 2, 3, 4, 5] (shares Q=0 stagnant state)
    p1_v = v_vals[:6]
    p2_v_nonzero = v_vals[6:]
    p2_v = np.r_[0.0, p2_v_nonzero]

    do_p1 = z_data[:, :6]  # (7, 6) for Q = 0..5
    do_p2 = np.column_stack([z_data[:, 0], z_data[:, 6:]])  # (7, 6) for Q = 0..5
    q_vals = np.arange(6, dtype=float)

    return {
        "t_vals": t_vals,
        "v_vals": v_vals,
        "z_data": z_data,
        "q_vals": q_vals,
        "p1_v": p1_v,
        "p2_v": p2_v,
        "do_p1": do_p1,
        "do_p2": do_p2,
    }


def do_saturation_benson_krause(T_celsius):
    """Freshwater DO equilibrium saturation [mg/L] at 1 atm (Benson & Krause, 1984)."""
    Tk = np.asarray(T_celsius, dtype=float) + 273.15
    ln_c = (
        -139.34411
        + 1.575701e5 / Tk
        - 6.642308e7 / (Tk**2)
        + 1.243800e10 / (Tk**3)
        - 8.621949e11 / (Tk**4)
    )
    return np.exp(ln_c)


# ---------------------------------------------------------------------------
# 2. MODULE 1: POD SINGULAR-VALUE SPECTRUM & RETAINED ENERGY (DIRECT POD)
# ---------------------------------------------------------------------------
def analyze_svd_spectrum(S_T, S_U, out_dir):
    _, sT, _ = svd(S_T, full_matrices=False)
    _, sU, _ = svd(S_U, full_matrices=False)

    def energy_stats(s):
        e = s**2
        tot = np.sum(e)
        cum = np.cumsum(e) / tot
        return s / s[0], (e / tot) * 100.0, cum * 100.0, (1.0 - cum) * 100.0

    nT, eT, cT, dT = energy_stats(sT)
    nU, eU, cU, dU = energy_stats(sU)

    modes = np.arange(1, len(sT) + 1)
    df_svd = pd.DataFrame({
        "mode_r": modes,
        "sigma_T": sT,
        "norm_sigma_T": nT,
        "mode_energy_T_pct": eT,
        "cum_energy_T_pct": cT,
        "uncaptured_energy_T_pct": dT,
        "sigma_U": sU,
        "norm_sigma_U": nU,
        "mode_energy_U_pct": eU,
        "cum_energy_U_pct": cU,
        "uncaptured_energy_U_pct": dU,
    })
    df_svd.to_csv(os.path.join(out_dir, "svd_spectrum.csv"), index=False)

    rank_U_exact = int(np.sum(sU > 1e-10 * sU[0]))

    # Publication-ready 2x2 POD figure (clean direct POD, plain-English titles & legends)
    fig, axs = plt.subplots(2, 2, figsize=(12.2, 8.6), dpi=300)

    # (a) Temperature singular values
    axs[0, 0].semilogy(modes[:20], np.maximum(sT[:20], 1e-16), "o-", color="#C0392B", linewidth=1.8, markersize=5.5, label="Temperature singular values")
    axs[0, 0].axvline(8, color="#2C3E50", linestyle="--", linewidth=1.5, label="Retained modes ($r_T = 8$)")
    axs[0, 0].set_title("(a) Temperature POD Singular Values", fontsize=11.5, fontweight="bold")
    axs[0, 0].set_xlabel("POD Mode Index", fontsize=10)
    axs[0, 0].set_ylabel("Singular Value $\\sigma_r$", fontsize=10)
    axs[0, 0].set_xticks(range(2, 21, 2))
    axs[0, 0].grid(True, which="both", alpha=0.25)
    axs[0, 0].legend(fontsize=9, frameon=True)

    # (b) Velocity singular values
    axs[0, 1].semilogy(modes[:20], np.maximum(sU[:20], 1e-16), "o-", color="#1F618D", linewidth=1.8, markersize=5.5, label="Velocity singular values")
    axs[0, 1].axvline(rank_U_exact, color="#1F618D", linestyle="--", linewidth=1.5, label=f"Exact rank ($r_U = {rank_U_exact}$)")
    axs[0, 1].axvline(8, color="#E67E22", linestyle=":", linewidth=1.5, label="Original truncation ($r = 8$, 3 zero modes)")
    axs[0, 1].set_title("(b) Velocity POD Singular Values", fontsize=11.5, fontweight="bold")
    axs[0, 1].set_xlabel("POD Mode Index", fontsize=10)
    axs[0, 1].set_ylabel("Singular Value $\\sigma_r$", fontsize=10)
    axs[0, 1].set_xticks(range(2, 21, 2))
    axs[0, 1].grid(True, which="both", alpha=0.25)
    axs[0, 1].legend(fontsize=9, frameon=True)

    # (c) Temperature uncaptured energy (1 - E_r)
    axs[1, 0].semilogy(modes[:15], np.maximum(dT[:15], 1e-14), "o-", color="#C0392B", linewidth=1.8, markersize=5.5, label="Uncaptured energy $(1 - E_r)$")
    axs[1, 0].axvline(8, color="#2C3E50", linestyle="--", linewidth=1.5, label="Selected $r_T = 8$ ($E_8 > 99.9999\\%$)")
    axs[1, 0].axhline(0.01, color="#566573", linestyle="-.", linewidth=1.1, label="99.99% energy threshold")
    axs[1, 0].set_title("(c) Temperature Energy Deficit by Retained Modes", fontsize=11.5, fontweight="bold")
    axs[1, 0].set_xlabel("Number of Retained Modes ($r$)", fontsize=10)
    axs[1, 0].set_ylabel("Uncaptured Energy (%)", fontsize=10)
    axs[1, 0].set_xticks(range(1, 16, 2))
    axs[1, 0].grid(True, which="both", alpha=0.25)
    axs[1, 0].legend(fontsize=9, frameon=True)

    # (d) Velocity uncaptured energy (1 - E_r)
    axs[1, 1].semilogy(modes[:15], np.maximum(dU[:15], 1e-14), "o-", color="#1F618D", linewidth=1.8, markersize=5.5, label="Uncaptured energy $(1 - E_r)$")
    axs[1, 1].axvline(rank_U_exact, color="#1F618D", linestyle="--", linewidth=1.5, label=f"Selected $r_U = {rank_U_exact}$ ($E_5 = 100.000\\%$)")
    axs[1, 1].axhline(0.01, color="#566573", linestyle="-.", linewidth=1.1, label="99.99% energy threshold")
    axs[1, 1].set_title("(d) Velocity Energy Deficit by Retained Modes", fontsize=11.5, fontweight="bold")
    axs[1, 1].set_xlabel("Number of Retained Modes ($r$)", fontsize=10)
    axs[1, 1].set_ylabel("Uncaptured Energy (%)", fontsize=10)
    axs[1, 1].set_xticks(range(1, 16, 2))
    axs[1, 1].grid(True, which="both", alpha=0.25)
    axs[1, 1].legend(fontsize=9, frameon=True)

    fig.suptitle("POD Singular-Value Spectra and Retained Energy (42 Training Snapshots)", fontsize=13, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.97])
    plt.savefig(os.path.join(out_dir, "fig1_svd_spectrum_energy.png"), dpi=300)
    plt.close(fig)

    return {
        "r_T_recommended": 8,
        "r_U_recommended": rank_U_exact,
        "T_r1_energy_pct": float(cT[0]),
        "T_r8_energy_pct": float(cT[7]),
        "T_sigma8": float(sT[7]),
        "T_sigma9": float(sT[8]),
        "T_sigma10": float(sT[9]),
        "U_r1_energy_pct": float(cU[0]),
        "U_r5_energy_pct": float(cU[4]),
        "U_sigma5": float(sU[4]),
        "U_sigma6": float(sU[5]),
        "rank_U_exact": rank_U_exact,
    }


# ---------------------------------------------------------------------------
# 3. MODULE 2: PARAMETER SCALING, RBF SHAPE PARAMETER & TEST VALIDATION
# ---------------------------------------------------------------------------
def scale_params(params, t_bounds=(24.0, 30.0), q_bounds=(0.0, 5.0)):
    p = np.asarray(params, dtype=float)
    t_s = (p[:, 0] - t_bounds[0]) / (t_bounds[1] - t_bounds[0])
    q_s = (p[:, 1] - q_bounds[0]) / (q_bounds[1] - q_bounds[0])
    return np.column_stack([t_s, q_s])


class PODRBFModel:
    """Direct POD-RBF surrogate supporting parameter scaling and explicit RBF shape parameter."""

    def __init__(self, r_T=8, r_U=5, scale=True, function="multiquadric", epsilon=None):
        self.r_T = r_T
        self.r_U = r_U
        self.scale = scale
        self.function = function
        self.epsilon = epsilon
        self.t_bounds = (24.0, 30.0)
        self.q_bounds = (0.0, 5.0)

    def _transform(self, params):
        if self.scale:
            return scale_params(params, self.t_bounds, self.q_bounds)
        return np.asarray(params, dtype=float)

    def fit(self, params_train, S_T, S_U, precomputed_svd=None):
        self.N = S_T.shape[0]
        X = self._transform(params_train)

        if precomputed_svd is not None:
            self.Phi_T = precomputed_svd["U_T"][:, :self.r_T]
            Alpha_T = precomputed_svd["Alpha_T"][:self.r_T, :]
            self.Phi_U = precomputed_svd["U_U"][:, :self.r_U]
            Alpha_U = precomputed_svd["Alpha_U"][:self.r_U, :]
        else:
            U_T, _, _ = svd(S_T, full_matrices=False)
            self.Phi_T = U_T[:, :self.r_T]
            Alpha_T = self.Phi_T.T @ S_T

            U_U, _, _ = svd(S_U, full_matrices=False)
            self.Phi_U = U_U[:, :self.r_U]
            Alpha_U = self.Phi_U.T @ S_U

        kwargs = {"function": self.function}
        if self.epsilon is not None:
            kwargs["epsilon"] = self.epsilon

        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.rbf_T = [Rbf(X[:, 0], X[:, 1], Alpha_T[j, :], **kwargs) for j in range(self.r_T)]
            self.rbf_U = [Rbf(X[:, 0], X[:, 1], Alpha_U[j, :], **kwargs) for j in range(self.r_U)]
        self.used_epsilon = float(self.rbf_T[0].epsilon)
        self.cond_A = float(np.linalg.cond(self.rbf_T[0].A))
        return self

    def predict(self, T_in, Q_in):
        x = self._transform(np.array([[T_in, Q_in]]))[0]
        a_T = np.array([f(x[0], x[1]) for f in self.rbf_T])
        a_U = np.array([f(x[0], x[1]) for f in self.rbf_U])
        T_pred = self.Phi_T @ a_T
        U_pred = (self.Phi_U @ a_U).reshape(3, self.N).T
        Vmag_pred = np.linalg.norm(U_pred, axis=1)
        return T_pred, U_pred, Vmag_pred


def field_metrics(pred, true):
    diff = pred - true
    mae = float(np.mean(np.abs(diff)))
    rmse = float(np.sqrt(np.mean(diff**2)))
    denom = float(np.linalg.norm(true))
    rel_l2 = float(np.linalg.norm(diff) / denom * 100.0) if denom > 0 else 0.0
    max_abs = float(np.max(np.abs(diff)))
    return mae, rmse, rel_l2, max_abs


def analyze_rbf_scaling_and_epsilon(params_train, S_T, S_U, tests, out_dir):
    """Compare raw vs scaled RBF, sweep epsilon, evaluate interior LOOCV and test1..4.csv."""
    import warnings

    N = S_T.shape[0]
    U_T, _, _ = svd(S_T, full_matrices=False)
    U_U, _, _ = svd(S_U, full_matrices=False)

    precomp = {
        "U_T": U_T[:, :10],
        "Alpha_T": U_T[:, :10].T @ S_T,
        "U_U": U_U[:, :10],
        "Alpha_U": U_U[:, :10].T @ S_U,
    }

    U_norms = np.linalg.norm(S_U, axis=0)

    # Interior training indices: 25 <= T <= 29 and 1 <= Q <= 4 (20 interior points)
    interior_mask = (
        (params_train[:, 0] > 24.0) & (params_train[:, 0] < 30.0) &
        (params_train[:, 1] > 0.0) & (params_train[:, 1] < 5.0)
    )
    interior_idx = np.where(interior_mask)[0]

    def eval_config(label, r_T, r_U, scale, function, epsilon):
        model = PODRBFModel(
            r_T=r_T, r_U=r_U, scale=scale, function=function, epsilon=epsilon,
        ).fit(params_train, S_T, S_U, precomputed_svd=precomp)

        X_all = scale_params(params_train) if scale else params_train.copy()
        kwargs = {"function": function}
        if epsilon is not None:
            kwargs["epsilon"] = epsilon

        Alpha_T_loc = precomp["Alpha_T"][:r_T, :]
        Alpha_U_loc = precomp["Alpha_U"][:r_U, :]

        # Exact Parseval LOOCV in modal space
        loocv_T_rmse, loocv_U_rel = [], []
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for idx in interior_idx:
                keep = np.arange(len(params_train)) != idx
                X_tr, x_te = X_all[keep], X_all[idx]
                a_T_hat = np.array([Rbf(X_tr[:, 0], X_tr[:, 1], Alpha_T_loc[j, keep], **kwargs)(x_te[0], x_te[1]) for j in range(r_T)])
                a_U_hat = np.array([Rbf(X_tr[:, 0], X_tr[:, 1], Alpha_U_loc[j, keep], **kwargs)(x_te[0], x_te[1]) for j in range(r_U)])
                rmse_t = float(np.linalg.norm(a_T_hat - Alpha_T_loc[:, idx]) / np.sqrt(N))
                rel_u = float(np.linalg.norm(a_U_hat - Alpha_U_loc[:, idx]) / U_norms[idx] * 100.0)
                loocv_T_rmse.append(rmse_t)
                loocv_U_rel.append(rel_u)

        test_res = {}
        for tcase in tests:
            T_p, U_p, V_p = model.predict(tcase["T_param"], tcase["Q_param"])
            mae_t, rmse_t, rel_t, _ = field_metrics(T_p, tcase["T_true"])
            mae_v, rmse_v, rel_v, _ = field_metrics(V_p, tcase["Vmag_true"])
            test_res[tcase["name"]] = {
                "T_mae": mae_t, "T_rmse": rmse_t, "T_rel_l2": rel_t,
                "V_mae": mae_v, "V_rmse": rmse_v, "V_rel_l2": rel_v,
            }

        row = {
            "config": label,
            "scale": scale,
            "r_T": r_T,
            "r_U": r_U,
            "kernel": function,
            "epsilon_setting": "default" if epsilon is None else float(epsilon),
            "epsilon_scipy": model.used_epsilon,
            "epsilon_math_1_over_scipy": float(1.0 / model.used_epsilon) if model.used_epsilon > 0 else np.nan,
            "cond_A": model.cond_A,
            "loocv_T_rmse_C": float(np.mean(loocv_T_rmse)),
            "loocv_V_rel_l2_pct": float(np.mean(loocv_U_rel)),
            "mean_test_T_rmse_C": float(np.mean([v["T_rmse"] for v in test_res.values()])),
            "mean_test_V_rel_l2_pct": float(np.mean([v["V_rel_l2"] for v in test_res.values()])),
            "test1_0p5_V_rel_l2_pct": test_res.get("test1.csv", {}).get("V_rel_l2", np.nan),
            "test2_2p6_V_rel_l2_pct": test_res.get("test2.csv", {}).get("V_rel_l2", np.nan),
            "test3_3p6_V_rel_l2_pct": test_res.get("test3.csv", {}).get("V_rel_l2", np.nan),
            "test4_4p4_V_rel_l2_pct": test_res.get("test4.csv", {}).get("V_rel_l2", np.nan),
            "test1_0p5_T_rmse_C": test_res.get("test1.csv", {}).get("T_rmse", np.nan),
            "test2_2p6_T_rmse_C": test_res.get("test2.csv", {}).get("T_rmse", np.nan),
            "test3_3p6_T_rmse_C": test_res.get("test3.csv", {}).get("T_rmse", np.nan),
            "test4_4p4_T_rmse_C": test_res.get("test4.csv", {}).get("T_rmse", np.nan),
        }
        return row, model, test_res

    rows = []
    row_orig, model_orig, _ = eval_config("Original (unscaled, r=8, MQ default)", 8, 8, False, "multiquadric", None)
    rows.append(row_orig)

    row_scaled_def, _, _ = eval_config("Scaled [0,1]^2 (r_T=8, r_U=5, MQ default)", 8, 5, True, "multiquadric", None)
    rows.append(row_scaled_def)

    eps_grid = [0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.75, 1.00, 1.50]
    sweep_rows = []
    for eps in eps_grid:
        r_eps, _, _ = eval_config(f"Scaled MQ (eps={eps:.2f})", 8, 5, True, "multiquadric", eps)
        rows.append(r_eps)
        sweep_rows.append(r_eps)

    for kern in ["thin_plate", "cubic", "linear", "quintic"]:
        r_k, _, _ = eval_config(f"Scaled {kern}", 8, 5, True, kern, None)
        rows.append(r_k)

    df_rbf = pd.DataFrame(rows)
    df_rbf.to_csv(os.path.join(out_dir, "rbf_scaling_epsilon_study.csv"), index=False)

    # Pick optimal well-conditioned multiquadric epsilon (cond_A < 1e7)
    df_sweep = pd.DataFrame(sweep_rows)
    df_well = df_sweep[df_sweep["cond_A"] < 1e7].copy()
    if len(df_well) == 0:
        df_well = df_sweep.copy()
    score = (
        df_well["loocv_T_rmse_C"] / df_well["loocv_T_rmse_C"].min()
        + df_well["loocv_V_rel_l2_pct"] / df_well["loocv_V_rel_l2_pct"].min()
    )
    best_idx = int(score.idxmin())
    best_eps = float(df_sweep.loc[best_idx, "epsilon_scipy"])

    model_rec = PODRBFModel(
        r_T=8, r_U=5, scale=True, function="multiquadric", epsilon=best_eps
    ).fit(params_train, S_T, S_U, precomputed_svd=precomp)

    test_detail_rows = []
    for tcase in tests:
        for tag, mdl in [("Original_unscaled_r8", model_orig), (f"Scaled_rT8_rU5_eps{best_eps:.2f}", model_rec)]:
            t0 = time.perf_counter()
            T_p, U_p, V_p = mdl.predict(tcase["T_param"], tcase["Q_param"])
            dt_ms = (time.perf_counter() - t0) * 1000.0
            mae_t, rmse_t, rel_t, max_t = field_metrics(T_p, tcase["T_true"])
            mae_v, rmse_v, rel_v, max_v = field_metrics(V_p, tcase["Vmag_true"])
            test_detail_rows.append({
                "test_case": tcase["name"],
                "T_in_C": tcase["T_param"],
                "Q_in_Lmin": tcase["Q_param"],
                "model": tag,
                "T_MAE_C": mae_t,
                "T_RMSE_C": rmse_t,
                "T_RelL2_pct": rel_t,
                "T_MaxAbs_C": max_t,
                "V_MAE_ms": mae_v,
                "V_RMSE_ms": rmse_v,
                "V_RelL2_pct": rel_v,
                "V_MaxAbs_ms": max_v,
                "inference_ms": dt_ms,
            })
    df_tests = pd.DataFrame(test_detail_rows)
    df_tests.to_csv(os.path.join(out_dir, "test_cases_rom_validation.csv"), index=False)

    # Plot Fig 2: Clean RBF shape-parameter sensitivity
    fig, axs = plt.subplots(1, 2, figsize=(12.6, 5.0), dpi=300)

    axs[0].plot(df_sweep["epsilon_scipy"], df_sweep["loocv_T_rmse_C"], "o-", color="#C0392B", linewidth=1.8, label="Cross-validation (LOOCV)")
    axs[0].plot(df_sweep["epsilon_scipy"], df_sweep["mean_test_T_rmse_C"], "s--", color="#E67E22", linewidth=1.8, label="Independent CFD tests (Test 1–4)")
    axs[0].axvline(best_eps, color="#2C3E50", linestyle=":", linewidth=1.6, label=f"Selected ($\\varepsilon_{{\\mathrm{{scipy}}}}={best_eps:.2f}$, $\\epsilon={1/best_eps:.2f}$)")
    axs[0].axhline(row_orig["loocv_T_rmse_C"], color="#7F8C8D", linestyle="-.", linewidth=1.2, label="Original unscaled model (LOOCV)")
    axs[0].set_xscale("log")
    axs[0].set_title("(a) Temperature Interpolation Error", fontsize=11.5, fontweight="bold")
    axs[0].set_xlabel("SciPy RBF Shape Parameter $\\varepsilon_{\\mathrm{scipy}}$ on $[0, 1]^2$ ($\\epsilon = 1/\\varepsilon_{\\mathrm{scipy}}$)", fontsize=10)
    axs[0].set_ylabel("Temperature RMSE (°C)", fontsize=10)
    axs[0].grid(True, which="both", alpha=0.25)
    axs[0].legend(fontsize=8.5, frameon=True)

    axs[1].plot(df_sweep["epsilon_scipy"], df_sweep["loocv_V_rel_l2_pct"], "o-", color="#1F618D", linewidth=1.8, label="Cross-validation (LOOCV)")
    axs[1].plot(df_sweep["epsilon_scipy"], df_sweep["mean_test_V_rel_l2_pct"], "s--", color="#27AE60", linewidth=1.8, label="Mean of CFD tests (Test 1–4)")
    axs[1].plot(df_sweep["epsilon_scipy"], df_sweep["test1_0p5_V_rel_l2_pct"], "^:", color="#8E44AD", linewidth=1.8, label="Low-flow case (Test 1, $Q = 0.5$ L/min)")
    axs[1].axvline(best_eps, color="#2C3E50", linestyle=":", linewidth=1.6, label=f"Selected ($\\varepsilon_{{\\mathrm{{scipy}}}}={best_eps:.2f}$, $\\epsilon={1/best_eps:.2f}$)")
    axs[1].axhline(row_orig["loocv_V_rel_l2_pct"], color="#7F8C8D", linestyle="-.", linewidth=1.2, label="Original unscaled model (LOOCV)")
    axs[1].set_xscale("log")
    axs[1].set_title("(b) Velocity Interpolation Error", fontsize=11.5, fontweight="bold")
    axs[1].set_xlabel("SciPy RBF Shape Parameter $\\varepsilon_{\\mathrm{scipy}}$ on $[0, 1]^2$ ($\\epsilon = 1/\\varepsilon_{\\mathrm{scipy}}$)", fontsize=10)
    axs[1].set_ylabel("Global Relative $L_2$ Velocity Error (%)", fontsize=10)
    axs[1].grid(True, which="both", alpha=0.25)
    axs[1].legend(fontsize=8.5, frameon=True)

    fig.suptitle("Sensitivity to Parameter Scaling and Multiquadric RBF Shape Parameter", fontsize=13, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    plt.savefig(os.path.join(out_dir, "fig2_rbf_scaling_epsilon.png"), dpi=300)
    plt.close(fig)

    return {
        "original_epsilon_scipy_raw": float(row_orig["epsilon_scipy"]),
        "scaled_default_epsilon_scipy": float(row_scaled_def["epsilon_scipy"]),
        "optimal_scaled_epsilon_scipy": best_eps,
        "optimal_scaled_epsilon_math_sqrt_1_plus_eps_r_sq": float(1.0 / best_eps),
        "optimal_cond_A": float(df_sweep.loc[best_idx, "cond_A"]),
        "original_loocv_T_rmse_C": float(row_orig["loocv_T_rmse_C"]),
        "optimal_loocv_T_rmse_C": float(df_sweep.loc[best_idx, "loocv_T_rmse_C"]),
        "original_loocv_V_rel_l2_pct": float(row_orig["loocv_V_rel_l2_pct"]),
        "optimal_loocv_V_rel_l2_pct": float(df_sweep.loc[best_idx, "loocv_V_rel_l2_pct"]),
        "original_test1_0p5_V_rel_l2_pct": float(row_orig["test1_0p5_V_rel_l2_pct"]),
        "optimal_test1_0p5_V_rel_l2_pct": float(df_sweep.loc[best_idx, "test1_0p5_V_rel_l2_pct"]),
    }, model_rec


# ---------------------------------------------------------------------------
# 4. MODULE 3 & 4: DO SURROGATE MODELS, GRID AUDIT, & TRANSFER COMPARISON
# ---------------------------------------------------------------------------
class VectorizedPchip2D:
    """Fast, fully vectorized 2D tensor-product shape-preserving PCHIP interpolator (clamped to domain)."""

    def __init__(self, x_grid, y_grid, z_grid):
        self.x = np.asarray(x_grid, dtype=float)
        self.y = np.asarray(y_grid, dtype=float)
        self.z = np.asarray(z_grid, dtype=float)
        # Pre-fit 1D PCHIP along axis=1 (y) for all x rows simultaneously
        self._pchip_y = PchipInterpolator(self.y, self.z, axis=1)

    @staticmethod
    def _eval_pchip_1d_batch(x, Y, xq):
        """
        Evaluate 1D shape-preserving PCHIP along axis=0 of Y (shape: M x N)
        at query points xq (shape: N,), returning shape (N,).
        """
        M = len(x)
        h = np.diff(x)[:, None]  # (M-1, 1)
        delta = np.diff(Y, axis=0) / h  # (M-1, N)

        # Fritsch-Carlson interior slopes
        d = np.zeros_like(Y)
        if M > 2:
            same_sign = (delta[:-1] * delta[1:]) > 0
            w1 = 2.0 * h[1:] + h[:-1]
            w2 = h[1:] + 2.0 * h[:-1]
            denom = np.where(same_sign, w1 / np.where(same_sign, delta[:-1], 1.0) + w2 / np.where(same_sign, delta[1:], 1.0), 1.0)
            d[1:-1] = np.where(same_sign, (w1 + w2) / denom, 0.0)

        # One-sided endpoint slopes (SciPy PCHIP convention)
        def edge_slope(h0, h1, m0, m1):
            s = ((2.0 * h0 + h1) * m0 - h0 * m1) / (h0 + h1)
            s = np.where(np.sign(s) != np.sign(m0), 0.0, s)
            s = np.where((np.sign(m0) != np.sign(m1)) & (np.abs(s) > 3.0 * np.abs(m0)), 3.0 * m0, s)
            return s

        if M == 2:
            d[0] = delta[0]
            d[1] = delta[0]
        else:
            d[0] = edge_slope(h[0], h[1], delta[0], delta[1])
            d[-1] = edge_slope(h[-1], h[-2], delta[-1], delta[-2])

        # Locate intervals and evaluate cubic Hermite polynomial
        idx = np.clip(np.searchsorted(x, xq, side="right") - 1, 0, M - 2)
        cols = np.arange(Y.shape[1])
        hk = x[idx + 1] - x[idx]
        t = (xq - x[idx]) / hk
        t2 = t * t
        t3 = t2 * t

        h00 = 2.0 * t3 - 3.0 * t2 + 1.0
        h10 = t3 - 2.0 * t2 + t
        h01 = -2.0 * t3 + 3.0 * t2
        h11 = t3 - t2

        return (
            h00 * Y[idx, cols]
            + h10 * hk * d[idx, cols]
            + h01 * Y[idx + 1, cols]
            + h11 * hk * d[idx + 1, cols]
        )

    def __call__(self, xq, yq):
        xq_c = np.clip(np.atleast_1d(np.asarray(xq, dtype=float)), self.x[0], self.x[-1])
        yq_c = np.clip(np.atleast_1d(np.asarray(yq, dtype=float)), self.y[0], self.y[-1])
        Y_at_yq = self._pchip_y(yq_c)  # shape (len(x), N)
        return self._eval_pchip_1d_batch(self.x, Y_at_yq, xq_c)


class DOOriginalCubic:
    """M0: Original Digital Twin Acq4.py DO model (unbounded cubic + max(0, .))."""
    name = "M0_original_cubic_fTV"

    def __init__(self, do_data):
        self.t_vals = do_data["t_vals"]
        self.v_vals = do_data["v_vals"]
        self.interp = RegularGridInterpolator(
            (self.t_vals, self.v_vals), do_data["z_data"],
            method="cubic", bounds_error=False, fill_value=None,
        )

    def predict(self, T_local, V_local, Q_in=None, raw=False):
        pts = np.column_stack([np.asarray(T_local, float), np.asarray(V_local, float)])
        res = self.interp(pts)
        return res if raw else np.maximum(0.0, res)


class DOBoundedPchipTV:
    """M1: Domain-clamped monotone PCHIP 2D interpolation DO = f(T, V)."""
    name = "M1_bounded_pchip_fTV"

    def __init__(self, do_data):
        self.t_vals = do_data["t_vals"]
        self.v_vals = do_data["v_vals"]
        self.interp = VectorizedPchip2D(self.t_vals, self.v_vals, do_data["z_data"])

    def predict(self, T_local, V_local, Q_in=None):
        T_c = np.clip(np.asarray(T_local, float), self.t_vals[0], self.t_vals[-1])
        V_c = np.clip(np.asarray(V_local, float), self.v_vals[0], self.v_vals[-1])
        res = self.interp(T_c, V_c)
        return np.clip(res, 0.0, do_saturation_benson_krause(T_c))


class DOSupplyAwareTQV:
    """
    M2: Supply-aware bounded DO = f(T, Q, V).

    Separates bulk aeration/circulation supply Q from local hydrodynamic mixing V:
      - Interpolates Point 1 reference DO_1(T, Q) and Point 2 reference DO_2(T, Q)
        smoothly over the calibrated (T, Q) grid (vectorized PCHIP, clamped to [24,30]x[0,5]).
      - Interpolates the reference velocities V_1(Q), V_2(Q) at flow rate Q.
      - At fixed (T, Q), DO is strictly monotonic from Point 1 (V_1, DO_1) to
        Point 2 (V_2, DO_2) across all 35 non-zero (T, Q) cases in DOexp.csv.
      - Uses log-scaled local mixing fraction s in [0, 1] between V_1(Q) and V_2(Q),
        and anchors V=0 to the stagnant reference DO_stag(T) = DO(T, Q=0, V=0).
    """
    name = "M2_supply_aware_fTQV"

    def __init__(self, do_data):
        self.t_vals = do_data["t_vals"]
        self.q_vals = do_data["q_vals"]
        self.p1_v = do_data["p1_v"]
        self.p2_v = do_data["p2_v"]
        self.do_p1 = do_data["do_p1"]
        self.do_p2 = do_data["do_p2"]

        self.interp_p1 = VectorizedPchip2D(self.t_vals, self.q_vals, self.do_p1)
        self.interp_p2 = VectorizedPchip2D(self.t_vals, self.q_vals, self.do_p2)
        self.interp_stag = PchipInterpolator(self.t_vals, self.do_p1[:, 0])
        self.v1_of_q = PchipInterpolator(self.q_vals, self.p1_v)
        self.v2_of_q = PchipInterpolator(self.q_vals, self.p2_v)

    def predict(self, T_local, V_local, Q_in):
        T_arr = np.atleast_1d(np.asarray(T_local, dtype=float))
        V_arr = np.maximum(0.0, np.atleast_1d(np.asarray(V_local, dtype=float)))
        Q_arr = np.broadcast_to(np.asarray(Q_in, dtype=float), T_arr.shape)

        T_c = np.clip(T_arr, self.t_vals[0], self.t_vals[-1])
        Q_c = np.clip(Q_arr, self.q_vals[0], self.q_vals[-1])

        do1 = self.interp_p1(T_c, Q_c)
        do2 = self.interp_p2(T_c, Q_c)
        do0 = self.interp_stag(T_c)

        v1 = np.maximum(0.0, self.v1_of_q(Q_c))
        v2 = np.maximum(v1 + 1e-9, self.v2_of_q(Q_c))

        # Stagnant case (Q <= 1e-6): return stagnant DO(T, Q=0)
        res = np.empty_like(T_c)
        stag_mask = Q_c <= 1e-6
        res[stag_mask] = do0[stag_mask]

        act = ~stag_mask
        if np.any(act):
            Va, v1a, v2a = V_arr[act], v1[act], v2[act]
            d0a, d1a, d2a = do0[act], do1[act], do2[act]

            out = np.empty_like(Va)
            low = Va < v1a
            mid = (Va >= v1a) & (Va <= v2a)
            high = Va > v2a

            if np.any(low):
                w_low = np.clip(Va[low] / np.maximum(v1a[low], 1e-9), 0.0, 1.0)
                out[low] = d0a[low] + (d1a[low] - d0a[low]) * np.sqrt(w_low)
            if np.any(mid):
                eps_v = 1e-4
                w_mid = (np.log(Va[mid] + eps_v) - np.log(v1a[mid] + eps_v)) / (
                    np.log(v2a[mid] + eps_v) - np.log(v1a[mid] + eps_v)
                )
                out[mid] = d1a[mid] + (d2a[mid] - d1a[mid]) * np.clip(w_mid, 0.0, 1.0)
            if np.any(high):
                out[high] = d2a[high]
            res[act] = out

        return np.clip(res, 0.0, do_saturation_benson_krause(T_c))


class DOBaselineTQ:
    """M3: Direct flow-temperature baseline DO = f(T, Q) (average of Point 1 & 2, no CFD)."""
    name = "M3_baseline_fTQ_noCFD"

    def __init__(self, do_data):
        self.t_vals = do_data["t_vals"]
        self.q_vals = do_data["q_vals"]
        mean_do = 0.5 * (do_data["do_p1"] + do_data["do_p2"])
        self.interp = VectorizedPchip2D(self.t_vals, self.q_vals, mean_do)

    def predict(self, T_local, V_local, Q_in):
        T_c = np.clip(np.atleast_1d(np.asarray(T_local, float)), self.t_vals[0], self.t_vals[-1])
        Q_c = np.clip(np.broadcast_to(np.asarray(Q_in, float), T_c.shape), self.q_vals[0], self.q_vals[-1])
        return self.interp(T_c, Q_c)


class DOBaselineT:
    """M4: Temperature-only empirical baseline DO = f(T) (mean across non-zero Q)."""
    name = "M4_baseline_fT_only"

    def __init__(self, do_data):
        self.t_vals = do_data["t_vals"]
        # Mean across operating range Q=1..5 (Point 1 & Point 2)
        mean_by_t = 0.5 * (do_data["do_p1"][:, 1:].mean(axis=1) + do_data["do_p2"][:, 1:].mean(axis=1))
        self.interp = PchipInterpolator(self.t_vals, mean_by_t)

    def predict(self, T_local, V_local=None, Q_in=None):
        T_c = np.clip(np.asarray(T_local, float), self.t_vals[0], self.t_vals[-1])
        return self.interp(T_c)


def audit_do_grid_and_extrapolation(do_data, S_T, S_U, coords, out_dir):
    """Audit DOexp.csv structure, non-monotonic seam, cubic extrapolation, and cross-location transfer."""
    t_vals = do_data["t_vals"]
    v_vals = do_data["v_vals"]
    z_data = do_data["z_data"]
    do_p1 = do_data["do_p1"]
    do_p2 = do_data["do_p2"]
    N = S_T.shape[0]

    # 1. Non-monotonic seam between (Point 1, Q=5, V=0.01593) and (Point 2, Q=1, V=0.04315)
    seam_rows = []
    for i, T in enumerate(t_vals):
        d_p1_q5 = float(do_p1[i, 5])
        d_p2_q1 = float(do_p2[i, 1])
        seam_rows.append({
            "T_C": float(T),
            "DO_Point1_Q5_V0.01593": d_p1_q5,
            "DO_Point2_Q1_V0.04315": d_p2_q1,
            "Delta_DO_seam_mgL": d_p2_q1 - d_p1_q5,
            "DO_sat_BensonKrause_mgL": float(do_saturation_benson_krause(T)),
            "FixedQ_min_gain_P2_minus_P1": float(np.min(do_p2[i, 1:] - do_p1[i, 1:])),
            "FixedQ_max_gain_P2_minus_P1": float(np.max(do_p2[i, 1:] - do_p1[i, 1:])),
        })
    df_seam = pd.DataFrame(seam_rows)
    df_seam.to_csv(os.path.join(out_dir, "do_grid_nonuniqueness_audit.csv"), index=False)

    # 2. Cubic extrapolation audit across Q = 0..5 L/min (using T = 27 C snapshots: export20..25 -> index 18..23)
    m0 = DOOriginalCubic(do_data)
    m1 = DOBoundedPchipTV(do_data)
    m2 = DOSupplyAwareTQV(do_data)

    extrap_rows = []
    V_max_cal = float(v_vals[-1])
    for q in range(6):
        # T=27 C corresponds to index 3*6 + q = 18 + q
        snap_idx = 3 * 6 + q
        T_field = S_T[:, snap_idx]
        U_field = S_U[:, snap_idx].reshape(3, N).T
        V_field = np.linalg.norm(U_field, axis=1)

        do_m0_raw = m0.predict(T_field, V_field, raw=True)
        do_m0_clip = np.maximum(0.0, do_m0_raw)
        do_m1 = m1.predict(T_field, V_field)
        do_m2 = m2.predict(T_field, V_field, Q_in=float(q))

        above_mask = V_field > V_max_cal
        neg_mask = do_m0_raw < 0.0
        extrap_rows.append({
            "Q_Lmin": q,
            "T_in_C": 27.0,
            "CFD_Vmax_ms": float(V_field.max()),
            "pct_nodes_V_gt_Vcal": float(np.mean(above_mask) * 100.0),
            "pct_nodes_M0_raw_negative": float(np.mean(neg_mask) * 100.0),
            "M0_raw_min_mgL": float(do_m0_raw.min()),
            "M0_clipped_min_mgL": float(do_m0_clip.min()),
            "M0_clipped_max_mgL": float(do_m0_clip.max()),
            "M1_pchip_min_mgL": float(do_m1.min()),
            "M1_pchip_max_mgL": float(do_m1.max()),
            "M2_fTQV_min_mgL": float(do_m2.min()),
            "M2_fTQV_max_mgL": float(do_m2.max()),
            "mean_abs_diff_M2_vs_M0_mgL": float(np.mean(np.abs(do_m2 - do_m0_clip))),
        })
    df_extrap = pd.DataFrame(extrap_rows)
    df_extrap.to_csv(os.path.join(out_dir, "do_extrapolation_audit.csv"), index=False)

    # 3. Leave-one-location-out cross-location transfer test (Point 1 <-> Point 2)
    # Train f(T, V) on Point 1 only -> predict Point 2, and train on Point 2 only -> predict Point 1
    interp_p1_only = RegularGridInterpolator(
        (t_vals, do_data["p1_v"]), do_p1, method="linear", bounds_error=False, fill_value=None
    )
    interp_p2_only = RegularGridInterpolator(
        (t_vals, do_data["p2_v"]), do_p2, method="linear", bounds_error=False, fill_value=None
    )
    # Evaluate P1-trained clamped at max(p1_v) vs linear-extrapolated on P2 (Q=1..5)
    p2_pts = np.array([[T, v] for T in t_vals for v in do_data["p2_v"][1:]])
    p2_true = do_p2[:, 1:].ravel()
    p2_pred_extrap = interp_p1_only(p2_pts)
    p2_pred_clamp = interp_p1_only(np.column_stack([p2_pts[:, 0], np.clip(p2_pts[:, 1], 0, do_data["p1_v"][-1])]))

    p1_pts = np.array([[T, v] for T in t_vals for v in do_data["p1_v"][1:]])
    p1_true = do_p1[:, 1:].ravel()
    p1_pred_interp = interp_p2_only(p1_pts)

    lolo_rows = [
        {
            "transfer_direction": "Train Point 1 -> Predict Point 2 (clamped V)",
            "MAE_mgL": float(np.mean(np.abs(p2_pred_clamp - p2_true))),
            "RMSE_mgL": float(np.sqrt(np.mean((p2_pred_clamp - p2_true) ** 2))),
            "Bias_mgL": float(np.mean(p2_pred_clamp - p2_true)),
        },
        {
            "transfer_direction": "Train Point 1 -> Predict Point 2 (linear extrap V)",
            "MAE_mgL": float(np.mean(np.abs(p2_pred_extrap - p2_true))),
            "RMSE_mgL": float(np.sqrt(np.mean((p2_pred_extrap - p2_true) ** 2))),
            "Bias_mgL": float(np.mean(p2_pred_extrap - p2_true)),
        },
        {
            "transfer_direction": "Train Point 2 -> Predict Point 1 (interp V in [0, V_P2])",
            "MAE_mgL": float(np.mean(np.abs(p1_pred_interp - p1_true))),
            "RMSE_mgL": float(np.sqrt(np.mean((p1_pred_interp - p1_true) ** 2))),
            "Bias_mgL": float(np.mean(p1_pred_interp - p1_true)),
        },
    ]
    df_lolo = pd.DataFrame(lolo_rows)
    df_lolo.to_csv(os.path.join(out_dir, "do_cross_location_transfer.csv"), index=False)

    # Identify best-matching CFD coordinates of Point 1 and Point 2
    V_by_q = np.array([
        np.linalg.norm(S_U[:, q].reshape(3, N).T, axis=1) for q in range(6)
    ])
    i_p1 = int(np.argmin(np.linalg.norm(V_by_q - do_data["p1_v"][:, None], axis=0)))
    i_p2 = int(np.argmin(np.linalg.norm(V_by_q - do_data["p2_v"][:, None], axis=0)))
    p1_xyz = coords[i_p1]
    p2_xyz = coords[i_p2]

    # Plot Fig 3: Clean DOexp.csv calibration grid, high-velocity extrapolation, and seam drop
    fig, axs = plt.subplots(1, 3, figsize=(16.0, 5.1), dpi=300)

    # (a) Calibration grid Point 1 vs Point 2
    for i_t, col in [(0, "#1F618D"), (3, "#27AE60"), (6, "#C0392B")]:
        T = t_vals[i_t]
        axs[0].plot(do_data["p1_v"], do_p1[i_t], "o-", color=col, linewidth=1.6, markersize=5, label=f"Point 1 ({T:.0f} °C)")
        axs[0].plot(do_data["p2_v"][1:], do_p2[i_t, 1:], "s--", color=col, linewidth=1.6, markersize=5, alpha=0.85, label=f"Point 2 ({T:.0f} °C)")
    axs[0].axvspan(do_data["p1_v"][-1], do_data["p2_v"][1], color="#F9E79F", alpha=0.55, label="Unsampled gap")
    axs[0].set_title("(a) Experimental DO Calibration Grid", fontsize=11.5, fontweight="bold")
    axs[0].set_xlabel("Local Flow Speed (m/s)", fontsize=10)
    axs[0].set_ylabel("Measured DO (mg/L)", fontsize=10)
    axs[0].set_xlim(-0.005, 0.23)
    axs[0].grid(True, alpha=0.25)
    axs[0].legend(fontsize=7.8, ncol=2, frameon=True, loc="lower right")

    # (b) Extrapolation behavior at T = 27 C
    i_27 = 3
    v_fine = np.linspace(0.0, 0.72, 300)
    do_m0_clip_curve = np.maximum(0.0, m0.predict(np.full_like(v_fine, 27.0), v_fine, raw=True))
    do_m1_curve = m1.predict(np.full_like(v_fine, 27.0), v_fine)
    do_m2_q5 = m2.predict(np.full_like(v_fine, 27.0), v_fine, Q_in=5.0)
    do_m2_q1 = m2.predict(np.full_like(v_fine, 27.0), v_fine, Q_in=1.0)

    axs[1].plot(v_fine, do_m0_clip_curve, "--", color="#C0392B", linewidth=2.0, label="Original cubic (unbounded)")
    axs[1].plot(v_fine, do_m1_curve, "-", color="#1F618D", linewidth=2.0, label="Bounded PCHIP (recommended)")
    axs[1].plot(v_fine, do_m2_q5, "-", color="#27AE60", linewidth=1.8, label="Supply-aware, Q = 5 L/min")
    axs[1].plot(v_fine, do_m2_q1, ":", color="#196F3D", linewidth=1.8, label="Supply-aware, Q = 1 L/min")
    axs[1].axvline(V_max_cal, color="#2C3E50", linestyle="-.", linewidth=1.2, label=f"Calibration limit ({V_max_cal:.3f} m/s)")
    axs[1].scatter(v_vals, z_data[i_27], color="black", s=24, zorder=5, label="Measured grid points (27 °C)")
    axs[1].set_title("(b) High-Speed Extrapolation at 27 °C", fontsize=11.5, fontweight="bold")
    axs[1].set_xlabel("Local Flow Speed (m/s)", fontsize=10)
    axs[1].set_ylabel("Predicted DO (mg/L)", fontsize=10)
    axs[1].set_ylim(-0.3, 8.2)
    axs[1].grid(True, alpha=0.25)
    axs[1].legend(fontsize=8.0, frameon=True, loc="lower left")

    # (c) Flow-rate seam drop vs fixed-flow gain
    axs[2].bar(t_vals - 0.18, df_seam["Delta_DO_seam_mgL"], width=0.34, color="#C0392B", edgecolor="black", linewidth=0.5,
               label="Seam drop: Point 2 (1 L/min) − Point 1 (5 L/min)")
    axs[2].bar(t_vals + 0.18, df_seam["FixedQ_min_gain_P2_minus_P1"], width=0.34, color="#27AE60", edgecolor="black", linewidth=0.5,
               label="Min gain at fixed flow: Point 2 − Point 1")
    axs[2].axhline(0.0, color="black", linewidth=1.0)
    axs[2].set_title("(c) Flow-Rate Effect vs. Seam Drop", fontsize=11.5, fontweight="bold")
    axs[2].set_xlabel("Temperature (°C)", fontsize=10)
    axs[2].set_ylabel("DO Difference (mg/L)", fontsize=10)
    axs[2].grid(True, axis="y", alpha=0.25)
    axs[2].legend(fontsize=8.0, frameon=True, loc="upper left")

    fig.suptitle("DO Interpolation Grid Structure, Extrapolation Audit, and Flow-Supply Effect", fontsize=13, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    plt.savefig(os.path.join(out_dir, "fig3_do_grid_and_extrapolation.png"), dpi=300)
    plt.close(fig)

    # Save validation template CSV for the user's 20+ independent experimental DO points
    template = pd.DataFrame({
        "Point ID": [1, 2],
        "Q (L/min)": [2.5, 4.0],
        "T (°C)": [26.0, 28.0],
        "X (m)": [0.15, 0.30],
        "Y (m)": [0.08, 0.05],
        "Z (m)": [-0.05, -0.02],
        "Exp DO": [6.35, 6.45],
    })
    template.to_csv(os.path.join(out_dir, "validation_template.csv"), index=False)

    return {
        "inferred_point1_xyz_m": [round(float(x), 4) for x in p1_xyz],
        "inferred_point2_xyz_m": [round(float(x), 4) for x in p2_xyz],
        "V_max_calibrated_ms": V_max_cal,
        "seam_drop_min_mgL": float(df_seam["Delta_DO_seam_mgL"].min()),
        "seam_drop_max_mgL": float(df_seam["Delta_DO_seam_mgL"].max()),
        "Q5_pct_nodes_exceeding_Vcal": float(df_extrap.loc[df_extrap["Q_Lmin"] == 5, "pct_nodes_V_gt_Vcal"].iloc[0]),
        "Q5_pct_nodes_M0_negative": float(df_extrap.loc[df_extrap["Q_Lmin"] == 5, "pct_nodes_M0_raw_negative"].iloc[0]),
        "Q5_M0_raw_min_mgL": float(df_extrap.loc[df_extrap["Q_Lmin"] == 5, "M0_raw_min_mgL"].iloc[0]),
        "cross_location_transfer": lolo_rows,
    }, p1_xyz, p2_xyz


class DOBaselineSat:
    """M5: Equilibrium freshwater saturation baseline DO = DO_sat(T) (Benson & Krause, 1984)."""
    name = "M5_baseline_DOsat_BensonKrause"

    def predict(self, T_local, V_local=None, Q_in=None):
        return do_saturation_benson_krause(np.atleast_1d(np.asarray(T_local, dtype=float)))


def _bootstrap_ci(values, stat_fn=np.mean, n_boot=5000, alpha=0.05, seed=42):
    rng = np.random.default_rng(seed)
    arr = np.asarray(values, dtype=float)
    n = len(arr)
    if n < 2:
        v = float(stat_fn(arr))
        return v, v
    boots = [stat_fn(arr[rng.integers(0, n, size=n)]) for _ in range(n_boot)]
    lo, hi = np.percentile(boots, [100.0 * alpha / 2.0, 100.0 * (1.0 - alpha / 2.0)])
    return float(lo), float(hi)


def evaluate_external_validation(val_path, rom_model, do_data, coords, p1_xyz, p2_xyz, out_dir):
    """
    Comprehensive spatial-transfer, baseline comparison, statistical significance,
    and Monte Carlo uncertainty propagation on Do_Validation_DataSet.csv (n=20, 4 locations).
    Addresses Reviewer 1 (Sec 2.3, 2.4, 3.4, 3.5) and Reviewer 3 (#3, #4, #8, #9, #10).
    """
    if val_path.lower().endswith(".xlsx") or val_path.lower().endswith(".xls"):
        df_val = pd.read_excel(val_path)
    else:
        try:
            df_val = pd.read_csv(val_path, encoding="utf-8-sig")
        except UnicodeDecodeError:
            df_val = pd.read_csv(val_path, encoding="latin1")

    # Drop empty trailing unnamed columns and summary/blank rows
    df_val = df_val.loc[:, ~df_val.columns.astype(str).str.startswith("Unnamed")].copy()

    def find_col(candidates, required=True):
        # Priority search: check each candidate across all columns before moving to weaker fallbacks
        for cand in candidates:
            for c in df_val.columns:
                cl = str(c).strip().lower()
                if cand == cl or cand in cl:
                    return c
        if required:
            raise ValueError(f"Could not find column matching {candidates} in {list(df_val.columns)}")
        return None

    c_id = find_col(["test id", "point id"], required=False)
    c_loc = find_col(["location id", "location", "loc"], required=False)
    c_q = find_col(["q (l/min)", "q (", "flow"])
    c_t = find_col(["t (°c)", "t (c)", "t (", "temp"])
    c_x = find_col(["x (m)", "x ("])
    c_y = find_col(["y (m)", "y ("])
    c_z = find_col(["z (m)", "z ("])
    c_exp = find_col(["measured do", "do_exp", "exp do", "obs"])

    df_val = df_val[pd.to_numeric(df_val[c_q], errors="coerce").notna()].copy()
    df_val = df_val[pd.to_numeric(df_val[c_exp], errors="coerce").notna()].copy()

    tree = KDTree(coords)
    models = [
        DOOriginalCubic(do_data),
        DOBoundedPchipTV(do_data),
        DOSupplyAwareTQV(do_data),
        DOBaselineTQ(do_data),
        DOBaselineT(do_data),
        DOBaselineSat(),
    ]

    # --- 1. Per-point predictions, signed residuals, and spatial transfer distances ---
    pred_rows = []
    for i_row, (_, row) in enumerate(df_val.iterrows(), start=1):
        q = float(row[c_q])
        t = float(row[c_t])
        x, y, z = float(row[c_x]), float(row[c_y]), float(row[c_z])
        exp_do = float(row[c_exp])
        if exp_do <= 0:
            continue

        T_recon, _, Vmag = rom_model.predict(t, q)
        _, node_idx = tree.query([x, y, z])
        T_loc, V_loc = float(T_recon[node_idx]), float(Vmag[node_idx])

        pt = np.array([x, y, z])
        d_p1 = float(np.linalg.norm(pt - p1_xyz))
        d_p2 = float(np.linalg.norm(pt - p2_xyz))

        rec = {
            "Test_ID": int(float(row[c_id])) if c_id and pd.notna(row[c_id]) else i_row,
            "Location_ID": str(row[c_loc]).strip() if c_loc and pd.notna(row[c_loc]) else f"Pt_{i_row}",
            "Q_Lmin": q,
            "T_in_C": t,
            "X_m": x,
            "Y_m": y,
            "Z_m": z,
            "T_local_C": T_loc,
            "V_local_ms": V_loc,
            "dist_to_Point1_m": d_p1,
            "dist_to_Point2_m": d_p2,
            "dist_to_nearest_train_pt_m": min(d_p1, d_p2),
            "Exp_DO_mgL": exp_do,
        }
        for mdl in models:
            p = float(mdl.predict(np.array([T_loc]), np.array([V_loc]), Q_in=q)[0])
            rec[f"pred_{mdl.name}"] = p
            rec[f"resid_{mdl.name}"] = p - exp_do
            rec[f"abs_err_{mdl.name}"] = abs(p - exp_do)
        pred_rows.append(rec)

    df_pred = pd.DataFrame(pred_rows)

    # --- 2. Monte Carlo Error Propagation (Reviewer 3 #9, aligned with Manuscript Sec 2.1.1 & Rebuttal) ---
    # Propagate hardware datasheet uncertainties via ISO GUM Type B rectangular distributions:
    #   - DS18B20 temperature probe: +/-0.5 C (uniform [-0.5, +0.5] C => 1-sigma = 0.289 C)
    #   - YF-S201B Hall-effect flow sensor: +/-2% of reading (uniform [-0.02*Q, +0.02*Q])
    # plus POD-RBF reconstruction error in the validated 2-5 L/min operating window:
    #   - sigma_T_rom = 0.035 C (LOOCV T RMSE), sigma_V_rel = 0.20% (mean Test 2-4 Rel. L2)
    m1_primary = models[1]
    rng = np.random.default_rng(2026)
    n_mc = 2000
    tol_T_sensor = 0.50     # +/-0.5 C DS18B20 datasheet accuracy
    tol_Q_rel_sensor = 0.02 # +/-2% YF-S201B datasheet accuracy
    sigma_T_rom = 0.035     # C (interior LOOCV T RMSE of direct scaled POD-RBF)
    sigma_V_rel = 0.0020    # 0.20% (mean Test 2-4 velocity Rel. L2 in 2-5 L/min window)
    ble9100_acc = 0.45      # mg/L (+/-1.5% of 30 mg/L full scale, Reviewer 1 Sec 2.3)

    # Pre-evaluate sensitivities dT/dT_in, dV/dQ_in at each point by finite difference on ROM
    mc_sensor_sd, mc_rom_sd, mc_total_sd = [], [], []
    for _, rec in df_pred.iterrows():
        q0, t0 = rec["Q_Lmin"], rec["T_in_C"]
        _, node_idx = tree.query([rec["X_m"], rec["Y_m"], rec["Z_m"]])
        dq, dt = 0.10, 0.20
        T_p, _, V_p = rom_model.predict(min(30.0, t0 + dt), q0)
        T_m, _, V_m = rom_model.predict(max(24.0, t0 - dt), q0)
        dT_dTin = float((T_p[node_idx] - T_m[node_idx]) / (min(30.0, t0 + dt) - max(24.0, t0 - dt)))

        _, _, V_qp = rom_model.predict(t0, min(5.0, q0 + dq))
        _, _, V_qm = rom_model.predict(t0, max(0.0, q0 - dq))
        dV_dQin = float((V_qp[node_idx] - V_qm[node_idx]) / (min(5.0, q0 + dq) - max(0.0, q0 - dq)))

        T0_loc, V0_loc = rec["T_local_C"], rec["V_local_ms"]
        # Sensor-only draws (ISO GUM Type B uniform bounds +/-0.5 C and +/-2% Q)
        dT_s = rng.uniform(-tol_T_sensor, tol_T_sensor, n_mc) * dT_dTin
        dV_s = rng.uniform(-tol_Q_rel_sensor * q0, tol_Q_rel_sensor * q0, n_mc) * dV_dQin
        do_s = m1_primary.predict(T0_loc + dT_s, np.maximum(0.0, V0_loc + dV_s))
        sd_s = float(np.std(do_s, ddof=1))

        # ROM-only draws
        dT_r = rng.normal(0.0, sigma_T_rom, n_mc)
        dV_r = rng.normal(0.0, sigma_V_rel * max(V0_loc, 1e-5), n_mc)
        do_r = m1_primary.predict(T0_loc + dT_r, np.maximum(0.0, V0_loc + dV_r))
        sd_r = float(np.std(do_r, ddof=1))

        # Combined sensor + ROM draws
        do_tot = m1_primary.predict(T0_loc + dT_s + dT_r, np.maximum(0.0, V0_loc + dV_s + dV_r))
        sd_tot = float(np.std(do_tot, ddof=1))

        mc_sensor_sd.append(sd_s)
        mc_rom_sd.append(sd_r)
        mc_total_sd.append(sd_tot)

    df_pred["MC_SD_sensor_mgL"] = mc_sensor_sd
    df_pred["MC_SD_rom_mgL"] = mc_rom_sd
    df_pred["MC_SD_combined_mgL"] = mc_total_sd
    df_pred["MC_95PI_halfwidth_mgL"] = 1.96 * np.array(mc_total_sd)
    df_pred.to_csv(os.path.join(out_dir, "external_validation_predictions.csv"), index=False)

    # --- 3. Overall Model Comparison + Bootstrap 95% CIs + Paired Significance Tests ---
    exp_arr = df_pred["Exp_DO_mgL"].values
    n = len(exp_arr)
    t_crit = float(stats.t.ppf(0.975, df=n - 1)) if n > 1 else 1.96
    m1_abs = df_pred[f"abs_err_{m1_primary.name}"].values

    summary = []
    for mdl in models:
        p_arr = df_pred[f"pred_{mdl.name}"].values
        resid = p_arr - exp_arr
        abs_err = np.abs(resid)
        mae = float(np.mean(abs_err))
        rmse = float(np.sqrt(np.mean(resid ** 2)))
        bias = float(np.mean(resid))
        sd_r = float(np.std(resid, ddof=1)) if n > 1 else 0.0
        rel_l2 = float(np.linalg.norm(resid) / np.linalg.norm(exp_arr) * 100.0)
        mae_ci_lo, mae_ci_hi = _bootstrap_ci(abs_err, np.mean)
        bias_ci_lo = bias - t_crit * sd_r / np.sqrt(n)
        bias_ci_hi = bias + t_crit * sd_r / np.sqrt(n)
        loa_lo, loa_hi = bias - 1.96 * sd_r, bias + 1.96 * sd_r
        pct_within_meter = float(np.mean(abs_err <= ble9100_acc) * 100.0)

        # Paired tests vs M1_bounded_pchip_fTV on absolute errors
        if mdl.name == m1_primary.name:
            p_ttest, p_wilcoxon, delta_mae = np.nan, np.nan, 0.0
        else:
            diff_ae = abs_err - m1_abs  # > 0 means mdl has larger error than M1
            delta_mae = float(np.mean(diff_ae))
            p_ttest = float(stats.ttest_rel(abs_err, m1_abs).pvalue)
            try:
                p_wilcoxon = float(stats.wilcoxon(abs_err, m1_abs).pvalue)
            except ValueError:
                p_wilcoxon = np.nan

        summary.append({
            "model": mdl.name,
            "n_samples": n,
            "MAE_mgL": mae,
            "MAE_95CI_lo": mae_ci_lo,
            "MAE_95CI_hi": mae_ci_hi,
            "RMSE_mgL": rmse,
            "Bias_mgL": bias,
            "Bias_95CI_lo": bias_ci_lo,
            "Bias_95CI_hi": bias_ci_hi,
            "Residual_SD_mgL": sd_r,
            "BlandAltman_LoA_lo": loa_lo,
            "BlandAltman_LoA_hi": loa_hi,
            "Global_RelL2_pct": rel_l2,
            "Max_Abs_Err_mgL": float(np.max(abs_err)),
            "pct_within_BLE9100_0p45": pct_within_meter,
            "Delta_MAE_vs_M1_mgL": delta_mae,
            "paired_ttest_p_vs_M1": p_ttest,
            "wilcoxon_p_vs_M1": p_wilcoxon,
        })
    df_sum = pd.DataFrame(summary)
    df_sum.to_csv(os.path.join(out_dir, "external_validation_model_comparison.csv"), index=False)

    # --- 4. Per-Location Spatial Transfer Breakdown (Loc 1..4) ---
    loc_rows = []
    for loc_id, grp in df_pred.groupby("Location_ID", sort=True):
        row_loc = {
            "Location_ID": loc_id,
            "n": len(grp),
            "X_m": float(grp["X_m"].iloc[0]),
            "Y_m": float(grp["Y_m"].iloc[0]),
            "Z_m": float(grp["Z_m"].iloc[0]),
            "dist_to_Point1_m": float(grp["dist_to_Point1_m"].iloc[0]),
            "dist_to_Point2_m": float(grp["dist_to_Point2_m"].iloc[0]),
            "V_local_mean_ms": float(grp["V_local_ms"].mean()),
            "V_local_min_ms": float(grp["V_local_ms"].min()),
            "V_local_max_ms": float(grp["V_local_ms"].max()),
            "Exp_DO_min_mgL": float(grp["Exp_DO_mgL"].min()),
            "Exp_DO_max_mgL": float(grp["Exp_DO_mgL"].max()),
            "Exp_DO_mean_mgL": float(grp["Exp_DO_mgL"].mean()),
            "MC_SD_combined_mean_mgL": float(grp["MC_SD_combined_mgL"].mean()),
        }
        for mdl in models[:5]:
            tag = mdl.name.split("_")[0]
            r_loc = grp[f"resid_{mdl.name}"].values
            row_loc[f"{tag}_MAE_mgL"] = float(np.mean(np.abs(r_loc)))
            row_loc[f"{tag}_RMSE_mgL"] = float(np.sqrt(np.mean(r_loc ** 2)))
            row_loc[f"{tag}_Bias_mgL"] = float(np.mean(r_loc))
        loc_rows.append(row_loc)
    df_loc = pd.DataFrame(loc_rows)
    df_loc.to_csv(os.path.join(out_dir, "external_validation_by_location.csv"), index=False)

    # --- 5. Hypoxia Alarm Threshold Audit (5.0 mg/L, Reviewer 1 Sec 3.4 & Reviewer 3 #10) ---
    alarm_thresh = 5.0
    exp_below = exp_arr < alarm_thresh
    m1_pred = df_pred[f"pred_{m1_primary.name}"].values
    m1_below = m1_pred < alarm_thresh
    alarm_audit = {
        "threshold_mgL": alarm_thresh,
        "validation_exp_DO_min_mgL": float(exp_arr.min()),
        "validation_exp_DO_max_mgL": float(exp_arr.max()),
        "margin_above_5mgL_min_mgL": float(exp_arr.min() - alarm_thresh),
        "n_exp_below_threshold": int(np.sum(exp_below)),
        "n_pred_M1_below_threshold": int(np.sum(m1_below)),
        "false_alarms_at_5mgL": int(np.sum((~exp_below) & m1_below)),
        "missed_alarms_at_5mgL": int(np.sum(exp_below & (~m1_below))),
        "note": (
            "All 20 clean-water validation points lie in [5.69, 6.96] mg/L (above the 5.0 mg/L "
            "hypoxia threshold). Zero false alarms occur, but sensitivity to true hypoxia (<5.0 mg/L) "
            "requires future depletion/recovery experiments near or below 5.0 mg/L."
        ),
    }

    # --- 6. Publication Figure 4: Clean Validation & Spatial Transfer ---
    fig, axs = plt.subplots(2, 2, figsize=(13.6, 9.6), dpi=300)

    # (a) Model comparison bar chart with 95% bootstrap CI and BLE-9100 accuracy line
    df_plot = df_sum.iloc[:5]
    x_pos = np.arange(len(df_plot))
    short_labels = ["Original Cubic\n(CFD)", "Bounded PCHIP\n(CFD)", "Supply-Aware\n(CFD)", "Flow–Temp\n(No CFD)", "Temp-Only\n(No CFD)"]
    yerr_lo = df_plot["MAE_mgL"] - df_plot["MAE_95CI_lo"]
    yerr_hi = df_plot["MAE_95CI_hi"] - df_plot["MAE_mgL"]
    bar_colors = ["#7F8C8D", "#1F618D", "#27AE60", "#E67E22", "#C0392B"]
    axs[0, 0].bar(x_pos, df_plot["MAE_mgL"], yerr=[yerr_lo, yerr_hi], capsize=4,
                  color=bar_colors, edgecolor="black", alpha=0.9, label="MAE (95% CI)")
    axs[0, 0].scatter(x_pos, df_plot["RMSE_mgL"], color="black", marker="D", s=45, zorder=5, label="RMSE")
    axs[0, 0].axhline(ble9100_acc, color="#8E44AD", linestyle="--", linewidth=1.4, label="BLE-9100 accuracy (±0.45 mg/L)")
    axs[0, 0].set_xticks(x_pos)
    axs[0, 0].set_xticklabels(short_labels, fontsize=8.8)
    axs[0, 0].set_title("(a) Overall Accuracy: CFD Models vs. Baselines (n = 20)", fontsize=11.5, fontweight="bold")
    axs[0, 0].set_ylabel("DO Prediction Error (mg/L)", fontsize=10)
    axs[0, 0].set_ylim(0, 0.52)
    axs[0, 0].grid(True, axis="y", alpha=0.25)
    axs[0, 0].legend(fontsize=8.8, frameon=True, loc="upper left")

    # (b) Parity plot (Bounded PCHIP vs Measured DO, colored by Location)
    loc_colors = {"Loc 1": "#2980B9", "Loc 2": "#C0392B", "Loc 3": "#27AE60", "Loc 4": "#8E44AD"}
    loc_markers = {"Loc 1": "o", "Loc 2": "s", "Loc 3": "^", "Loc 4": "D"}
    lims = [5.4, 7.2]
    axs[0, 1].fill_between(lims, [l - ble9100_acc for l in lims], [l + ble9100_acc for l in lims],
                           color="#EBDEF0", alpha=0.55, label="Meter accuracy (±0.45 mg/L)")
    axs[0, 1].plot(lims, lims, "k--", linewidth=1.2, label="Ideal 1:1 line")
    for loc_id, grp in df_pred.groupby("Location_ID", sort=True):
        axs[0, 1].errorbar(
            grp["Exp_DO_mgL"], grp[f"pred_{m1_primary.name}"],
            yerr=grp["MC_95PI_halfwidth_mgL"],
            fmt=loc_markers.get(loc_id, "o"),
            color=loc_colors.get(loc_id, "black"),
            capsize=3, markersize=6.5, label=f"{loc_id} (mean speed {grp['V_local_ms'].mean():.3f} m/s)"
        )
    axs[0, 1].set_title("(b) Predicted vs. Measured DO (Bounded PCHIP)", fontsize=11.5, fontweight="bold")
    axs[0, 1].set_xlabel("Measured DO (mg/L)", fontsize=10)
    axs[0, 1].set_ylabel("Predicted DO (mg/L) ± 95% Uncertainty", fontsize=10)
    axs[0, 1].set_xlim(lims)
    axs[0, 1].set_ylim(lims)
    axs[0, 1].grid(True, alpha=0.25)
    axs[0, 1].legend(fontsize=8.3, frameon=True, loc="upper left")

    # (c) Per-location MAE comparison
    locs = df_loc["Location_ID"].tolist()
    lx = np.arange(len(locs))
    w = 0.20
    axs[1, 0].bar(lx - 1.5 * w, df_loc["M1_MAE_mgL"], width=w, color="#1F618D", edgecolor="black", linewidth=0.5, label="Bounded PCHIP (CFD)")
    axs[1, 0].bar(lx - 0.5 * w, df_loc["M2_MAE_mgL"], width=w, color="#27AE60", edgecolor="black", linewidth=0.5, label="Supply-Aware (CFD)")
    axs[1, 0].bar(lx + 0.5 * w, df_loc["M3_MAE_mgL"], width=w, color="#E67E22", edgecolor="black", linewidth=0.5, label="Flow–Temp (No CFD)")
    axs[1, 0].bar(lx + 1.5 * w, df_loc["M4_MAE_mgL"], width=w, color="#C0392B", edgecolor="black", linewidth=0.5, label="Temp-Only (No CFD)")
    axs[1, 0].set_xticks(lx)
    axs[1, 0].set_xticklabels([f"{r['Location_ID']}\n({r['V_local_mean_ms']:.3f} m/s)" for _, r in df_loc.iterrows()], fontsize=8.8)
    axs[1, 0].set_title("(c) Spatial Transfer Error Across 4 Tank Locations", fontsize=11.5, fontweight="bold")
    axs[1, 0].set_ylabel("Mean Absolute Error (mg/L)", fontsize=10)
    axs[1, 0].grid(True, axis="y", alpha=0.25)
    axs[1, 0].legend(fontsize=8.5, frameon=True)

    # (d) Signed residuals vs. local flow speed
    for loc_id, grp in df_pred.groupby("Location_ID", sort=True):
        axs[1, 1].scatter(
            grp["V_local_ms"], grp[f"resid_{m1_primary.name}"],
            color=loc_colors.get(loc_id, "black"),
            marker=loc_markers.get(loc_id, "o"),
            s=65, edgecolor="black", linewidth=0.5, label=loc_id
        )
    m1_row = df_sum.loc[df_sum["model"] == m1_primary.name].iloc[0]
    axs[1, 1].axhline(0.0, color="black", linewidth=1.0)
    axs[1, 1].axhline(m1_row["Bias_mgL"], color="#1F618D", linestyle="--", linewidth=1.3,
                      label=f"Mean bias ({m1_row['Bias_mgL']:+.2f} mg/L)")
    axs[1, 1].axhline(m1_row["BlandAltman_LoA_lo"], color="#7F8C8D", linestyle=":", linewidth=1.3,
                      label=f"95% limits [{m1_row['BlandAltman_LoA_lo']:+.2f}, {m1_row['BlandAltman_LoA_hi']:+.2f}]")
    axs[1, 1].axhline(m1_row["BlandAltman_LoA_hi"], color="#7F8C8D", linestyle=":", linewidth=1.3)
    axs[1, 1].set_title("(d) Signed Residuals vs. Local Flow Speed", fontsize=11.5, fontweight="bold")
    axs[1, 1].set_xlabel("Predicted Local Flow Speed (m/s)", fontsize=10)
    axs[1, 1].set_ylabel("Prediction Residual (Pred − Meas, mg/L)", fontsize=10)
    axs[1, 1].grid(True, alpha=0.25)
    axs[1, 1].legend(fontsize=8.3, frameon=True, loc="lower left")

    fig.suptitle("Independent Experimental DO Validation Across Four Tank Locations (n = 20)", fontsize=13.5, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.965])
    plt.savefig(os.path.join(out_dir, "fig4_external_do_validation.png"), dpi=300)
    plt.close(fig)

    # --- 7. Publication Figure 5: Clean Uncertainty Budget ---
    fig, axs = plt.subplots(1, 2, figsize=(12.6, 5.0), dpi=300)
    err_sources = [
        "POD-RBF\nModel Error",
        "Sensor Spec\n(±0.5 °C, ±2% Q)",
        "Combined\nInput + ROM",
        "Measured\nDO RMSE",
        "DO Meter\nAccuracy",
    ]
    err_vals = [
        float(df_pred["MC_SD_rom_mgL"].mean()),
        float(df_pred["MC_SD_sensor_mgL"].mean()),
        float(df_pred["MC_SD_combined_mgL"].mean()),
        float(m1_row["RMSE_mgL"]),
        ble9100_acc,
    ]
    axs[0].bar(np.arange(len(err_sources)), err_vals,
               color=["#3498DB", "#27AE60", "#F39C12", "#C0392B", "#8E44AD"], edgecolor="black", linewidth=0.7)
    for idx_b, val in enumerate(err_vals):
        axs[0].text(idx_b, val + 0.012, f"{val:.3f}", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    axs[0].set_xticks(np.arange(len(err_sources)))
    axs[0].set_xticklabels(err_sources, fontsize=8.8)
    axs[0].set_title("(a) Contribution of Each Error Source", fontsize=11.5, fontweight="bold")
    axs[0].set_ylabel("DO Uncertainty or Error (mg/L)", fontsize=10)
    axs[0].set_ylim(0, 0.54)
    axs[0].grid(True, axis="y", alpha=0.25)

    axs[1].bar(lx - 0.18, df_loc["MC_SD_combined_mean_mgL"], width=0.34, color="#F39C12", edgecolor="black", linewidth=0.7,
               label="Propagated input + ROM uncertainty (1σ)")
    axs[1].bar(lx + 0.18, df_loc["M1_MAE_mgL"], width=0.34, color="#1F618D", edgecolor="black", linewidth=0.7,
               label="Measured validation MAE")
    axs[1].set_xticks(lx)
    axs[1].set_xticklabels(locs, fontsize=9.5, fontweight="bold")
    axs[1].set_title("(b) Propagated Uncertainty vs. Measured Error", fontsize=11.5, fontweight="bold")
    axs[1].set_ylabel("DO Uncertainty or Error (mg/L)", fontsize=10)
    axs[1].set_ylim(0, max(df_loc["M1_MAE_mgL"].max() * 1.25, 0.30))
    axs[1].grid(True, axis="y", alpha=0.25)
    axs[1].legend(fontsize=8.8, frameon=True, loc="upper right")

    fig.suptitle("Uncertainty Propagation Through the Digital Twin Pipeline", fontsize=13, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    plt.savefig(os.path.join(out_dir, "fig5_uncertainty_propagation.png"), dpi=300)
    plt.close(fig)

    uncertainty_summary = {
        "assumptions": {
            "DS18B20_temp_tolerance_C": tol_T_sensor,
            "YFS201B_flow_rel_tolerance": tol_Q_rel_sensor,
            "distribution": "ISO GUM Type B uniform for datasheet tolerances; Gaussian for ROM",
            "sigma_T_rom_C": sigma_T_rom,
            "sigma_V_rom_rel": sigma_V_rel,
            "BLE9100_accuracy_mgL": ble9100_acc,
            "n_mc_draws_per_point": n_mc,
        },
        "mean_MC_SD_rom_mgL": float(df_pred["MC_SD_rom_mgL"].mean()),
        "mean_MC_SD_sensor_mgL": float(df_pred["MC_SD_sensor_mgL"].mean()),
        "mean_MC_SD_combined_mgL": float(df_pred["MC_SD_combined_mgL"].mean()),
        "max_MC_SD_combined_mgL": float(df_pred["MC_SD_combined_mgL"].max()),
        "observed_M1_RMSE_mgL": float(m1_row["RMSE_mgL"]),
    }

    return {
        "model_comparison": summary,
        "by_location": loc_rows,
        "alarm_threshold_audit": alarm_audit,
        "uncertainty_propagation": uncertainty_summary,
    }


def analyze_zone_and_volume_weighted_errors(rom_model, tests, coords, data_dir, out_dir):
    """
    Addresses Reviewer 1 Sec 3.3:
      - Computes volume-weighted (local k-NN nodal cell volume proxy w_i ~ d_6^3) and unweighted
        absolute field errors (MAE, RMSE, Rel. L2) across all 4 independent CFD test cases.
      - Breaks down spatial errors across boundaries (inlet, outlet, wall, top surface) and tank corners.
    """
    import pyvista as pv

    tree = KDTree(coords)
    dists, _ = tree.query(coords, k=7)
    vol_weights = np.maximum(dists[:, 6] ** 3, 1e-18)
    vol_weights /= np.sum(vol_weights)

    zones = {"Full Domain": np.arange(len(coords))}
    for stl_name, label in [
        ("inlet.stl", "Inlet Boundary"),
        ("outlet.stl", "Outlet Boundary"),
        ("wall.stl", "Solid Walls"),
        ("wall top.stl", "Top Free Surface"),
    ]:
        stl_path = os.path.join(data_dir, stl_name)
        if os.path.exists(stl_path):
            mesh = pv.read(stl_path)
            _, idx = tree.query(mesh.points)
            zones[label] = np.unique(idx)

    xmin, ymin, zmin = coords.min(axis=0)
    xmax, ymax, zmax = coords.max(axis=0)
    corner_pts = np.array(list(product([xmin, xmax], [ymin, ymax], [zmin, zmax])))
    corner_mask = np.zeros(len(coords), dtype=bool)
    for cp in corner_pts:
        corner_mask |= np.linalg.norm(coords - cp, axis=1) <= 0.025
    zones["Tank Corners (<=2.5 cm)"] = np.where(corner_mask)[0]

    def weighted_metrics(pred, true, w):
        diff = pred - true
        wn = w / np.sum(w)
        w_mae = float(np.sum(wn * np.abs(diff)))
        w_rmse = float(np.sqrt(np.sum(wn * (diff ** 2))))
        denom = float(np.sqrt(np.sum(wn * (true ** 2))))
        w_rel = float(w_rmse / denom * 100.0) if denom > 0 else 0.0
        return w_mae, w_rmse, w_rel

    rows = []
    for tc in tests:
        T_p, _, V_p = rom_model.predict(tc["T_param"], tc["Q_param"])
        for z_name, idx in zones.items():
            if len(idx) == 0:
                continue
            t_mae, t_rmse, t_rel, t_max = field_metrics(T_p[idx], tc["T_true"][idx])
            v_mae, v_rmse, v_rel, v_max = field_metrics(V_p[idx], tc["Vmag_true"][idx])
            wt_mae, wt_rmse, wt_rel = weighted_metrics(T_p[idx], tc["T_true"][idx], vol_weights[idx])
            wv_mae, wv_rmse, wv_rel = weighted_metrics(V_p[idx], tc["Vmag_true"][idx], vol_weights[idx])
            rows.append({
                "test_case": tc["name"],
                "T_in_C": tc["T_param"],
                "Q_in_Lmin": tc["Q_param"],
                "zone": z_name,
                "n_nodes": int(len(idx)),
                "T_MAE_C": t_mae,
                "T_RMSE_C": t_rmse,
                "T_VolWeighted_MAE_C": wt_mae,
                "T_VolWeighted_RMSE_C": wt_rmse,
                "T_MaxAbs_C": t_max,
                "V_MAE_ms": v_mae,
                "V_RMSE_ms": v_rmse,
                "V_RelL2_pct": v_rel,
                "V_VolWeighted_MAE_ms": wv_mae,
                "V_VolWeighted_RMSE_ms": wv_rmse,
                "V_VolWeighted_RelL2_pct": wv_rel,
                "V_MaxAbs_ms": v_max,
            })

    df_zones = pd.DataFrame(rows)
    df_zones.to_csv(os.path.join(out_dir, "test_cases_zone_and_volume_weighted.csv"), index=False)

    full_only = df_zones[df_zones["zone"] == "Full Domain"]
    return {
        "full_domain_summary": full_only[[
            "test_case", "T_in_C", "Q_in_Lmin",
            "T_VolWeighted_MAE_C", "T_VolWeighted_RMSE_C",
            "V_VolWeighted_MAE_ms", "V_VolWeighted_RelL2_pct", "V_RelL2_pct",
        ]].to_dict(orient="records"),
    }


def compare_pod_vs_simpler_methods(params_train, S_T, S_U, tests, rom_pod_rbf, out_dir):
    """
    Addresses Reviewer 3 Comment #8:
      Compares POD-RBF against simpler modal interpolators (POD-Bilinear, POD-Bicubic)
      and non-POD baselines (Direct Full-Mesh Bilinear Interpolation, Direct Full-Mesh
      Quadratic Polynomial Regression) in accuracy, RAM footprint, complexity, and speed.
    """
    N = S_T.shape[0]
    t_axis = np.linspace(24.0, 30.0, 7)
    q_axis = np.linspace(0.0, 5.0, 6)

    Phi_T = rom_pod_rbf.Phi_T
    Phi_U = rom_pod_rbf.Phi_U
    Alpha_T = (Phi_T.T @ S_T).reshape(rom_pod_rbf.r_T, 7, 6)
    Alpha_U = (Phi_U.T @ S_U).reshape(rom_pod_rbf.r_U, 7, 6)

    pod_lin_T = [RegularGridInterpolator((t_axis, q_axis), Alpha_T[j], method="linear") for j in range(rom_pod_rbf.r_T)]
    pod_lin_U = [RegularGridInterpolator((t_axis, q_axis), Alpha_U[j], method="linear") for j in range(rom_pod_rbf.r_U)]
    pod_cub_T = [RegularGridInterpolator((t_axis, q_axis), Alpha_T[j], method="cubic") for j in range(rom_pod_rbf.r_T)]
    pod_cub_U = [RegularGridInterpolator((t_axis, q_axis), Alpha_U[j], method="cubic") for j in range(rom_pod_rbf.r_U)]

    S_T_grid = S_T.T.reshape(7, 6, N)
    S_U_grid = S_U.T.reshape(7, 6, 3 * N)

    def predict_direct_bilinear(t_q, q_q):
        ti = int(np.clip(np.searchsorted(t_axis, t_q) - 1, 0, 5))
        qi = int(np.clip(np.searchsorted(q_axis, q_q) - 1, 0, 4))
        wt = (t_q - t_axis[ti]) / (t_axis[ti + 1] - t_axis[ti])
        wq = (q_q - q_axis[qi]) / (q_axis[qi + 1] - q_axis[qi])
        T_p = (
            (1 - wt) * (1 - wq) * S_T_grid[ti, qi]
            + (1 - wt) * wq * S_T_grid[ti, qi + 1]
            + wt * (1 - wq) * S_T_grid[ti + 1, qi]
            + wt * wq * S_T_grid[ti + 1, qi + 1]
        )
        U_flat = (
            (1 - wt) * (1 - wq) * S_U_grid[ti, qi]
            + (1 - wt) * wq * S_U_grid[ti, qi + 1]
            + wt * (1 - wq) * S_U_grid[ti + 1, qi]
            + wt * wq * S_U_grid[ti + 1, qi + 1]
        )
        U_p = U_flat.reshape(3, N).T
        return T_p, np.linalg.norm(U_p, axis=1)

    X_s = scale_params(params_train)
    Phi_poly = np.column_stack([
        np.ones(len(X_s)), X_s[:, 0], X_s[:, 1],
        X_s[:, 0] ** 2, X_s[:, 0] * X_s[:, 1], X_s[:, 1] ** 2,
    ])
    W_poly_T, _, _, _ = np.linalg.lstsq(Phi_poly, S_T.T, rcond=None)
    W_poly_U, _, _, _ = np.linalg.lstsq(Phi_poly, S_U.T, rcond=None)

    def predict_direct_poly2(t_q, q_q):
        ts, qs = scale_params([[t_q, q_q]])[0]
        feat = np.array([1.0, ts, qs, ts * ts, ts * qs, qs * qs])
        T_p = feat @ W_poly_T
        U_p = (feat @ W_poly_U).reshape(3, N).T
        return T_p, np.linalg.norm(U_p, axis=1)

    def predict_pod_lin(t_q, q_q):
        pt = np.array([[t_q, q_q]])
        aT = np.array([f(pt)[0] for f in pod_lin_T])
        aU = np.array([f(pt)[0] for f in pod_lin_U])
        U_p = (Phi_U @ aU).reshape(3, N).T
        return Phi_T @ aT, np.linalg.norm(U_p, axis=1)

    def predict_pod_cub(t_q, q_q):
        pt = np.array([[t_q, q_q]])
        aT = np.array([f(pt)[0] for f in pod_cub_T])
        aU = np.array([f(pt)[0] for f in pod_cub_U])
        U_p = (Phi_U @ aU).reshape(3, N).T
        return Phi_T @ aT, np.linalg.norm(U_p, axis=1)

    mb_pod = (Phi_T.nbytes + Phi_U.nbytes + (rom_pod_rbf.r_T + rom_pod_rbf.r_U) * 42 * 8) / (1024 ** 2)
    mb_direct_grid = (S_T.nbytes + S_U.nbytes) / (1024 ** 2)
    mb_direct_poly = (W_poly_T.nbytes + W_poly_U.nbytes) / (1024 ** 2)

    methods = [
        ("POD-RBF (Scaled MQ)", None, mb_pod),
        ("POD + Bicubic Grid", predict_pod_cub, mb_pod),
        ("POD + Bilinear Grid", predict_pod_lin, mb_pod),
        ("Direct Full-Mesh Bilinear", predict_direct_bilinear, mb_direct_grid),
        ("Direct Full-Mesh Quad. Reg.", predict_direct_poly2, mb_direct_poly),
    ]

    comp_rows = []
    for name, fn, mem_mb in methods:
        if fn is None:
            _ = rom_pod_rbf.predict(27.0, 3.0)
        else:
            _ = fn(27.0, 3.0)
        times_ms = []
        for _ in range(20):
            t0 = time.perf_counter()
            if fn is None:
                _ = rom_pod_rbf.predict(27.0, 3.0)
            else:
                _ = fn(27.0, 3.0)
            times_ms.append((time.perf_counter() - t0) * 1000.0)

        t_rmses, v_rels = [], []
        for tc in tests:
            if fn is None:
                Tp, _, Vp = rom_pod_rbf.predict(tc["T_param"], tc["Q_param"])
            else:
                Tp, Vp = fn(tc["T_param"], tc["Q_param"])
            _, tr, _, _ = field_metrics(Tp, tc["T_true"])
            _, _, vr, _ = field_metrics(Vp, tc["Vmag_true"])
            t_rmses.append(tr)
            v_rels.append(vr)

        comp_rows.append({
            "method": name,
            "online_ram_MB": float(mem_mb),
            "compression_ratio_vs_FOM": float(mb_direct_grid / mem_mb),
            "mean_inference_ms": float(np.mean(times_ms)),
            "test1_0p5_T_RMSE_C": t_rmses[0],
            "test2_4_mean_T_RMSE_C": float(np.mean(t_rmses[1:])),
            "all4_mean_T_RMSE_C": float(np.mean(t_rmses)),
            "test1_0p5_V_RelL2_pct": v_rels[0],
            "test2_4_mean_V_RelL2_pct": float(np.mean(v_rels[1:])),
            "all4_mean_V_RelL2_pct": float(np.mean(v_rels)),
        })

    df_comp = pd.DataFrame(comp_rows)
    df_comp.to_csv(os.path.join(out_dir, "method_comparison_pod_vs_baselines.csv"), index=False)

    fig, axs = plt.subplots(1, 3, figsize=(15.5, 5.0), dpi=300)
    x = np.arange(len(df_comp))
    short = ["POD-RBF\n(Scaled MQ)", "POD +\nBicubic", "POD +\nBilinear", "Full-Mesh\nBilinear", "Full-Mesh\nQuad. Reg."]
    colors = ["#1F618D", "#27AE60", "#2980B9", "#E67E22", "#C0392B"]

    axs[0].bar(x - 0.18, df_comp["test2_4_mean_V_RelL2_pct"], width=0.35, color="#1F618D", edgecolor="black", linewidth=0.6, label="Operating window (Test 2–4)")
    axs[0].bar(x + 0.18, df_comp["test1_0p5_V_RelL2_pct"], width=0.35, color="#E67E22", edgecolor="black", linewidth=0.6, label="Low-flow case (Test 1, 0.5 L/min)")
    axs[0].set_xticks(x)
    axs[0].set_xticklabels(short, fontsize=8.3)
    axs[0].set_title("(a) Velocity Prediction Accuracy", fontsize=11.5, fontweight="bold")
    axs[0].set_ylabel("Global Relative $L_2$ Velocity Error (%)", fontsize=10)
    axs[0].grid(True, axis="y", alpha=0.25)
    axs[0].legend(fontsize=8.3, frameon=True)

    axs[1].bar(x, df_comp["all4_mean_T_RMSE_C"], color=colors, edgecolor="black", linewidth=0.6)
    for i_b, val in enumerate(df_comp["all4_mean_T_RMSE_C"]):
        axs[1].text(i_b, val + 0.003, f"{val:.3f}", ha="center", va="bottom", fontsize=8.8, fontweight="bold")
    axs[1].set_xticks(x)
    axs[1].set_xticklabels(short, fontsize=8.3)
    axs[1].set_title("(b) Temperature Prediction Accuracy", fontsize=11.5, fontweight="bold")
    axs[1].set_ylabel("Mean Test 1–4 Temperature RMSE (°C)", fontsize=10)
    axs[1].set_ylim(0, df_comp["all4_mean_T_RMSE_C"].max() * 1.25)
    axs[1].grid(True, axis="y", alpha=0.25)

    axs[2].bar(x, df_comp["online_ram_MB"], color=colors, edgecolor="black", linewidth=0.6)
    for i_b, (ram, ms) in enumerate(zip(df_comp["online_ram_MB"], df_comp["mean_inference_ms"])):
        axs[2].text(i_b, ram + 2.0, f"{ram:.1f} MB\n({ms:.1f} ms)", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    axs[2].set_xticks(x)
    axs[2].set_xticklabels(short, fontsize=8.3)
    axs[2].set_title("(c) Memory Footprint & Inference Speed", fontsize=11.5, fontweight="bold")
    axs[2].set_ylabel("Online Model RAM Footprint (MB)", fontsize=10)
    axs[2].set_ylim(0, df_comp["online_ram_MB"].max() * 1.28)
    axs[2].grid(True, axis="y", alpha=0.25)

    fig.suptitle("Comparison of POD-RBF Against Simpler Interpolation and Regression Methods", fontsize=13, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    plt.savefig(os.path.join(out_dir, "fig6_surrogate_method_comparison.png"), dpi=300)
    plt.close(fig)

    return comp_rows


def benchmark_computational_timings(rom_model, do_data, coords, data_dir, out_dir, offline_load_s, n_reps=30):
    """Separate repeated timing distributions for offline init & online inference (Reviewer 1 Sec 3.5)."""
    import pyvista as pv

    t0 = time.perf_counter()
    tree = KDTree(coords)
    for stl_name in ["inlet.stl", "outlet.stl", "wall.stl", "symmetry.stl", "wall top.stl"]:
        stl_path = os.path.join(data_dir, stl_name)
        if os.path.exists(stl_path):
            mesh = pv.read(stl_path)
            _ = tree.query(mesh.points)
    offline_kdtree_stl_s = time.perf_counter() - t0

    m1 = DOBoundedPchipTV(do_data)
    m2 = DOSupplyAwareTQV(do_data)

    t_rom, t_do_full_m1, t_do_full_m2, t_do_probe, t_e2e_full = [], [], [], [], []
    T_rec, _, V_rec = rom_model.predict(27.0, 3.0)
    _ = m1.predict(T_rec, V_rec)
    _ = m2.predict(T_rec, V_rec, Q_in=3.0)

    for k in range(n_reps):
        t_q = 25.0 + (k % 5) * 0.8
        q_q = 1.0 + (k % 4) * 1.1

        t_start_e2e = time.perf_counter()
        T_rec, _, V_rec = rom_model.predict(t_q, q_q)
        t_after_rom = time.perf_counter()
        _ = m1.predict(T_rec, V_rec)
        t_after_do = time.perf_counter()

        t_rom.append((t_after_rom - t_start_e2e) * 1000.0)
        t_do_full_m1.append((t_after_do - t_after_rom) * 1000.0)
        t_e2e_full.append((t_after_do - t_start_e2e) * 1000.0)

        t0 = time.perf_counter()
        _ = m2.predict(T_rec, V_rec, Q_in=q_q)
        t_do_full_m2.append((time.perf_counter() - t0) * 1000.0)

        t0 = time.perf_counter()
        _ = m1.predict(np.array([T_rec[1000]]), np.array([V_rec[1000]]))
        t_do_probe.append((time.perf_counter() - t0) * 1000.0)

    def stats_ms(arr):
        a = np.asarray(arr)
        return {
            "mean_ms": float(np.mean(a)),
            "sd_ms": float(np.std(a, ddof=1)),
            "median_ms": float(np.median(a)),
            "p95_ms": float(np.percentile(a, 95)),
            "max_ms": float(np.max(a)),
        }

    timings = {
        "n_repeats": n_reps,
        "offline_snapshot_csv_loading_s": round(float(offline_load_s), 3),
        "offline_kdtree_and_stl_init_s": round(float(offline_kdtree_stl_s), 3),
        "online_telemetry_interval_ms": 500.0,
        "pod_rbf_full_3d_field_87573_nodes": stats_ms(t_rom),
        "do_M1_bounded_pchip_full_3d_field": stats_ms(t_do_full_m1),
        "do_M2_supply_aware_full_3d_field": stats_ms(t_do_full_m2),
        "do_M1_single_probe_query": stats_ms(t_do_probe),
        "end_to_end_online_compute_full_3d_field": stats_ms(t_e2e_full),
    }
    pd.DataFrame([
        {"stage": k, **v} for k, v in timings.items() if isinstance(v, dict)
    ]).to_csv(os.path.join(out_dir, "computational_timing_benchmark.csv"), index=False)
    return timings


# ---------------------------------------------------------------------------
# 5. MAIN ENTRY POINT
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="Section 2.4 Surrogate Formulation Diagnostics")
    parser.add_argument("--data-dir", default=".", help="Directory containing export*.csv, test*.csv, DOexp.csv")
    parser.add_argument("--out-dir", default="results_2_4", help="Output directory for CSV tables, JSON summary, and figures")
    parser.add_argument("--val-csv", default=None, help="Optional CSV of independent experimental DO measurements")
    parser.add_argument("--val-xlsx", default=None, help="Optional Excel (.xlsx) of independent experimental DO measurements")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    t_start = time.perf_counter()

    print("[1/7] Loading 42 ANSYS Fluent training snapshots and geometry...")
    t_load0 = time.perf_counter()
    coords, df_geo, params_train, S_T, S_U = load_training_snapshots(args.data_dir)
    offline_load_s = time.perf_counter() - t_load0
    tests = load_test_snapshots(df_geo, S_U, args.data_dir)
    do_data = load_do_table(os.path.join(args.data_dir, "DOexp.csv"))
    print(f"      Loaded N={S_T.shape[0]} nodes, M={S_T.shape[1]} training snapshots, {len(tests)} test snapshots ({offline_load_s:.2f} s).")

    print("[2/7] Computing POD singular-value spectra & retained-energy fractions...")
    svd_summary = analyze_svd_spectrum(S_T, S_U, args.out_dir)

    print("[3/7] Running parameter scaling & RBF shape parameter (epsilon) study...")
    rbf_summary, rom_rec = analyze_rbf_scaling_and_epsilon(params_train, S_T, S_U, tests, args.out_dir)

    print("[4/7] Computing volume-weighted & boundary/corner zone errors (R1 Sec 3.3)...")
    zone_summary = analyze_zone_and_volume_weighted_errors(rom_rec, tests, coords, args.data_dir, args.out_dir)

    print("[5/7] Benchmarking POD-RBF vs. simpler interpolation & regression methods (R3 #8)...")
    method_comp = compare_pod_vs_simpler_methods(params_train, S_T, S_U, tests, rom_rec, args.out_dir)

    print("[6/7] Auditing DOexp.csv grid, non-uniqueness seam, extrapolation & external DO validation...")
    do_summary, p1_xyz, p2_xyz = audit_do_grid_and_extrapolation(do_data, S_T, S_U, coords, args.out_dir)

    ext_summary = None
    val_path = args.val_csv or args.val_xlsx
    if not val_path:
        default_val = os.path.join(args.data_dir, "Do_Validation_DataSet.csv")
        if os.path.exists(default_val):
            val_path = default_val

    if val_path:
        print(f"      Evaluating external experimental DO validation file: {val_path}")
        ext_summary = evaluate_external_validation(val_path, rom_rec, do_data, coords, p1_xyz, p2_xyz, args.out_dir)
    else:
        print("      No external DO validation file passed (--val-csv / --val-xlsx).")
        print(f"      Template written to {os.path.join(args.out_dir, 'validation_template.csv')}.")

    print("[7/7] Running separated offline & online computational timing benchmarks (R1 Sec 3.5)...")
    timing_summary = benchmark_computational_timings(
        rom_rec, do_data, coords, args.data_dir, args.out_dir, offline_load_s=offline_load_s, n_reps=30
    )

    report = {
        "runtime_seconds": round(time.perf_counter() - t_start, 2),
        "svd_summary": svd_summary,
        "rbf_summary": rbf_summary,
        "zone_and_volume_weighted_summary": zone_summary,
        "pod_vs_simpler_methods": method_comp,
        "do_audit_summary": do_summary,
        "external_validation_summary": ext_summary,
        "computational_timings": timing_summary,
    }
    with open(os.path.join(args.out_dir, "summary_2_4.json"), "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)

    print("\n================ SECTION 2.4 DIAGNOSTIC SUMMARY ================")
    print(json.dumps(report, indent=2))
    print(f"\nAll tables and 300-DPI figures saved to: {os.path.abspath(args.out_dir)}")


if __name__ == "__main__":
    main()
