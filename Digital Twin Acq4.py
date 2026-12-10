import sys
import time
import pandas as pd
import numpy as np
import pyvista as pv
import serial
from serial.tools import list_ports
import matplotlib.pyplot as plt 
from PyQt5 import QtWidgets, QtCore, QtGui
from pyvistaqt import QtInteractor
from scipy.linalg import svd
from scipy.interpolate import Rbf, PchipInterpolator
from itertools import product
from scipy.spatial import KDTree
from sklearn.linear_model import LinearRegression

# Offline CFD training snapshot bounds (42 cases: 24-30 C x 0-5 L/min; Q=0..1 acts as boundary buffer)
T_TRAIN_MIN, T_TRAIN_MAX = 24.0, 30.0
Q_TRAIN_MIN, Q_TRAIN_MAX = 0.0, 5.0

# Online validated operational clipping bounds (Algorithm 2 & Table 4 in revised manuscript/rebuttal)
T_MIN_VALID, T_MAX_VALID = 24.0, 30.0
Q_MIN_VALID, Q_MAX_VALID = 2.0, 5.0

# Multiquadric RBF shape parameter on normalized [0, 1]^2 domain (selected via interior LOOCV, cond(A) < 1e7):
# SciPy uses phi(r) = sqrt((r / eps_scipy)^2 + 1), equivalent to textbook phi(r) = sqrt(1 + (eps_math * r)^2)
# with eps_math = 1 / eps_scipy = 2.50.
RBF_EPSILON_SCALED = 0.40
RBF_EPSILON_MATH = 1.0 / RBF_EPSILON_SCALED


def do_saturation_benson_krause(t_celsius):
    """Freshwater DO equilibrium saturation [mg/L] at 1 atm (Benson & Krause, 1984)."""
    tk = np.asarray(t_celsius, dtype=float) + 273.15
    ln_c = (
        -139.34411
        + 1.575701e5 / tk
        - 6.642308e7 / (tk ** 2)
        + 1.243800e10 / (tk ** 3)
        - 8.621949e11 / (tk ** 4)
    )
    return np.exp(ln_c)


class _VectorizedPchip2D:
    """Fast vectorized 2D tensor-product shape-preserving PCHIP interpolator (domain-clamped)."""

    def __init__(self, x_grid, y_grid, z_grid):
        self.x = np.asarray(x_grid, dtype=float)
        self.y = np.asarray(y_grid, dtype=float)
        self.z = np.asarray(z_grid, dtype=float)
        self._pchip_y = PchipInterpolator(self.y, self.z, axis=1)

    @staticmethod
    def _eval_pchip_1d_batch(x, Y, xq):
        m = len(x)
        h = np.diff(x)[:, None]
        delta = np.diff(Y, axis=0) / h
        d = np.zeros_like(Y)
        if m > 2:
            same_sign = (delta[:-1] * delta[1:]) > 0
            w1 = 2.0 * h[1:] + h[:-1]
            w2 = h[1:] + 2.0 * h[:-1]
            denom = np.where(
                same_sign,
                w1 / np.where(same_sign, delta[:-1], 1.0) + w2 / np.where(same_sign, delta[1:], 1.0),
                1.0,
            )
            d[1:-1] = np.where(same_sign, (w1 + w2) / denom, 0.0)

        def edge_slope(h0, h1, m0, m1):
            s = ((2.0 * h0 + h1) * m0 - h0 * m1) / (h0 + h1)
            s = np.where(np.sign(s) != np.sign(m0), 0.0, s)
            s = np.where((np.sign(m0) != np.sign(m1)) & (np.abs(s) > 3.0 * np.abs(m0)), 3.0 * m0, s)
            return s

        if m == 2:
            d[0] = delta[0]
            d[1] = delta[0]
        else:
            d[0] = edge_slope(h[0], h[1], delta[0], delta[1])
            d[-1] = edge_slope(h[-1], h[-2], delta[-1], delta[-2])

        idx = np.clip(np.searchsorted(x, xq, side="right") - 1, 0, m - 2)
        cols = np.arange(Y.shape[1])
        hk = x[idx + 1] - x[idx]
        t = (xq - x[idx]) / hk
        t2 = t * t
        t3 = t2 * t
        return (
            (2.0 * t3 - 3.0 * t2 + 1.0) * Y[idx, cols]
            + (t3 - 2.0 * t2 + t) * hk * d[idx, cols]
            + (-2.0 * t3 + 3.0 * t2) * Y[idx + 1, cols]
            + (t3 - t2) * hk * d[idx + 1, cols]
        )

    def __call__(self, xq, yq):
        xq_c = np.clip(np.atleast_1d(np.asarray(xq, dtype=float)), self.x[0], self.x[-1])
        yq_c = np.clip(np.atleast_1d(np.asarray(yq, dtype=float)), self.y[0], self.y[-1])
        return self._eval_pchip_1d_batch(self.x, self._pchip_y(yq_c), xq_c)


# --- 0. DO MODEL SETUP ---
class DOModel:
    """
    Bounded empirical DO surrogate calibrated on steady-state clean-water measurements (DOexp.csv).
    Supports:
      - mode='bounded_pchip' (default, validated best on Do_Validation_DataSet.csv: MAE=0.1368 mg/L,
        RMSE=0.1894 mg/L, 100% within BLE-9100 +/-0.45 mg/L spec): domain-clamped monotone 2D PCHIP
        DO = f(T, V) bounded by [0, DO_sat(T)].
      - mode='supply_aware' (optional): supply-aware bounded DO = f(T, Q, V) separating global
        aeration supply Q from local hydrodynamic mixing V.
    Both modes eliminate unbounded cubic extrapolation artifacts in high-speed jet regions.
    """

    def __init__(self, csv_path='DOexp.csv', mode='bounded_pchip'):
        self.mode = mode
        try:
            df = pd.read_csv(csv_path, header=None)
            self.v_vals = df.iloc[1, 2:].astype(float).values
            self.t_vals = df.iloc[2:, 1].astype(float).values
            self.z_data = df.iloc[2:, 2:].astype(float).values

            # Separate Point 1 (cols 0..5, Q=0..5) and Point 2 (cols 6..10, Q=1..5, sharing Q=0)
            self.q_vals = np.arange(6, dtype=float)
            self.p1_v = self.v_vals[:6]
            self.p2_v = np.r_[0.0, self.v_vals[6:]]
            self.do_p1 = self.z_data[:, :6]
            self.do_p2 = np.column_stack([self.z_data[:, 0], self.z_data[:, 6:]])

            # Primary bounded 2D PCHIP f(T, V) interpolator (M1)
            self.interpolator = _VectorizedPchip2D(self.t_vals, self.v_vals, self.z_data)

            # Optional supply-aware f(T, Q, V) interpolators (M2)
            self._interp_p1 = _VectorizedPchip2D(self.t_vals, self.q_vals, self.do_p1)
            self._interp_p2 = _VectorizedPchip2D(self.t_vals, self.q_vals, self.do_p2)
            self._interp_stag = PchipInterpolator(self.t_vals, self.do_p1[:, 0])
            self._v1_of_q = PchipInterpolator(self.q_vals, self.p1_v)
            self._v2_of_q = PchipInterpolator(self.q_vals, self.p2_v)
            self.v_max_calibrated = float(self.v_vals[-1])
        except Exception as e:
            print(f"DO Model Load Error: {e}")
            self.interpolator = None

    def predict_array(self, velocities, temperatures, flow_rate=None, mode=None):
        v_arr = np.maximum(0.0, np.atleast_1d(np.asarray(velocities, dtype=float)))
        t_arr = np.atleast_1d(np.asarray(temperatures, dtype=float))
        if self.interpolator is None:
            return np.zeros_like(v_arr)

        active_mode = mode or self.mode
        t_c = np.clip(t_arr, self.t_vals[0], self.t_vals[-1])

        if active_mode != 'supply_aware' or flow_rate is None:
            v_c = np.clip(v_arr, self.v_vals[0], self.v_vals[-1])
            results = self.interpolator(t_c, v_c)
            return np.clip(results, 0.0, do_saturation_benson_krause(t_c))

        q_arr = np.broadcast_to(np.asarray(flow_rate, dtype=float), t_c.shape)
        q_c = np.clip(q_arr, self.q_vals[0], self.q_vals[-1])

        do1 = self._interp_p1(t_c, q_c)
        do2 = self._interp_p2(t_c, q_c)
        do0 = self._interp_stag(t_c)
        v1 = np.maximum(0.0, self._v1_of_q(q_c))
        v2 = np.maximum(v1 + 1e-9, self._v2_of_q(q_c))

        results = np.empty_like(t_c)
        stag_mask = q_c <= 1e-6
        results[stag_mask] = do0[stag_mask]

        act = ~stag_mask
        if np.any(act):
            va, v1a, v2a = v_arr[act], v1[act], v2[act]
            d0a, d1a, d2a = do0[act], do1[act], do2[act]
            out = np.empty_like(va)

            low = va < v1a
            mid = (va >= v1a) & (va <= v2a)
            high = va > v2a

            if np.any(low):
                w_low = np.clip(va[low] / np.maximum(v1a[low], 1e-9), 0.0, 1.0)
                out[low] = d0a[low] + (d1a[low] - d0a[low]) * np.sqrt(w_low)
            if np.any(mid):
                eps_v = 1e-4
                w_mid = (np.log(va[mid] + eps_v) - np.log(v1a[mid] + eps_v)) / (
                    np.log(v2a[mid] + eps_v) - np.log(v1a[mid] + eps_v)
                )
                out[mid] = d1a[mid] + (d2a[mid] - d1a[mid]) * np.clip(w_mid, 0.0, 1.0)
            if np.any(high):
                out[high] = d2a[high]
            results[act] = out

        return np.clip(results, 0.0, do_saturation_benson_krause(t_c))
    
# --- 1. DATA LOADING UTILITY ---
def load_ansys_csv(path, cols):
    try:
        with open(path, 'r') as f: lines = f.readlines()
        start = next(i for i, line in enumerate(lines) if "Node" in line)
        df = pd.read_csv(path, skiprows=start)
        df.columns = [c.strip() for c in df.columns]
        return df[cols].apply(pd.to_numeric, errors='coerce').dropna()
    except: return None

# --- 2. DO VALIDATION WINDOW (UPDATED WITH LIVE RECALCULATION) ---
class DOValidationWindow(QtWidgets.QDialog):
    def __init__(self, main_app):
        super().__init__(main_app)
        self.main_app = main_app
        self.setWindowTitle("DO Surrogate Experimental Validation")
        self.resize(1000, 650)
        self.setStyleSheet("background-color: #f0f3f4;")
        
        self.plot_data = None 
        self.is_updating = False 
        
        layout = QtWidgets.QVBoxLayout(self)
        
        lbl_header = QtWidgets.QLabel("Random Sampling & Error Distribution")
        lbl_header.setStyleSheet("font-size: 20px; font-weight: bold; color: #2C3E50;")
        layout.addWidget(lbl_header)
        
        ctrl_layout = QtWidgets.QHBoxLayout()
        self.spin_n = QtWidgets.QSpinBox()
        self.spin_n.setRange(1, 100)
        self.spin_n.setValue(10)
        
        btn_load = QtWidgets.QPushButton("Load CSV/Excel")
        btn_load.setStyleSheet("background-color: #16A085; color: white; padding: 8px; font-weight: bold;")
        btn_load.clicked.connect(self.load_validation_file)

        btn_generate = QtWidgets.QPushButton("1. Generate Points")
        btn_generate.setStyleSheet("background-color: #2980B9; color: white; padding: 8px; font-weight: bold;")
        btn_generate.clicked.connect(self.generate_points)
        
        btn_calc = QtWidgets.QPushButton("2. Calculate Errors")
        btn_calc.setStyleSheet("background-color: #27AE60; color: white; padding: 8px; font-weight: bold;")
        btn_calc.clicked.connect(self.calculate_errors)

        btn_plot = QtWidgets.QPushButton("3. Plot Error Distributions")
        btn_plot.setStyleSheet("background-color: #8E44AD; color: white; padding: 8px; font-weight: bold;")
        btn_plot.clicked.connect(self.show_plots)

        btn_export = QtWidgets.QPushButton("4. Export to Excel")
        btn_export.setStyleSheet("background-color: #E67E22; color: white; padding: 8px; font-weight: bold;")
        btn_export.clicked.connect(self.export_excel)
        
        ctrl_layout.addWidget(QtWidgets.QLabel("Random Points:"))
        ctrl_layout.addWidget(self.spin_n)
        ctrl_layout.addWidget(btn_load)
        ctrl_layout.addWidget(btn_generate)
        ctrl_layout.addWidget(btn_calc)
        ctrl_layout.addWidget(btn_plot)
        ctrl_layout.addWidget(btn_export)
        ctrl_layout.addStretch()
        layout.addLayout(ctrl_layout)
        
        self.table = QtWidgets.QTableWidget(0, 8)
        self.table.setHorizontalHeaderLabels(["Q (L/min)", "T (°C)", "X (m)", "Y (m)", "Z (m)", "ROM DO (Pred)", "Exp DO (Input)", "Local Error %"])
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Stretch)
        self.table.setStyleSheet("background-color: white; gridline-color: #d0d3d4;")
        
        self.table.cellChanged.connect(self.on_cell_changed)
        layout.addWidget(self.table)
        
        res_layout = QtWidgets.QHBoxLayout()
        self.lbl_mae = QtWidgets.QLabel("MAE: -- mg/L")
        self.lbl_rmse = QtWidgets.QLabel("RMSE: -- mg/L")
        self.lbl_global = QtWidgets.QLabel("Global Relative Error: -- %")
        
        for lbl in [self.lbl_mae, self.lbl_rmse, self.lbl_global]:
            lbl.setStyleSheet("font-size: 16px; font-weight: bold; color: #C0392B; padding: 10px; border: 1px solid #C0392B; background-color: #FDEDEC;")
            res_layout.addWidget(lbl)
            
        layout.addLayout(res_layout)

    def load_validation_file(self):
        """Load measured experimental DO validation points from CSV or Excel (e.g. Do_Validation_DataSet.csv)."""
        file_path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Load Experimental DO Validation Dataset", "Do_Validation_DataSet.csv",
            "Data Files (*.csv *.xlsx *.xls)"
        )
        if not file_path:
            return
        try:
            if file_path.lower().endswith((".xlsx", ".xls")):
                df = pd.read_excel(file_path)
            else:
                try:
                    df = pd.read_csv(file_path, encoding="utf-8-sig")
                except UnicodeDecodeError:
                    df = pd.read_csv(file_path, encoding="latin1")
            df = df.loc[:, ~df.columns.astype(str).str.startswith("Unnamed")].copy()

            def find_col(cands):
                for cand in cands:
                    for col in df.columns:
                        cl = str(col).strip().lower()
                        if cand == cl or cand in cl:
                            return col
                raise ValueError(f"Missing required column matching {cands}")

            cq = find_col(["q (l/min)", "q (", "flow"])
            ct = find_col(["t (°c)", "t (c)", "t (", "temp"])
            cx = find_col(["x (m)", "x ("])
            cy = find_col(["y (m)", "y ("])
            cz = find_col(["z (m)", "z ("])
            ce = find_col(["measured do", "do_exp", "exp do", "obs"])

            df = df[pd.to_numeric(df[cq], errors="coerce").notna() & pd.to_numeric(df[ce], errors="coerce").notna()].copy()
            self.is_updating = True
            self.table.setRowCount(len(df))
            for i, (_, r) in enumerate(df.iterrows()):
                q, t = float(r[cq]), float(r[ct])
                x, y, z = float(r[cx]), float(r[cy]), float(r[cz])
                exp_do = float(r[ce])
                T_recon, _, Vmag, _ = self.main_app.reconstruct_fields(t, q)
                _, idx = self.main_app.rom_tree.query([x, y, z])
                do_pred = self.main_app.solver_do.predict_array(np.array([Vmag[idx]]), np.array([T_recon[idx]]), flow_rate=q)[0]

                self.table.setItem(i, 0, QtWidgets.QTableWidgetItem(f"{q:.2f}"))
                self.table.setItem(i, 1, QtWidgets.QTableWidgetItem(f"{t:.2f}"))
                self.table.setItem(i, 2, QtWidgets.QTableWidgetItem(f"{x:.4f}"))
                self.table.setItem(i, 3, QtWidgets.QTableWidgetItem(f"{y:.4f}"))
                self.table.setItem(i, 4, QtWidgets.QTableWidgetItem(f"{z:.4f}"))
                pred_item = QtWidgets.QTableWidgetItem(f"{do_pred:.3f}")
                pred_item.setFlags(QtCore.Qt.ItemIsEnabled)
                self.table.setItem(i, 5, pred_item)
                exp_item = QtWidgets.QTableWidgetItem(f"{exp_do:.3f}")
                exp_item.setBackground(QtGui.QColor("#FEF9E7"))
                self.table.setItem(i, 6, exp_item)
                err_item = QtWidgets.QTableWidgetItem("--")
                err_item.setFlags(QtCore.Qt.ItemIsEnabled)
                self.table.setItem(i, 7, err_item)
            self.is_updating = False
            self.calculate_errors()
        except Exception as exc:
            self.is_updating = False
            QtWidgets.QMessageBox.critical(self, "Load Error", f"Failed to load validation file:\n{exc}")

    def generate_points(self):
        self.is_updating = True 

        n = self.spin_n.value()
        self.table.setRowCount(n)
        
        Q_rand = np.round(np.random.uniform(2.0, 5.0, n), 1)
        T_rand = np.round(np.random.uniform(24.0, 30.0, n), 1)
        X_rand = np.round(np.random.uniform(0.0, 0.39, n), 2)
        Y_rand = np.round(np.random.uniform(0.0, 0.15, n), 2)
        Z_rand = np.round(np.random.uniform(-0.10, 0.0, n), 2)
        
        for i in range(n):
            q, t = Q_rand[i], T_rand[i]
            x, y, z = X_rand[i], Y_rand[i], Z_rand[i]
            
            T_recon, _, Vmag, _ = self.main_app.reconstruct_fields(t, q)
            
            _, idx = self.main_app.rom_tree.query([x, y, z])
            T_p, V_p = T_recon[idx], Vmag[idx]
            DO_pred = self.main_app.solver_do.predict_array(np.array([V_p]), np.array([T_p]), flow_rate=q)[0]
            
            self.table.setItem(i, 0, QtWidgets.QTableWidgetItem(f"{q:.1f}"))
            self.table.setItem(i, 1, QtWidgets.QTableWidgetItem(f"{t:.1f}"))
            self.table.setItem(i, 2, QtWidgets.QTableWidgetItem(f"{x:.2f}"))
            self.table.setItem(i, 3, QtWidgets.QTableWidgetItem(f"{y:.2f}"))
            self.table.setItem(i, 4, QtWidgets.QTableWidgetItem(f"{z:.2f}"))
            
            pred_item = QtWidgets.QTableWidgetItem(f"{DO_pred:.3f}")
            pred_item.setFlags(QtCore.Qt.ItemIsEnabled) 
            self.table.setItem(i, 5, pred_item)
            
            exp_item = QtWidgets.QTableWidgetItem("0.00")
            exp_item.setBackground(QtGui.QColor("#FEF9E7")) 
            self.table.setItem(i, 6, exp_item)
            
            err_item = QtWidgets.QTableWidgetItem("--")
            err_item.setFlags(QtCore.Qt.ItemIsEnabled)
            self.table.setItem(i, 7, err_item)

        self.plot_data = None 
        self.is_updating = False 

    def on_cell_changed(self, row, col):
        if self.is_updating:
            return 

        if col in [0, 1, 2, 3, 4]:
            try:
                q = float(self.table.item(row, 0).text())
                t = float(self.table.item(row, 1).text())
                x = float(self.table.item(row, 2).text())
                y = float(self.table.item(row, 3).text())
                z = float(self.table.item(row, 4).text())
                
                T_recon, _, Vmag, _ = self.main_app.reconstruct_fields(t, q)
                
                _, idx = self.main_app.rom_tree.query([x, y, z])
                T_p, V_p = T_recon[idx], Vmag[idx]
                DO_pred = self.main_app.solver_do.predict_array(np.array([V_p]), np.array([T_p]), flow_rate=q)[0]
                
                self.is_updating = True
                self.table.item(row, 5).setText(f"{DO_pred:.3f}")
                
                if self.table.item(row, 7) is not None:
                    self.table.item(row, 7).setText("--")
                    
                self.is_updating = False
                
            except (ValueError, AttributeError):
                pass

    def calculate_errors(self):
        n = self.table.rowCount()
        data = []
        
        for i in range(n):
            try:
                q = float(self.table.item(i, 0).text())
                t = float(self.table.item(i, 1).text())
                x = float(self.table.item(i, 2).text())
                y = float(self.table.item(i, 3).text())
                z = float(self.table.item(i, 4).text())
                pred = float(self.table.item(i, 5).text())
                exp = float(self.table.item(i, 6).text())
                
                if exp > 0:
                    err = abs(exp - pred) / exp * 100
                else:
                    err = 0.0
                
                self.is_updating = True 
                self.table.setItem(i, 7, QtWidgets.QTableWidgetItem(f"{err:.2f}"))
                self.is_updating = False
                
                data.append({'Point ID': i+1, 'Q (L/min)': q, 'T (°C)': t, 'X (m)': x, 'Y (m)': y, 'Z (m)': z, 
                             'ROM DO': pred, 'Exp DO': exp, 'Local Error (%)': err})
            except ValueError:
                QtWidgets.QMessageBox.warning(self, "Input Error", f"Invalid input at row {i+1}")
                return

        self.plot_data = pd.DataFrame(data)
        
        preds = self.plot_data['ROM DO'].values
        exps = self.plot_data['Exp DO'].values
        
        mae = np.mean(np.abs(exps - preds))
        rmse = np.sqrt(np.mean((exps - preds)**2))
        
        norm_exp = np.linalg.norm(exps)
        global_err = (np.linalg.norm(exps - preds) / norm_exp * 100) if norm_exp > 0 else 0.0
            
        self.lbl_mae.setText(f"MAE: {mae:.4f} mg/L")
        self.lbl_rmse.setText(f"RMSE: {rmse:.4f} mg/L")
        self.lbl_global.setText(f"Global Relative Error: {global_err:.2f} %")

    def show_plots(self):
        if self.plot_data is None:
            QtWidgets.QMessageBox.warning(self, "Warning", "Please calculate errors first!")
            return
            
        df = self.plot_data
        
        fig, axs = plt.subplots(1, 3, figsize=(16, 5))
        fig.canvas.manager.set_window_title('DO Surrogate Error Analysis')
        
        axs[0].bar(df['Point ID'], df['Local Error (%)'], color='skyblue', edgecolor='black')
        axs[0].set_title('Local Relative Error per Spatial Point', fontweight='bold')
        axs[0].set_xlabel('Random Test Point ID')
        axs[0].set_ylabel('Relative Error (%)')
        axs[0].set_xticks(df['Point ID'])
        
        axs[1].scatter(df['Q (L/min)'], df['Local Error (%)'], color='coral', s=100, edgecolors='black', alpha=0.8)
        axs[1].set_title('Error Distribution vs. Flow Rate', fontweight='bold')
        axs[1].set_xlabel('Flow Rate (L/min)')
        axs[1].set_ylabel('Relative Error (%)')
        axs[1].grid(True, linestyle='--', alpha=0.7)
        
        axs[2].scatter(df['T (°C)'], df['Local Error (%)'], color='mediumseagreen', s=100, edgecolors='black', alpha=0.8)
        axs[2].set_title('Error Distribution vs. Temperature', fontweight='bold')
        axs[2].set_xlabel('Temperature (°C)')
        axs[2].set_ylabel('Relative Error (%)')
        axs[2].grid(True, linestyle='--', alpha=0.7)
        
        plt.tight_layout()
        plt.show()

    def export_excel(self):
        if self.plot_data is None:
            QtWidgets.QMessageBox.warning(self, "Warning", "Please calculate errors first!")
            return
            
        options = QtWidgets.QFileDialog.Options()
        file_path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save Validation Results", "DO_Validation_Results.xlsx", "Excel Files (*.xlsx)", options=options)
        
        if file_path:
            try:
                metrics = pd.DataFrame([{
                    'Point ID': 'METRICS',
                    'ROM DO': self.lbl_mae.text(),
                    'Exp DO': self.lbl_rmse.text(),
                    'Local Error (%)': self.lbl_global.text()
                }])
                df_export = pd.concat([self.plot_data, metrics], ignore_index=True)
                
                df_export.to_excel(file_path, index=False)
                QtWidgets.QMessageBox.information(self, "Success", f"Validation data successfully exported to:\n{file_path}")
            except Exception as e:
                QtWidgets.QMessageBox.critical(self, "Export Error", f"Failed to save Excel file:\n{str(e)}")

# --- 3. MAIN APPLICATION ---
class ROMApp(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("Digital Twin Acq - Live High-Visibility Dashboard")
        self.display_mode = "Temperature" 
        self.camera_view = "XY"
        self.vector_submode = "Top"
        self.pt = np.array([0.0, 0.0, 0.0])
        self.ser = None
        self.connected_port = None
        self.current_inputs = {'temp': 25.0, 'flow': 0.0, 'ph': 7.0}
        self.is_test_mode = False

        # Telemetry health & stale-data watchdog (addresses Reviewer 1 Sec 3.1)
        self.STALE_TIMEOUT_SEC = 2.5
        self.last_packet_time = None
        self.is_stale = False
        self.serial_fault_msg = None
        self.last_out_of_domain = False

        # ตัวแปรสำหรับระบบแจ้งเตือน (Alarm & Blinking)
        self.alarms = {'temp': False, 'flow': False, 'ph': False, 'do': False}
        self.blink_state = False
        self.blink_timer = QtCore.QTimer()
        self.blink_timer.timeout.connect(self.blink_warnings)
        self.blink_timer.start(500) # กระพริบทุกๆ 0.5 วินาที

        self.setup_engine()
        self.setup_ui()
        
        self.update_connection_ui_state(False)

        self.acq_timer = QtCore.QTimer()
        self.acq_timer.timeout.connect(self.read_serial_data)
        self.acq_timer.start(500) 

    def scale_params(self, t_vals, q_vals):
        """Min-max scale (T, Q) over the 42-case CFD training domain [24, 30] C x [0, 5] L/min to [0, 1]^2."""
        t_norm = (np.asarray(t_vals, dtype=float) - T_TRAIN_MIN) / (T_TRAIN_MAX - T_TRAIN_MIN)
        q_norm = (np.asarray(q_vals, dtype=float) - Q_TRAIN_MIN) / (Q_TRAIN_MAX - Q_TRAIN_MIN)
        return t_norm, q_norm

    def reconstruct_fields(self, t_raw, q_raw, enforce_operational_clip=True):
        """
        Reconstruct 3D Temperature and Velocity fields via scaled POD-RBF (Algorithm 2).
        By default enforces the validated operational clipping bounds [24, 30] C x [2, 5] L/min
        while retaining raw telemetry for Algorithm 3 threshold alarms and flagging out-of-domain states.
        """
        out_of_domain = not (T_MIN_VALID <= t_raw <= T_MAX_VALID and Q_MIN_VALID <= q_raw <= Q_MAX_VALID)
        if enforce_operational_clip:
            t_clamped = float(np.clip(t_raw, T_MIN_VALID, T_MAX_VALID))
            q_clamped = float(np.clip(q_raw, Q_MIN_VALID, Q_MAX_VALID))
        else:
            t_clamped = float(np.clip(t_raw, T_TRAIN_MIN, T_TRAIN_MAX))
            q_clamped = float(np.clip(q_raw, Q_TRAIN_MIN, Q_TRAIN_MAX))
        t_s, q_s = self.scale_params(t_clamped, q_clamped)

        a_T = np.array([f(t_s, q_s) for f in self.rbf_T])
        a_U = np.array([f(t_s, q_s) for f in self.rbf_U])
        T_recon = self.Phi_T @ a_T
        U_recon = (self.Phi_U @ a_U).reshape(3, self.N).T
        Vmag = np.linalg.norm(U_recon, axis=1)
        return T_recon, U_recon, Vmag, out_of_domain

    def setup_engine(self):
        start_time = time.perf_counter()
        T_axis = np.linspace(T_TRAIN_MIN, T_TRAIN_MAX, 7)
        Q_axis = np.linspace(Q_TRAIN_MIN, Q_TRAIN_MAX, 6)
        self.params_train = np.array(list(product(T_axis, Q_axis)))
        t_train_s, q_train_s = self.scale_params(self.params_train[:, 0], self.params_train[:, 1])

        df_geo = load_ansys_csv('exportgeometry.csv', ['Node Number', 'X [ m ]', 'Y [ m ]', 'Z [ m ]'])
        self.snaps = {'T': [], 'u': [], 'v': [], 'w': []}
        for i in range(1, 43):
            df_p = load_ansys_csv(f'export{i}.csv', ['Node Number', 'Temperature [ C ]', 'Velocity u [ m s^-1 ]', 'Velocity v [ m s^-1 ]', 'Velocity w [ m s^-1 ]'])
            m = pd.merge(df_geo, df_p, on='Node Number').sort_values('Node Number')
            for k in self.snaps: self.snaps[k].append(m['Temperature [ C ]' if k=='T' else f'Velocity {k} [ m s^-1 ]'].values)

        # Direct POD ranks calibrated from singular-value spectra:
        #   - Temperature T: r_T = 8 (>99.9999% retained energy)
        #   - Velocity U:    r_U = 5 (exact numerical rank, 100% energy; avoids 3 zero modes)
        self.r_T = 8
        self.r_U = 5
        self.r = self.r_T
        self.N = len(self.snaps['T'][0])
        S_T = np.array(self.snaps['T']).T
        S_U = np.vstack([np.array(self.snaps['u']).T, np.array(self.snaps['v']).T, np.array(self.snaps['w']).T])

        U_T, s_T, _ = svd(S_T, full_matrices=False)
        self.Phi_T = U_T[:, :self.r_T]
        Alpha_T = self.Phi_T.T @ S_T
        self.energy_T_pct = float(np.sum(s_T[:self.r_T] ** 2) / np.sum(s_T ** 2) * 100.0)
        self.rbf_T = [
            Rbf(t_train_s, q_train_s, Alpha_T[j, :], function='multiquadric', epsilon=RBF_EPSILON_SCALED)
            for j in range(self.r_T)
        ]

        U_U, s_U, _ = svd(S_U, full_matrices=False)
        self.Phi_U = U_U[:, :self.r_U]
        Alpha_U = self.Phi_U.T @ S_U
        self.energy_U_pct = float(np.sum(s_U[:self.r_U] ** 2) / np.sum(s_U ** 2) * 100.0)
        self.rbf_U = [
            Rbf(t_train_s, q_train_s, Alpha_U[j, :], function='multiquadric', epsilon=RBF_EPSILON_SCALED)
            for j in range(self.r_U)
        ]
        self.solver_do = DOModel('DOexp.csv'); self.coords = m[['X [ m ]', 'Y [ m ]', 'Z [ m ]']].values
        self.cloud = pv.PolyData(self.coords); self.rom_tree = KDTree(self.coords)
        self.boundaries = {}
        for name in ['inlet', 'outlet', 'wall', 'symmetry', 'wall top']:
            mesh = pv.read(f"{name}.stl")
            _, idx = self.rom_tree.query(mesh.points); self.boundaries[name] = {'mesh': mesh, 'indices': idx}
        self.clim_temp = [S_T.min(), S_T.max()]; self.clim_vel = [0, np.sqrt(S_U**2).max()]; self.clim_Do = [3, 10]
        end_time = time.perf_counter()
        elapsed_time = end_time - start_time
        print(
            f"ROM setup time: {elapsed_time:.4f} s | "
            f"r_T={self.r_T} ({self.energy_T_pct:.4f}%), r_U={self.r_U} ({self.energy_U_pct:.4f}%), "
            f"scaled MQ eps_scipy={RBF_EPSILON_SCALED:.2f} (eps_math={RBF_EPSILON_MATH:.2f})"
        )

    def setup_ui(self):
        cw = QtWidgets.QWidget()
        self.setCentralWidget(cw)
        cw.setStyleSheet("background-color: #e6e6e6;") 
        
        main_layout = QtWidgets.QVBoxLayout(cw)
        main_layout.setContentsMargins(0, 0, 0, 0)
        main_layout.setSpacing(8) 

        # --- 1. HEADER ---
        header = QtWidgets.QLabel("Digital Twin for Aquarium Monitoring")
        header.setStyleSheet("background-color: #1A5276; color: white; font-size: 35px; font-weight: bold; padding: 15px;")
        header.setAlignment(QtCore.Qt.AlignCenter)
        main_layout.addWidget(header)

        # Out-of-domain warning banner (visible only when raw telemetry exceeds [24, 30] C or [0, 5] L/min)
        self.lbl_domain_warn = QtWidgets.QLabel("")
        self.lbl_domain_warn.setStyleSheet(
            "background-color: #FCF3CF; color: #9A7D0A; font-size: 14px; font-weight: bold; "
            "padding: 6px; border-bottom: 1px solid #D4AC0D;"
        )
        self.lbl_domain_warn.setAlignment(QtCore.Qt.AlignCenter)
        self.lbl_domain_warn.setVisible(False)
        main_layout.addWidget(self.lbl_domain_warn)

        # Content Layout
        content_layout = QtWidgets.QHBoxLayout()
        content_layout.setContentsMargins(35, 10, 35, 20)
        main_layout.addLayout(content_layout)

        # ==========================================
        #               ฝั่งซ้าย (3D & Controls)
        # ==========================================
        left_layout = QtWidgets.QVBoxLayout()
        content_layout.addLayout(left_layout, stretch=7)

        # 1.1 Flow Rate Banner
        flow_frame = QtWidgets.QFrame()
        flow_frame.setStyleSheet("background-color: #1A5276; border-radius: 0px;")
        flow_layout = QtWidgets.QHBoxLayout(flow_frame)
        flow_layout.setContentsMargins(10, 8, 10, 8)

        icon_flow_lbl = QtWidgets.QLabel()
        pixmap_flow = QtGui.QPixmap("icon_flow.png")
        pixmap_flow = pixmap_flow.scaled(100, 100, QtCore.Qt.KeepAspectRatio, QtCore.Qt.SmoothTransformation)
        icon_flow_lbl.setPixmap(pixmap_flow)
        
        flow_title = QtWidgets.QLabel(" Flow Rate [L/min] (Meas.):")
        flow_title.setStyleSheet("color: white; font-size: 25px; font-weight: bold; border: none;")
        
        white_box_flow = QtWidgets.QFrame()
        white_box_flow.setStyleSheet("background-color: white; border: 1px solid black;")
        white_box_flow.setFixedWidth(150)  
        
        wb_flow_layout = QtWidgets.QHBoxLayout(white_box_flow)
        wb_flow_layout.setContentsMargins(5, 2, 10, 2) 
        wb_flow_layout.setSpacing(5)

        self.card_q_in = QtWidgets.QLabel("0.00")
        self.card_q_in.setStyleSheet("color: black; font-size: 25px; font-weight: bold; border: none;")
        self.card_q_in.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)

        self.warn_q_in = QtWidgets.QLabel()
        warn_pix_q = QtGui.QPixmap("icon_warning.png").scaled(25, 25, QtCore.Qt.KeepAspectRatio, QtCore.Qt.SmoothTransformation)
        self.warn_q_in.setPixmap(warn_pix_q)
        self.warn_q_in.setFixedSize(25, 25)
        self.warn_q_in.setVisible(False) 
        self.warn_q_in.setStyleSheet("border: none;")

        wb_flow_layout.addWidget(self.warn_q_in)
        wb_flow_layout.addWidget(self.card_q_in, stretch=1)
        
        flow_layout.addStretch()
        flow_layout.addWidget(icon_flow_lbl) 
        flow_layout.addWidget(flow_title)
        flow_layout.addWidget(white_box_flow) 
        flow_layout.addStretch()
        left_layout.addWidget(flow_frame)

        # 1.2 3D Plotter
        self.plotter = QtInteractor(self, shape=(1, 1))
        self.plotter.set_background('white') 
        left_layout.addWidget(self.plotter.interactor, stretch=1)

        # ==========================================
        # 1.3 กล่อง TEST MODE (Sliders)
        # ==========================================
        self.test_panel = QtWidgets.QGroupBox("TEST MODE CONTROLS")
        self.test_panel.setStyleSheet("QGroupBox { border: 2px dashed #3498DB; margin-top: 10px; font-size: 15px; background-color: white;} QGroupBox::title { subcontrol-origin: margin; left: 10px; padding: 0 3px; color: #3498DB; font-weight: bold;}")
        test_vbox = QtWidgets.QVBoxLayout()
        test_vbox.setContentsMargins(15, 15, 15, 15)
        
        def create_test_slider(layout, label_text, min_val, max_val, start_val, param_key):
            h_layout = QtWidgets.QHBoxLayout()
            lbl = QtWidgets.QLabel(label_text)
            lbl.setFixedWidth(120)
            lbl.setStyleSheet("font-size: 14px; font-weight: bold;")

            val_lbl = QtWidgets.QLabel(f"{start_val:.2f}")
            val_lbl.setFixedWidth(50)
            val_lbl.setStyleSheet("font-size: 14px; font-weight: bold; color: #2980B9;")

            slider = QtWidgets.QSlider(QtCore.Qt.Horizontal)
            slider.setMinimum(int(min_val * 100))
            slider.setMaximum(int(max_val * 100))
            slider.setValue(int(start_val * 100))

            def on_change(val):
                real_val = val / 100.0
                val_lbl.setText(f"{real_val:.2f}")
                self.test_val_changed(param_key, real_val)

            slider.valueChanged.connect(on_change)
            h_layout.addWidget(lbl)
            h_layout.addWidget(slider)
            h_layout.addWidget(val_lbl)
            layout.addLayout(h_layout)
            return slider

        self.slider_temp = create_test_slider(test_vbox, "Temp [°C]:", 23.0, 31.0, 25.0, 'temp')
        self.slider_flow = create_test_slider(test_vbox, "Flow [L/min]:", 0.0, 6.0, 2.5, 'flow')
        self.slider_ph = create_test_slider(test_vbox, "pH:", 0.0, 14.0, 7.5, 'ph')

        self.test_panel.setLayout(test_vbox)
        self.test_panel.setVisible(False) 
        left_layout.addWidget(self.test_panel)

        # 1.4 Bottom Controls
        bottom_ctrl_layout = QtWidgets.QHBoxLayout()
        
        group_display = QtWidgets.QGroupBox("DISPLAY VIEW")
        group_display.setStyleSheet("QGroupBox { border: 1px solid gray; margin-top: 10px; font-size: 15px; } QGroupBox::title { subcontrol-origin: margin; left: 10px; padding: 0 3px; }")
        
        disp_grid = QtWidgets.QGridLayout()
        views = [("Velocity View", "Velocity"), ("Temperature View", "Temperature"), ("DO View", "Do"), ("Probe View", "Probe"), ("Vectors View", "Vectors")]
        
        for i, (txt, mode) in enumerate(views):
            btn = QtWidgets.QPushButton(txt)
            btn.setStyleSheet("background-color: white; border: 1px solid gray; padding: 5px; font-size: 14px;")
            btn.clicked.connect(lambda checked, m=mode: self.set_view(m))
            
            if i == 4: disp_grid.addWidget(btn, 2, 0, 1, 2) 
            else: disp_grid.addWidget(btn, i//2, i%2)
                
        group_display.setLayout(disp_grid)
        bottom_ctrl_layout.addWidget(group_display)

        self.vector_panel = QtWidgets.QGroupBox("Vector Orientation")
        self.vector_panel.setStyleSheet("QGroupBox { border: 1px solid gray; margin-top: 10px; font-size: 15px; } QGroupBox::title { subcontrol-origin: margin; left: 10px; padding: 0 3px; }")

        vec_vbox = QtWidgets.QVBoxLayout()
        btn_top = QtWidgets.QPushButton("TOP (XY)")
        btn_top.setStyleSheet("background-color: white; border: 1px solid gray; padding: 5px; font-size: 14px;")
        btn_top.clicked.connect(lambda: self.set_vector_view("Top"))
        btn_side = QtWidgets.QPushButton("Side (XY)")
        btn_side.setStyleSheet("background-color: white; border: 1px solid gray; padding: 5px; font-size: 14px;")
        btn_side.clicked.connect(lambda: self.set_vector_view("Side"))
        vec_vbox.addWidget(btn_top); vec_vbox.addWidget(btn_side)
        self.vector_panel.setLayout(vec_vbox)
        self.vector_panel.setVisible(False) 
        bottom_ctrl_layout.addWidget(self.vector_panel)

        group_cam = QtWidgets.QGroupBox("CAMERA ORIENTATION")
        group_cam.setStyleSheet("QGroupBox { border: 1px solid gray; margin-top: 10px; font-size: 15px; } QGroupBox::title { subcontrol-origin: margin; left: 10px; padding: 0 3px; }")

        cam_grid = QtWidgets.QGridLayout()
        cams = [("Front (XY)", "XY"), ("Isometric view", "ISO"), ("Top (XZ)", "XZ")]
        for i, (txt, mode) in enumerate(cams):
            btn = QtWidgets.QPushButton(txt)
            btn.setStyleSheet("background-color: white; border: 1px solid gray; padding: 5px; font-size: 14px;")
            btn.clicked.connect(lambda checked, m=mode: self.set_camera(m))
            cam_grid.addWidget(btn, i//2, i%2)
        group_cam.setLayout(cam_grid)
        bottom_ctrl_layout.addWidget(group_cam)

        left_layout.addLayout(bottom_ctrl_layout)

        # ==========================================
        #               ฝั่งขวา (Sensors & Probe)
        # ==========================================
        right_layout = QtWidgets.QVBoxLayout()
        content_layout.addLayout(right_layout, stretch=2) 

        # 2.1 Sensor Inputs (clearly distinguishing measured telemetry vs. estimated DO proxy)
        sensor_box = QtWidgets.QVBoxLayout()
        self.card_t_in, self.warn_t_in = self.create_right_sensor(sensor_box, " Temp [°C] (Meas.):", "icon_temp.png", bg_color="#1A5276")
        self.card_ph, self.warn_ph = self.create_right_sensor(sensor_box, " pH (Meas.):", "icon_ph.png", bg_color="#1A5276")
        self.card_do_in, self.warn_do = self.create_right_sensor(sensor_box, " Est. DO [mg/L]:", "icon_do.png", bg_color="#117864")
        
        right_layout.addLayout(sensor_box)

        # 2.2 Logo Placeholder (ใส่โลโก้คณะแทนกล่องว่าง)
        self.graph_frame = QtWidgets.QFrame()
        self.graph_frame.setStyleSheet("background-color: white; border: 1px solid #CCC;")
        self.graph_frame.setMinimumHeight(200)
        
        # สร้าง Layout ภายในกล่องสีขาว
        logo_layout = QtWidgets.QVBoxLayout(self.graph_frame)
        logo_layout.setContentsMargins(10, 10, 10, 10)
        
        # โหลดรูปภาพโลโก้
        self.logo_lbl = QtWidgets.QLabel()
        pixmap_logo = QtGui.QPixmap("SIITec logo.png") 
        
        # ปรับขนาดรูปให้พอดี (สามารถเปลี่ยนเลข 300 เพื่อปรับความเล็ก/ใหญ่ได้ตามต้องการ)
        pixmap_logo = pixmap_logo.scaled(300, 300, QtCore.Qt.KeepAspectRatio, QtCore.Qt.SmoothTransformation)
        
        self.logo_lbl.setPixmap(pixmap_logo)
        self.logo_lbl.setAlignment(QtCore.Qt.AlignCenter) # จัดรูปให้อยู่กึ่งกลางกล่อง
        
        logo_layout.addWidget(self.logo_lbl)
        right_layout.addWidget(self.graph_frame, stretch=1)

        # 2.3 Probe Position Group
        group_probe = QtWidgets.QGroupBox("PROBE POSITION [m]")
        group_probe.setStyleSheet("QGroupBox { border: 1px solid gray; margin-top: 10px; font-size: 15px; } QGroupBox::title { subcontrol-origin: margin; left: 10px; padding: 0 3px; }")
        probe_vbox = QtWidgets.QVBoxLayout()
        
        self.in_x = self.create_input_field(probe_vbox, "  X:")
        self.in_y = self.create_input_field(probe_vbox, "  Y:")
        self.in_z = self.create_input_field(probe_vbox, "  Z:")
        
        btn_probe_layout = QtWidgets.QHBoxLayout()
        btn_probe_update = QtWidgets.QPushButton("UPDATE PROBE POSITION")
        btn_probe_update.setStyleSheet("background-color: #7D3C98; color: white; font-weight: bold; padding: 10px; margin: 10px 0px;")
        btn_probe_update.clicked.connect(self.manual_probe_sync)
        
        self.btn_test = QtWidgets.QPushButton("TEST")
        self.btn_test.setStyleSheet("background-color: #3498DB; color: white; font-weight: bold; padding: 10px; margin: 10px 0px;")
        self.btn_test.clicked.connect(self.toggle_test_mode)
        
        btn_probe_layout.addWidget(btn_probe_update, stretch=7) 
        btn_probe_layout.addWidget(self.btn_test, stretch=3)    
        probe_vbox.addLayout(btn_probe_layout)

        self.card_res_v = self.create_output_field(probe_vbox, "Probe Velocity [m/s]:")
        self.card_res_t = self.create_output_field(probe_vbox, "Probe Temp [°C]:")
        self.card_res_do = self.create_output_field(probe_vbox, "Probe DO [mg/L]:")
        
        group_probe.setLayout(probe_vbox)
        right_layout.addWidget(group_probe)

        # --- เพิ่มปุ่ม OPEN DO VALIDATION MODULE ตรงนี้ตามรูปเป๊ะๆ ---
        self.btn_open_val = QtWidgets.QPushButton("OPEN DO VALIDATION MODULE")
        self.btn_open_val.setStyleSheet("background-color: #E67E22; color: white; font-weight: bold; padding: 10px; margin: 5px 0px; border: 1px solid black;")
        self.btn_open_val.clicked.connect(self.open_validation_window)
        right_layout.addWidget(self.btn_open_val)
        # --------------------------------------------------------

        # 2.4 Connect Buttons
        connection_layout = QtWidgets.QHBoxLayout()
        self.btn_connect_com = QtWidgets.QPushButton("CONNECTED (COM)")
        self.btn_connect_com.clicked.connect(self.connect_serial)
        self.btn_disconnect = QtWidgets.QPushButton("DISCONNECTED")
        self.btn_disconnect.clicked.connect(self.disconnect_serial)
        
        connection_layout.addWidget(self.btn_connect_com)
        connection_layout.addWidget(self.btn_disconnect)
        right_layout.addLayout(connection_layout)

        self.update_plots()

    # --- UI Helper Functions ---
    def create_right_sensor(self, layout, title, icon_path=None, bg_color="#1A5276"):
        frame = QtWidgets.QFrame()
        frame.setStyleSheet(f"background-color: {bg_color}; border-radius: 0px;")
        h_layout = QtWidgets.QHBoxLayout(frame)
        h_layout.setContentsMargins(10, 8, 10, 8)
        
        if icon_path:
            icon_lbl = QtWidgets.QLabel()
            pixmap = QtGui.QPixmap(icon_path)
            pixmap = pixmap.scaled(37, 37, QtCore.Qt.KeepAspectRatio, QtCore.Qt.SmoothTransformation)
            icon_lbl.setPixmap(pixmap)
            h_layout.addWidget(icon_lbl)

        lbl = QtWidgets.QLabel(title)
        lbl.setStyleSheet("color: white; font-size: 25px; font-weight: bold; border: none;")
        
        # --- ปรับโครงสร้างกล่องสีขาว ฝั่งขวา (ย้ายไอคอนเตือนมาฝั่งซ้าย) ---
        white_box = QtWidgets.QFrame()
        white_box.setStyleSheet("background-color: white; border: 1px solid black;")
        white_box.setMinimumWidth(160)
        wb_layout = QtWidgets.QHBoxLayout(white_box)
        # ปรับขอบ: ซ้าย 5, บน 2, ขวา 10, ล่าง 2
        wb_layout.setContentsMargins(5, 2, 10, 2) 
        wb_layout.setSpacing(5)

        val_lbl = QtWidgets.QLabel("0.00")
        val_lbl.setStyleSheet("color: black; font-size: 25px; font-weight: bold; border: none;")
        val_lbl.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)

        warn_lbl = QtWidgets.QLabel()
        warn_pix = QtGui.QPixmap("icon_warning.png").scaled(25, 25, QtCore.Qt.KeepAspectRatio, QtCore.Qt.SmoothTransformation)
        warn_lbl.setPixmap(warn_pix)
        warn_lbl.setFixedSize(25, 25)
        warn_lbl.setVisible(False) 
        warn_lbl.setStyleSheet("border: none;")

        # นำไอคอนเตือนเข้าก่อน เพื่อให้อยู่ซ้ายมือ แล้วค่อยตามด้วยตัวเลข
        wb_layout.addWidget(warn_lbl)
        wb_layout.addWidget(val_lbl, stretch=1)
        # --------------------------------------

        h_layout.addWidget(lbl)
        h_layout.addStretch()
        h_layout.addWidget(white_box)
        layout.addWidget(frame)
        
        return val_lbl, warn_lbl

    def create_input_field(self, layout, label_text):
        h_layout = QtWidgets.QHBoxLayout()
        lbl = QtWidgets.QLabel(label_text)
        lbl.setStyleSheet("font-size: 15px; font-weight: normal; color: #000000;")
        lbl.setFixedWidth(30)
        line_edit = QtWidgets.QLineEdit("0.00")
        line_edit.setStyleSheet("background-color: white; border: 1px solid gray; padding: 3px; font-size: 14px;")
        h_layout.addWidget(lbl)
        h_layout.addWidget(line_edit)
        layout.addLayout(h_layout)
        return line_edit

    def create_output_field(self, layout, label_text):
        h_layout = QtWidgets.QHBoxLayout()
        lbl = QtWidgets.QLabel(label_text)
        lbl.setStyleSheet("font-size: 15px; font-weight: normal; color: #000000;")

        lbl.setFixedWidth(150)
        val_lbl = QtWidgets.QLineEdit("0.00") 
        val_lbl.setReadOnly(True)
        val_lbl.setStyleSheet("background-color: white; border: 1px solid gray; padding: 3px; font-size: 14px;")
        h_layout.addWidget(lbl)
        h_layout.addWidget(val_lbl)
        layout.addLayout(h_layout)
        return val_lbl

    @staticmethod
    def evaluate_operational_state(t_raw, q_raw, ph_raw, do_est, is_active, is_stale=False, serial_fault=None):
        """
        Pure-logic decision & status evaluator (Algorithm 2 + Algorithm 3):
          - Retains raw sensor telemetry for threshold alarms.
          - Flags surrogate predictions outside the validated [24-30 C, 0-5 L/min] domain.
          - Detects stale telemetry or serial link loss so operators distinguish trusted
            measured inputs from uncertain/degraded DO proxy estimates.
        """
        out_of_domain = not (T_MIN_VALID <= t_raw <= T_MAX_VALID and Q_MIN_VALID <= q_raw <= Q_MAX_VALID)
        if is_active:
            alarms = {
                'flow': not (2.0 <= q_raw <= 5.0),
                'temp': not (24.0 <= t_raw <= 30.0),
                'ph': not (7.0 <= ph_raw <= 8.0),
                'do': not (do_est >= 5.0),
            }
        else:
            alarms = {'temp': False, 'flow': False, 'ph': False, 'do': False}

        do_uncertain = out_of_domain or is_stale or (serial_fault is not None)
        if serial_fault:
            status_level = "error"
            status_text = f"SENSOR DISCONNECTED ({serial_fault}) — Telemetry halted; DO estimate uncertain."
        elif is_stale:
            status_level = "error"
            status_text = "STALE TELEMETRY (>2.5 s since last serial packet) — Check Arduino/sensor link; DO estimate uncertain."
        elif out_of_domain:
            status_level = "warning"
            status_text = (
                f"OUT OF VALIDATED OPERATING DOMAIN (T={t_raw:.2f} °C, Q={q_raw:.2f} L/min): "
                f"ROM clipped to [{T_MIN_VALID:.0f}-{T_MAX_VALID:.0f} °C, {Q_MIN_VALID:.0f}-{Q_MAX_VALID:.0f} L/min]; "
                f"raw telemetry retained for alarms; DO estimate uncertain."
            )
        else:
            status_level = "ok"
            status_text = ""

        return {
            "alarms": alarms,
            "out_of_domain": out_of_domain,
            "do_uncertain": do_uncertain,
            "status_level": status_level,
            "status_text": status_text,
        }

    def update_status_banner(self, status_level, status_text):
        if not hasattr(self, 'lbl_domain_warn'):
            return
        if status_level == "error":
            self.lbl_domain_warn.setStyleSheet(
                "background-color: #FADBD8; color: #922B21; font-size: 14px; font-weight: bold; "
                "padding: 6px; border-bottom: 1px solid #C0392B;"
            )
            self.lbl_domain_warn.setText(status_text)
            self.lbl_domain_warn.setVisible(True)
        elif status_level == "warning":
            self.lbl_domain_warn.setStyleSheet(
                "background-color: #FCF3CF; color: #9A7D0A; font-size: 14px; font-weight: bold; "
                "padding: 6px; border-bottom: 1px solid #D4AC0D;"
            )
            self.lbl_domain_warn.setText(status_text)
            self.lbl_domain_warn.setVisible(True)
        else:
            self.lbl_domain_warn.setVisible(False)

    # ==========================================
    # ระบบการแจ้งเตือน (Alarm Systems)
    # ==========================================
    def update_alarms(self, t, q, ph, do):
        is_active = (self.ser is not None) or self.is_test_mode
        state = self.evaluate_operational_state(
            t, q, ph, do, is_active=is_active,
            is_stale=self.is_stale, serial_fault=self.serial_fault_msg
        )
        self.alarms = state["alarms"]
        self.last_out_of_domain = state["out_of_domain"]
        self.update_status_banner(state["status_level"], state["status_text"])

        # ฟังก์ชันช่วยเปลี่ยนสีตัวอักษร และจัดการซ่อนไอคอน
        def set_alarm_ui(lbl, warn_icon, is_alarm, is_uncertain=False):
            color = "red" if is_alarm else ("#B7950B" if is_uncertain else "black")
            lbl.setStyleSheet(f"color: {color}; font-size: 25px; font-weight: bold; border: none;")
            if not is_alarm:
                warn_icon.setVisible(False)

        # สั่งอัปเดตทั้งตัวเลขและไอคอนไปพร้อมๆ กัน
        set_alarm_ui(self.card_q_in, self.warn_q_in, self.alarms['flow'])
        set_alarm_ui(self.card_t_in, self.warn_t_in, self.alarms['temp'])
        set_alarm_ui(self.card_ph, self.warn_ph, self.alarms['ph'])
        set_alarm_ui(self.card_do_in, self.warn_do, self.alarms['do'], is_uncertain=state["do_uncertain"])

    def blink_warnings(self):
        self.blink_state = not self.blink_state
        
        # กระพริบเฉพาะค่าที่กำลังมีปัญหา (Alarm = True)
        if self.alarms['flow']: self.warn_q_in.setVisible(self.blink_state)
        if self.alarms['temp']: self.warn_t_in.setVisible(self.blink_state)
        if self.alarms['ph']: self.warn_ph.setVisible(self.blink_state)
        if self.alarms['do']: self.warn_do.setVisible(self.blink_state)
    # ==========================================

    # --- Action Functions ---
    def open_validation_window(self):
        """เปิดหน้าต่าง DO Validation Module"""
        val_win = DOValidationWindow(self)
        val_win.exec_()
        
    def toggle_test_mode(self):
        self.is_test_mode = not self.is_test_mode
        if self.is_test_mode:
            if self.ser is not None: self.disconnect_serial()
            self.serial_fault_msg = None
            self.is_stale = False
            self.test_panel.setVisible(True)
            self.btn_test.setText("STOP TEST")
            self.btn_test.setStyleSheet("background-color: #E74C3C; color: white; font-weight: bold; padding: 10px; margin: 10px 0px;") 
            self.test_val_changed('temp', self.slider_temp.value() / 100.0)
            self.test_val_changed('flow', self.slider_flow.value() / 100.0)
            self.test_val_changed('ph', self.slider_ph.value() / 100.0)
        else:
            self.test_panel.setVisible(False)
            self.btn_test.setText("TEST")
            self.btn_test.setStyleSheet("background-color: #3498DB; color: white; font-weight: bold; padding: 10px; margin: 10px 0px;") 
            self.update_plots()

    def test_val_changed(self, param, value):
        if self.is_test_mode:
            self.current_inputs[param] = value
            self.card_t_in.setText(f"{self.current_inputs['temp']:.2f}")
            self.card_q_in.setText(f"{self.current_inputs['flow']:.2f}")
            self.card_ph.setText(f"{self.current_inputs['ph']:.2f}")
            self.update_plots()

    def detect_serial_port(self):
        ports = list(list_ports.comports())
        if not ports:
            return None

        port_names = [p.device for p in ports]
        candidates = []
        for p in ports:
            desc = (p.description or "").lower()
            if any(key in desc for key in ["arduino", "usb serial", "cp210", "ch340", "ftdi", "wchusbserial"]):
                candidates.append(p.device)

        return candidates[0] if candidates else port_names[0]

    def connect_serial(self):
        if self.is_test_mode: self.toggle_test_mode()
        if self.ser is None:
            try:
                port_name = self.detect_serial_port()
                if port_name is None:
                    QtWidgets.QMessageBox.warning(self, "Connection Error", "No serial device detected.")
                    self.update_connection_ui_state(False)
                    return

                self.ser = serial.Serial(port_name, 9600, timeout=0.1)
                self.connected_port = port_name
                self.last_packet_time = time.monotonic()
                self.is_stale = False
                self.serial_fault_msg = None
                self.btn_connect_com.setText(f"CONNECTED ({port_name})")
                self.update_connection_ui_state(True)
            except Exception as exc:
                self.connected_port = None
                QtWidgets.QMessageBox.warning(self, "Connection Error", f"Arduino not detected.\n{exc}")
                self.update_connection_ui_state(False)

    def disconnect_serial(self, fault_msg=None):
        if self.ser is not None:
            try:
                self.ser.close()
            except Exception:
                pass
            self.ser = None
        self.connected_port = None
        self.last_packet_time = None
        self.is_stale = False
        self.serial_fault_msg = fault_msg
        self.btn_connect_com.setText("CONNECTED (COM)")
        self.update_connection_ui_state(False)
        self.update_plots() 

    def update_connection_ui_state(self, is_connected):
        base_style = "color: white; font-weight: bold; padding: 10px; font-size: 14px;"
        if is_connected:
            self.btn_connect_com.setStyleSheet(f"background-color: #27AE60; {base_style}") 
            self.btn_disconnect.setStyleSheet(f"background-color: #95A5A6; {base_style}")  
            self.btn_connect_com.setEnabled(False) 
            self.btn_disconnect.setEnabled(True)   
        else:
            self.btn_connect_com.setStyleSheet(f"background-color: #95A5A6; {base_style}") 
            self.btn_disconnect.setStyleSheet(f"background-color: #E74C3C; {base_style}")  
            self.btn_connect_com.setEnabled(True)  
            self.btn_disconnect.setEnabled(False) 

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
                    self.card_t_in.setText(f"{self.current_inputs['temp']:.1f}")
                    self.card_q_in.setText(f"{self.current_inputs['flow']:.2f}")
                    self.card_ph.setText(f"{self.current_inputs['ph']:.2f}")
                    self.update_plots()
                    return
            # Watchdog: detect silent telemetry stall (> STALE_TIMEOUT_SEC without valid packet)
            if self.last_packet_time is not None and (time.monotonic() - self.last_packet_time) > self.STALE_TIMEOUT_SEC:
                if not self.is_stale:
                    self.is_stale = True
                    self.update_plots()
        except (serial.SerialException, OSError) as exc:
            self.disconnect_serial(fault_msg=f"Serial link lost: {exc}")
        except ValueError:
            pass

    def set_camera(self, mode):
        if mode == "XY": 
            self.plotter.view_xy()
        elif mode == "XZ": 
            self.plotter.view_xz(negative=True)
            self.plotter.camera.roll += 180
        else: 
            # ==========================================
            # --- สร้างมุมมอง Custom Isometric ด้วยตัวเอง ---
            # ==========================================
            self.plotter.view_xy()  # 1. เริ่มตั้งกล้องมองจากด้านหน้าตรงๆ
            
            # 2. หมุนกล้องแนวนอน (Azimuth) ให้เห็นด้านข้าง
            # (ถ้าหมุนแล้วสลับฝั่ง ให้ลองเปลี่ยนจาก += เป็น -= ดูนะครับ)
            self.plotter.camera.azimuth -= 25   
            
            # 3. ยกกล้องขึ้นแนวตั้ง (Elevation) ให้เห็นด้านบนนิดหน่อย
            self.plotter.camera.elevation += 15 
            # ==========================================
            
        self.plotter.reset_camera() 
        self.plotter.camera.zoom(1.3)
        self.plotter.render()

    def update_plots(self):
        t_raw = float(self.current_inputs['temp'])
        q_raw = float(self.current_inputs['flow'])
        q_clamped = float(np.clip(q_raw, Q_MIN_VALID, Q_MAX_VALID))

        rom_start_time = time.perf_counter()
        T_recon, U_recon, Vmag, out_of_domain = self.reconstruct_fields(t_raw, q_raw)
        rom_elapsed_time = time.perf_counter() - rom_start_time
        print(f"ROM calculation time: {rom_elapsed_time:.6f} seconds")

        # --- ตรวจสอบการเปลี่ยนโหมด เพื่อล้างหน้าจอเฉพาะตอนเปลี่ยนมุมมอง ---
        mode_changed = not hasattr(self, '_last_mode') or self._last_mode != self.display_mode
        submode_changed = not hasattr(self, '_last_submode') or self._last_submode != self.vector_submode
        need_rebuild = mode_changed or submode_changed

        title_str = self.display_mode
        if title_str == "Vectors": title_str = "Velocity"
        if title_str == "Do": title_str = "DO"
            
        sbar_args = {
            "title": f"{title_str}",
            "vertical": True,        
            "position_x": 0.05,      
            "position_y": 0.15,      
            "height": 0.7,           
            "width": 0.08,           
            "color": "black",        
            "title_font_size": 20,
            "label_font_size": 16,
            "fmt": "%.3f"            
        }
        
        # ล้างหน้าจอเฉพาะตอนกดปุ่มเปลี่ยนมุมมองเท่านั้น
        if need_rebuild:
            self.plotter.clear()
            self._last_mode = self.display_mode
            self._last_submode = self.vector_submode

        if self.display_mode == "Vectors":
            self.cloud.point_data['Velocity'] = Vmag
            b = self.cloud.bounds; thick = 0.005
            if self.vector_submode == "Top":
                self.cloud.point_data['vec'] = U_recon * [1, 0, 1] 
                sl_main = self.cloud.clip_box([b[0], b[1], b[3]-thick, b[3]+thick, b[4],b[5]], invert=False)
                new_mesh = sl_main.glyph(orient='vec', scale='Velocity', factor=0.15)
            else:
                self.cloud.point_data['vec'] = U_recon * [1, 1, 0]
                sl_side = self.cloud.clip_box([b[0], b[1], b[2], b[3], -thick, thick], invert=False)
                new_mesh = sl_side.glyph(orient='vec', scale='Velocity', factor=0.15) if sl_side.n_points > 0 else None

            # --- แก้ไขจุดที่กระพริบ: ใช้ name='vector_arrows' เพื่ออัปเดตลูกศรแบบ In-place ทับไปเลย ---
            if new_mesh is not None:
                self.plotter.add_mesh(new_mesh, name='vector_arrows', scalars='Velocity', cmap='turbo', scalar_bar_args=sbar_args, reset_camera=False)

        elif self.display_mode == "Probe":
            if need_rebuild:
                for name, data in self.boundaries.items():
                    self.plotter.add_mesh(data['mesh'], style='wireframe', color='black', opacity=0.15, reset_camera=False)
            
            # --- อัปเดตลูกบอลแบบ In-place ด้วย parameter name เช่นเดียวกัน ---
            if self.pt is not None:
                self.plotter.add_mesh(pv.Sphere(radius=0.005, center=self.pt), name='probe_sphere', color='red', reset_camera=False)

        else:
            s_name = self.display_mode
            data_arr = T_recon if s_name == "Temperature" else Vmag
            if s_name == "Do": data_arr = self.solver_do.predict_array(Vmag, T_recon, flow_rate=q_clamped)
            cmap = "jet" if s_name == "Temperature" else "turbo" if s_name == "Velocity" else "viridis"
            clim=self.clim_temp if s_name == "Temperature" else self.clim_vel if s_name == "Velocity" else self.clim_Do
            
            if need_rebuild:
                # สร้างวัตถุ 3D ขึ้นมาในครั้งแรก
                for name, data in self.boundaries.items():
                    data['mesh'].point_data[s_name] = data_arr[data['indices']]
                    self.plotter.add_mesh(data['mesh'], scalars=s_name, cmap=cmap, clim=clim, show_edges=False, reset_camera=False, scalar_bar_args=sbar_args)
            else:
                # ครั้งต่อไป อัปเดตแค่ค่าสี (Array) ลงในเนื้อเดิม
                for name, data in self.boundaries.items():
                    data['mesh'].point_data[s_name] = data_arr[data['indices']]
        
        # Calculation at Probe
        _, idx = self.rom_tree.query(self.pt)
        T_p, V_p = T_recon[idx], Vmag[idx]
        DO_p = self.solver_do.predict_array(np.array([V_p]), np.array([T_p]), flow_rate=q_clamped)[0]
        self.card_res_t.setText(f"{T_p:.2f}")
        self.card_res_v.setText(f"{V_p:.3f}")
        do_uncertain = out_of_domain or self.is_stale or (self.serial_fault_msg is not None)
        do_text = f"{DO_p:.2f}*" if do_uncertain else f"{DO_p:.2f}"
        self.card_res_do.setText(do_text)
        self.card_do_in.setText(do_text)
        
        # ------------------------------------------
        # ตรวจสอบและอัปเดตระบบแจ้งเตือน (Alarms)
        # ------------------------------------------
        self.update_alarms(self.current_inputs['temp'], self.current_inputs['flow'], self.current_inputs['ph'], DO_p)
        
        self.plotter.render()

    def manual_probe_sync(self):
        try:
            self.pt = np.array([float(self.in_x.text()), float(self.in_y.text()), float(self.in_z.text())])
            self.update_plots()
        except: pass

    def set_view(self, mode): 
        self.display_mode = mode
        self.vector_panel.setVisible(mode == "Vectors")
        self.update_plots()
        
    def set_vector_view(self, sub): 
        self.vector_submode = sub
        self.update_plots()

if __name__ == "__main__":
    app = QtWidgets.QApplication(sys.argv)
    window = ROMApp()
    window.showMaximized()
    sys.exit(app.exec_())