"""
Automated Headless Verification Suite for Digital Twin Acq4.py
==============================================================
Addresses Reviewer #1 (Sec 2.4, 3.1, 3.4, 4) and Reviewer #3 (#11, #12):
  1. Algorithm 2 input clamping strictly to [24, 30] C x [0, 5] L/min while retaining
     raw telemetry for threshold alarms.
  2. Algorithm 3 threshold crossings (Temp, Flow, pH, DO), stale-data watchdog,
     and serial disconnection fault handling.
  3. Bounded DOModel physical range [0, DO_sat(T)] with zero cubic extrapolation
     blow-up in high-velocity jet regions (V up to 0.72 m/s).
  4. End-to-end POD-RBF + DO verification on Do_Validation_DataSet.csv (n=20).

Run:
    python test_digital_twin.py
"""

import importlib.util
import unittest
import numpy as np
import pandas as pd


def load_dt_module():
    spec = importlib.util.spec_from_file_location("dt_acq4", "Digital Twin Acq4.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class TestDigitalTwinCore(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = load_dt_module()
        cls.do_model = cls.mod.DOModel("DOexp.csv")

        class _HeadlessApp:
            scale_params = cls.mod.ROMApp.scale_params
            setup_engine = cls.mod.ROMApp.setup_engine
            reconstruct_fields = cls.mod.ROMApp.reconstruct_fields
            evaluate_operational_state = staticmethod(cls.mod.ROMApp.evaluate_operational_state)

        cls.app = _HeadlessApp()
        cls.app.setup_engine()

    def test_algorithm2_clamping_and_out_of_domain_flags(self):
        # In-domain operational state (24-30 C, 2-5 L/min)
        T_in, U_in, V_in, ood_in = self.app.reconstruct_fields(27.0, 3.0)
        self.assertFalse(ood_in)
        self.assertEqual(len(T_in), 87573)
        self.assertGreater(V_in.max(), 0.40)

        # Out-of-domain high Q (>5 L/min) must clamp to Q=5.0 L/min
        T_hi, _, V_hi, ood_hi = self.app.reconstruct_fields(27.0, 8.0)
        T_b5, _, V_b5, ood_b5 = self.app.reconstruct_fields(27.0, 5.0)
        self.assertTrue(ood_hi)
        self.assertFalse(ood_b5)
        np.testing.assert_allclose(V_hi, V_b5, atol=1e-12)
        np.testing.assert_allclose(T_hi, T_b5, atol=1e-12)

        # Out-of-domain low Q (<2 L/min, e.g. 0.5 L/min) must clamp to Q=2.0 L/min per Algorithm 2
        T_qlo, _, V_qlo, ood_qlo = self.app.reconstruct_fields(27.0, 0.5)
        T_b2, _, V_b2, ood_b2 = self.app.reconstruct_fields(27.0, 2.0)
        self.assertTrue(ood_qlo)
        self.assertFalse(ood_b2)
        np.testing.assert_allclose(V_qlo, V_b2, atol=1e-12)
        np.testing.assert_allclose(T_qlo, T_b2, atol=1e-12)

        # Out-of-domain low T (<24 C) must clamp to T=24.0 C
        T_lo, _, _, ood_lo = self.app.reconstruct_fields(20.0, 3.0)
        T_b24, _, _, _ = self.app.reconstruct_fields(24.0, 3.0)
        self.assertTrue(ood_lo)
        np.testing.assert_allclose(T_lo, T_b24, atol=1e-12)

    def test_algorithm3_alarms_stale_and_disconnect_states(self):
        eval_fn = self.app.evaluate_operational_state

        # Normal in-range active telemetry
        s_ok = eval_fn(27.0, 3.0, 7.5, 6.2, is_active=True)
        self.assertFalse(any(s_ok["alarms"].values()))
        self.assertFalse(s_ok["out_of_domain"])
        self.assertFalse(s_ok["do_uncertain"])
        self.assertEqual(s_ok["status_level"], "ok")

        # Raw telemetry threshold crossings (out-of-domain T=32, Q=0.5, pH=6.4, DO=4.5)
        s_alarm = eval_fn(32.0, 0.5, 6.4, 4.5, is_active=True)
        self.assertTrue(s_alarm["alarms"]["temp"])
        self.assertTrue(s_alarm["alarms"]["flow"])
        self.assertTrue(s_alarm["alarms"]["ph"])
        self.assertTrue(s_alarm["alarms"]["do"])
        self.assertTrue(s_alarm["out_of_domain"])
        self.assertTrue(s_alarm["do_uncertain"])
        self.assertEqual(s_alarm["status_level"], "warning")

        # Stale telemetry (>2.5 s without serial packet)
        s_stale = eval_fn(27.0, 3.0, 7.5, 6.2, is_active=True, is_stale=True)
        self.assertTrue(s_stale["do_uncertain"])
        self.assertEqual(s_stale["status_level"], "error")
        self.assertIn("STALE TELEMETRY", s_stale["status_text"])

        # Serial link disconnect fault
        s_disc = eval_fn(27.0, 3.0, 7.5, 6.2, is_active=False, serial_fault="USB unplugged")
        self.assertTrue(s_disc["do_uncertain"])
        self.assertEqual(s_disc["status_level"], "error")
        self.assertIn("SENSOR DISCONNECTED", s_disc["status_text"])

    def test_bounded_do_no_jet_extrapolation_blowup(self):
        v_jet = np.linspace(0.0, 0.72, 500)
        t_jet = np.full_like(v_jet, 27.0)
        do_sat = self.mod.do_saturation_benson_krause(27.0)

        do_pchip = self.do_model.predict_array(v_jet, t_jet, flow_rate=5.0, mode="bounded_pchip")
        do_sup = self.do_model.predict_array(v_jet, t_jet, flow_rate=5.0, mode="supply_aware")

        self.assertGreater(do_pchip.min(), 3.5)
        self.assertLessEqual(do_pchip.max(), do_sat)
        self.assertGreater(do_sup.min(), 3.5)
        self.assertLessEqual(do_sup.max(), do_sat)

    def test_do_validation_dataset_agreement(self):
        df = pd.read_csv("Do_Validation_DataSet.csv", encoding="utf-8-sig").dropna(subset=["Test ID"])
        preds, exps = [], []
        for _, r in df.iterrows():
            q, t = float(r["Q (L/min)"]), float(r["T (°C)"])
            x, y, z = float(r["X (m)"]), float(r["Y (m)"]), float(r["Z (m)"])
            T_rec, _, V_rec, _ = self.app.reconstruct_fields(t, q)
            _, idx = self.app.rom_tree.query([x, y, z])
            do_p = float(self.app.solver_do.predict_array([V_rec[idx]], [T_rec[idx]], flow_rate=q)[0])
            preds.append(do_p)
            exps.append(float(r["Measured DO_exp (mg/L)"]))

        err = np.array(preds) - np.array(exps)
        mae = float(np.mean(np.abs(err)))
        max_abs = float(np.max(np.abs(err)))
        self.assertLess(mae, 0.15)
        self.assertLess(max_abs, 0.45)  # 100% within BLE-9100 +/-0.45 mg/L accuracy


if __name__ == "__main__":
    unittest.main(verbosity=2)
