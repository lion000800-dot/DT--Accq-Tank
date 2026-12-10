# Aquarium Digital Twin: Open-Source Online Surrogate Framework (PODI-RBF + Static DO ROM)

This repository contains the open-source Python online Digital Twin (Digital Shadow) desktop interface (`Digital Twin Acq4.py`), full surrogate diagnostic/validation scripts (`surrogate_analysis_2_4.py`), and automated headless verification tests (`test_digital_twin.py`).

> **Scope note (offline vs. online):** Offline Full-Order Model (FOM) CFD snapshots (`export1.csv`–`export42.csv`, `test1.csv`–`test4.csv`) were generated using proprietary **ANSYS Fluent 2022R1**. The entire online reduced-order surrogate, 3D PyVista visualization, virtual probe, and threshold-alert interface is **open-source Python** under the MIT [LICENSE](./LICENSE).

**A physical sensor is not required to run or test the ROM.** The application starts with default inputs and includes a slider-based test mode and a 1-click loader for `Do_Validation_DataSet.csv`. A physical Arduino serial sensor is optional.

## What a reviewer needs

The application reads files by relative path from its current working directory. Start it from the project directory and make sure the following data files are beside `Digital Twin Acq4.py`.

> The simulation exports and meshes are not tracked in this source repository. A source-only clone cannot start the ROM until the authors provide these files separately. Please confirm that the reviewer has access to the files before asking them to run the application.

| Required file(s) | Format and use |
| --- | --- |
| `exportgeometry.csv` | ANSYS geometry export. It must contain `Node Number`, `X [ m ]`, `Y [ m ]`, and `Z [ m ]` columns. |
| `export1.csv` through `export42.csv` | Forty-two ANSYS snapshots. Each must contain `Node Number`, `Temperature [ C ]`, `Velocity u [ m s^-1 ]`, `Velocity v [ m s^-1 ]`, and `Velocity w [ m s^-1 ]`. Node numbers must match the geometry export. |
| `DOexp.csv` | Read without treating any row as a column header. The velocity axis is read from row 2, starting at column 3; the temperature axis is read from column 2, starting at row 3; grid values start at row 3, column 3. The axes and grid values must be numeric, ordered, and dimensionally consistent. Cubic interpolation requires at least four values on each axis. |
| `inlet.stl`, `outlet.stl`, `wall.stl`, `symmetry.stl`, `wall top.stl` | STL boundary meshes used to display the reconstructed fields. |

The application also looks for `icon_flow.png`, `icon_temp.png`, `icon_ph.png`, `icon_do.png`, `icon_warning.png`, and `SIITec logo.png` for the dashboard artwork. These are visual assets rather than ROM input data.

The other CSV and STL files in the project folder are not read by this application. Keep the column names, units, and node-number correspondence in the required files unchanged when preparing replacement exports.

## Install

The ROM engine was smoke-tested on Windows with Python 3.13.5. `requirements.txt` pins the direct dependency versions used for that check. Other Python and operating-system combinations have not been verified.

From the project directory, create an environment, install dependencies, and start the app:

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe "Digital Twin Acq4.py"
```

Run the final command from the project directory so the application can find the input files and artwork. The ROM setup reads all 42 snapshots and may take several seconds; the setup and prediction times are printed to the console.

## Run the ROM without a sensor

1. Start the app with the command above. Do not click the serial connection button. The app begins with default inputs of **25 °C**, **0 L/min**, and **pH 7** and calculates the initial fields without a sensor.
2. In the dashboard, choose **Temperature View**, **Velocity View**, or **DO View** to inspect the corresponding field. Choose **Probe View** to inspect the local temperature, velocity, and DO readouts.
3. Click **TEST** to show the test sliders. Set temperature to **25 °C** and flow to **2.5 L/min** (both are within the simulation training range), then move a slider. The reconstructed fields and probe values update automatically. The pH slider changes the displayed pH input; pH is not an input to the ROM field reconstruction.
4. Click **STOP TEST** to hide the sliders. The most recent test values remain active.

The offline CFD training snapshots span 24–30 °C and 0–5 L/min (with 0–1 L/min serving as a boundary buffer). During online operation, Algorithm 2 clips surrogate inputs strictly to the validated operating window (**24–30 °C** and **2–5 L/min**), retains raw unclipped telemetry for threshold alarms (Algorithm 3), flags out-of-domain or stale/disconnected states on the dashboard banner, and bounds DO estimates via domain-clamped monotone 2D PCHIP within $[0, \text{DO}_{\text{sat}}(T)]$.

The dashboard's test mode is an interactive demonstration, not an experimental validation. In the **DO Validation Module**, click **Load CSV/Excel** to load the 20 independent laboratory measurements in `Do_Validation_DataSet.csv` and reproduce the reported validation metrics directly.

## Reproducing Manuscript Diagnostics & Automated Tests

Run the complete Section 2.4 / 3.3 / 3.4 / 3.5 verification suite (generates all CSV tables, `summary_2_4.json`, and 300-DPI figures in `results_2_4/`):

```powershell
python surrogate_analysis_2_4.py
```

Run the automated headless verification test suite (checks Algorithm 2 clamping, Algorithm 3 alarms, stale-data/disconnect handling, bounded DO extrapolation safety, and 20-point validation agreement):

```powershell
python test_digital_twin.py
```

## Optional serial sensor

The app can read one comma-separated line containing numeric temperature, flow, and pH values:

```text
25.0,2.5,7.0
```

The serial connection is optional and uses 9600 baud. The app attempts to detect a serial device when the connection button is used. In test mode, clicking **TEST** disconnects an active serial connection.

## Reproduction and publication

For a reviewer-facing demonstration, provide the required simulation exports and meshes along with access to the source repository, then follow the sensor-free steps above. Do not present test-mode results as experimental evidence. See [JOURNAL_SUBMISSION.md](./JOURNAL_SUBMISSION.md) for the manuscript, software citation, data availability, and publication checklist.

This repository is released under the MIT [LICENSE](./LICENSE). Offline CFD snapshot generation requires ANSYS Fluent; all online Python surrogate, validation, and visualization code is open source.
