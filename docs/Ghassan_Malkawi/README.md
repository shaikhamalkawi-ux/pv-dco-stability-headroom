# Spectral Stability Decisions and Static Operating Headroom Optimization in Grid-Connected Photovoltaic Systems with Direct-Current Optimizers

PV-DCO Research Companion V4.1. Presentation-only update; the numerical tools, examples and original source links are unchanged. The V4.0 baseline is preserved in commit `615b185837ded88020086be71ae7f4623987fb7f`.

## Quick start
1. Open `index.html` in a recent Chrome or Edge browser (or download the same standalone file and open it locally). No server, Python, account, installation or automatic network access is needed.
2. Select **Try an Excel example** to run the built-in sample immediately. Or download `PV32_Example.xlsx`, edit values and import the workbook. Use `PV32_Blank_Template.xlsx` to start your own input file.
3. Select **Run audit** and then **Export results to Excel** or **Export batch JSON**. The supplied `PV32_Example_Results.xlsx` is the actual result exported by the application. The workbook has `Start`, `Model`, `Queries`, `Thermal` and `Reference` sheets. Model and Queries headers are required, but their rows may be empty; Thermal is optional. Retain headers and paste values (not formulas). Each input sheet supports up to 250 rows, with an 8 MiB file limit.

## What is new
- Task-based home screen and isolated English tools. Direct operating-point input, necessary bound, and numerical single-condition voltage range for a positive target inside the illustrative 0.95–1.05 pu reference band (R26/R24 S10/S11 equations). The same target range appears in Excel audit results. The original archived roster is not recomputed.
- R55–R59 stored finite-prefix evidence: both cases, both resolutions, common-prefix coverage and conditional audit links. Original public evidence JSON is unchanged.
- Interactive exact quotient/transverse dimension accounting, signed pole-count teaching examples and symmetric isolated-network hidden-mean algebra. These are not full eigenvalue or native waveform solves.
- Optional finite thermal scenario calculator (fixed SCR=2, eight modeled temperature scenarios, three tested references), and four verified synthetic examples from the separate ContinuousWind R5 directed-rounded engine. The browser does not perform the R5 interval algorithm for arbitrary new inputs. Original Python implementation and source-only INFINITY counterfactual audit are linked as separate research companions.
- English Excel example, blank template, local import, output workbook, JSON, and standalone HTML save. Synthetic example input rows only; no measured records, draft manuscript or private reviewer material.

## Interpretation
A static result is not a spectral, trajectory or field acceptance. The displayed voltage interval is a floating-point single-condition model result, not a validated numerical interval or operating command. HOLD is unresolved, not a demonstrated physical failure. The archived R55 prefix does not expand to 20 ms or to all 1,971 states. The continuous-wind interval examples are fixed synthetic inputs, not a new field or cohort result. R26 remains the adopted scientific baseline; later manuscript work remains author-review material. No new license grant is made.

## Verification and links
- V4.0 baseline: 129/129 Chromium UI, offline-content, workbook, boundary, download and responsive-layout checks; 170/170 interval comparisons and synthetic controls. See `PV32_V4_QA_Summary.json`. Direct `file://` navigation is blocked by the managed test browser; the exact standalone content and its saved copy were tested in an offline browser context, with no outbound HTTP requests or JS page errors. Desktop Microsoft Excel and independent human usability were not tested.
- [Complete mathematical source companion](https://github.com/shaikhamalkawi-ux/pv-dco-stability-headroom/tree/6ce99cd7622a3c813c266cb2d42f9d217a35dbbf/Ghassan_Malkawi).
- [Original immutable V2 application](https://github.com/shaikhamalkawi-ux/pv-dco-stability-headroom/blob/7759bb68e3460ace236cfbd1059e190a60476825/docs/index.html). Earlier versions are retained, not deleted.

V4.1 targeted regression: 14/14 checks passed in offline Chromium, including the full title, English interface, removal of visible personal-name branding, responsive layout, unchanged example results, downloaded HTML and evidence decisions. No fresh numerical research or independent physical validation.
