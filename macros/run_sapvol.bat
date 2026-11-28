@echo off
rem ============================================================
rem  SAP-only columns: volume pipeline (Python, no Claude / MCP needed)
rem  Double-click to run all steps, or pass a step name:
rem    run_sapvol.bat            -> prepare, measure, summary
rem    run_sapvol.bat convert    -> VOX -> TIFF sequences (VOXfiles -> VOX_tiff)
rem    run_sapvol.bat bin4       -> 4x4x4 binned stacks (VOX_tiff -> work\bin4)
rem    run_sapvol.bat prepare    -> decide ranges/threshold -> params\sapvol\*.json
rem    run_sapvol.bat measure    -> full-resolution volumes (skips finished scans)
rem    run_sapvol.bat redo       -> measure again for all scans
rem    run_sapvol.bat sensitivity SCAN [SCAN ...] -> sensitivity analysis
rem    run_sapvol.bat summary    -> uncertainty + summary tables + figures
rem  Results: D:\SAP_VolumeCalculate\results\sapvol   Report: docs\REPORT_20261129_SAPvol.md
rem ============================================================
setlocal
set PY=C:\venvs\sap-analysis\Scripts\python.exe
set BASE=%~dp0..
cd /d "%BASE%\analysis"

if "%1"=="" goto all
if /i "%1"=="convert" ( "%PY%" vox_to_tiff.py "%BASE%\VOXfiles" "%BASE%\VOX_tiff" & goto end )
if /i "%1"=="bin4" ( "%PY%" bin4_sequence.py "%BASE%\VOX_tiff" "%BASE%\work\bin4" & goto end )
if /i "%1"=="prepare" ( "%PY%" sapvol_prepare.py & goto end )
if /i "%1"=="measure" ( "%PY%" sapvol_measure.py & goto end )
if /i "%1"=="redo" ( "%PY%" sapvol_measure.py --redo & goto end )
if /i "%1"=="sensitivity" ( shift & goto sens )
if /i "%1"=="summary" ( "%PY%" sapvol_uncertainty.py & "%PY%" sapvol_summary.py & goto end )
echo Unknown step: %1
goto end

:sens
"%PY%" sapvol_sensitivity.py %1 %2 %3 %4 %5 %6
goto end

:all
"%PY%" sapvol_prepare.py
"%PY%" sapvol_measure.py
"%PY%" sapvol_uncertainty.py
"%PY%" sapvol_summary.py

:end
echo.
echo Done. Results: %BASE%\results\sapvol
pause
endlocal
