# Island form drag and lift on the Mahé plateau (Seychelles)

MATLAB code for the figures and the added-mass analysis in the manuscript
"Near-Inertial Enhancement of Form Drag and Generation of Lateral ‘Lift’ by a Tropical Island" (H.-Y. Chen and G. Pawlak, submitted to *Journal of Physical Oceanography*).

## Repository layout

```
setup_paths.m        run once per session: adds functions/, figures/, added_mass/ to the path
functions/           helper functions (from github.com/hsinyichen4work-starfish/phd_island_wake)
functions/third_party/  cmocean colormaps (C. Greene / K. Thyng) and CSIRO seawater
                     routines (sw_dens0, sw_smow), included unmodified with their original headers
figures/             one script per manuscript figure
added_mass/          added-mass (inertial force) analysis, Section 6
data_processing/     scripts that produced the input .mat files from the ROMS output
                     and field data (reference only, see below)
```

## Quick start

1. Put the input files (listed below) in a folder `data/` at the repository root,
   or point to another folder:
   ```matlab
   setenv('DRAG_DATA_DIR', '/path/to/data')
   ```
2. From the repository root:
   ```matlab
   setup_paths
   figure6_form_drag      % writes figure6_form_drag.png to the data folder
   ```

All figures are written to the data folder.
Written for MATLAB R2026a. Figures and added-mass scripts need the Signal Processing Toolbox (`butter`, `filtfilt`, `hilbert`).
The `data_processing/` scripts additionally use the Parallel Computing, Mapping and Curve Fitting toolboxes.

## Figures

| Script | Content | Input files |
|---|---|---|
| `figures/figure_model_validation.m` | Model vs. ADCP / thermistor / ERA5 validation | `adcpe_vel`, `chain_loc_model_vel`, `upstream_velocity_no_tide_his`, `therm_loc_model_temp`, `redo_t0_temp`, `ERA5_DATA.nc`, `Mygrid_real` |
| `figures/figure3.m` | Seasonal temperature anomaly, wind rose, current rose | `monthly_avg`, `Mygrid_real`, `ERA5_DATA.nc`, `redo_t0_temp`, `upstream_velocity_no_tide_his` |
| `figures/figure_temp_pcolor.m` | Thermistor temperature anomaly, obs vs. model | `therm_loc_model_temp`, `redo_t0_temp`, `Mygrid_real` |
| `figures/figure5.m` | Seasonal bottom-pressure anomaly and form drag | `monthly_avg`, `monthly_avg_rho_and_zeta`, `Mygrid_real` |
| `figures/figure6_form_drag.m` | Barotropic and baroclinic form drag time series and polar scatter | `drag_calculation` |
| `figures/figure7.m` | Drag coefficients vs. flow steadiness | `drag_calculation`, `upstream_velocity_no_tide_his` |
| `figures/figure8_cd_cl.m` | C_D and C_L vs. flow direction (12-h values) | `drag_calculation`, `upstream_velocity_no_tide_his`, `Mygrid_real` |
| `figures/figure8_cd_cl_12d.m` | Same as Fig. 8 but from 12-day running means. Default `QMODE = 'stress'` normalises by the time-averaged stress ½ρ\|⟨u\|u\|⟩\|LH (as C_Dt in Fig. 7); `QMODE = 'mean'` uses ½ρ\|Ū\|²LH | same as above |
| `figures/figure9.m` | Lee temperature anomaly vs. drag (30 m isobath) | `isobath25_loc_model_temp`, `isobath_loc_model_temp_multi`, `temp_profile`, `drag_calculation`, `upstream_velocity_no_tide_his`, `real_ssh_gradient`, `ERA5_DATA.nc` |
| `figures/figure10.m` | Baroclinic/barotropic drag ratio vs. wake temperature and vorticity | `inwake_tempano_pm30`, `inwake_zeta`, `temp_profile`, `upstream_velocity_no_tide_his`, `drag_calculation` |

## Added-mass analysis (`added_mass/`)

| Script | Content |
|---|---|
| `added_mass_recal.m` | Theoretical added mass M_A = C_M ρ₀ V (cone and elliptic-cylinder geometries) and the inertial force M_A dU/dt compared with the form drag (12-h values, envelopes, 12-day windows) |
| `added_mass_lift.m` | Cross-stream added-mass force vs. lift, for 12-h steps and 12-day window means |
| `added_mass_estimate.m` | Earlier approach: added mass fitted to the modeled form drag |
| `added_mass_roughly.m` | Order-of-magnitude scale comparison |

The settings `FORCE` ('BT' / 'total') and `H` (depth used for the island volume) are at the top of each script.

## Data

The input `.mat` / `.nc` files are not included in this repository (several are > 1 GB).
They come from a ROMS simulation of the Seychelles plateau without tides, field ADCP and thermistor data, and ERA5 reanalysis.

The scripts in `data_processing/` show how the model-derived files were made. They ran on the group's compute server against the full ROMS history files, so their paths are not portable:

| Script | Produces |
|---|---|
| `upstream_velocity.m` | `upstream_velocity_no_tide_his.mat` |
| `monthly_avg.m` | `monthly_avg_rho_and_zeta.mat` (the velocity/temperature `monthly_avg.mat` came from an earlier version of this script) |
| `real_gradient.m` | `real_ssh_gradient.mat` |
| `model_isobath_data.m` | `isobath25_loc_model_temp.mat` |
| `model_therm_data.m` | `therm_loc_model_temp.mat` |
| `model_vel_data.m` | `chain_loc_model_vel.mat` |
| `inwake_zeta_calc.m` | `inwake_zeta.mat` |
| `thermistor_redo_t0.m` | `redo_t0_temp.mat` (field thermistors, 12-h) |

`drag_calculation.mat` (barotropic and baroclinic form drag, `BT_X/BT_Y/BC_X/BC_Y`), `temp_profile.mat`,
`isobath_loc_model_temp_multi.mat`, `adcpe_vel.mat`,
`inwake_tempano_pm30.mat` and `Mygrid_real.mat` were produced outside this repository.

## Sign conventions

- Lift / C_L: positive = force to the **left** (counterclockwise) of the flow.
- Angles: mathematical convention, counterclockwise from east.
