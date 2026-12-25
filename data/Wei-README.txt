Processed MAVEN observations for:
"Dual-Channel Structure of Martian Heavy-Ion Tail Escape"
Guanchun Wei et al.

This archive contains the processed MAVEN STATIC/MAG data (2015-2024) and upstream
IMF series used in the paper. Gridded maps, regional ratios, and bootstrap
uncertainties are computed from these files with the analysis code on GitHub:
https://github.com/weiguanchun/Dual-Channel-Structure-of-Martian-Heavy-Ion-Tail-Escape

Files
-----
o2plus_broadband_moments.nc
  1,064,091 candidate O2+ records (24 <= m/q < 40 amu/e) in -2.0 <= X_MSO <= 0 RM
  (RM = 3396 km). Contains UTC epoch, MSO position (km), local MAG B (nT), partial
  density (cm^-3) and MSO flux (cm^-2 s^-1) in three energy bands (0-40, 40-1000,
  >1000 eV), 40-1000 eV net/raw counts, and two FOV flags (tail_axis_unblocked,
  peak_inside_fov).

o2plus_fine_energy_moments.nc
  193,471 O2+ records in the main near-tail slice (-1.5 <= X_MSE <= -1.0 RM,
  |Y_MSE|, |Z_MSE| <= 2 RM) across six 40-1000 eV sub-bands. Linked to the
  broadband file via zero-based record_idx.

oplus_moments.nc
  212,433 O+ records (14 <= m/q < 20 amu/e, 40-1000 eV) in -1.5 <= X_MSE <= -1.0 RM.
  Linked to the broadband file via zero-based record_idx.

imf_orbit_average.nc / imf_high_resolution.nc
  Orbit-averaged and high-resolution upstream IMF vectors in MSO (nT), parsed from
  the MAVEN upstream driver dataset (Halekas et al., 2017).

static_energy_mass_counts.csv
  Coarse 2D energy-mass raw D0 and subtracted IV4 count sums for four regions
  (center, +E, -E, and outer_annulus). Signed net counts = raw_counts - iv4_counts.

Notes
-----
- Variable dimensions and units are stored in each NetCDF-4 file.
- MSE coordinates: X_MSE = X_MSO, Z_MSE along E = -v_sw x B_IMF, Y_MSE = Z_MSE x X_MSE.
  Each orbit-averaged IMF timestamp defines a 4.5 h (16200 s) tail interval.
- Tailward flux is -Jx; tailward speed is -Jx / (n * 1e5) in km/s.
- Standard count screening: net_counts >= 5, net_counts > sqrt(raw_counts),
  density > 0, Jx < 0.

Data sources & related deposits
-------------------------------
- MAVEN PDS (STATIC D0/IV4, MAG): https://pds-ppi.igpp.ucla.edu/mission/MAVEN
- MAVEN upstream drivers: https://homepage.physics.uiowa.edu/~jhalekas/drivers.html
- RHybrid simulation outputs: https://doi.org/10.57760/sciencedb.space.00382

Citation: Wei, G. Processed MAVEN data for Dual-Channel Structure of Martian
Heavy-Ion Tail Escape [Dataset]. Zenodo (2026). https://doi.org/10.5281/zenodo.21132077
License: CC BY 4.0
