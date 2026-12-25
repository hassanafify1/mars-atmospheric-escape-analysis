# Solar Activity and Atmospheric Escape Analyzer

An independent computational astrophysics project investigating the relationship between solar-wind conditions and oxygen-ion flux in the Martian magnetotail using NASA MAVEN observations.

## Research Question

How do solar-wind conditions relate to measurements of ions escaping from Mars?

The analysis specifically investigates whether higher solar-wind dynamic pressure is associated with greater tailward oxygen-ion flux, and whether solar-wind speed has an additional association at fixed pressure.

## Data

The study uses public MAVEN observations from 2017–2022:

- **SWIA and MAG:** Upstream proton density, velocity, and magnetic field from the [University of Iowa MAVEN archive](https://homepage.physics.uiowa.edu/~jhalekas/drivers.html).
- **STATIC:** Processed atomic oxygen (O⁺) and molecular oxygen (O₂⁺) moments from [Wei's published dataset](https://doi.org/10.5281/zenodo.24962364) (CC BY 4.0).
- **EUVM:** Orbit-averaged solar ultraviolet irradiance from the [MAVEN Science Data Center](https://lasp.colorado.edu/maven/sdc/public/data/sci/euv/l2b/).
- **Orbital information:** Spacecraft orbit timing and geometry from NASA's [Planetary Data System](https://pds-atmospheres.nmsu.edu/data_and_services/atmospheres_data/MAVEN/maven_main.html).

## Methodology

1. Calculate proton dynamic pressure using P = mₚ nₚ v².
2. Screen oxygen-ion measurements for count quality, direction, and near-tail spacecraft position.
3. Match oxygen observations to preceding upstream solar-wind measurements within 4.5 hours.
4. Match solar EUV irradiance and aggregate paired observations by spacecraft orbit.
5. Fit log-linear regression models controlling for magnetic field, irradiance, spacecraft position, season, year, and measurement timing.
6. Estimate 95% confidence intervals with 3,000 seven-day block-bootstrap resamples and perform a leave-one-year-out sensitivity analysis.

The final sample contains 29,469 paired ion measurements across 1,376 distinct orbits.

## Results

![Regression results](regression_figure.png)

| Estimated change in tailward flux | O⁺ | O₂⁺ |
|---|---:|---:|
| Doubling solar-wind pressure | +63.83% | +77.80% |
| 95% confidence interval | +45.93% to +82.02% | +57.37% to +99.27% |
| 25% faster wind at fixed pressure | −4.49% | +0.63% |
| 95% confidence interval | −13.57% to +4.13% | −10.88% to +9.39% |

The results show a positive association between solar-wind dynamic pressure and tailward flux for both oxygen-ion species. The association remained positive when each year was excluded individually. At fixed pressure, the analysis did not establish a clear additional association with wind speed.

## Running the Analysis

Requirements: Python 3.11, pandas 2.x, NumPy, SciPy, and Matplotlib.

Install the dependencies:

`python -m pip install -r requirements.txt`

The results and figure can be viewed without running the analysis. The prepared `data/oxygen.npz` input is included under CC BY 4.0.

Obtain the remaining three input files from the sources listed in `DATA.md` and place them in `data/`. Verify the original snapshots with `(cd data && shasum -a 256 -c SHA256SUMS)`. Updated source downloads may have different checksums.

Then run:

`python analysis.py`

The script displays three scientific figures and generates:

- `passes.csv` — processed orbit-level dataset
- `regression_results.csv` — estimated effects and confidence intervals
- `sensitivity_results.csv` — leave-one-year-out results

See `DATA.md` for detailed provenance, processing rules, and citations.

## Limitations

This is an observational analysis of selected near-tail measurements, not a direct estimate of Mars' global atmospheric loss rate. The findings do not establish causation. Solar-wind measurements and tailward ion observations are not simultaneous measurements of the same plasma parcel. Selection effects, instrument uncertainties, and unmeasured physical conditions may influence the estimates.

## About the Project

Hassan Afify | Astrophysics student at UC Santa Cruz

The analysis was implemented in Python and reproduced locally in Visual Studio Code using publicly available MAVEN data. Data sources and instrument teams are credited in `DATA.md`.
