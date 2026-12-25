"""Solar Activity and Atmospheric Escape Analyzer.

Reproduce the 2017–2022 MAVEN near-tail oxygen-ion analysis using the
bundled data snapshots. The four source datasets, selection rules, and
attribution are documented in DATA.md and the original Wei README.

Run: python3 analysis.py
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.io import readsav


# Project settings
PROJECT = Path(__file__).resolve().parent
DATA = PROJECT / "data"
RM = 3396  # Mars radius in km
BOOTSTRAP_DRAWS = 3000
BOOTSTRAP_SEED = 7419


# 1. Data ingestion and quality screening
def load_solar_wind():
    solar_columns = [
        "time", "proton_density", "alpha_density",
        "speed", "vx", "vy", "vz",
        "temperature", "bx", "by", "bz"
    ]

    solar = pd.read_csv(
        DATA / "drivers_merge_l2.txt",
        sep=r"\s+", header=None, names=solar_columns
    )
    solar["time"] = pd.to_datetime(
        solar["time"], format="%Y-%m-%d/%H:%M:%S"
    )

    # Proton dynamic pressure: P = m_p * n * v², in nPa.
    valid_wind = (
        np.isfinite(solar["proton_density"])
        & np.isfinite(solar["speed"])
        & (solar["proton_density"] > 0)
        & (solar["speed"] > 0)
    )
    solar["dynamic_pressure"] = (
        1.67262e-6 * solar["proton_density"] * solar["speed"] ** 2
    ).where(valid_wind)

    print(f"Solar-wind records: {len(solar):,}")

    return solar

def load_and_screen_ions():
    with np.load(DATA / "oxygen.npz") as oxygen:
        ions = pd.DataFrame({name: oxygen[name] for name in oxygen.files})

    ions["time"] = pd.to_datetime(ions["epoch"], unit="s", errors="coerce")

    print(f"Oxygen records: {len(ions):,}")


    # 4. Screen ion data and calculate tailward flux
    # Channel 1: O+; channel 2: O2+.
    # Negative MSO X flux is tailward (antisunward).
    for i in (1, 2):
        valid_ion = (
            np.isfinite(ions[f"jx{i}"])
            & np.isfinite(ions[f"n{i}"])
            & (ions[f"net{i}"] >= 5)
            & (ions[f"raw{i}"] >= 0)
            & (ions[f"net{i}"] > np.sqrt(ions[f"raw{i}"].clip(lower=0)))
            & (ions[f"n{i}"] > 0)
            & (ions[f"jx{i}"] < 0)
        )
        ions[f"tailward_flux{i}"] = (-ions[f"jx{i}"]).where(valid_ion)

    # 5. Select the near-tail region and paired detections
    ions["x_rm"] = ions["x_km"] / RM
    ions["rho_rm"] = np.hypot(ions["y_km"], ions["z_km"]) / RM

    selected = ions.loc[
        ions["x_rm"].between(-1.5, -1.0)
        & (ions["rho_rm"] <= 1)
        & (ions["axis"] == 1)
        & ions["time"].notna()
        & ions["tailward_flux1"].notna()
        & ions["tailward_flux2"].notna()
    ].copy()
    selected = selected.rename(columns={
        "tailward_flux1": "oplus",
        "tailward_flux2": "o2plus"
    })

    return selected

# 2. Time alignment and orbit aggregation
def match_solar_wind(selected, solar):
    wind = solar.rename(columns={"time": "sw_time"})
    matched = pd.merge_asof(
        selected.sort_values("time"),
        wind.sort_values("sw_time"),
        left_on="time",
        right_on="sw_time",
        direction="backward",
        tolerance=pd.Timedelta(hours=4.5)
    ).dropna(subset=["dynamic_pressure"])

    matched["gap_hours"] = (
        matched["time"] - matched["sw_time"]
    ).dt.total_seconds() / 3600

    print("\n--- MATCHED OBSERVATIONS ---")
    print("Selected ion records:", len(selected))
    print("Matched ion records:", len(matched))

    return matched

def assign_orbits(matched):
    orbits = pd.read_csv(
        DATA / "orbits.csv",
        usecols=["Orbit No.", "Time of Event (UTC)", "Ls"]
    ).rename(columns={
        "Orbit No.": "orbit",
        "Time of Event (UTC)": "periapsis",
        "Ls": "ls_deg"
    })

    # Handle the mixed timestamp formats in NASA's orbit CSV.
    orbits["periapsis"] = pd.to_datetime(
        orbits["periapsis"], format="mixed", errors="coerce", utc=True
    ).dt.tz_localize(None)
    orbits["orbit"] = pd.to_numeric(orbits["orbit"], errors="coerce")
    orbits["ls_deg"] = pd.to_numeric(orbits["ls_deg"], errors="coerce")

    # Rows without parseable timestamps cannot establish orbit starts.
    orbits = orbits.dropna(subset=["orbit", "periapsis"])

    # Correct two documented truncated orbit numbers.
    orbits.loc[orbits["periapsis"] == pd.Timestamp("2022-07-01 02:35:18"), "orbit"] = 16704
    orbits.loc[orbits["periapsis"] == pd.Timestamp("2022-10-01 02:57:28"), "orbit"] = 17311

    orbits = orbits.sort_values("periapsis", kind="stable").drop_duplicates("periapsis")
    orbits["orbit"] = orbits["orbit"].astype(int)



    # 8. Assign each ion observation to its spacecraft orbit
    matched = pd.merge_asof(
        matched.sort_values("time"),
        orbits,
        left_on="time",
        right_on="periapsis",
        direction="backward"
    ).dropna(subset=["orbit"])

    matched["hours_from_periapsis"] = (
        matched["time"] - matched["periapsis"]
    ).dt.total_seconds() / 3600

    print(f"Orbit assignments: {matched['orbit'].nunique():,} orbits")
    print(f"Longest time from periapsis: {matched['hours_from_periapsis'].max():.3f} h")

    return matched

def match_euv(matched):
    euv_record = readsav(DATA / "mvn_euv_l2b_orbit_merged_v18_r02.sav")["mvn_euv_l2_orbit"][0]

    # EUVM channel A: 17–22 nm.
    irradiance = np.asarray(euv_record["DIODE_MEAN"], dtype=float)

    euv_table = pd.DataFrame({
        "orbit": np.asarray(euv_record["ORBIT_NUMBER"], dtype=int),
        "euv_time": pd.to_datetime(
            np.asarray(euv_record["TIME_UNIX"], dtype=float),
            unit="s", errors="coerce"
        ),
        "euv_wm2": irradiance[0],
        "euv_samples": np.asarray(euv_record["OBSERVATIONS"], dtype=float)
    })

    euv_table = euv_table.loc[
        np.isfinite(euv_table["euv_wm2"])
        & (euv_table["euv_wm2"] > 0)
        & (euv_table["euv_samples"] >= 600)
    ].copy()

    with_euv = matched.merge(euv_table, on="orbit", how="inner")
    with_euv["euv_time_error"] = (
        with_euv["euv_time"] - with_euv["periapsis"]
    ).dt.total_seconds().abs()

    with_euv = with_euv.loc[with_euv["euv_time_error"] <= 60].copy()

    print(f"EUV-matched records: {len(with_euv):,}")
    if with_euv["record_idx"].duplicated().any():
        raise ValueError("Duplicate oxygen source records after EUV matching.")

    return with_euv

def build_orbit_sample(with_euv):
    with_euv["y_rm"] = with_euv["y_km"] / RM
    with_euv["z_rm"] = with_euv["z_km"] / RM

    # Retain orbits with >= 5 paired records and one wind reference.
    groups = with_euv.groupby("orbit")
    counts = groups.size()
    drivers = groups["sw_time"].nunique()
    valid_orbits = counts.index[(counts >= 5) & (drivers == 1)]

    filtered = with_euv.loc[with_euv["orbit"].isin(valid_orbits)]
    passes = filtered.groupby("orbit").agg(
        time=("time", "median"),
        sw_time=("sw_time", "first"),
        samples=("record_idx", "size"),
        pressure_npa=("dynamic_pressure", "first"),
        speed_kms=("speed", "first"),
        bx=("bx", "first"), by=("by", "first"), bz=("bz", "first"),
        oplus=("oplus", "median"),
        o2plus=("o2plus", "median"),
        x_rm=("x_rm", "median"),
        y_rm=("y_rm", "median"),
        z_rm=("z_rm", "median"),
        rho_rm=("rho_rm", "median"),
        gap_hours=("gap_hours", "median"),
        euv_wm2=("euv_wm2", "first"),
        ls_deg=("ls_deg", "first")
    ).reset_index()

    # Do not reuse the same upstream driver across different passes.
    passes = passes.loc[~passes["sw_time"].duplicated(keep=False)].copy()
    passes["b_nt"] = np.sqrt(passes["bx"]**2 + passes["by"]**2 + passes["bz"]**2)
    passes["year"] = passes["time"].dt.year

    passes.to_csv(PROJECT / "passes.csv", index=False)

    print(f"Final sample: {len(passes):,} orbits, {passes['samples'].sum():,} paired records")

    return passes

# 3. Regression and uncertainty analysis
def prepare_models(passes):
    model = passes.copy()
    model["log2_pressure"] = np.log2(model["pressure_npa"])
    model["speed_contrast"] = np.log(model["speed_kms"] / 400) / np.log(1.25)
    model["log_b"] = np.log(model["b_nt"])
    model["bx_unit"] = model["bx"] / model["b_nt"]
    model["by_unit"] = model["by"] / model["b_nt"]
    model["bz_unit"] = model["bz"] / model["b_nt"]
    model["rho_squared"] = model["rho_rm"] ** 2
    model["log_euv"] = np.log(model["euv_wm2"] / 0.0002)
    model["sin_ls"] = np.sin(np.deg2rad(model["ls_deg"]))
    model["cos_ls"] = np.cos(np.deg2rad(model["ls_deg"]))

    controls = [
        "log_b", "bx_unit", "by_unit", "bz_unit",
        "x_rm", "y_rm", "z_rm", "rho_rm", "rho_squared",
        "log_euv", "gap_hours", "sin_ls", "cos_ls"
    ]

    model = model.replace([np.inf, -np.inf], np.nan).dropna(
        subset=["log2_pressure", "speed_contrast", "oplus", "o2plus"] + controls
    ).copy()

    year_indicators = pd.get_dummies(model["year"], drop_first=True, dtype=float)

    def build_design(joint=False):
        predictors = ["log2_pressure"]
        if joint:
            predictors.append("speed_contrast")
        predictors += controls
        values = np.column_stack([
            np.ones(len(model)),
            model[predictors].to_numpy(dtype=float),
            year_indicators.to_numpy(dtype=float)
        ])
        return values

    # 14. Account for transverse magnetic-field orientation
    bt = np.hypot(model["by"], model["bz"])
    model["y_field"] = (
        model["y_rm"] * model["by"] + model["z_rm"] * model["bz"]
    ) / bt
    model["z_field"] = (
        model["z_rm"] * model["by"] - model["y_rm"] * model["bz"]
    ) / bt

    controls += ["y_field", "z_field"]
    model = model.replace([np.inf, -np.inf], np.nan).dropna(
        subset=["y_field", "z_field"]
    ).copy()
    year_indicators = pd.get_dummies(model["year"], drop_first=True, dtype=float)

    X = build_design()
    X_joint = build_design(joint=True)



    return model, X, X_joint

def fit_and_bootstrap(model, X, X_joint):
    Y = np.log(model[["oplus", "o2plus"]].to_numpy())

    block_id = (
        (model["time"] - pd.Timestamp("2017-01-01"))
        .dt.total_seconds() // (7 * 86400)
    ).to_numpy()

    blocks = [np.flatnonzero(block_id == b) for b in np.unique(block_id)]
    rng = np.random.default_rng(BOOTSTRAP_SEED)

    pressure_draws = []
    speed_draws = []

    for _ in range(BOOTSTRAP_DRAWS):
        choices = rng.integers(0, len(blocks), size=len(blocks))
        rows = np.concatenate([blocks[j] for j in choices])

        bp, _, rank_p, _ = np.linalg.lstsq(X[rows], Y[rows], rcond=None)
        bs, _, rank_s, _ = np.linalg.lstsq(X_joint[rows], Y[rows], rcond=None)

        if rank_p == X.shape[1]:
            pressure_draws.append(100 * np.expm1(bp[1]))
        if rank_s == X_joint.shape[1]:
            speed_draws.append(100 * np.expm1(bs[2]))

    pressure_ci = np.percentile(pressure_draws, [2.5, 97.5], axis=0)
    speed_ci = np.percentile(speed_draws, [2.5, 97.5], axis=0)
    pressure_est = 100 * np.expm1(np.linalg.lstsq(X, Y, rcond=None)[0][1])
    speed_est = 100 * np.expm1(np.linalg.lstsq(X_joint, Y, rcond=None)[0][2])

    results = pd.DataFrame({
        "species": ["O+", "O2+"],
        "pressure_effect_pct": pressure_est,
        "pressure_ci_low": pressure_ci[0],
        "pressure_ci_high": pressure_ci[1],
        "speed_effect_pct": speed_est,
        "speed_ci_low": speed_ci[0],
        "speed_ci_high": speed_ci[1]
    })

    print("\n--- FINAL RESULTS WITH 95% INTERVALS ---")
    print(results.round(2).to_string(index=False))
    print("Retained bootstrap draws:", len(pressure_draws), len(speed_draws))
    results.to_csv(PROJECT / "regression_results.csv", index=False)

    return results, pressure_est, pressure_ci, speed_est, speed_ci, Y

def leave_one_year_out(model, X, Y):
    sensitivity = []

    for year in sorted(model["year"].unique()):
        keep = (model["year"] != year).to_numpy()
        coefficients = np.linalg.lstsq(X[keep], Y[keep], rcond=None)[0]
        effects = 100 * np.expm1(coefficients[1])
        sensitivity.append({
            "excluded_year": year,
            "orbits": int(keep.sum()),
            "O+_pressure_effect_pct": effects[0],
            "O2+_pressure_effect_pct": effects[1]
        })

    sensitivity = pd.DataFrame(sensitivity)
    print("\n--- LEAVE-ONE-YEAR-OUT CHECK ---")
    print(sensitivity.round(2).to_string(index=False))
    sensitivity.to_csv(PROJECT / "sensitivity_results.csv", index=False)

    return sensitivity

# 4. Scientific visualizations
def plot_solar_wind(solar):
    fig, ax = plt.subplots(figsize=(12, 5))
    ax.scatter(solar["time"], solar["dynamic_pressure"], s=3, alpha=0.5)
    ax.set_yscale("log")
    ax.set_xlabel("Date (UTC)")
    ax.set_ylabel("Proton dynamic pressure (nPa)")
    ax.set_title("MAVEN Solar-Wind Dynamic Pressure")
    fig.tight_layout()
    return fig

def plot_pressure_flux(passes):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharex=True)

    for ax, species, label in zip(
        axes, ["oplus", "o2plus"], ["O+", "O2+"]
    ):
        ax.scatter(passes["pressure_npa"], passes[species],
                   s=10, alpha=0.35)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("Solar-wind dynamic pressure (nPa)")
        ax.set_ylabel("Median tailward flux (ions/cm²/s)")
        ax.set_title(label)

    fig.suptitle("Solar-Wind Pressure vs. Martian Oxygen-Ion Flux")
    fig.tight_layout()
    return fig

def plot_regression_results(pressure_est, pressure_ci, speed_est, speed_ci, n_orbits):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    positions = [1, 0]
    labels = [r"O$^+$", r"O$_2^+$"]

    for ax, effect, ci, title, color in [
        (axes[0], pressure_est, pressure_ci,
         "Doubling solar-wind pressure", "#167D9A"),
        (axes[1], speed_est, speed_ci,
         "25% faster wind at fixed pressure", "#D66B37")
    ]:
        for i in range(2):
            ax.errorbar(
                effect[i], positions[i],
                xerr=[[effect[i] - ci[0, i]], [ci[1, i] - effect[i]]],
                fmt="o", color=color, capsize=5, markersize=7
            )
        ax.axvline(0, color="gray", linestyle="--", linewidth=1)
        ax.set_yticks(positions, labels)
        ax.set_xlabel("Estimated change in tailward flux (%)")
        ax.set_title(title)
        ax.grid(axis="x", alpha=0.2)

    fig.suptitle(f"MAVEN: Solar-Wind Conditions and Martian Ion Flux\n{n_orbits:,} orbits, 2017–2022 | 95% block-bootstrap intervals")
    fig.tight_layout()
    return fig

# 5. Run the complete pipeline
def main():
    solar = load_solar_wind()
    selected = load_and_screen_ions()
    matched = match_solar_wind(selected, solar)
    matched = assign_orbits(matched)
    with_euv = match_euv(matched)
    passes = build_orbit_sample(with_euv)

    print("\n--- EXPLORATORY CORRELATION ---")
    print(passes[["pressure_npa", "oplus", "o2plus"]].corr(method="spearman"))

    model, X, X_joint = prepare_models(passes)
    results, pressure_est, pressure_ci, speed_est, speed_ci, Y = fit_and_bootstrap(model, X, X_joint)
    leave_one_year_out(model, X, Y)

    # Display all three figures after the calculations finish.
    # No PNG or PDF files are written automatically.
    plot_solar_wind(solar)
    plot_pressure_flux(passes)
    plot_regression_results(pressure_est, pressure_ci, speed_est, speed_ci, len(model))
    plt.show()


if __name__ == "__main__":
    main()
