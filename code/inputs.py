"""Read and cross-check the four final input files. All joins use cup identifiers."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
from scipy.stats import linregress

INPUTS = ("final_analysis_data.xlsx", "CHN_and_ash.xlsx", "oxygen_measurements.csv",
          "environmental_temperature.xlsx")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def same(left, right, message, tolerance=1e-9):
    require(np.allclose(np.asarray(left, float), np.asarray(right, float),
                        atol=tolerance, rtol=0, equal_nan=True), message)


def oxygen_recordings(data_dir, endpoints, output):
    traces = pd.read_csv(data_dir / INPUTS[2], low_memory=False)
    require(set(traces.record_type) == {"cup", "blank"}, "Unexpected recording type")
    same(traces.oxygen_umol_l, traces.oxygen_mg_l * 1000 / 32, "Oxygen units")
    slopes, metadata, floors = {}, {}, {}
    for key, raw in traces.groupby(["record_type", "sample_id"]):
        g = raw.sort_values("point_index")
        require(g.point_index.tolist() == list(range(1, len(g)+1)) and
                g.elapsed_s.diff().dropna().gt(0).all(), f"Time ordering: {key}")
        for field in ("temperature_c","food_portions_day","round","recording","matched_blank_ids",
                      "final_wet_mass_g","chamber_volume_l"):
            require(g[field].nunique(dropna=False) == 1, f"Recording metadata: {key} {field}")
        fit = linregress(g.elapsed_s / 60, g.oxygen_umol_l)
        slopes[key] = fit.slope
        metadata[key] = g.iloc[0]
        if key[0] == "cup":
            require(g.air_saturation_pct.notna().all(), f"Saturation: {key}")
            below = np.flatnonzero(g.air_saturation_pct.to_numpy() < 50)
            take = int(below[0]) if len(below) else len(g)
            require(take >= 3, f"Too few readings above the saturation floor: {key}")
            floor_slope = linregress(g.elapsed_s.iloc[:take] / 60, g.oxygen_umol_l.iloc[:take]).slope
            floors[key] = (take, len(g), floor_slope, fit.rvalue**2)
    e = endpoints.set_index("unit_id", verify_integrity=True)
    cups = {sample for kind, sample in slopes if kind == "cup"}
    require(cups == set(e.oxygen_umol_min_g_wet.dropna().index), "Oxygen cups differ between inputs")
    rows = []
    for cup in sorted(cups):
        key = ("cup", cup)
        meta = metadata[key]
        ids = [s.strip() for s in meta.matched_blank_ids.split(",")]
        require(len(ids) == len(set(ids)), f"Repeated blank: {cup}")
        for b in ids:
            blank = metadata[("blank", b)]
            require((blank.temperature_c, blank["round"]) == (meta.temperature_c, meta["round"]),
                    f"Blank assignment: {cup}")
        e_row = e.loc[cup]
        same([meta.temperature_c, meta.food_portions_day, meta.final_wet_mass_g, meta.chamber_volume_l],
             [e_row.temperature_c, e_row.food_portions_day, e_row.total_mussel_wet_mass_g,
              e_row.chamber_volume_l], f"Treatment, chamber or mass mismatch: {cup}")
        background = np.mean([slopes[("blank", i)] for i in ids])
        slope = slopes[key] - background
        kept, points, floor_slope, r2 = floors[key]
        factor = -meta.chamber_volume_l / meta.final_wet_mass_g
        rate = factor * slope
        same([slope, rate], [e_row.oxygen_slope_umol_l_min, e_row.oxygen_umol_min_g_wet],
             f"Reconstructed oxygen slope or rate: {cup}")
        # Unshortened sensitivity traces keep the endpoint value at its recorded precision.
        floor_rate = factor * (floor_slope-background) if kept < points else e_row.oxygen_umol_min_g_wet
        rows.append(dict(unit_id=cup,recording=meta.recording,round=meta["round"],blank_ids=meta.matched_blank_ids,
                         points=points,points_floor50=kept,raw_slope=slopes[key],blank_mean_signed_slope=background,
                         corrected_slope=slope,raw_R2=r2,reconstructed_rate=rate,oxygen_floor50=floor_rate))
    audit = pd.DataFrame(rows)
    audit.to_csv(output/"oxygen_trace_checks.csv",index=False)
    return endpoints.merge(audit[["unit_id","oxygen_floor50"]],how="left",on="unit_id",validate="one_to_one")


def prepare(data_dir, output):
    manifest = []
    for name in INPUTS:
        path = data_dir / name
        manifest.append(dict(file=name, bytes=path.stat().st_size, sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    pd.DataFrame(manifest).to_csv(output/"input_hashes.csv",index=False)
    master = data_dir / INPUTS[0]
    e = pd.read_excel(master, sheet_name="Endpoint_cups").set_index("unit_id", verify_integrity=True)
    base = pd.read_excel(master, sheet_name="Baseline_cups")
    require(len(e) == 80 and e.groupby(["temperature_c","food_portions_day"]).size().eq(4).sum() == 20,
            "Expected 20 treatments with four cups each")
    require(base.unit_id.is_unique and not set(base.unit_id) & set(e.index), "Baseline cup IDs")
    raw = pd.read_excel(data_dir/INPUTS[1],sheet_name="Measurements").set_index("unit_id",verify_integrity=True)
    require(set(raw.index) <= set(e.index), "Unknown CHN or ash cup")
    raw = raw.reindex(e.index)
    for col in ("CHN_sample_id","carbon_percent_dw","hydrogen_percent_dw","nitrogen_percent_dw","ash_percent_dw"):
        same(raw[col],e[col],f"Cup or tube mismatch in {col}")
    require(raw.CHN_sample_id.dropna().is_unique and
            raw.CHN_sample_id.notna().equals(raw.nitrogen_percent_dw.notna()), "Tube assignment")
    weights = raw[["ash_tare_g","ash_dry_gross_g","ash_combusted_gross_g"]]
    require((weights.notna().sum(axis=1) == 3*raw.ash_percent_dw.notna()).all(),"Incomplete ash weights")
    calc_ash = 100*(raw.ash_combusted_gross_g-raw.ash_tare_g)/(raw.ash_dry_gross_g-raw.ash_tare_g)
    same(calc_ash,e.ash_percent_dw,"Ash from tare-corrected weighings",1e-7)
    same(5.8*raw.nitrogen_percent_dw,e.protein_percent_dw,"Protein from nitrogen")
    energy = .66265*raw.carbon_percent_dw-.04436*raw.nitrogen_percent_dw-11.92*(1-calc_ash/100)
    same(energy,e.energy_CN_ash_kj_g_dw,"Energy from carbon, nitrogen and ash",1e-7)
    e = oxygen_recordings(data_dir, e.reset_index(), output)
    require(e.n_mussels_final.between(0,e.n_mussels_initial).all(),"Survivor counts")
    e["oxygen_per_mussel"] = e.oxygen_umol_min_g_wet*e.total_mussel_wet_mass_g/e.n_mussels_final
    e["oxygen_per_est_g_dry"] = e.oxygen_per_mussel/e.mean_dry_tissue_g
    e.to_csv(output/"endpoint.csv",index=False,float_format="%.17g")
    base.to_csv(output/"baseline.csv",index=False,float_format="%.17g")
    return e,base
