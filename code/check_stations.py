"""Verify the archived station comparisons against IOLR/ISRAMAR ODV temperature exports."""
import argparse
from calendar import isleap, monthrange
from pathlib import Path

import numpy as np
import pandas as pd


def load_odv(path):
    with path.open(encoding="utf-8-sig") as stream:
        header_row = next(i for i, line in enumerate(stream) if line.startswith("Cruise\t"))
    header = pd.read_csv(path, sep="\t", skiprows=header_row, nrows=0).columns.tolist()
    fields = ["time_ISO8601 [yyyy-mm-ddThh:mm:ss.sss]", "Depth [m]", "WaterTemp [degC]"]
    columns = []
    for field in fields:
        quality_field = header[header.index(field) + 1]
        if not quality_field.startswith("QV:SEADATANET"):
            raise ValueError(f"Missing SeaDataNet quality flag for {field}")
        columns.extend([field, quality_field])
    raw = pd.read_csv(path, sep="\t", skiprows=header_row, usecols=columns)[columns]
    raw.columns = ["time", "time_flag", "depth", "depth_flag", "temperature", "temp_flag"]
    raw["time"] = pd.to_datetime(raw["time"], utc=True).dt.tz_localize(None)
    good = raw.time_flag.isin([1, 2]) & raw.depth_flag.isin([1, 2]) & raw.temperature.between(5, 40)
    return raw.loc[good & raw.time.lt("2026-01-01")]


def paired_days(raw, depth, flags, min_hours, noaa):
    selected = raw.loc[raw.depth.eq(depth) & raw.temp_flag.isin(flags)]
    if selected.groupby("time").temperature.nunique().gt(1).any():
        raise ValueError(f"Conflicting observations at identical UTC times at {depth} m")
    hourly = (selected.drop_duplicates("time").set_index("time").temperature
              .sort_index().resample("h").mean().dropna())
    days = hourly.index.normalize()
    by_day = hourly.groupby(days).agg(["mean", "count"]).rename(columns={"mean": "local"})
    block_count = hourly.groupby([days, hourly.index.hour // 6]).size().groupby(level=0).size()
    eligible = by_day.loc[by_day["count"].ge(min_hours) & block_count.eq(4)]
    return eligible.join(noaa.rename("noaa"), how="inner")


def measures(frame):
    n = len(frame)
    if n == 0:
        return {"days": 0}
    a, b = frame.local.gt(27), frame.noaa.gt(27)
    difference = frame.local - frame.noaa
    return dict(days=n, local_hot=int(a.sum()), noaa_hot=int(b.sum()),
                delta_noaa_minus_local=int(b.sum()-a.sum()), local_only=int((a & ~b).sum()),
                noaa_only=int((b & ~a).sum()), agreement_pct=100*a.eq(b).mean(),
                mean_local_minus_noaa=difference.mean(), mae_C=difference.abs().mean(),
                corr=frame.local.corr(frame.noaa) if n > 1 else np.nan)


def verify(actual, reference, keys):
    generated = pd.DataFrame(actual).set_index(keys).sort_index()
    expected = reference.set_index(keys).sort_index()
    pd.testing.assert_frame_equal(generated[expected.columns], expected, check_dtype=False,
                                  rtol=1e-7, atol=1e-8, check_names=True)


def check(path, book, station):
    hadera = station == "Hadera"
    raw = load_odv(path)
    sheet = "NOAA_daily" if hadera else "Shikmona_NOAA_daily"
    noaa = pd.read_excel(book, sheet, parse_dates=["date_utc"]).set_index("date_utc").sst_c
    reference = pd.read_excel(book, station.lower() + "_annual")
    annual, pooled = [], []
    settings = [("primary", [0, 1, 2], 18), ("all_24h", [0, 1, 2], 24), ("QC_1_2", [1, 2], 18)]
    for depth in ([12] if hadera else [1.2, 2]):
        deployment = raw.loc[raw.depth.eq(depth), "time"].dt.year
        for run, flags, min_hours in settings:
            pairs = paired_days(raw, depth, flags, min_hours, noaa)
            if hadera:
                pooled.append(dict(run=run, **measures(pairs)))
            for year in range(deployment.min(), deployment.max()+1):
                part = pairs.loc[pairs.index.year == year]
                row = dict(run=run, year=year, **measures(part))
                if hadera:
                    coverage = len(part)/(365 + isleap(year))
                    counts = part.groupby(part.index.month).size()
                    warm_min = min(counts.get(m, 0)/monthrange(year, m)[1] for m in range(5, 12))
                    row.update(annual_coverage=coverage, min_May_Nov_month_coverage=warm_min,
                               annual_eligible=coverage >= .95 and warm_min >= .90)
                else:
                    row["site"] = f"Shikmona_{depth}m"
                annual.append(row)
    verify(annual, reference, ["run", "year"] if hadera else ["site", "run", "year"])
    if hadera:
        verify(pooled, pd.read_excel(book, "hadera_pooled"), ["run"])
    print(f"{station}: station observations reproduce all archived comparisons through 2025.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hadera", type=Path, help="HaderaCTD tab-delimited ODV export")
    parser.add_argument("--shikmona", type=Path, help="ShikBuoyTw tab-delimited ODV export")
    parser.add_argument("--workbook", type=Path,
                        default=Path(__file__).resolve().parents[1] / "data" / "environmental_temperature.xlsx")
    args = parser.parse_args()
    if not (args.hadera or args.shikmona):
        parser.error("Specify at least one station export.")
    for name, export in [("Hadera", args.hadera), ("Shikmona", args.shikmona)]:
        if export:
            check(export, args.workbook, name)
