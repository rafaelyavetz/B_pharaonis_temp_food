# Supplementary Data S1

Data and analysis for *Elevated Temperature Increases Oxygen Consumption and Is Associated with Lower Tissue Condition in the Invasive Mussel Brachidontes pharaonis*.

## Reproduce the study

Use R 4.5.0 (base and standard packages) and Python 3.12. From this folder run:

```sh
python -m pip install -r code/requirements.txt
python code/run_analysis.py
```

Alternatively, open `code/RUN_ALL.R` in RStudio and choose **Source** after installing the Python requirements. The launcher finds the four input files relative to the code. Set `RSCRIPT` or `PYTHON` if the executables are outside the system path. Each completed run writes to a new subfolder of `results/`. The 1,999-draw oxygen bootstraps use fixed seeds.

The run produces manuscript Tables 1–4, Supplementary Tables S1–S4, Figures 1–4, and the underlying numerical results. Scheme 1 is the experimental design illustration. `Analysis_results.xlsx` contains the full-precision tests and data counts. The accompanying PDF formats the four supplementary tables for publication.

Tables S1–S4 give the Arrhenius parameters, CHN sensitivity analysis, survival and tissue/shell masses, and oxygen–tissue correlations, respectively. In the generated `Analysis_results.xlsx`, the `Primary tests` worksheet reports the primary six-test Holm adjustment across protein and energy density (`p_holm_family`) and the secondary three-test adjustment within each response (`p_holm_3`). The same columns appear in `primary.csv`.

## Inputs

| File in data/ | Contents |
| --- | --- |
| oxygen_measurements.csv | Selected oxygen recordings and their matched blanks. `sample_id` identifies the cup or blank, `round` the measurement session, and `elapsed_s` time in seconds. Depletion slopes use µmol/L and minutes. Blank-corrected uptake uses chamber volume (L) and final whole-cup mussel wet mass (g). |
| CHN_and_ash.xlsx | Elemental concentrations and ash (% dry mass), with ash tare and gross masses (g). `CHN_sample_id` identifies the analytical tube. |
| final_analysis_data.xlsx | One row per endpoint cup, plus four independent baseline cup means. Field definitions are included. Missing values are specific to each response. |
| environmental_temperature.xlsx | Daily NOAA OISST v2.1, annual checks, and matched-day station summaries through 31 December 2025. The Sources sheet identifies the data providers. |

Cup identifiers link the three laboratory files. The main dataset contains 79 oxygen, 78 tissue-index, 73 protein and 71 energy-density observations. Matching cup and tube IDs in the CHN analyzer records identified elevated hydrogen in D3 (701), G1 (703), M2 (719), P2 (726) and T4 (707). These five measurements ranged from 9.88% to 13.46% of dry mass. The other 68 ranged from 3.41% to 8.31%. All five cups contribute to the primary composition analyses and are omitted by ID in the Table S2 sensitivity analysis. At 27 °C and one portion/day, O2 lacked composition measurements. Omitting M2 and P2 left N2 as the only cup with protein and energy-density estimates in that group. O1 (tube 714, 27 °C and two portions/day) is included in both analyses. M1 has no valid CHN result.

Seven oxygen traces were recalculated at the chamber temperature. For the four recalculated cup traces, percent air saturation was derived from the corrected concentration using temperature, salinity and pressure. The 50% saturation sensitivity analysis retains all points in those four traces.

## Station comparison

The main analysis uses the archived paired summaries. To verify them from the original IOLR/ISRAMAR time-series exports, run:

```sh
python code/check_stations.py --hadera HaderaCTD.txt --shikmona ShikBuoyTw.txt
```

Either station can be checked separately. Use tab-delimited ODV exports with UTC time, depth, temperature and their SeaDataNet quality flags. Hadera uses 12 m, Shikmona uses 1.2 and 2 m separately. Missing station days are excluded from paired counts. The primary Hadera series has no qualifying days in 2013. Station records are available from [ISRAMAR](https://isramar.ocean.org.il/). The gridded temperatures come from [NOAA OISST v2.1](https://doi.org/10.25921/RE9P-PT57).
