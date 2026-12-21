"""Collect reproducible numerical outputs into a single workbook, keeping full precision."""
import pandas as pd
from supplement import format_tables
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


def mass_summary(frame):
    good = frame.dropna(subset=["mean_dry_tissue_g","mean_combusted_shell_g"])
    return dict(mass_cups=len(good),dry_tissue_mean_mg=1000*good.mean_dry_tissue_g.mean(),
                dry_tissue_sd_mg=1000*good.mean_dry_tissue_g.std(),shell_mean_g=good.mean_combusted_shell_g.mean(),
                shell_sd_g=good.mean_combusted_shell_g.std())


def publish(out):
    def read(name):
        return pd.read_csv(out/(name+".csv"))
    e, base = read("endpoint"),read("baseline")
    wet = "oxygen/wet_mass/"
    t1=read(wet+"hypothesis_tests")[["test","LR","df","p_bootstrap","p_holm","B","failed_replicates"]]
    primary=read("primary")
    t2=primary[["outcome","test","n","df1","df2","F","p_raw","p_holm_family"]]
    eq=read("equations")
    t3=eq.pivot_table(index=["outcome","model","food_portions_day"],columns="coefficient",
                      values="estimate").reset_index()
    t3["quadratic_estimated"] = t3.model.str.contains("quadratic")
    correlations=read("associations")
    wet_mass_correlations=correlations.query("denominator=='oxygen_umol_min_g_wet'")[
        ["outcome","n","analysis","r","estimate","lower95","upper95","p_raw","p_holm_2"]]
    rows=[]
    for (temp,food),g in e.groupby(["temperature_c","food_portions_day"]):
        initial, final = int(g.n_mussels_initial.sum()),int(g.n_mussels_final.sum())
        rows.append(dict(stage="endpoint",temperature_c=temp,portions_day=food,n_initial=initial,
                         n_survived=final,survival_pct=100*final/initial,**mass_summary(g)))
    rows.append(dict(stage="T0",**mass_summary(base)))
    survival_masses=pd.DataFrame(rows)
    ma=read("marginal_means").query("variable=='temp'").pivot(index="outcome",columns="level",values="estimate")
    declines = pd.DataFrame([dict(outcome=outcome,from_c=a,to_c=b,mean_from=g[a],mean_to=g[b],
                                  percent_lower=100*(1-g[b]/g[a])) for outcome,g in ma.iterrows()
                             for a,b in [(15,31),(15,27),(23,27)]])
    counts=read("counts")
    diag=[]
    for basis in ("wet_mass","saturation50","per_survivor","estimated_dry_mass"):
        tests=read(f"oxygen/{basis}/hypothesis_tests")
        tests.insert(0,"basis",basis)
        tests.insert(1,"n",len(read(f"oxygen/{basis}/model_input")))
        diag.append(tests)
    arrhenius_parameters=read(wet+"arrhenius_parameters")
    means_dry_amp = survival_masses.query("stage=='endpoint' and temperature_c>=27")
    extra = pd.DataFrame([dict(baseline_dry_mg=survival_masses.iloc[-1].dry_tissue_mean_mg,
            warm_dry_mg=means_dry_amp.dry_tissue_mean_mg.mean(),baseline_shell_g=survival_masses.iloc[-1].shell_mean_g,
            warm_shell_g=means_dry_amp.shell_mean_g.mean(),mussels_initial=int(e.n_mussels_initial.sum()),
            survived=int(e.n_mussels_final.sum()),baseline_cups=len(base),oxygen_cups=int(e.oxygen_umol_min_g_wet.count()))])
    oxygen_temp=e.groupby("temperature_c").oxygen_umol_min_g_wet.agg(["count","mean","std"]).reset_index()
    sheets = {"Table 1 oxygen":t1,"Table 2 factorial":t2,"Table 3 equations":t3,"Table 4 baseline":read("Table_4"),
              "S1 Arrhenius":arrhenius_parameters,"S2 high-H sensitivity":read("Table_S2"),
              "S3 survival and masses":survival_masses,"S4 correlations":wet_mass_correlations,"Sample counts":counts,
              "Relative changes":declines,"Marginal means":read("marginal_means"),"Pairwise comparisons":read("pairwise"),
              "Primary tests":primary,"Log scale":read("log_sensitivity"),"Additive":read("additive"),
              "Model ranking":read("model_rank"),"Curvature and slopes":read("model_shape"),
              "Model lack of fit":read("lack_of_fit"),"Coefficient intervals":eq,"Treatment cells":read("treatment_cells"),
              "All oxygen associations":correlations,"Oxygen tests all bases":pd.concat(diag,ignore_index=True),
              "Oxygen lognormal":read(wet+"lognormal_tests"),"Oxygen Welch":read(wet+"welch_by_temperature"),
              "Oxygen means":oxygen_temp,"Baseline group means":read("baseline_means"),"Baseline crossing":read("baseline_crossing"),
              "Survival and body masses":extra,"SST trend":read("SST_trend"),"SST decades":read("SST_decades"),
              "SST annual":read("SST_annual"),"SST threshold sensitivity":read("SST_threshold_trends"),"Hadera paired":read("Hadera_station_paired_summary"),
              "Oxygen trace checks":read("oxygen_trace_checks"),"Input hashes":read("input_hashes")}
    for key,frame in {"Table_1":t1,"Table_2":t2,"Table_3":t3,"Table_S1":arrhenius_parameters,
                      "Table_S3":survival_masses,"Table_S4":wet_mass_correlations,
                      "Relative_changes":declines}.items():
        frame.to_csv(out/(key+".csv"),index=False)
    with pd.ExcelWriter(out/"Analysis_results.xlsx",engine="openpyxl") as excel:
        for name, frame in sheets.items():
            frame.to_excel(excel,sheet_name=name,index=False,freeze_panes=(1,1))
            ws=excel.sheets[name]
            ws.auto_filter.ref=ws.dimensions
            ws.sheet_view.showGridLines=False
            ws.row_dimensions[1].height=32
            for cell in ws[1]:
                cell.fill=PatternFill("solid",fgColor="204E5C")
                cell.font=Font(name="Calibri",size=11,bold=True,color="FFFFFF")
                cell.alignment=Alignment(vertical="center",wrap_text=True)
            for ix, col in enumerate(frame.columns,1):
                text_width=max([len(str(col))]+[len(str(v)) for v in frame[col].dropna().head(120)])
                column_letter = get_column_letter(ix)
                ws.column_dimensions[column_letter].width=min(54,max(13,text_width+2))
                if name in {"Table 2 factorial", "Primary tests", "S2 high-H sensitivity"} and col.startswith("p_"):
                    for cell in ws[column_letter][1:]:
                        cell.number_format = '[<0.001]"<0.001";0.000'
    format_tables(out)
