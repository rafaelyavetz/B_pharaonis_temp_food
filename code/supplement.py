"""Typeset the four supplementary tables from the numerical outputs of this run."""
from pathlib import Path

import matplotlib as mpl
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure
import pandas as pd


PAGE_WIDTH, PAGE_HEIGHT = 8.27, 11.69
INK, ACCENT = "#22282d", "#294b5c"


def page(number):
    fig = Figure(figsize=(PAGE_WIDTH, PAGE_HEIGHT))
    ax = fig.add_axes([.085, .055, .83, .885])
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    ax.text(0, 1.025, "Brachidontes pharaonis", fontsize=9, style="italic", color=ACCENT)
    ax.text(1, 1.025, "Supplementary tables", ha="right", fontsize=9, color=ACCENT)
    ax.axhline(1.01, color=ACCENT, lw=.7, clip_on=False)
    ax.text(1, -.015, str(number), ha="right", fontsize=8.5, color=INK)
    return fig, ax


def heading(ax, y, label, title):
    ax.text(0, y, label, va="top", size=10, weight="bold", color=ACCENT)
    ax.text(0, y - .028, title, va="top", size=13, weight="semibold", color=INK)


def table(ax, top, header, rows, widths, row_height, header_height=.048):
    height = header_height + row_height * len(rows)
    t = ax.table(cellText=rows, colLabels=header, colWidths=widths, cellLoc="center",
                 bbox=(0, top-height, 1, height))
    t.auto_set_font_size(False)
    for (r, c), cell in t.get_celld().items():
        cell.set_height(header_height if r == 0 else row_height)
        cell.set_edgecolor("white")
        cell.set_linewidth(.5)
        cell.set_facecolor("#e3eaed" if r == 0 else ("#f4f6f7" if r % 2 == 0 else "white"))
        cell.get_text().set_fontsize(8.2 if r == 0 else 8.7)
        cell.get_text().set_color(INK)
        if r == 0:
            cell.get_text().set_weight("semibold")
        if c == 0:
            cell.get_text().set_ha("left")
            cell.PAD = .07
    ax.plot([0, 1], [top, top], color=ACCENT, lw=1)
    ax.plot([0, 1], [top-height, top-height], color=ACCENT, lw=.65)
    return top-height


def note(ax, y, text):
    ax.text(0, y, text, va="top", fontsize=8.7, linespacing=1.38, color=INK)


def pvalue(value, digits=4):
    threshold = 10 ** -digits
    if value < threshold:
        return f"<{threshold:.{digits}f}"
    return f"{value:.{digits}f}"


def ci(row, estimate, lower, upper, precision):
    values = [getattr(row, col) for col in (estimate, lower, upper)]
    a, lo, hi = [f"{v:.{precision}f}" for v in values]
    return f"{a} ({lo}–{hi})"


def format_tables(output):
    output = Path(output)

    def read(number):
        return pd.read_csv(output / f"Table_S{number}.csv")

    with mpl.rc_context({"font.family": "DejaVu Sans", "pdf.fonttype": 42}), PdfPages(
            output / "Supplementary_Tables_S1-S4.pdf",
            metadata={"Title": "Supplementary Tables S1–S4 | Brachidontes pharaonis",
                      "CreationDate": None, "ModDate": None}) as pdf:
        fig, ax = page(1)
        heading(ax, .985, "Table S1", "Arrhenius parameters and fitted thermal response")
        parameters = read(1)
        rows = [[int(r.food_group), ci(r, "rate23_umol_min_g_wet", "rate23_ci_low", "rate23_ci_high", 4),
                 ci(r, "E_eV", "E_ci_low", "E_ci_high", 3),
                 ci(r, "rate_ratio_31_vs_15", "ratio31vs15_ci_low", "ratio31vs15_ci_high", 2)]
                for r in parameters.itertuples()]
        y = table(ax, .91, ["Portions/day", "Rate at 23 °C\n(95% CI)", "Activation energy, eV\n(95% CI)",
                            "Rate ratio, 31/15 °C\n(95% CI)"], rows, [.15, .32, .27, .26], .036)
        note(ax, y-.018, "Rates are µmol O₂ min⁻¹ g⁻¹ total wet mussel mass, including shells. Intervals are pointwise\n"
             "95% percentile intervals from 1,999 parametric bootstrap samples of the full Gaussian model.")
        heading(ax, .596, "Table S2", "Sensitivity to elevated CHN hydrogen values")
        rows = []
        for r in read(2).itertuples():
            rows.append([r.scenario, "Protein" if r.outcome == "protein" else "Energy density", r.n,
                         pvalue(r.p_temperature_holm6, 3), f"{r.percent_change:.1f}".replace("-", "−"),
                         pvalue(r.p_contrast_holm10, 3)])
        y = table(ax, .525, ["Analysis", "Response", "Cups", "Overall temp.\nadjusted p",
                             "31 vs 15 °C\nchange (%)", "Contrast\nadjusted p"],
                  rows, [.235, .18, .07, .17, .17, .175], .038)
        note(ax, y-.018, "Matching tube IDs to CHN analyzer records identified elevated hydrogen in D3, G1, M2, P2 and T4\n"
             "(9.88–13.46% of dry mass). The sensitivity analysis omits these five cups. O1 (tube 714, 6.23% H)\n"
             "is included in both analyses. M1 lacked a valid CHN result. Hydrogen is not used to calculate\n"
             "protein or energy density.\n\n"
             "At 27 °C and one portion/day, O2 lacked composition measurements. Excluding M2 and P2 left\n"
             "only N2 (n = 1), so within-group variation could not be estimated for either response.\n\n"
             "Overall temperature tests use Holm adjustment across six tests. The primary temperature p-value\n"
             "for energy density exceeded 0.05 before rounding. Contrast p-values are Holm-adjusted across ten\n"
             "temperature pairs per response. Percent change is relative to the 15 °C mean, with equal weights\n"
             "for the four feeding levels.")
        pdf.savefig(fig)

        fig, ax = page(2)
        heading(ax, .985, "Table S3", "Survival and soft-tissue and shell masses")
        rows = []
        for r in read(3).itertuples():
            endpoint = r.stage == "endpoint"
            rows.append([f"{r.temperature_c:.0f}" if endpoint else "Baseline",
                         f"{r.portions_day:.0f}" if endpoint else "—",
                         f"{r.n_survived:.0f}/{r.n_initial:.0f}" if endpoint else "—",
                         f"{r.survival_pct:.1f}" if endpoint else "—", int(r.mass_cups),
                         f"{r.dry_tissue_mean_mg:.1f} ± {r.dry_tissue_sd_mg:.1f}",
                         f"{r.shell_mean_g:.3f} ± {r.shell_sd_g:.3f}"])
        y = table(ax, .915, ["Temp.\n(°C)", "Portions/\nday", "Survived/\ninitial", "Survival\n(%)",
                            "Cups for\nmass", "Dry soft tissue\n(mg)", "Combusted shell\n(g)"],
                  rows, [.12, .125, .135, .13, .12, .17, .20], .0225)
        note(ax, y-.014, "Survival was counted on 3 April. Masses are means ± SD across cup means, expressed per mussel.\n"
             "Baseline comprises four independent pre-ramp cups. Dashes indicate that survival was not assessed.")
        heading(ax, .307, "Table S4", "Associations with mass-specific oxygen consumption")
        correlations = read(4).set_index(["outcome", "analysis"])
        rows = []
        for key, label in [("tissue", "Tissue index"), ("protein", "Estimated protein"),
                           ("energy", "Energy density")]:
            pooled, within = correlations.loc[(key, "pooled")], correlations.loc[(key, "within_cell")]
            rows.append([label, int(pooled.n), f"{pooled.r:.3f}", pvalue(pooled.p_holm_2),
                         f"{within.r:.3f}", pvalue(within.p_holm_2)])
        y = table(ax, .235, ["Response", "Cups", "Pooled\nr", "Adjusted p\n(pooled)",
                             "Within-cell\npartial r", "Adjusted p\n(within cell)"],
                  rows, [.25, .085, .14, .17, .17, .185], .025)
        note(ax, y-.013, "Pooled values are Pearson correlations. Within-cell correlations remove the means of the 20\n"
             "temperature–feeding combinations. Holm adjustment covers the two slope tests per response.")
        pdf.savefig(fig)
