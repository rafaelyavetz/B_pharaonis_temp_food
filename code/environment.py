"""Annual SST counts, Newey–West trend, warm spells, and station comparisons."""
import numpy as np
import pandas as pd
from scipy.stats import t
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerTuple
from matplotlib.patches import Rectangle
from inputs import INPUTS, require, same

# Elapsed time from 7 March to the end of the first respirometry round on 6 April.
EXPERIMENT_DAYS = 30


def draw(annual, fitted, margin, output):
    year = annual.year.to_numpy()
    plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':10, 'pdf.fonttype':42,
                         'axes.spines.top':False, 'axes.spines.right':False, 'axes.linewidth':.8})
    fig, ax = plt.subplots(figsize=(7.45,4.65))
    fig.subplots_adjust(left=.102,right=.985,bottom=.14,top=.80)
    ink, orange, line, band, stem = '#233C50','#AD4C18','#40768C','#D6E5EC','#8095A0'
    ax.fill_between(year, fitted-margin, fitted+margin, edgecolor='none', facecolor=band, zorder=1)
    ax.plot(year,fitted,color=line,lw=1.6,zorder=2)
    ax.axhline(EXPERIMENT_DAYS,color='#59595D',lw=1.05,dashes=(4,3),zorder=2)
    ax.vlines(year,annual.longest_spell_days,annual.days_above,color=stem,lw=1,zorder=3)
    ax.scatter(year,annual.days_above,s=38,marker='o',facecolors='white',edgecolors=ink,lw=1.05,zorder=4)
    ax.scatter(year,annual.longest_spell_days,s=13,marker='D',facecolors=orange,edgecolors='white',lw=.32,zorder=5)
    ax.set(xlim=(1980.8,2026.2),ylim=(0,134),ylabel='Days above 27 °C',xlabel='Year',
           xticks=[1982,1990,2000,2010,2020,2025],yticks=range(0,121,20))
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#E0E6E7',lw=.55)
    ax.tick_params(length=3.4)
    circle = Line2D([],[],ls='',marker='o',ms=6,markerfacecolor='white',markeredgecolor=ink,markeredgewidth=1.05)
    diamond = Line2D([],[],ls='',marker='D',ms=4.3,markerfacecolor=orange,markeredgecolor='white',markeredgewidth=.35)
    trend_key = (Rectangle((0,0),1,1,facecolor=band,edgecolor='none'),Line2D([],[],color=line,lw=1.6))
    ref_key = Line2D([],[],color='#59595D',lw=1.05,dashes=(4,3))
    ax.legend([circle,diamond,trend_key,ref_key],['Annual total','Longest uninterrupted spell','Trend in annual total (95% CI)',f'{EXPERIMENT_DAYS} days to end of round 1'],
              handler_map={tuple:HandlerTuple(ndivide=1,pad=0)},loc='lower left',bbox_to_anchor=(0,1.025),
              frameon=False,ncol=2,columnspacing=2.5,handlelength=2.2,fontsize=9,
              borderaxespad=0,labelspacing=.65,handletextpad=.6)
    for ext in ['pdf','png']:
        fig.savefig(output/f'Figure_4_warm_spells.{ext}',dpi=600,facecolor='white')
    plt.close(fig)


def trend(years, y):
    X = np.column_stack([np.ones(len(years)), years-years.mean()])
    beta = np.linalg.lstsq(X,y,rcond=None)[0]
    fit = X @ beta
    scores = X * (y-fit)[:,None]
    meat = scores.T @ scores
    for lag in range(1,4):
        cross = scores[lag:].T @ scores[:-lag]
        meat += (1-lag/4)*(cross+cross.T)
    bread = np.linalg.inv(X.T @ X)
    n, k = X.shape
    cov = (n/(n-k)) * bread @ meat @ bread
    critical = t.ppf(.975,n-k)
    margin = critical*np.sqrt(np.einsum("ij,jk,ik->i",X,cov,X))
    slope = 10*beta[1]
    half = 10*critical*np.sqrt(cov[1,1])
    stats = dict(slope_per_decade=slope,lower95=slope-half,upper95=slope+half,
                 r_squared=1-np.sum((y-fit)**2)/np.sum((y-y.mean())**2))
    return stats, fit, margin


def hot_spells(sst, threshold):
    edges = np.diff(np.r_[0,(sst.to_numpy()>threshold).astype(int),0])
    starts, stops = np.flatnonzero(edges==1),np.flatnonzero(edges==-1)
    return pd.DataFrame({"start":sst.index[starts],"end":sst.index[stops-1],"length":stops-starts})


def environment(data_dir, output):
    book = data_dir/INPUTS[3]
    daily = pd.read_excel(book, sheet_name="NOAA_daily").set_index("date_utc")
    daily.index = pd.to_datetime(daily.index)
    require(daily.index.equals(pd.date_range("1982-01-01","2025-12-31")) and
            np.isfinite(daily.sst_c).all(), "Incomplete NOAA daily calendar")
    events, rows = [], []
    for threshold in (23,27):
        all_events = hot_spells(daily.sst_c,threshold)
        events.append(all_events.assign(threshold_c=threshold))
        for year, g in daily.groupby(daily.index.year):
            spells = hot_spells(g.sst_c,threshold)
            longest = int(spells.length.max()) if len(spells) else 0
            rows.append(dict(threshold_c=threshold,year=year,valid_days=len(g),days_above=int(spells.length.sum()),
                             longest_spell_days=longest,spells_ge30days=int(spells.length.ge(EXPERIMENT_DAYS).sum())))
    spells_annual = pd.DataFrame(rows)
    spells_annual.to_csv(output/"SST_thresholds_annual.csv",index=False)
    pd.concat(events,ignore_index=True).to_csv(output/"SST_spell_dates.csv",index=False)
    all_trends, periods = [], []
    for threshold,g in spells_annual.groupby("threshold_c"):
        for metric in ("days_above","longest_spell_days"):
            stats, _, _ = trend(g.year.to_numpy(),g[metric].to_numpy())
            all_trends.append(dict(threshold_c=threshold,metric=metric,**stats))
        for start,end in [(1982,1991),(2016,2025),(1982,2025)]:
            years = g[g.year.between(start,end)]
            periods.append(dict(threshold_c=threshold,start_year=start,end_year=end,n_years=len(years),
                                mean_days_above=years.days_above.mean(),mean_longest_days=years.longest_spell_days.mean(),
                                min_longest_days=years.longest_spell_days.min(),max_longest_days=years.longest_spell_days.max(),
                                years_with_spell_ge30=int(years.spells_ge30days.gt(0).sum())))
    pd.DataFrame(all_trends).to_csv(output/"SST_threshold_trends.csv",index=False)
    pd.DataFrame(periods).to_csv(output/"SST_threshold_periods.csv",index=False)
    annual = spells_annual.loc[spells_annual.threshold_c.eq(27)].copy()
    archive = pd.read_excel(book,sheet_name="NOAA_annual").sort_values("year")
    same(annual[["year","days_above","valid_days"]],archive[["year","days_above_27c","valid_days"]],
         "Annual >27 C counts differ from daily readings")
    primary_trend, fit, margin = trend(annual.year.to_numpy(),annual.days_above.to_numpy())
    annual.assign(fitted=fit,lower95=fit-margin,upper95=fit+margin).to_csv(output/"SST_annual.csv",index=False)
    pd.DataFrame([dict(days=len(daily),years=len(annual),**primary_trend)]).to_csv(output/"SST_trend.csv",index=False)
    dec = []
    for start,end in [(1982,1991),(2016,2025)]:
        g=annual[annual.year.between(start,end)]
        dec.append(dict(first_year=start,last_year=end,mean_days_above_27=g.days_above.mean(),
                        mean_longest=g.longest_spell_days.mean(),years_with_spell_ge30=int(g.spells_ge30days.gt(0).sum())))
    pd.DataFrame(dec).to_csv(output/"SST_decades.csv",index=False)
    h = pd.read_excel(book,sheet_name="hadera_annual")
    pooled = pd.read_excel(book,sheet_name="hadera_pooled").set_index("run")
    shik = pd.read_excel(book,sheet_name="shikmona_annual")
    shik = shik.loc[shik.year <= daily.index.max().year].copy()
    require(h.year.max() <= daily.index.max().year, "Hadera years exceed the NOAA study period")
    count_cols=["days","local_hot","noaa_hot","local_only","noaa_only","delta_noaa_minus_local"]
    for name, station in [("Hadera",h),("Shikmona",shik)]:
        same(station.noaa_hot-station.local_hot,station.delta_noaa_minus_local,name+" threshold counts")
        same(station.local_hot-station.local_only,station.noaa_hot-station.noaa_only,name+" paired counts")
        same(100*(1-(station.local_only+station.noaa_only)/station.days),station.agreement_pct,name+" agreement",1e-7)
    # Hourly station readings are outside this four-file dataset. Aggregate the archived paired-day counts.
    for run, g in h.groupby("run"):
        same(g[count_cols].sum(),pooled.loc[run,count_cols],"Hadera pooled counts")
        observed = g[g.days > 0]
        for field in ("mean_local_minus_noaa","mae_C","agreement_pct"):
            same(np.average(observed[field],weights=observed.days),pooled.loc[run,field],"Hadera pooled "+field,1e-7)
    pooled.reset_index().to_csv(output/"Hadera_station_paired_summary.csv",index=False)
    h.to_csv(output/"Hadera_station_annual.csv",index=False)
    shik.to_csv(output/"Shikmona_station_annual.csv",index=False)
    draw(annual,fit,margin,output)
