#!/usr/bin/env python3
"""Summarize field phenotypes for the fixed DeepG×E W1 ranking groups."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from run_maize_dtt_sensitivity import (
    ENVS, SCENARIOS, TRAITS, assign_groups, export_figure, load_data, normalize,
    rank, rounded_count, set_plot_style, sha256,
)


UNITS = {"DTT": "days", "PH": "cm", "EW": "g"}
FEATURES = {"DTT": "Days to tasseling", "PH": "Plant height", "EW": "Ear weight"}
FIGURE = "Cyber_Seeding_Figure_S5_W1_Observed_Traits"


def fixed_assignments(predicted, reference):
    means = predicted.groupby("hybrid", sort=True)[TRAITS].mean().reset_index()
    normalized, _ = normalize(means, "prediction_mean", "ALL_5_ENV")
    ranked = rank(normalized, SCENARIOS["W1"])
    tail_size = rounded_count(len(ranked), 10)
    groups = ranked[["hybrid", "rank"]].assign(group=assign_groups(ranked, tail_size))
    if reference is not None:
        expected = pd.read_csv(reference, sep="\t", usecols=["hybrid", "W1_rank", "W1_group_10pct"],
                               dtype={"hybrid": str}).rename(columns={"W1_rank": "rank_ref",
                                                                     "W1_group_10pct": "group_ref"})
        checked = groups.merge(expected, on="hybrid", how="outer", validate="one_to_one", indicator=True)
        matches = checked._merge.eq("both") & checked["rank"].eq(checked["rank_ref"]) & checked.group.eq(checked.group_ref)
        if not matches.all():
            raise ValueError("Recomputed W1 assignments disagree with the reference ranking.")
    return groups


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--ranking-reference',type=Path)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    out=args.output
    out.mkdir(exist_ok=True,parents=True)
    pred,obs,_=load_data(args.input,'DeepGxE','Observed',6210)
    ranks=fixed_assignments(pred,args.ranking_reference).drop(columns='group')
    base=obs.merge(ranks,on='hybrid',validate='many_to_one').dropna(subset=TRAITS)
    assert not base.duplicated(['env','hybrid']).any()
    fractions=list(range(10,21,2))
    pieces=[]
    for pct in fractions:
        k=rounded_count(len(ranks),pct)
        for tail in ['Top','Bottom']:
            mask=base['rank']<=k if tail=='Top' else base['rank']>len(ranks)-k
            pieces.append(base.loc[mask,['env','hybrid','rank',*TRAITS]].assign(selection_pct=pct,tail=tail,k=k))
    data=pd.concat(pieces,ignore_index=True)
    def save(frame,name):
        frame.to_csv(out/(name+'.tsv'),sep='\t',index=False,float_format='%.12g')
    save(data,'W1_observed_plot_data')
    rows=[]
    colors=['#006C77','#A7481B']
    fills=['#90D4CE','#FFBC92']
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    fig,axs=plt.subplots(5,3,figsize=(9,8.65),sharex=True,sharey='col')
    fig.subplots_adjust(left=.102,right=.99,top=.904,bottom=.078,hspace=.13,wspace=.19)
    fig.legend(handles=[Patch(facecolor=f,edgecolor=c,label=t) for t,c,f in zip(['Top','Bottom'],colors,fills)],loc='upper center',ncol=2,frameon=False,fontsize=11)
    for i,env in enumerate(ENVS):
        for j,trait in enumerate(TRAITS):
            ax=axs[i,j]
            if not i: ax.set_title(FEATURES[trait]+' ('+UNITS[trait]+')',fontsize=11,weight='bold',pad=8)
            if not j: ax.text(-.23,.5,env,transform=ax.transAxes,ha='center',va='center',weight='bold',fontsize=11)
            for g,tail in enumerate(['Top','Bottom']):
                series=[]
                for pct in fractions:
                    part=data.query('env == @env and tail == @tail and selection_pct == @pct')
                    v=part[trait].to_numpy()
                    q1,med,q3=np.quantile(v,[.25,.5,.75])
                    rows.append([env,trait,pct,tail,part.k.iloc[0],len(v),q1,med,q3])
                    series.append(v)
                c=colors[g]
                ax.boxplot(series,positions=np.arange(6)+(g-.5)*.39,widths=.33,manage_ticks=False,patch_artist=True,
                    boxprops=dict(facecolor=fills[g],edgecolor=c,linewidth=.9),medianprops=dict(color='#142637',linewidth=1.1),
                    capprops=dict(color=c,linewidth=.8),whiskerprops=dict(color=c,linewidth=.8),
                    flierprops=dict(marker='o',markeredgewidth=0,markerfacecolor=c,markersize=1.7,alpha=.55))
            ax.set_xticks(range(6),fractions)
            ax.set_xlim(-.6,5.6)
            ax.set_axisbelow(True)
            ax.grid(axis='y',color='#DEE5EB',linewidth=.55)
            ax.tick_params(length=2,color='#67737F')
            for s in ax.spines.values(): s.set_color('#8597A6')
    fig.supxlabel('Selection fraction in each tail (%)',fontsize=11,y=.017)
    export_figure(fig,out,FIGURE,600)
    summary=pd.DataFrame(rows,columns=['env','trait','selection_pct','tail','assigned','n','q1','median','q3'])
    save(summary,'W1_observed_description')
    diff=summary.pivot(index=['env','trait','selection_pct'],columns='tail',values='median').reset_index()
    diff['Top_minus_Bottom']=diff.Top-diff.Bottom
    save(diff,'W1_observed_median_differences')
    print(diff.groupby('trait').Top_minus_Bottom.agg(['min','max']))
    print(diff.query('selection_pct==10'))

if __name__=='__main__':
    main()
