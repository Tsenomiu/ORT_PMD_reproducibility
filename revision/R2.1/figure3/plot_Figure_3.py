"""Regenerate Figure 3 from archived per-bin values and count-based NRD.
Run with Python, matplotlib and numpy. No access to raw genotypes is required.
The two paired uncertainty intervals are verified inputs, not SEs of individual rates.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
RSQUARE = json.loads((HERE / "rsquare_all16.json").read_text())


# Colour-blind-aware colours plus distinct line styles and markers.
STRATEGIES = [
    ("Uncorrected", "raw", "#4D4D4D", ":", "x"),
    ("Trim-5", "trim5", "#E69F00", "-", "o"),
    ("Trim-10", "trim10", "#D55E00", "--", "s"),
    ("Rescale-5", "rescale5", "#0072B2", "-", "o"),
    ("Rescale-10", "rescale10", "#56B4E9", "--", "s"),
    ("Rescale-12", "rescaled", "#CC79A7", ":", "^"),
    ("bamRefine-5", "bamrefine5", "#009E73", "-", "D"),
    ("bamRefine-10", "bamrefine10", "#332288", "--", "P"),
]


def curve(sample: str, treatment: str) -> tuple[list[float], list[float]]:
    rows = [row for row in RSQUARE[f"{sample}_{treatment}"] if row["bin"] >= 1]
    return [row["meanMAF"] for row in rows], [row["c5"] for row in rows]



import matplotlib.ticker as tick


def read(name):
    with (HERE / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f,delimiter="\t"))

rates = read('NRD_counts.tsv')
ci = read('NRD_paired.tsv')
people = ['ORT15','ORT16']
cols = {k:color for _,k,color,_,_ in STRATEGIES}
cols.update(trim3p5='#E69F00',trim3p10='#D55E00')
def rate(v):
    v0=100*int(v['discordant'])/int(v['denominator'])
    assert f'{v0:.2f}'==v['NRD_percent']
    return v0

def style(ax,letter):
    ax.set_axisbelow(True)
    ax.grid(axis='y', color='#D2D9DF', linestyle=':', lw=.55)
    ax.tick_params(labelsize=7.8, width=.7, length=3)
    for s in ('top','right'): ax.spines[s].set_visible(False)
    for s in ('bottom','left'): ax.spines[s].set_linewidth(.7)
    ax.text(-.155,1.095,letter,weight='bold',fontsize=11,va='center',transform=ax.transAxes)

def draw(out):
    out.mkdir(exist_ok=True,parents=True)
    fig=plt.figure(figsize=(7.2,7.9))
    for i,s in enumerate(people):
        left = (.091,.572)[i]
        ax=fig.add_axes([left,.697,.403,.239])
        for name,k,col,ls,m in STRATEGIES:
            x,y=curve(s,k)
            assert len(x)==len(y)==8
            ax.plot(x,y,linestyle=ls,marker=m,ms=3.8,lw=1.3,color=col,label=name)
        style(ax,'ab'[i])
        ax.set_xscale('log'); ax.set_xlim(.002,.60); ax.set_ylim(0,1)
        ax.set_xticks([.003,.01,.03,.1,.3],['0.3','1','3','10','30'])
        ax.xaxis.set_minor_locator(tick.NullLocator())
        ax.set_xlabel('Minor allele frequency (%)',labelpad=3)
        if not i: ax.set_ylabel('Dosage $r^2$')
        ax.set_title(s+(': non-UDG 0.27× vs full-UDG 0.90×',': non-UDG 0.35× vs full-UDG 1.46×')[i],fontsize=8.4,pad=9)
        if not i:
            fig.legend(*ax.get_legend_handles_labels(),loc='center',bbox_to_anchor=(.525,.596),ncol=4,fontsize=7.75,frameon=False,columnspacing=1.7,handletextpad=.6,handlelength=2.8)
        ax=fig.add_axes([left,.315,.403,.215])
        vals=[v for v in rates if v['individual']==s]
        assert len(vals)==10 and {v['key'] for v in vals if v['shared_check']=='yes'}==set(cols)
        for j,v in enumerate(vals):
            h=rate(v); key=v['key']
            ax.bar(j,h,.71,color=cols[key],edgecolor='#263746',lw=.45,hatch='////' if key.startswith('trim3p') else None)
            ax.text(j,h+.37,f'{h:.2f}',fontsize=7.15,rotation=90,ha='center',va='bottom')
        ax.set_xlim(-.6,9.6); ax.set_ylim(0,27.5); ax.set_yticks([0,5,10,15,20,25])
        ax.set_xticks(range(10),[v['treatment'] for v in vals],rotation=49,rotation_mode='anchor',ha='right')
        style(ax,'cd'[i]); ax.tick_params(axis='x',labelsize=7.3)
        ax.set_title(s,fontsize=9,weight='bold',pad=6)
        if not i: ax.set_ylabel('NRD (%)')
    fig.text(.028,.181,'e',fontsize=11,weight='bold',va='center')
    fig.text(.091,.181,"Difference in NRD: 3′-only-10 minus Trim-5",weight='bold',fontsize=8.9,va='center')
    fig.text(.946,.181,"Difference (95% CI)",fontsize=8.25,weight='bold',ha='right',va='center')
    ax=fig.add_axes([.199,.066,.467,.09])
    ax.axvline(0,color='#4B5967',ls='--',lw=.9)
    for i,s in enumerate(people):
        rr={v['key']:rate(v) for v in rates if v['individual']==s}
        row=next(r for r in ci if r['individual']==s)
        d=rr['trim3p10']-rr['trim5']
        lo,hi=float(row['lower_pp']),float(row['upper_pp'])
        assert round(d,4)==float(row['observed_pp']) and lo<d<hi
        ax.errorbar(d,1-i,xerr=[[d-lo],[hi-d]],fmt='o',lw=1.4,ms=4.5,capsize=3,color=('#2B6CB0','#C43D3D')[i])
        ax.text(1.6,1-i,f'{d:.2f} ({lo:.2f} to {hi:.2f})'.replace('-','−'),transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=8.1)
    ax.set_xlim(-.85,.05); ax.set_ylim(-.55,1.55)
    ax.set_xticks([-.8,-.6,-.4,-.2,0]); ax.set_yticks([1,0],people)
    ax.tick_params(axis='both',labelsize=8); ax.tick_params(axis='y',length=0,pad=7)
    for s in ('top','left','right'): ax.spines[s].set_visible(False)
    ax.set_xlabel('Percentage points',fontsize=8,labelpad=3)
    fig.savefig(out/'Figure_3.pdf',metadata={'CreationDate':None,'ModDate':None})
    fig.savefig(out/'Figure_3.png',dpi=600)
    plt.close(fig)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    draw(p.parse_args().out)
