# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 解得科技
"""Draw the performance figures from numbers.json: standalone comparison per example (article figures 2/4/6/8)
and factorization inside JOREK (figure 9). Usage: perf_charts.py numbers.json OUTPUT_DIR"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from decimal import Decimal, ROUND_HALF_UP
R=lambda v: str(Decimal(str(v)).quantize(Decimal('0.01'),ROUND_HALF_UP))
import json, sys
N=json.load(open(sys.argv[1])); out=sys.argv[2].rstrip('/')+'/'
import os; os.makedirs(out, exist_ok=True)
plt.rcParams['font.family']='DejaVu Sans'
C={'MUMPS':'#0B9D79','PARDISO':'#7FCDB4','cuDSS':'#8EC3DD','PanguLU':'#087EAE'}
LAB={'MUMPS':'MUMPS','PARDISO':'PARDISO','cuDSS':'cuDSS','PanguLU':'PanguLU'}
# first (analysis+factor+solve), refactor+solve
TITLES={'pellet':'Pellet injection','aug_spi':'Shattered pellet injection','rmp':'Resonant magnetic perturbation','tear':'Tearing mode'}
# first (analysis + factorization + solve) and refactorization + solve from the BEST lines
D={c:(t,{s:(N['standalone'][c][s]['first'],N['standalone'][c][s]['refac_solve']) for s in ('MUMPS','PARDISO','cuDSS','PanguLU')}) for c,t in TITLES.items()}
order=['MUMPS','PARDISO','cuDSS','PanguLU']
for k,(title,d) in D.items():
    fig,ax=plt.subplots(figsize=(11,8.2),dpi=300)
    x=np.arange(2); w=0.19
    ymax=max(v[0] for v in d.values())
    for i,s in enumerate(order):
        vals=d[s]; xs=x+(i-1.5)*w*1.08
        ax.bar(xs,vals,w,color=C[s],label=LAB[s],zorder=3)
        for xx,v in zip(xs,vals):
            ax.text(xx,v+ymax*0.012,R(v),ha='center',va='bottom',fontsize=17,color=C[s] if s in('MUMPS','PanguLU') else '#444444')
    ax.set_xticks(x); ax.set_xticklabels(['Analysis + factorization\n+ solve','Refactorization + solve'],fontsize=20)
    ax.set_ylabel('Time (s)',fontsize=20); ax.tick_params(axis='y',labelsize=18)
    ax.set_ylim(0,ymax*1.12); ax.grid(axis='y',color='#e5e5e5',zorder=0)
    for sp in ('top','right'): ax.spines[sp].set_visible(False)
    ax.set_title(title,fontsize=30,fontweight='bold',pad=48)
    ax.legend(loc='lower center',bbox_to_anchor=(0.5,1.01),fontsize=18,frameon=False,ncol=4,columnspacing=2.2,handlelength=1.4,handletextpad=0.6)
    s1=d['MUMPS'][0]/d['PanguLU'][0]; s2=d['MUMPS'][1]/d['PanguLU'][1]
    ax.text(1.0,-0.17,f'PanguLU vs MUMPS: {s1:.2f}x / {s2:.2f}x',transform=ax.transAxes,ha='right',fontsize=16,color='#555555')
    fig.tight_layout(); fig.savefig(out+f'perf_{k}.png',facecolor='white'); plt.close(fig)
# in-JOREK factorization
def jf(c,step,s): return N['in_jorek'][c][s][step-1]['factor']
SEL=[('Pellet\nstep 1','pellet',1),('SPI\nstep 1','aug_spi',1),('RMP\nstep 1','rmp',1),('Tearing\nstep 1','tear',1),
     ('Pellet\nstep 4\n(refactor)','pellet',4),('RMP\nstep 2\n(refactor)','rmp',2),('RMP\nstep 3\n(refactor)','rmp',3)]
G=[(lab,jf(c,k,'MUMPS'),jf(c,k,'PanguLU')) for lab,c,k in SEL]
fig,ax=plt.subplots(figsize=(13,8),dpi=300); x=np.arange(len(G)); w=0.36
m=[g[1] for g in G]; p=[g[2] for g in G]
ax.bar(x-w/2-0.01,m,w,color=C['MUMPS'],label='JOREK + MUMPS',zorder=3)
ax.bar(x+w/2+0.01,p,w,color=C['PanguLU'],label='JOREK + PanguLU',zorder=3)
for xx,v in zip(x-w/2,m): ax.text(xx,v+0.2,f'{v:.2f}',ha='center',va='bottom',fontsize=16,color=C['MUMPS'])
for xx,v in zip(x+w/2,p): ax.text(xx,v+0.2,f'{v:.2f}',ha='center',va='bottom',fontsize=16,color=C['PanguLU'])
ax.set_xticks(x); ax.set_xticklabels([g[0] for g in G],fontsize=16)
ax.set_ylabel('Factorization time in JOREK (s)',fontsize=20); ax.tick_params(axis='y',labelsize=18)
ax.set_ylim(0,max(g[1] for g in G)*1.166); ax.grid(axis='y',color='#e5e5e5',zorder=0)
for sp in ('top','right'): ax.spines[sp].set_visible(False)
ax.set_title('Preconditioner factorization inside JOREK',fontsize=28,fontweight='bold',pad=58)
ax.legend(loc='lower center',bbox_to_anchor=(0.5,1.01),fontsize=18,frameon=False,ncol=2,columnspacing=2.2,handlelength=1.4,handletextpad=0.6)
fig.tight_layout(); fig.savefig(out+'perf_in_jorek.png',facecolor='white'); plt.close(fig)
print('ok')
