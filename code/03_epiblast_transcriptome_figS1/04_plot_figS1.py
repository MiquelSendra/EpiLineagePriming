import os
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd())  # data root (see README)
import pandas as pd, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
A=ROOT+'/intermediate/analysis/s1/'
T=pd.read_csv(A+'S1_group_tests.csv'); D=pd.read_csv(A+'S1_detection_limit.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
sig2t={'Blood_progenitors':'Blood progenitors','Haematoendothelial_progenitors':'Haematoendothelial progenitors','Forebrain_Midbrain_Hindbrain':'Forebrain/Midbrain/Hindbrain','Caudal_Mesoderm':'Caudal Mesoderm','Caudal_neurectoderm':'Caudal neurectoderm','ExE_mesoderm':'ExE mesoderm','Intermediate_mesoderm':'Intermediate mesoderm','Neural_crest':'Neural crest','Paraxial_mesoderm':'Paraxial mesoderm','Pharyngeal_mesoderm':'Pharyngeal mesoderm','Rostral_neurectoderm':'Rostral neurectoderm','Somitic_mesoderm':'Somitic mesoderm','Spinal_cord':'Spinal cord','Surface_ectoderm':'Surface ectoderm'}
tname=lambda s: sig2t.get(s,s)
def own_z(s):
    d=T[(T.group=='E8+|'+tname(s))&(T.signature==s)]; return d.z.iloc[0]
sigs=T.signature.unique(); valid=[s for s in sigs if own_z(s)>=5]
order=[('Cardiovascular / blood / extra-embryonic mesoderm',['Endothelium','Haematoendothelial_progenitors','Cardiomyocytes','Allantois','Blood_progenitors','Erythroid','ExE_mesoderm','Mesenchyme']),
       ('Other mesoderm',['Pharyngeal_mesoderm','Paraxial_mesoderm','Somitic_mesoderm','Intermediate_mesoderm','Caudal_Mesoderm','NMP','Notochord']),
       ('Endoderm',['Gut']),('Ectoderm',['Forebrain_Midbrain_Hindbrain','Spinal_cord','Surface_ectoderm','Neural_crest'])]
rows=[]; 
for g,l in order:
    for s in l:
        if s in valid: rows.append((g,s))
print('signatures shown',len(rows),'excluded',[s for s in sigs if s not in valid])
cols=[('E6.5|Epiblast','E6.5'),('E6.75|Epiblast','E6.75'),('E7.0|Epiblast','E7.0'),('E7.25|Epiblast','E7.25'),None,('E7.25|Nascent mesoderm','Nascent\nmesoderm'),('E7.25|Mixed mesoderm','Mixed\nmesoderm'),('E7.25|Haematoendothelial progenitors','Haemato-\nendothelial\nprogenitors'),None,('own','Same cell type\nat E8.0–8.5')]
def getz(g,s):
    if g=='own': return own_z(s),T[(T.group=='E8+|'+tname(s))&(T.signature==s)].padj.iloc[0]
    d=T[(T.group==g)&(T.signature==s)]; return d.z.iloc[0],d.padj.iloc[0]
nr=len(rows); nc=len(cols)
fig=plt.figure(figsize=(12,11.6)); gs=fig.add_gridspec(3,3,height_ratios=[nr*0.42,0.5,2.6],width_ratios=[1.55,0.02,0.55],hspace=0.25,wspace=0.05)
ax=fig.add_subplot(gs[0,0]); norm=TwoSlopeNorm(vmin=-6,vcenter=0,vmax=20); cmap=plt.get_cmap('RdBu_r')
im=None
for i,(g,s) in enumerate(rows):
    for j,c in enumerate(cols):
        if c is None: continue
        z,p=getz(c[0],s); im=ax.add_patch(plt.Rectangle((j,i),0.94,0.94,color=cmap(norm(np.clip(z,-6,20)))))
        if p<0.05 and z>0: ax.text(j+0.47,i+0.5,'*',ha='center',va='center',fontsize=12,color='k')
ax.set_xlim(0,nc); ax.set_ylim(nr,0); ax.set_yticks([i+0.47 for i in range(nr)]); ax.set_yticklabels([tname(s).replace('_',' ') for g,s in rows],fontsize=9)
ax.set_xticks([j+0.47 for j,c in enumerate(cols) if c]); ax.set_xticklabels([c[1] for c in cols if c],fontsize=8.5)
ax.xaxis.tick_top(); ax.tick_params(length=0)
for sp in ax.spines.values(): sp.set_visible(False)
# group separators + labels
r0=0
for g,l in order:
    n=len([s for s in l if s in valid])
    if n==0: continue
    if r0>0: ax.axhline(r0-0.03,color='k',lw=0.6)
    ax.text(-0.02,r0+n/2,'',ha='right'); r0+=n
ax.text(1.9,-2.5,'E6.5–E7.25 epiblast',ha='center',fontsize=10.5,fontweight='bold'); ax.text(6.45,-2.5,'Positive controls, E7.25',ha='center',fontsize=10.5,fontweight='bold')
ax.set_title('Lineage signatures of E8.0–E8.5 cell types: null-calibrated enrichment',loc='left',fontsize=12,fontweight='bold',pad=66)
ax.text(-0.18,1.13,'A',transform=ax.transAxes,fontsize=20,fontweight='bold')
cax=fig.add_subplot(gs[1,0]); cax.set_position([0.2,cax.get_position().y0+0.012,0.28,0.012]); cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax,orientation='horizontal'); cb.set_label('enrichment vs. expression-matched random gene sets (z; clipped at 20; * adj. p < 0.05)',fontsize=9); cb.set_ticks([-5,0,5,10,15,20])
# B detection limit
axB=fig.add_subplot(gs[0,2]); y=np.arange(nr)+0.47
for k,(st,col,mk) in enumerate([('E6.5','#4e79a7','o'),('E7.25','#e15759','s')]):
    v=[max(D[(D.stage==st)&(D.signature==s)].f95_E8.iloc[0]*100,0.1) for g,s in rows]
    axB.scatter(v,y,s=34,color=col,marker=mk,label=f'{st} epiblast',zorder=3)
axB.set_xscale('log'); axB.set_xlim(0.2,30); axB.set_ylim(nr,0); axB.set_yticks(y); axB.set_yticklabels([]); axB.grid(axis='x',color='#ddd',lw=0.6); axB.set_axisbelow(True)
axB.set_xticks([0.3,1,3,10,30]); axB.set_xticklabels(['0.3','1','3','10','30']); axB.set_xlabel('% of epiblast cells needed for detection',fontsize=9)
axB.xaxis.set_label_position('top'); axB.xaxis.tick_top(); axB.legend(frameon=False,fontsize=8.5,loc='upper center',bbox_to_anchor=(0.5,-0.01),ncol=2)
axB.set_title('Detection limit',loc='left',fontsize=12,fontweight='bold',pad=66); axB.text(-0.10,1.13,'B',transform=axB.transAxes,fontsize=20,fontweight='bold')
# C time courses
st_order=['E6.5','E6.75','E7.0','E7.25']; states=[('Epiblast','#2b2b2b'),('Primitive Streak','#c9a063'),('Nascent mesoderm','#a05fa0'),('Mixed mesoderm','#2a9d8f'),('Haematoendothelial progenitors','#e07b39')]
gC=gs[2,:].subgridspec(1,4,wspace=0.12)
_axC=[]
for k,s in enumerate(['Endothelium','Haematoendothelial_progenitors','Cardiomyocytes','Allantois']):
    a=fig.add_subplot(gC[0,k])
    for stn,colr in states:
        xs=[];zs=[]
        for q,sn in enumerate(st_order):
            d=T[(T.group==f'{sn}|{stn}')&(T.signature==s)]
            if len(d) and d.n.iloc[0]>=20: xs.append(q); zs.append(d.z.iloc[0])
        if xs: a.plot(xs,zs,'-o',color=colr,lw=2 if stn=='Epiblast' else 1.4,ms=5,label=stn if k==0 else None,zorder=3 if stn=='Epiblast' else 2)
    a.axhline(1.64,color='k',ls=':',lw=1); a.axhline(0,color='#999',lw=0.6)
    a.set_xticks(range(4)); a.set_xticklabels(st_order,fontsize=9); a.set_xlim(-0.2,3.2); a.set_title(tname(s).replace('_',' '),fontsize=10.5)
    if k==0: a.set_ylabel('enrichment (z)')
    if k==0: a.text(-0.42,1.32,'C',transform=a.transAxes,fontsize=20,fontweight='bold')
    _axC.append(a)
_lo=min(min(l.get_ydata()) for a in _axC for l in a.get_lines() if len(l.get_ydata())>1)
_hi=max(max(l.get_ydata()) for a in _axC for l in a.get_lines() if len(l.get_ydata())>1)
_pad=0.06*(_hi-_lo)
for _i,_a in enumerate(_axC):
    _a.set_ylim(_lo-_pad,_hi+_pad)
    if _i>0: _a.set_yticklabels([])
print('panel C shared y-limits:', round(_lo-_pad,2), round(_hi+_pad,2))
h,l=fig.axes[-4].get_legend_handles_labels(); fig.legend(h,[x.replace('Haematoendothelial progenitors','Haemato-endothelial progenitors') for x in l],loc='lower center',ncol=5,frameon=False,fontsize=9,bbox_to_anchor=(0.5,0.0))
plt.rcParams['svg.fonttype']='none'; plt.rcParams['pdf.fonttype']=42
fig.savefig('FigureS1_v3.png',dpi=300,bbox_inches='tight'); fig.savefig('FigureS1_v3.svg',bbox_inches='tight'); fig.savefig('FigureS1_v3.pdf',bbox_inches='tight')
