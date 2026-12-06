import os
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd())  # data root (see README)
import pandas as pd, numpy as np, openpyxl
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
R=ROOT+'/'
wb=openpyxl.load_workbook(R+'Supplementary_Data_3_6_linear_update.xlsx',read_only=True)
rows=list(wb['3A_sample_profiles'].iter_rows(values_only=True)); d=pd.DataFrame(rows[1:],columns=rows[0])
fix={'SRX17749117':'ESC','SRX17749118':'ESC','SRX19352633':'ESC','SRX2440030':'EpiLC','SRX2440031':'EpiLC'}
d['state_orig']=d.state; d['state']=d.sample_id.map(fix).fillna(d.state)
d=d[~d.sample_id.isin(['ERX4714579','ERX4714580','ERX4714581','ERX4714582','ERX4714583'])]
d.drop(columns=['bw_path']).to_csv('fig3A_sample_profiles_corrected.csv',index=False)
n=d.groupby('state').sample_id.nunique().to_dict(); print(n)
st=pd.read_csv(R+'intermediate/accessions/fig3A_sample_level_corrected.csv')
# stats (recomputed earlier): adj KW and window means
kwp={'C2':0.0375,'C3':0.1658,'C4':0.0409}
cols={'ESC':'#4d4d4d','EpiLC':'#d55e00','EpiSC':'#0e8a9e'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':15})
fig,axs=plt.subplots(1,3,figsize=(16,6),sharey=False)
for ax,c in zip(axs,['C2','C3','C4']):
    for s in ['ESC','EpiLC','EpiSC']:
        x=d[(d.cluster==c)&(d.state==s)].pivot_table(index='sample_id',columns='position_bp',values='sample_mean_signal_linear')
        pos=x.columns.values; m=x.mean(); se=x.std()/np.sqrt(len(x)); t=stats.t.ppf(.975,len(x)-1)
        ax.fill_between(pos,m-t*se,m+t*se,color=cols[s],alpha=.18,lw=0); ax.plot(pos,m,color=cols[s],lw=3.5,label=s)
    ax.axvspan(-250,250,color='#f7e9a6',alpha=.45,lw=0); ax.axvline(0,color='k',ls='--',lw=1.2,alpha=.7)
    mm=st[st.cluster==c].groupby('state').micropeak_mean_signal_linear.mean()
    hi=mm.idxmax() if c!='C3' else 'EpiSC'; pct=100*(mm[hi]/mm['ESC']-1)
    ymax=ax.get_ylim()[1]; ax.set_ylim(-0.02*ymax,ymax*1.12)
    ax.text(0.04,0.95,'adj. KW p(BH)=%.3f%s'%(kwp[c],' (n.s.)' if kwp[c]>0.05 else ''),transform=ax.transAxes,va='top',fontsize=14.5)
    xb=-520; ax.plot([xb,xb],[mm['ESC'],mm[hi]],color='#444',lw=3); 
    ax.plot([xb-60,xb+60],[mm['ESC']]*2,color=cols['ESC'],lw=4); ax.plot([xb-60,xb+60],[mm[hi]]*2,color=cols[hi],lw=4)
    ax.text(xb-90,(mm['ESC']+mm[hi])/2,'%+.0f%%'%pct,ha='right',va='center',fontsize=15)
    ax.set_title(c,fontweight='bold',fontsize=16,pad=8,bbox=dict(fc='white',ec='k',lw=1.8,boxstyle='square,pad=0.35')); ax.set_xlabel('')
    ax.set_xticks([-2000,-1000,0,1000,2000]); ax.tick_params(labelsize=13); [sp.set_visible(False) for k,sp in ax.spines.items() if k in('top','right')]
axs[0].set_ylabel('Mean signal (size-factor normalised)',fontweight='bold',fontsize=15)
fig.supxlabel('Position from peak center (bp)',fontweight='bold',fontsize=16,y=0.0)
h,l=axs[0].get_legend_handles_labels(); l=['%s (n = %d)'%(k,n[k]) for k in l]
fig.legend(h,l,title='Cell type',loc='center right',frameon=False,fontsize=14,title_fontsize=16,bbox_to_anchor=(1.0,0.52))
fig.suptitle('Chromatin accessibility ATAC-seq (ESC/EpiLC/EpiSC), ±2 kb around epiblast marker peaks',x=0.07,ha='left',fontsize=15.5,y=0.985)
plt.tight_layout(rect=[0.0,0.05,0.88,0.94],w_pad=2.5); fig.savefig('Fig3A_corrected.png',dpi=200); fig.savefig('Fig3A_corrected.svg')
