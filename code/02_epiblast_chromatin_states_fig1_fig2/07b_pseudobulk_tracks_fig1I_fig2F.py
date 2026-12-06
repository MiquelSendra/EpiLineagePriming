# Fig. 1I and Fig. 2F: E6.5 cluster pseudobulk coverage tracks (and the gastrulation-atlas pseudobulks of Fig. 2F) with harmonised, size-factor-normalised axes. Run 07a first (gene models).
#
# PROVENANCE: extracted from the interactive analysis notebook (Nov-Dec 2026): the notebook
# steps that produced the published panel and its inputs, concatenated in run order
# (preview calls removed, absolute paths made relative to EPIPRIME_ROOT).
# Kept close to the original for traceability; it has not been re-run end-to-end from a clean
# checkout and may print diagnostics or write intermediate files in the working directory.

import os, sys
import numpy as np, pandas as pd
import matplotlib as mpl, matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.environ.get("EPIPRIME_REPO", "."), "code", "00_utils"))
from figure_style import apply_figure_style, panel_letter, set_frame, META_GREY
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd()); os.chdir(ROOT)
R = ROOT + "/"
os.makedirs("work", exist_ok=True)

# ---- notebook step 190 ----
import pandas as pd, numpy as np, pyBigWig, os
R="./"
Q=R+"results/WT_text_steady_and_studywise_meta/qc/"
sm=pd.read_csv(Q+"steady_state_plus_epiblast_samples.csv")
sf=pd.read_csv(Q+"steady_state_plus_epiblast_size_factors.csv").set_index("sample_id")["size_factor"]
print(sm[sm.source_type!="steady_state"][["sample_id","state","bw_path"]].to_string(index=False))

# ---- notebook step 193 ----
import pandas as pd, numpy as np, pyBigWig, os
mk=pd.read_csv("./results/Epiblast_clusters_marker_peaks_annotated_reg.tsv",sep="\t")
print(mk.columns.tolist()[:20])
g=mk[mk.get("gene","").isin(["Aplnr","Mixl1","Nfatc1","Mesp1"])] if "gene" in mk.columns else None
print(mk.head(2).to_string())

# ---- notebook step 196 ----
import matplotlib as mpl, matplotlib.pyplot as plt, numpy as np, pandas as pd, pyBigWig, os
apply_figure_style(sizes=(8,7,6))
R="./"
NB=1200
COL={"E6.5 C3":"#4F9E3F","ESC":"#4D4D4D","EpiLC":"#D1601A","EpiSC":"#1F7A8C"}

def profile(bwrel,c,s,e,fac):
    p=R+bwrel.replace("../","")
    bw=pyBigWig.open(p)
    try: v=np.array(bw.stats(c,s,e,nBins=NB,type="mean"),dtype=float)
    except Exception: v=np.zeros(NB)
    bw.close()
    return np.nan_to_num(v)/fac

def state_profile(state,c,s,e):
    sub=sm[(sm.source_type=="steady_state")&(sm.state_corr==state)]
    acc=[profile(r.bw_path,c,s,e,sf.get(r.sample_id,1.0)) for _,r in sub.iterrows()
         if os.path.exists(R+r.bw_path.replace("../",""))]
    return np.mean(acc,axis=0), len(acc)

LOCI={
 "Figure3B":[("Nfatc1","chr18",80621000,80630000,[(80624873,80625770)]),
             ("Mesp1","chr7",79793000,79802000,[(79796897,79797786),(79798696,79799579)])],
 "FigureS3B":[("Aplnr","chr2",85127000,85136685,[(85131295,85132080),(85135748,85136685)]),
              ("Mixl1","chr1",180693000,180702000,[(180696875,180697652)])],
}
DATA={}
for fig_name,loci in LOCI.items():
    for g,c,s,e,pk in loci:
        d={"E6.5 C3":profile("../data/Epiblast/Sendra_C3.bw",c,s,e,sf["Epiblast_C3"])}
        ns={}
        for st_ in ["ESC","EpiLC","EpiSC"]:
            d[st_],ns[st_]=state_profile(st_,c,s,e)
        DATA[g]=(d,ns,c,s,e,pk)
        print(g, {k:round(float(v.max()),2) for k,v in d.items()}, ns)

# ---- notebook step 197 ----
import numpy as np, pandas as pd, pyBigWig
def peakvals(bwrel,regions,fac):
    p=R+bwrel.replace("../",""); bw=pyBigWig.open(p); out=[]
    for reg in regions:
        c,s,e=reg.split("-")
        try: v=bw.stats(c,int(s),int(e),type="mean")[0]
        except Exception: v=None
        out.append(0.0 if v is None else float(v))
    bw.close(); return np.array(out)/fac

sets={cl:mk[mk.cluster==cl].region.tolist() for cl in ["C1","C3","C4"]}
rep={}
for cl,regs in sets.items():
    c3=peakvals("../data/Epiblast/Sendra_C3.bw",regs,sf["Epiblast_C3"])
    row={"n_peaks":len(regs),"C3":np.median(c3)}
    for state in ["ESC","EpiLC","EpiSC"]:
        sub=sm[(sm.source_type=="steady_state")&(sm.state_corr==state)]
        acc=np.mean([peakvals(r.bw_path,regs,sf.get(r.sample_id,1.0)) for _,r in sub.iterrows()],axis=0)
        row[state]=np.median(acc)
        row[f"log2 {state}/C3"]=np.log2(np.median(acc)/np.median(c3))
    rep[cl]=row
print(pd.DataFrame(rep).T.round(3).to_string())

# ---- notebook step 236 ----
import numpy as np, pandas as pd
regs=mk.region.tolist()   # 691 published marker peaks, all clusters
vals={}
for cl in ["C0","C1","C2","C3","C4"]:
    v=peakvals(f"../data/Epiblast/Sendra_{cl}.bw",regs,1.0)
    vals[cl]={"mean":np.mean(v),"median":np.median(v),"sum":np.sum(v)}
known={"C2":sf["Epiblast_C2"],"C3":sf["Epiblast_C3"],"C4":sf["Epiblast_C4"]}
df=pd.DataFrame(vals).T
df["known_sf"]=[np.nan,np.nan,known["C2"],known["C3"],known["C4"]]
for stat in ["mean","median","sum"]:
    r=df["known_sf"]/df[stat]
    df[f"sf/{stat}"]=r
print(df.round(4).to_string())
print("\nratio consistency (should be constant across C2-C4):")
for stat in ["mean","median","sum"]:
    k=(df["known_sf"]/df[stat]).dropna(); print(f"  {stat}: {k.values.round(4)}  cv={k.std()/k.mean():.4f}")

# ---- notebook step 239 ----
import numpy as np, pandas as pd, matplotlib.pyplot as plt, matplotlib as mpl
from matplotlib.gridspec import GridSpec
from scipy.ndimage import gaussian_filter1d
exw2=pd.read_csv("exons_windows2.csv"); gnw2=pd.read_csv("genes_windows2.csv")

# --- size factors: stored for C2-C4, fitted for C0/C1 (median over 691 marker peaks) ---
k=np.mean([known[c]/vals[c]["median"] for c in ["C2","C3","C4"]])
SFC={c:(known[c] if c in known else k*vals[c]["median"]) for c in ["C0","C1","C2","C3","C4"]}
SFA={}
for name in ["Epiblast","Primitive_Streak","Cardiomyocytes","Endothelium"]:
    v=peakvals(f"../data/Arg/Arg_{name}.bw",regs,1.0); SFA[name]=k*np.median(v)
print("cluster size factors:",{c:round(v,3) for c,v in SFC.items()})
print("check fitted vs stored:",{c:(round(k*vals[c]['median'],3),round(known[c],3)) for c in ['C2','C3','C4']})
print("Arg size factors:",{n:round(v,3) for n,v in SFA.items()})

# ---- notebook step 240 ----
import numpy as np, matplotlib.pyplot as plt, matplotlib as mpl
from matplotlib.gridspec import GridSpec
from scipy.ndimage import gaussian_filter1d
R="./"
CLCOL={"C0":"#6B5B4A","C1":"#4C79B0","C2":"#D6B96A","C3":"#4F9E3F","C4":"#E27BA5"}
ARGCOL="#5E5E8A"

def getprof(bwrel,c,s,e,fac,nb=1500,sig=2.5):
    return gaussian_filter1d(np.log2(profile(bwrel,c,s,e,fac)+1),sig)

def gtrack(ax,gdf,edf,s,e,fs=10):
    for _,row in gdf.iterrows():
        gs,ge=max(row.start,s),min(row.end,e)
        ax.plot([gs,ge],[0.5,0.5],color="k",lw=0.9,zorder=2)
        n=max(int((ge-gs)/((e-s)/22)),1)
        for xp in np.linspace(gs,ge,n+2)[1:-1]:
            ax.plot(xp,0.5,marker=">" if row.strand=="+" else "<",ms=3.0,color="k",zorder=3)
        for _,x2 in edf[edf.gene_name==row.gene_name].iterrows():
            ax.add_patch(plt.Rectangle((x2.start,0.20),max(x2.end-x2.start,(e-s)*0.0016),0.60,color="k",lw=0,zorder=4))
        ax.text((gs+ge)/2,1.18,f"$\\it{{{row.gene_name}}}$",ha="center",va="bottom",fontsize=fs)
    ax.set_xlim(s,e); ax.set_ylim(0,1.1); ax.axis("off")

def panel(groups,c,s,e,gdf,edf,pk,outfile,title,scalebar,figh=None):
    ntr=sum(len(g[1]) for g in groups)
    figh=figh or 0.42*ntr+1.05
    fig=plt.figure(figsize=(5.0,figh))
    gs=GridSpec(ntr+1,1,height_ratios=[0.55]+[1]*ntr,hspace=0.0,
                left=0.30,right=0.985,top=1-0.42/figh,bottom=0.42/figh)
    gtrack(fig.add_subplot(gs[0,0]),gdf,edf,s,e)
    prof={}; 
    for gl,trs in groups:
        for (lab,bwrel,fac) in trs: prof[lab]=getprof(bwrel,c,s,e,fac)
    ymaxg={gl:max(prof[l].max() for l,_,_ in trs)*1.06 for gl,trs in groups}
    x=np.linspace(s,e,len(next(iter(prof.values())))); row=1
    for gl,trs in groups:
        ym=ymaxg[gl]
        for gi,(lab,bwrel,fac) in enumerate(trs):
            ax=fig.add_subplot(gs[row,0]); row+=1
            for (ps,pe) in pk: ax.axvspan(ps,pe,color="#FBE9A8",zorder=0,lw=0)
            col=CLCOL.get(lab.split()[-1],ARGCOL)
            ax.fill_between(x,0,prof[lab],color=col,lw=0,zorder=2)
            ax.set_xlim(s,e); ax.set_ylim(0,ym)
            ax.set_yticks([0,round(ym*0.6,1)])
            set_frame(ax,"none")
            for sp_ in ("left","bottom"):
                ax.spines[sp_].set_visible(True); ax.spines[sp_].set_linewidth(0.6)
            ax.spines["bottom"].set_color("#BBBBBB")
            ax.tick_params(axis="y",length=2.5,width=0.6,labelsize=7.5)
            ax.tick_params(axis="x",bottom=False,labelbottom=False)
            ax.text(-0.015,0.5,lab,transform=ax.transAxes,ha="right",va="center",fontsize=9)
            if gi==0:
                ax.text(0.0,1.14,gl,transform=ax.transAxes,ha="left",va="bottom",
                        fontsize=8.5,color=META_GREY)
    ax.plot([s+0.03*(e-s),s+0.03*(e-s)+scalebar],[-0.30]*2,color="k",lw=1.4,
            clip_on=False,solid_capstyle="butt",transform=ax.get_xaxis_transform())
    ax.text(s+0.03*(e-s)+scalebar/2,-0.52,f"{scalebar//1000} kb",ha="center",va="top",fontsize=8,
            transform=ax.get_xaxis_transform())
    ax.text(0.99,-0.52,f"{c}",transform=ax.transAxes,ha="right",va="top",fontsize=8,color=META_GREY)
    fig.text(0.012,0.5,"Mean log$_2$(signal + 1)",rotation=90,ha="center",va="center",fontsize=9.5,style="italic")
    fig.savefig(outfile+".pdf"); fig.savefig(outfile+".png",dpi=400); fig.savefig(outfile+".svg")
    r=fig.canvas.get_renderer()
    tx=[(t_,t_.get_window_extent(r)) for t_ in fig.findobj(mpl.text.Text) if t_.get_text().strip() and t_.get_visible()]
    ov=[(a.get_text(),b.get_text()) for i,(a,ba) in enumerate(tx) for b,bb in tx[i+1:] if ba.overlaps(bb)]
    plt.close(fig); return ov

# Figure 1I — Eomes, clusters C0-C4
g1=[("E6.5 snATAC-seq",[(f"Epiblast {c}",f"../data/Epiblast/Sendra_{c}.bw",SFC[c]) for c in ["C0","C1","C2","C3","C4"]])]
ov1=panel(g1,"chr9",118476000,118487000,gnw2[gnw2.panel=="Eomes"],exw2[exw2.panel=="Eomes"],
          [],"Fig1I_tracks_harmonised","",2000)
print("Fig1I overlaps:",ov1[:4])

# ---- notebook step 241 ----
import numpy as np, matplotlib.pyplot as plt, matplotlib as mpl
from matplotlib.gridspec import GridSpec

def panel(groups,c,s,e,gdf,edf,pk,outfile,scalebar,width=5.6):
    ntr=sum(len(g[1]) for g in groups)
    figh=0.40*ntr+1.15
    fig=plt.figure(figsize=(width,figh))
    gs=GridSpec(ntr+1,1,height_ratios=[0.60]+[1]*ntr,hspace=0.0,
                left=0.115,right=0.985,top=1-0.40/figh,bottom=0.50/figh)
    gtrack(fig.add_subplot(gs[0,0]),gdf,edf,s,e)
    prof={}
    for gl,trs in groups:
        for (lab,bwrel,fac) in trs: prof[lab]=getprof(bwrel,c,s,e,fac)
    ymaxg={gl:max(prof[l].max() for l,_,_ in trs)*1.06 for gl,trs in groups}
    x=np.linspace(s,e,len(next(iter(prof.values())))); row=1
    for gl,trs in groups:
        ym=ymaxg[gl]
        for gi,(lab,bwrel,fac) in enumerate(trs):
            ax=fig.add_subplot(gs[row,0]); row+=1
            for (ps,pe) in pk: ax.axvspan(ps,pe,color="#FBE9A8",zorder=0,lw=0)
            col=CLCOL.get(lab.split()[-1],ARGCOL)
            ax.fill_between(x,0,prof[lab],color=col,lw=0,zorder=2)
            ax.set_xlim(s,e); ax.set_ylim(0,ym)
            tick=1 if ym>1.15 else round(ym*0.65,1)
            ax.set_yticks([0,tick])
            set_frame(ax,"none")
            for sp_ in ("left","bottom"):
                ax.spines[sp_].set_visible(True); ax.spines[sp_].set_linewidth(0.6)
            ax.spines["bottom"].set_color("#BBBBBB")
            ax.tick_params(axis="y",length=2.5,width=0.6,labelsize=8)
            ax.tick_params(axis="x",bottom=False,labelbottom=False)
            ax.text(0.010,0.90,lab,transform=ax.transAxes,ha="left",va="top",fontsize=9)
            if gi==0:
                ax.text(0.993,0.90,gl,transform=ax.transAxes,ha="right",va="top",
                        fontsize=8,color=META_GREY,style="italic")
    ax.plot([s+0.025*(e-s),s+0.025*(e-s)+scalebar],[-0.34]*2,color="k",lw=1.4,
            clip_on=False,solid_capstyle="butt",transform=ax.get_xaxis_transform())
    ax.text(s+0.025*(e-s)+scalebar/2,-0.56,f"{scalebar//1000} kb",ha="center",va="top",fontsize=8,
            transform=ax.get_xaxis_transform())
    ax.text(0.99,-0.56,c,transform=ax.transAxes,ha="right",va="top",fontsize=8,color=META_GREY)
    fig.text(0.016,0.5,"Mean log$_2$(signal + 1)",rotation=90,ha="center",va="center",fontsize=9.5,style="italic")
    fig.savefig(outfile+".pdf"); fig.savefig(outfile+".png",dpi=400); fig.savefig(outfile+".svg")
    r=fig.canvas.get_renderer()
    tx=[(t_,t_.get_window_extent(r)) for t_ in fig.findobj(mpl.text.Text) if t_.get_text().strip() and t_.get_visible()]
    ov=[(a.get_text(),b.get_text()) for i,(a,ba) in enumerate(tx) for b,bb in tx[i+1:] if ba.overlaps(bb)]
    plt.close(fig); return ov

ov1=panel(g1,"chr9",118476000,118487000,gnw2[gnw2.panel=="Eomes"],exw2[exw2.panel=="Eomes"],
          [],"Fig1I_tracks_harmonised",2000)
g2=[("snATAC-seq, this paper",[(f"Epiblast {c}",f"../data/Epiblast/Sendra_{c}.bw",SFC[c]) for c in ["C0","C1","C2","C3","C4"]]),
    ("snATAC-seq, Argelaguet et al. 2022",
     [("E7.5 Epiblast","../data/Arg/Arg_Epiblast.bw",SFA["Epiblast"]),
      ("E7.5 Primitive Streak","../data/Arg/Arg_Primitive_Streak.bw",SFA["Primitive_Streak"]),
      ("E8 Cardiomyocytes","../data/Arg/Arg_Cardiomyocytes.bw",SFA["Cardiomyocytes"]),
      ("E8 Endothelium","../data/Arg/Arg_Endothelium.bw",SFA["Endothelium"])])]
ov2=panel(g2,"chr18",80590000,80810000,gnw2[gnw2.panel=="Nfatc1_wide"],exw2[exw2.panel=="Nfatc1_wide"],
          [(80624873,80625770)],"Fig2F_tracks_harmonised",50000,width=6.2)
print("Fig1I:",ov1[:3]); print("Fig2F:",ov2[:3])
