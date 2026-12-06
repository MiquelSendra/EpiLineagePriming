import os
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd())  # data root (see README)
import pyBigWig, pandas as pd, numpy as np, glob, os, re, sys
np.random.seed(1)
G=ROOT+'/intermediate/schroder2025/geo'; L=ROOT+'/intermediate/lin2022'; E=ROOT+'/data/Epiblast'
tracks = {}
for f in sorted(glob.glob(G+'/*.bigwig')):
    n = re.sub(r'-CS_\d+\.bigwig','',os.path.basename(f)); n = re.sub(r'GSM\d+_bamCoverage_','',n); tracks['SCH_'+n]=f
for f in sorted(glob.glob(L+'/*.bw')): tracks['LIN_'+os.path.basename(f).replace('.bw','')]=f
for f in sorted(glob.glob(E+'/*.bw')): tracks['EPI_'+os.path.basename(f).replace('.bw','')]=f
names = sorted(tracks)
if len(sys.argv)>1 and sys.argv[1]=='list':
    print('\n'.join(names)); sys.exit()
mk = pd.read_csv('marker_peaks_annotated_schroder.tsv', sep='\t'); mk['set']='marker_'+mk.cluster
allp = pd.read_csv(ROOT+'/results/Epiblast_all_peaks.bed', sep='\t', header=None).iloc[:,:3]; allp.columns=['Chromosome','Start','End']
allp = allp[allp.Chromosome.str.match(r'^chr[0-9XY]+$')]
bg = allp.sample(3000, random_state=1).copy(); bg['set']='bg_random_epiblast_peaks'; bg['cluster']='bg'
me = pd.read_csv('beds/schroder_EOMES_ME_enhancers.bed', sep='\t', header=None, names=['Chromosome','Start','End']).sample(2500, random_state=1); me['set']='schroder_EOMES_ME_enh'; me['cluster']='ME'
cl = pd.read_csv('beds/schroder_closing.bed', sep='\t', header=None).iloc[:,:3].sample(2000, random_state=1); cl.columns=['Chromosome','Start','End']; cl['set']='schroder_closing'; cl['cluster']='closing'
reg = pd.concat([mk[['Chromosome','Start','End','set','cluster','gene','log2FC']], bg, me, cl], ignore_index=True)
reg['mid'] = ((reg.Start+reg.End)//2).astype(int); reg['region_id'] = reg.Chromosome+':'+reg.Start.astype(str)+'-'+reg.End.astype(str)
reg.to_csv('signal_regions.tsv', sep='\t', index=False)
W=2500; B=50; nb=2*W//B
os.makedirs('sig_parts', exist_ok=True)
for name in sys.argv[1:]:
    out = f'sig_parts/{name}.npz'
    if os.path.exists(out): continue
    bw = pyBigWig.open(tracks[name]); chroms = bw.chroms()
    m = np.full(len(reg), np.nan); P = np.full((len(reg), nb), np.nan)
    for i,(c,s,e,mid) in enumerate(zip(reg.Chromosome, reg.Start, reg.End, reg.mid)):
        if c not in chroms: continue
        v = bw.stats(c, int(s), int(e), type='mean'); m[i] = v[0] if v[0] is not None else 0
        a = mid-W; b = mid+W
        if a<0 or b>chroms[c]: continue
        p = bw.stats(c, a, b, type='mean', nBins=nb); P[i] = [x if x is not None else 0 for x in p]
    bw.close(); np.savez_compressed(out, mean=m, prof=P); print(name, 'done', flush=True)
