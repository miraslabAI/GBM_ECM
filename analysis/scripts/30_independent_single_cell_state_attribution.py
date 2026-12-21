from pathlib import Path
import gzip
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
ROOT=Path(r'E:/momayez'); DATA=ROOT/'data/external/GSE131928'; OUT=ROOT/'results/reanalysis/independent_single_cell_state'; OUT.mkdir(parents=True,exist_ok=True)
SIGNATURE=['MMP2','FN1','MMP9','ITGB1','PXDN','COL1A1','SPP1','SPARC','TIMP1','TIMP2','VIM','CHI3L1']
MARKERS={'tumor_like_mesenchymal':['SOX2','EGFR','OLIG2','GFAP','NES','PDGFRA','CD44','SERPINE1','TGFBI'],'macrophage_microglia':['PTPRC','AIF1','CD68','C1QA','C1QB','CSF1R','TYROBP','LST1'],'endothelial':['KDR','EMCN','PECAM1','VWF','CLDN5','RAMP2','ENG'],'astrocyte':['AQP4','SLC1A3','ALDH1L1','GJA1','SOX9'],'neuron':['RBFOX3','SNAP25','SYT1','MAP2','NEFL'],'oligodendrocyte':['MOG','MBP','PLP1','MAG','MOBP']}
SELECTED=sorted(set(SIGNATURE).union(*[set(x) for x in MARKERS.values()]))
def read_selected(path):
    with gzip.open(path,'rt',encoding='utf-8',errors='replace') as f:
        cells=f.readline().rstrip('\r\n').split('\t')[1:]; values={}
        for line in f:
            x=line.rstrip('\r\n').split('\t'); gene=x[0].upper()
            if gene not in SELECTED: continue
            v=pd.to_numeric(pd.Series(x[1:]),errors='coerce').to_numpy(float)
            values[gene]=np.nanmean(np.vstack([values[gene],v]),axis=0) if gene in values else v
    return cells,values
def score(path,dataset):
    cells,values=read_selected(path); genes=sorted(values); log=pd.DataFrame({g:np.log2(np.clip(values[g],0,None)+1) for g in genes},index=cells); z=log.sub(log.mean(axis=0),axis='columns').div(log.std(axis=0,ddof=1),axis='columns')
    out=pd.DataFrame({'cell_id':cells,'dataset':dataset,'patient':[c.split('-')[0].split('_')[0] for c in cells]},index=cells)
    avail=[g for g in SIGNATURE if g in z]; out['ecm_signature_score']=z[avail].mean(axis=1)
    for state,markers in MARKERS.items():
        present=[g for g in markers if g in z]; out[f'state_{state}_score']=z[present].mean(axis=1) if present else np.nan
    return out
def permutation_p(x,y,n=2000,seed=20261203):
    rng=np.random.default_rng(seed); observed=abs(spearmanr(x,y,nan_policy='omit').statistic); hits=0
    for _ in range(n):
        if abs(spearmanr(x,rng.permutation(y),nan_policy='omit').statistic)>=observed: hits+=1
    return (hits+1)/(n+1)
def main():
    files={'Smartseq2':DATA/'GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz','10X':DATA/'GSM3828673_10X_GBM_IDHwt_processed_TPM.tsv.gz'}; all_dat=[]
    for dataset,path in files.items():
        dat=score(path,dataset); dat.to_csv(OUT/f'{dataset.lower()}_independent_cell_scores.tsv',sep='\t',index=False); all_dat.append(dat)
    all_dat=pd.concat(all_dat,ignore_index=True); all_dat.to_csv(OUT/'combined_independent_cell_scores.tsv',sep='\t',index=False)
    rows=[]
    for dataset,dat in all_dat.groupby('dataset'):
        ps=dat.groupby('patient').agg(cells=('cell_id','size'),ecm_signature_score=('ecm_signature_score','mean'),tumor_like=('state_tumor_like_mesenchymal_score','mean'),macrophage=('state_macrophage_microglia_score','mean'),endothelial=('state_endothelial_score','mean')).reset_index()
        ps.to_csv(OUT/f'{dataset.lower()}_independent_patient_summary.tsv',sep='\t',index=False)
        for state in ['tumor_like','macrophage','endothelial']:
            x=ps['ecm_signature_score'].to_numpy(); y=ps[state].to_numpy(); ok=np.isfinite(x)&np.isfinite(y); rho,p=spearmanr(x[ok],y[ok]); rows.append({'dataset':dataset,'state':state,'n_patient':int(ok.sum()),'spearman_rho':rho,'spearman_p':p,'permutation_p':permutation_p(x[ok],y[ok])})
    assoc=pd.DataFrame(rows); assoc['fdr_bh']=np.minimum(1,assoc['spearman_p']*len(assoc)); assoc.to_csv(OUT/'independent_single_cell_patient_associations.tsv',sep='\t',index=False)
    prov={'signature_genes':SIGNATURE,'marker_panels':MARKERS,'overlap_removed':True,'analysis_unit':'patient-level aggregation','interpretation':'Independent marker-based cell-state attribution; not formal deconvolution or definitive cell-of-origin evidence'}; (OUT/'provenance.json').write_text(json.dumps(prov,indent=2),encoding='utf-8'); print(assoc.to_string(index=False)); print(f'Outputs written to: {OUT}')
if __name__=='__main__': main()
