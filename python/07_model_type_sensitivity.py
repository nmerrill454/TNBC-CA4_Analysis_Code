"""
07_model_type_sensitivity.py

Sensitivity of the CA4 results to model type (cell line vs PDX), in response to
the reviewer question about pooling 27 cell lines and 8 PDXs.

Repeats the EGFR correlation and the five-gene panel with model type as a
covariate and in the cell lines alone, and re-tests every significant correlate
after regressing model type out of both the expression values and DSS3.
"""
import sys, warnings
import pandas as pd, numpy as np
warnings.filterwarnings('ignore')
from scipy import stats
d=pd.read_excel(DSS3_FILE,sheet_name='DSS3 Table',header=1); d=d[d['Drug'].notna()].set_index('Drug').drop(columns=['Line of Origin']).astype(float)
rna_map={'240090403Dp42':'MUM51 CL_P40','BT203Dp13':'BT20CL P11','BT5493Dp12':'BT549CL P12','CAL1483Dp2612-26-18':'CAL148CL_P25','CAL513Dp71-14-19':'Cal51CL_P7','DU44753Dp1':'DU4475CL_p9','HCC11433Dp41-15-19':'HCC1143CL_P4','HCC1187p41-8-19':'HCC1187CL_P4','HCC15993Dp3':'HCC1599CL p2','HCC18063Dp891-21-19':'HCC1806CL_P89','HCC19373Dp181-7-19':'HCC1937CL P18','HCC21573D':'HCC2157p3CL','HCC383Dp1611-16-18':'HCC38CL P16','HCC703DMycoplFreep10':'HCC70CL_P11','HS578T3Dp111-11-19':'Hs578TCL_P9','MDA-MB-1573Dp810-22-18':'MDAMB157CL_P8','MDA-MB-2313Dp1612-12-18':'MDAMB231-CL-P11','MDA-MB-4363Dp1312-26-18':'MDAMB436CL_P11','MDA-MB-453mycofree3Dp13':'MDAMB453CL_P11','MDA-MB-4683Dp1910-29-18':'MDAMB468CL_P17','MFM-2233Dp1110-29-18':'MFM223CL_P12','PDX2001075184PEP38-31':'2001_075_184_PE_P3','PDX2001075248LNP108-8':'2001.075.248LN PDX P1','PDX24009040P3':'PDXMUM51_P3','PDX24009040P4':'MUM51 PDX P4','PDX3402P308-30':'3402 P3','PDX4110P210-17':'PDX4110_P2','PDXBC3P29-10':'PDXBC3 P2','SUM1023Dp6112-31-18':'SUM102Cl P59','SUM1493Dp5611-5-18':'SUM149CL_P56','SUM1593Dp3312-26-18':'SUM159CL p35','SUM1853DMycoplFree':'Sum185CL P56','SUM52P423D10-28-18':'SUM52CL_P42','VARI0683Dp4912-11-188':'VARI068-CL-P43','VARI068HighPassagePDX9-4':'VARI068PDX High Passage'}
RNASEQ_FILE = 'data/rnaseq_expression.xlsx'
rna=pd.read_excel(RNASEQ_FILE,sheet_name='Sheet2').drop(columns=['gene_id']).drop_duplicates('gene_name').set_index('gene_name').rename(columns=rna_map)
fe,sp=load(); tr=sp['Combretastatin A4'].notna(); base=[n.split(' : ')[0].strip() for n in fe.index[tr]]
ns_map={'24009040 PDX P4':'MUM51 PDX P4','24009040CL_P40':'MUM51 CL_P40','PDX24009040_P3':'PDXMUM51_P3'}
ns=fe.loc[tr].iloc[:,:730].copy(); ns.index=[ns_map.get(b,b) for b in base]
order=list(d.index); rna=rna[order].T; ns=ns.loc[order]; y=d.loc[order,'Combretastatin A4'].values
pdx=np.array([('PDX' in n) or (n in ('2001_075_184_PE_P3','3402 P3','PDXBC3 P2')) for n in order]); print('PDX rows:',[n for n,p in zip(order,pdx) if p]); print('n cell lines',int((~pdx).sum()),'n PDX',int(pdx.sum()))
typ=pdx.astype(float)
print('\nCA4 DSS3 mean: cell lines %.1f (n=%d), PDX %.1f (n=%d); Welch t p=%.2f'%(y[~pdx].mean(),(~pdx).sum(),y[pdx].mean(),pdx.sum(),stats.ttest_ind(y[~pdx],y[pdx],equal_var=False).pvalue))
def resid(v,Z): 
    Z=np.c_[np.ones(len(v)),Z]; b,*_=np.linalg.lstsq(Z,v,rcond=None); return v-Z@b
for g,src in (('EGFR',ns),('EGFR (RNA-seq)',rna)):
    x=src['EGFR'].values; r_all,p_all=stats.pearsonr(x,y); r_cl,p_cl=stats.pearsonr(x[~pdx],y[~pdx]); r_px,p_px=stats.pearsonr(x[pdx],y[pdx])
    rp,pp=stats.pearsonr(resid(x,typ),resid(y,typ)); print(f'{g}: all r={r_all:.2f} (p={p_all:.1e}); cell lines r={r_cl:.2f} (p={p_cl:.1e}, n=27); PDX r={r_px:.2f} (p={p_px:.2f}, n=8); partial r adjusted for model type={rp:.2f} (p={pp:.1e})')
# five-gene panel OLS with/without type
P5=['EGFR','CCNA2','ITGA2','ITGA9','CDC25C']; X=ns[P5].values
def ols(X,y):
    A=np.c_[np.ones(len(y)),X]; b,*_=np.linalg.lstsq(A,y,rcond=None); res=y-A@b; rss=(res**2).sum(); n,k=A.shape; r2=1-rss/((y-y.mean())**2).sum(); return b,rss,r2,1-(1-r2)*(n-1)/(n-k)
b0,rss0,r20,ar0=ols(X,y); b1,rss1,r21,ar1=ols(np.c_[X,typ],y); n=len(y); F=((rss0-rss1)/1)/(rss1/(n-7)); pF=stats.f.sf(F,1,n-7)
print('\nfive-gene panel: R2 %.3f (adj %.3f); with model type R2 %.3f (adj %.3f); F-test for adding model type p=%.2f; type coefficient %.1f DSS3 units'%(r20,ar0,r21,ar1,pF,b1[-1]))
print('coefficients without type:',dict(zip(['int']+P5,np.round(b0,2)))); print('coefficients with type   :',dict(zip(['int']+P5+['type(PDX)'],np.round(b1,2))))
# cell lines only: panel R2 and LOO rho
Xc=X[~pdx]; yc=y[~pdx]; bc,rssc,r2c,arc=ols(Xc,yc); loo=[]
for i in range(len(yc)):
    m=np.ones(len(yc),bool); m[i]=False; b,*_=np.linalg.lstsq(np.c_[np.ones(m.sum()),Xc[m]],yc[m],rcond=None); loo.append(np.r_[1,Xc[i]]@b)
print('cell lines only (n=27): panel R2 %.3f (adj %.3f); leave-one-out Spearman rho %.2f'%(r2c,arc,stats.spearmanr(loo,yc)[0]))
bc2={k:v for k,v in zip(['int']+P5,np.round(bc,2))}; print('cell-line-only coefficients:',bc2)
# genome-wide: correlates unadjusted vs adjusted for model type
def bh(p):
    p=np.asarray(p); m=len(p); o=np.argsort(p); r=np.empty(m); run=1
    for rank,i in reversed(list(enumerate(o))): run=min(run,p[i]*m/(rank+1)); r[i]=run
    return r
for name,M in (('NanoString',ns.loc[:,ns.std()>0]),('RNA-seq',rna.loc[:,rna.std()>0])):
    G=M.values; n=len(y)
    r0=np.array([stats.pearsonr(G[:,j],y)[0] for j in range(G.shape[1])]); p0=2*stats.t.sf(np.abs(r0*np.sqrt((n-2)/(1-r0**2))),n-2); f0=bh(p0)
    yr=resid(y,typ); Gr=np.column_stack([resid(G[:,j],typ) for j in range(G.shape[1])]); r1=np.array([np.corrcoef(Gr[:,j],yr)[0,1] for j in range(G.shape[1])]); p1=2*stats.t.sf(np.abs(r1*np.sqrt((n-3)/(1-r1**2))),n-3); f1=bh(p1)
    s0=set(M.columns[f0<0.05]); s1=set(M.columns[f1<0.05])
    print(f'\n{name}: genes FDR<0.05 unadjusted {len(s0)}, adjusted for model type {len(s1)}, in both {len(s0&s1)}; EGFR adj FDR {f1[list(M.columns).index("EGFR")]:.3f}; ITGA2 adj FDR {f1[list(M.columns).index("ITGA2")]:.3f}')
    print('   lost after adjustment:',sorted(s0-s1)[:12],'| gained:',sorted(s1-s0)[:12])
