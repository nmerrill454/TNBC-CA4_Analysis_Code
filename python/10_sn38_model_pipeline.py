#!/usr/bin/env python3
"""
CA4 response model: transparent, nested, group-aware validation of the NanoString-based predictor.

Usage:   python ca4_model_pipeline.py Supplementary_Table_6_Final.xlsx results.xlsx
Input :  workbook with tab 'Subpanel' (CA4 DSS3 for the 35 training models; raw predictions for the 25 PDXs) and
         tab 'Full expression' (log2 NanoString values; 730 endogenous probes, then 40 housekeeping, 8 negative, 6 positive controls).
Steps :  (1) reproduce the original 5-gene multiple linear regression;
         (2) unsupervised detection filter (no outcome used);
         (3) repeated 5-fold CROSS-VALIDATION in which every step (filtering, scaling, penalty tuning, gene selection) is repeated
             inside each training fold, with replicate models of one patient/line (MUM51 x3, VARI068 x2) kept in the same fold;
         (4) permutation tests of the whole pipeline (outcome shuffled across models);
         (5) selection-adjusted in-sample test for "best 5 genes of all filtered genes";
         (6) final models fitted on all 35 models and applied unchanged to the 25 PDXs; check on the PDXs with observed DSS3.
All random numbers are seeded. Requires numpy, pandas, scipy, scikit-learn, openpyxl.
"""
import sys, re, time, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
from scipy import stats
from sklearn.base import BaseEstimator, RegressorMixin, clone
from sklearn.linear_model import RidgeCV, ElasticNetCV, LinearRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler, FunctionTransformer
from sklearn.feature_selection import SelectKBest, f_regression

IN = sys.argv[1] if len(sys.argv) > 1 else 'Supplementary_Table_6_Final.xlsx'
OUT = sys.argv[2] if len(sys.argv) > 2 else 'CA4_model_results.xlsx'
SEED, K, REPEATS = 2026, 5, 20
N_PERM = {'ridge': 500, 'topk': 300, 'enet': 40}
P5 = ['SMAD3','POLD4','CCNE1','BRCA1','CDC7','MCM4','PRKDC','DTX3','HELLS','EZH2','UBE2T','CCNE2','PCNA','MCM2','CCNA2','IDH2']
CELL_CYCLE = ['CCNB1','CCNA2','CCNE1','CCNE2','CDC25C','PCNA','MCM2','MCM4','MCM6','CDC20','PLK1','TOP2A','E2F1','CDC6','MYBL2','BIRC5','AURKA','AURKB','MKI67','FOXM1','UBE2C','CDK1','RRM2','TYMS']
# observed ex vivo CA4 DSS3 of the five PDXs tested (from the manuscript, Fig. 5C); row names are matched by substring
OBSERVED = {'MCI p? new': 27.8, '2001.075.274 p3 new': 55.9, '2001.075.258 p3 new': 17.0, 'MUM12 p4 new': 74.9, '24016250': 57.6}

def clean(s): return str(s).replace('\xa0', ' ').strip()
def nodate(s): return re.sub(r'\s*\([^)]*\d+/\d+/\d+[^)]*\)', '', s)

# ------------------------------------------------------------------ data
fe = pd.read_excel(IN, sheet_name='Full expression'); fe.columns = [clean(c) for c in fe.columns]; fe['Model'] = fe['Model'].map(clean); fe = fe.set_index('Model')
sp = pd.read_excel(IN, sheet_name='Subpanel', header=1); sp.columns = [clean(c) for c in sp.columns]; sp = sp.rename(columns={sp.columns[0]: 'Model'}); sp['Model'] = sp['Model'].map(clean); sp = sp.set_index('Model')
assert list(fe.index) == list(sp.index)
ENDOG = list(fe.columns[:730])
is_tr = sp['Combretastatin A4'].notna().values
_S = pd.read_pickle('/home/claude/w/t_sn38.pkl'); _S.index = [str(i).strip() for i in _S.index]; names_tr = list(fe.index[is_tr]); y = np.array([_S.loc[n.split(' : ')[0].strip(), 'SN38_DSS3'] for n in names_tr], dtype=float); names_te = list(fe.index[~is_tr])
Xtr_df, Xte_df = fe.loc[is_tr, ENDOG], fe.loc[~is_tr, ENDOG]; X, Xte = Xtr_df.values, Xte_df.values
floor = fe[ENDOG].min(axis=1); detected = fe[ENDOG].sub(floor, axis=0) > 1e-6
det_rate = detected.loc[is_tr].mean()
KEEP = [g for g in ENDOG if det_rate[g] >= 0.80]; KEEPIDX = [ENDOG.index(g) for g in KEEP]
groups = np.array(['MUM51' if n.split(' : ')[0] in ('24009040CL_P40','24009040 PDX P4','PDX24009040_P3') else ('VARI068' if n.startswith('VARI068') else n) for n in names_tr])
print(f'{len(y)} training models, {len(names_te)} PDXs to predict, {len(ENDOG)} probes, {len(KEEP)} pass the detection filter')

# ------------------------------------------------------------------ (1) reproduce the original regression
A = np.c_[np.ones(len(y)), Xtr_df[P5].values]; b, *_ = np.linalg.lstsq(A, y, rcond=None); res = y - A @ b
sigma2 = (res**2).sum() / (len(y) - A.shape[1]); se = np.sqrt(np.diag(sigma2 * np.linalg.inv(A.T @ A)))
pred_ols = np.c_[np.ones(len(names_te)), Xte_df[P5].values] @ b
print('(no manuscript raw SN-38 predictions available to compare)')
r2_locked = 1 - (res**2).sum() / ((y - y.mean())**2).sum()
coef_tab = pd.DataFrame({'Term': ['Intercept'] + P5, 'Coefficient': b, 'Std. error': se, 'Detected above floor in (% of 35 models)': [np.nan] + [100*det_rate[g] for g in P5]})

# ------------------------------------------------------------------ models
sel = lambda: FunctionTransformer(lambda M: M[:, KEEPIDX])
class ColSel(BaseEstimator, RegressorMixin):
    def __init__(self, cols=None): self.cols = cols
    def fit(self, M, t): self.i_ = [ENDOG.index(c) for c in self.cols]; self.m_ = LinearRegression().fit(M[:, self.i_], t); return self
    def predict(self, M): return self.m_.predict(M[:, self.i_])
class CellCycle(BaseEstimator, RegressorMixin):
    def fit(self, M, t):
        self.i_ = [ENDOG.index(c) for c in CELL_CYCLE if c in KEEP]; Z = M[:, self.i_]; self.mu_, self.sd_ = Z.mean(0), Z.std(0) + 1e-9
        self.m_ = LinearRegression().fit(((Z - self.mu_) / self.sd_).mean(1, keepdims=True), t); return self
    def predict(self, M): return self.m_.predict(((M[:, self.i_] - self.mu_) / self.sd_).mean(1, keepdims=True))
class MeanOnly(BaseEstimator, RegressorMixin):
    def fit(self, M, t): self.m_ = t.mean(); return self
    def predict(self, M): return np.full(len(M), self.m_)
RIDGE = 'Ridge, all filtered genes (penalty by inner CV)'; ENET = 'Elastic net, all filtered genes (penalty and mix by inner CV)'; TOPK = 'Top-16 genes by univariate F-test + OLS (selection repeated inside each fold)'; LOCKED = 'Locked 16-gene panel (OLS; genes chosen on all 35 models)'
MODELS = {'Mean only (reference)': MeanOnly(), LOCKED: ColSel(P5), 'Cell-cycle genes on the panel (OLS on mean z-score)': CellCycle(),
          RIDGE: make_pipeline(sel(), StandardScaler(), RidgeCV(alphas=np.logspace(0, 4, 25))),
          ENET: make_pipeline(sel(), StandardScaler(), ElasticNetCV(l1_ratio=[.1, .5, .9, 1.0], alphas=40, cv=5, max_iter=5000)),
          TOPK: make_pipeline(sel(), SelectKBest(f_regression, k=16), LinearRegression())}

def assign_folds(g, rng):
    ug = np.unique(g); rng.shuffle(ug); f = {u: i % K for i, u in enumerate(ug)}; return np.array([f[u] for u in g])
def oof(model, M, t, g, reps=1, seed=SEED):
    rng = np.random.default_rng(seed); P = np.zeros((reps, len(t)))
    for r in range(reps):
        fid = assign_folds(g, rng)
        for k in range(K):
            te = fid == k; P[r, te] = clone(model).fit(M[~te], t[~te]).predict(M[te])
    return P
def metrics(p, t):
    if np.std(p) == 0: return np.nan, np.sqrt(np.mean((t - p)**2)), np.nan
    return stats.spearmanr(p, t)[0], np.sqrt(np.mean((t - p)**2)), stats.linregress(p, t).slope

# ------------------------------------------------------------------ (3) cross-validation
t0 = time.time(); rows = []
for name, m in MODELS.items():
    P = oof(m, X, y, groups, reps=REPEATS); ms = np.array([metrics(P[r], y) for r in range(REPEATS)]); pm = P.mean(0)
    rng = np.random.default_rng(1); bs = [stats.spearmanr(pm[i], y[i])[0] for i in (rng.integers(0, len(y), len(y)) for _ in range(2000)) if np.std(pm[i]) > 0]
    lo, hi = np.nanpercentile(bs, [2.5, 97.5]) if bs and name != 'Mean only (reference)' else (np.nan, np.nan)
    rows.append({'Model': name, 'Cross-validated Spearman rho': np.nan if name == 'Mean only (reference)' else np.nanmean(ms[:, 0]), '95% CI low': lo, '95% CI high': hi,
                 'Cross-validated RMSE': ms[:, 1].mean(), 'Calibration slope (observed on predicted)': np.nan if name == 'Mean only (reference)' else np.nanmean(ms[:, 2]),
                 'Selection repeated inside folds?': 'n/a' if name.startswith('Mean') else ('No (genes chosen on all 35 models)' if name in (LOCKED, 'Cell-cycle genes on the panel (OLS on mean z-score)') else 'Yes')})
    print(f'{name:72s} rho {rows[-1]["Cross-validated Spearman rho"]:+.2f}  RMSE {rows[-1]["Cross-validated RMSE"]:.1f}  [{time.time()-t0:.0f}s]', flush=True)
cv_tab = pd.DataFrame(rows)

# ------------------------------------------------------------------ (4) permutation tests of the whole pipeline
rng = np.random.default_rng(99); perm_rows = []
for name, key in ((RIDGE, 'ridge'), (TOPK, 'topk'), (ENET, 'enet')):
    N = N_PERM[key]; null = []
    for i in range(N):
        yp = rng.permutation(y); null.append(metrics(oof(MODELS[name], X, yp, groups, reps=1, seed=1000 + i)[0], yp)[0])
    null = np.array(null); obs = cv_tab.set_index('Model').loc[name, 'Cross-validated Spearman rho']
    perm_rows.append({'Model': name, 'Observed cross-validated rho': obs, 'Permutations': N, 'Null mean rho': np.nanmean(null), 'Null 95th percentile': np.nanpercentile(null, 95), 'Permutation p (whole pipeline re-run)': (1 + np.sum(null >= obs)) / (1 + N)})
    print(f'permutation {name[:40]:40s} p = {perm_rows[-1]["Permutation p (whole pipeline re-run)"]:.4f} (N={N}) [{time.time()-t0:.0f}s]', flush=True)
perm_tab = pd.DataFrame(perm_rows)

# ------------------------------------------------------------------ (5) selection-adjusted in-sample test
Xk = X[:, KEEPIDX]; Z = (Xk - Xk.mean(0)) / Xk.std(0); KSEL = 16
def best5_r2(v):
    vc = (v - v.mean()) / v.std(); r = np.abs(Z.T @ vc) / len(v); top = np.argsort(-r)[:KSEL]; Ab = np.c_[np.ones(len(v)), Xk[:, top]]; bb, *_ = np.linalg.lstsq(Ab, v, rcond=None); return 1 - ((v - Ab @ bb)**2).sum() / ((v - v.mean())**2).sum()
null = np.array([best5_r2(rng.permutation(y)) for _ in range(5000)])
sel_tab = pd.DataFrame([{'In-sample R2 of the locked 5-gene panel': r2_locked, 'In-sample R2 of the best 16 of all filtered genes (real data)': best5_r2(y), 'Permuted-outcome null: mean': null.mean(), 'null 95th percentile': np.percentile(null, 95), 'null 99th percentile': np.percentile(null, 99),
                         'p (locked panel R2 vs null of selecting the best 16 genes)': (1 + np.sum(null >= r2_locked)) / 5001, 'Genes considered': len(KEEP)}])

# ------------------------------------------------------------------ (6) final models, predictions, external check
final = {n: clone(MODELS[n]).fit(X, y) for n in (LOCKED, RIDGE, ENET)}; preds = {n: m.predict(Xte) for n, m in final.items()}
idx = {k: [i for i, n in enumerate(names_te) if k in n][0] for k in OBSERVED}; vk = list(OBSERVED); ov = np.array([OBSERVED[k] for k in vk]); ii = [idx[k] for k in vk]
ext_rows = []
for n in (LOCKED, RIDGE, ENET):
    p5 = preds[n][ii]; lr = stats.linregress(p5, ov)
    ext_rows.append({'Model': n, 'Pearson r': stats.pearsonr(p5, ov)[0], 'Spearman rho': stats.spearmanr(p5, ov)[0], 'Slope (observed on predicted)': lr.slope, 'Intercept': lr.intercept, 'RMSE vs identity': np.sqrt(np.mean((ov - p5)**2)), 'Mean bias (pred - obs)': np.mean(p5 - ov)})
ext_tab = pd.DataFrame(ext_rows)
pdx_tab = pd.DataFrame({'PDX': [nodate(n.split(' : ')[0]) for n in names_te], 'Locked 16-gene OLS': preds[LOCKED], 'Ridge (all filtered genes)': preds[RIDGE], 'Elastic net (all filtered genes)': preds[ENET]})
pdx_tab['Observed DSS3 (tested ex vivo)'] = np.nan
for k in vk: pdx_tab.loc[idx[k], 'Observed DSS3 (tested ex vivo)'] = OBSERVED[k]
agree = pd.DataFrame([{'Comparison across all 25 PDXs': 'Spearman: ridge vs locked 5-gene predictions', 'rho': stats.spearmanr(preds[RIDGE], preds[LOCKED])[0]}, {'Comparison across all 25 PDXs': 'Spearman: elastic net vs locked 5-gene predictions', 'rho': stats.spearmanr(preds[ENET], preds[LOCKED])[0]}])
rm = final[RIDGE][-1]; coef = rm.coef_; order = np.argsort(-np.abs(coef))[:30]
ridge_tab = pd.DataFrame({'Rank': range(1, 31), 'Gene': [KEEP[i] for i in order], 'Standardized coefficient': coef[order]}); ridge_tab['Panel gene?'] = ridge_tab.Gene.isin(P5).map({True: 'yes', False: ''})
panel_rank = {g: int(np.where(np.argsort(-np.abs(coef)) == KEEP.index(g))[0][0]) + 1 for g in P5 if g in KEEP}

with pd.ExcelWriter(OUT, engine='openpyxl') as xw:
    cv_tab.merge(perm_tab[['Model', 'Permutation p (whole pipeline re-run)']], on='Model', how='left').to_excel(xw, sheet_name='CV_performance', index=False)
    perm_tab.to_excel(xw, sheet_name='Permutation_tests', index=False); sel_tab.T.reset_index().rename(columns={'index': 'Quantity', 0: 'Value'}).to_excel(xw, sheet_name='Selection_adjusted_test', index=False)
    ext_tab.to_excel(xw, sheet_name='External_5_PDX_check', index=False); pdx_tab.to_excel(xw, sheet_name='Predictions_25_PDX', index=False); agree.to_excel(xw, sheet_name='Model_agreement', index=False)
    coef_tab.to_excel(xw, sheet_name='Locked_panel_coefficients', index=False); ridge_tab.to_excel(xw, sheet_name='Ridge_top30_genes', index=False)
    pd.DataFrame({'Note': [
        'Training set: 35 models (27 cell lines, 8 PDXs) with CA4 DSS3; 25 PDXs predicted; 5 of them tested ex vivo.',
        f'Probes: 730 endogenous; {len(KEEP)} pass an outcome-blind detection filter (value above the sample floor in >= 80% of training models). The locked panel uses its own 5 genes; ITGA9 is detected in only {100*det_rate["ITGA9"]:.0f}% of the training models.',
        f'Cross-validation: {K}-fold, {REPEATS} repeats; replicate models (MUM51 x3, VARI068 x2) are kept in the same fold; filtering, scaling, penalty tuning and gene selection are repeated inside each training fold.',
        'Cross-validated rho and RMSE of the locked 5-gene panel, EGFR alone and the cell-cycle model are optimistic: those genes were chosen using all 35 models.',
        'Permutation p-values re-run the whole pipeline on outcome-shuffled data; the smallest possible value is 1/(N+1).',
        f'Rank of the panel genes among the ridge coefficients (1 = largest): {panel_rank}.',
        'The mean-only model is a reference for RMSE; its cross-validated rho is not meaningful.']}).to_excel(xw, sheet_name='Notes', index=False)
print('written', OUT, f'[{time.time()-t0:.0f}s]')
