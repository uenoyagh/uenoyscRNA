import sys, zipfile, hashlib, itertools
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr
src,prev,out=map(Path,sys.argv[1:4]);out.mkdir(parents=True,exist_ok=True)
z=zipfile.ZipFile(src); p=zipfile.ZipFile(prev)
def read(z,n):
 f=[x for x in z.namelist() if x.endswith('/'+n)];assert len(f)==1,(n,f);return pd.read_csv(z.open(f[0]),sep='\t')
def save(rows,n):
 pd.DataFrame(rows).to_csv(out/n,sep='\t',index=False,na_rep='NA')
S=read(p,'02_model_scores.tsv'); M=read(p,'01_frozen_membership.tsv');spec=read(p,'10_model_spec.tsv')
for x in [S,M]: x.cluster=x.cluster.astype(str)
classes=['Pro-inflammatory','Resolution-dominant','Double-low','Dual-active / Mixed','Boundary','LAM/TREM2','Unclassified']
def label(i,r,ti=.25,tr=.25,margin=.25):
 return pd.Series(np.select([(i>=ti)&(i-r>=margin),(r>=tr)&(r-i>=margin),(i>=ti)&(r>=tr),(i<ti)&(r<tr)],classes[:2]+[classes[3],classes[2]],default=classes[4]),index=i.index)
def fit(X,e,w=None):
 if w is None:w=pd.Series(1.,index=X.index)
 w=w[e];w=w/w.sum();mu=X[e].mul(w,axis=0).sum();sd=np.sqrt((X[e]-mu).pow(2).mul(w,axis=0).sum()/(1-(w*w).sum()));assert (sd>0).all();v=((X-mu)/sd).mean(axis=1);pm=(v[e]*w).sum();ps=np.sqrt(((v[e]-pm)**2*w).sum()/(1-(w*w).sum()));assert ps>0;return (v-pm)/ps
def agree(a,b,w,e):return np.average(a[e].eq(b[e]),weights=w[e]) if e.any() else np.nan
def proj(l,m,e):
 l=l.copy();l.loc[~e]='Unclassified';l.loc[m.LAM]='LAM/TREM2';return l
def rho(x,y):return spearmanr(x,y).statistic if len(x)>2 and np.std(x)>0 and np.std(y)>0 else np.nan
grid=[];comp=[];anchors=[];resid=[];gas=[];diff=[];dmarkers=[];lig=[];coverage=[];qa=[]; validation=[]
for sp in ['Human','Mouse']:
 m=M[M.species.eq(sp)].copy().reset_index(drop=True);w=m.n_cells; e=m.eligible_primary; non=e&~m.LAM
 d=read(z,sp+'_02_donor_state_cluster_expression.tsv');d=d[d.view.eq('Cluster')].rename(columns={'state':'cluster'});d.cluster=d.cluster.astype(str);d.gene=d.gene.str.upper()
 def mat(v):return d.pivot(index=['donor','cluster'],columns='gene',values=v).reindex(pd.MultiIndex.from_frame(m[['donor','cluster']])).reset_index(drop=True)
 X=mat('pb_log1p_CPM'); E=mat('mean_expr'); P=mat('pct'); Q=mat('pct_expected_1500'); umi=mat('median_umi').iloc[:,0]
 assert X.notna().all().all(); assert w.sum()==(6720 if sp=='Human' else 17856)
 for g in ['SPP1','CDCP1','TGFB1','PDGFA','PDGFB','PDGFC','THBS1']:coverage.append(dict(species=sp,gene=g,available=g in E))
 allused=set(spec[spec.species.eq(sp)].gene); independent=[g for g in ['CD163','MRC1','FOLR2','IGF1','MAF','HMOX1','IL10','IL1RN','MFGE8','KLF4','NLRP3','IRF5','CXCL10','PTGS2','ISG15','IL1A'] if g not in allused and g in E]
 base_labels={'A_frozen':m.old_label}
 def summarize_lig(model,l):
  for g in [g for g in ['SPP1','CDCP1','TGFB1','PDGFA','PDGFB','PDGFC','THBS1'] if g in E]:
   for donor in m.donor.unique():
    u=m.donor.eq(donor);total=(w[u]*E.loc[u,g]).sum();
    for lab in sorted(l[u].unique()):
     a=u&l.eq(lab); n=w[a].sum(); b=(w[a]*E.loc[a,g]).sum();lig.append(dict(species=sp,model=model,donor=donor,stage=m.loc[u,'stage'].iloc[0],gene=g,label=lab,n_cells=n,mean_expr=b/n,positive_pct=np.average(P.loc[a,g],weights=w[a]),share_log_expression_sum_pct=100*b/total if total>0 else np.nan))
 summarize_lig('A_frozen',m.old_label)
 # Matched eligible non-LAM units: legacy labels only, not a re-fit of A in mouse.
 for donor in m.donor.unique():
  u=m.donor.eq(donor)&non;pro=u&m.old_label.eq(classes[0]);res=u&m.old_label.eq(classes[1]);
  if w[pro].sum()<20 or w[res].sum()<20:continue
  for gg in independent:
   validation.append(dict(species=sp,model='A_frozen',donor=donor,gene=gg,delta_R_minus_I=np.average(E.loc[res,gg],weights=w[res])-np.average(E.loc[pro,gg],weights=w[pro]),n_pro=w[pro].sum(),n_res=w[res].sum()))
 for model in spec[spec.species.eq(sp)].model.unique():
  t=S[(S.species==sp)&(S.model==model)].set_index(['donor','cluster']).reindex(pd.MultiIndex.from_frame(m[['donor','cluster']])).reset_index(drop=True)
  g=spec[(spec.species==sp)&(spec.model==model)];ig=g[g.axis.eq('Inflammatory')].gene.tolist();rg=g[g.axis.eq('Resolution')].gene.tolist();i=fit(X[ig],e);r=fit(X[rg],e)
  assert np.max(np.abs(i[e]-t.I_z[e]))<1e-9 and np.max(np.abs(r[e]-t.R_z[e]))<1e-9
  b=label(i,r);l=proj(b,m,e);assert l.eq(t.projected_label).all();base_labels[model]=l;qa.append(dict(species=sp,model=model,check='v1.0.2 scores and labels reproduced',status='PASS'))
  summarize_lig(model,l)
  for ti,tr,dm in itertools.product([0,.25,.5,.75,1],[0,.25,.5,.75,1],[.25,.5,.75]):
   a=label(i,r,ti,tr,dm);v=proj(a,m,e);grid.append(dict(species=sp,model=model,I_activity=ti,R_activity=tr,dominance=dm,agreement=agree(a,b,w,non),n_units=non.sum(),**{k.replace(' ','_'):w[v.eq(k)].sum() for k in classes}))
   for donor in m.donor.unique():
    u=m.donor.eq(donor);n=w[u].sum()
    for k in classes:comp.append(dict(species=sp,model=model,I_activity=ti,R_activity=tr,dominance=dm,donor=donor,stage=m.loc[u,'stage'].iloc[0],label=k,pct=100*w[u&v.eq(k)].sum()/n))
  # Same frozen units, varying calibration. UMI is a unit-level median, not a cell-level correction.
  strategies={'all_units':e,'equal_donor':e}
  if sp=='Mouse':strategies.update({'disease_only':e&m.donor.isin(['STD','CDAHFD']),'therapy_only':e&m.donor.isin(['Sham1','Sham20','Tx17','Tx5'])})
  for key,sub in strategies.items():
   dw=1/m.donor.map(m[sub].donor.value_counts()) if key=='equal_donor' else None
   ii=fit(X[ig],sub,dw);rr=fit(X[rg],sub,dw);a=label(ii,rr);u=sub&~m.LAM
   for donor in m.loc[u,'donor'].unique():
    v=u&m.donor.eq(donor);anchors.append(dict(species=sp,model=model,anchor=key,donor=donor,agreement=agree(a,b,w,v),n_units=v.sum(),n_cells=w[v].sum(),rho_R_logUMI=rho(rr[v],np.log1p(umi[v])),rho_I_logUMI=rho(ii[v],np.log1p(umi[v]))))
  # Descriptive within-donor centered partial association. Not causal adjustment.
  f=pd.DataFrame({'R':r[non],'resident':t.resident_z[non],'I':i[non],'logUMI':np.log1p(umi[non]),'donor':m.donor[non]});cols=['R','resident','I','logUMI'];v=f[cols]-f.groupby('donor')[cols].transform('mean')
  beta=np.linalg.lstsq(v[['resident','logUMI']].values,v.R.values,rcond=None)[0];rr=v.R-v[['resident','logUMI']].values@beta
  resid.append(dict(species=sp,model=model,n_units=len(f),rho_raw_R_resident=rho(f.R,f.resident),rho_within_donor_R_resident=rho(v.R,v.resident),rho_within_donor_R_logUMI=rho(v.R,v.logUMI),beta_resident=beta[0],beta_logUMI=beta[1],residual_sd=rr.std(),within_R_sd=v.R.std(),fraction_within_variance_explained=1-(rr**2).sum()/(v.R**2).sum()))
  for donor in m.donor.unique():
   u=m.donor.eq(donor)&non; pro=u&b.eq(classes[0]); res=u&b.eq(classes[1]);
   if w[pro].sum()<20 or w[res].sum()<20:continue
   for gg in independent:
    validation.append(dict(species=sp,model=model,donor=donor,gene=gg,delta_R_minus_I=np.average(E.loc[res,gg],weights=w[res])-np.average(E.loc[pro,gg],weights=w[pro]),n_pro=w[pro].sum(),n_res=w[res].sum()))
  if sp=='Human' and 'GAS6' in rg:
   rr=fit(X[[a for a in rg if a!='GAS6']],e);a=label(i,rr)
   for donor in m.donor.unique():
    u=non&m.donor.eq(donor);gas.append(dict(model=model,donor=donor,n_cells=w[u].sum(),agreement=agree(a,b,w,u),R_before=w[u&b.eq(classes[1])].sum(),R_after=w[u&a.eq(classes[1])].sum(),R_retained=w[u&b.eq(classes[1])&a.eq(classes[1])].sum(),R_new=w[u&~b.eq(classes[1])&a.eq(classes[1])].sum()))
 if sp=='Mouse':
  a=base_labels['C_species'];b=base_labels['D_multiaxis'];
  for j in m.index[non]:
   diff.append(dict(donor=m.donor[j],stage=m.stage[j],cluster=m.cluster[j],n_cells=w[j],identity=m.SixState[j],A=m.old_label[j],C=a[j],D=b[j],changed=a[j]!=b[j],median_umi=umi[j]))
   if a[j]!=b[j]:
    for gg in ['MRC1','MAF','IGF1','FOLR2','CD163','HMOX1','MARCO','VSIG4','C1QA','CLEC4F','MERTK','AXL','IL10','SPP1']:
     dmarkers.append(dict(donor=m.donor[j],cluster=m.cluster[j],C=a[j],D=b[j],gene=gg,n_cells=w[j],mean_expr=E.loc[j,gg],pct=P.loc[j,gg]))
for rows,n in [(grid,'01_threshold_grid.tsv'),(comp,'02_donor_threshold_composition.tsv'),(anchors,'03_anchor_and_depth.tsv'),(resid,'04_resident_within_donor.tsv'),(gas,'05_GAS6_removal.tsv'),(diff,'06_mouse_C_D_units.tsv'),(dmarkers,'07_mouse_C_D_changed_markers.tsv'),(validation,'08_disjoint_marker_donor.tsv'),(lig,'09_SPP1_source.tsv'),(coverage,'10_HSC_coverage.tsv'),(qa,'00_QA.tsv')]:save(rows,n)
val=pd.DataFrame(validation);save(val.groupby(['species','model','gene']).delta_R_minus_I.agg(n_pairs='count',mean_delta='mean',n_R_higher=lambda x:(x>0).sum()).reset_index(),'11_disjoint_marker_summary.tsv')
# Paired-donor model comparison; same donor subset per gene, no unpaired averages.
common=[]
for (sp,gene),a in val.groupby(['species','gene']):
 for model in ['B_common','C_species','D_multiaxis']:
  b=a[a.model.eq('A_frozen')].merge(a[a.model.eq(model)],on='donor',suffixes=('_A','_candidate'))
  if not len(b):continue
  common.append(dict(species=sp,gene=gene,candidate=model,n_common_donors=len(b),donors=';'.join(b.donor),A_mean=b.delta_R_minus_I_A.mean(),candidate_mean=b.delta_R_minus_I_candidate.mean(),A_positive=(b.delta_R_minus_I_A>0).sum(),candidate_positive=(b.delta_R_minus_I_candidate>0).sum()))
save(common,'12_common_donor_marker_comparison.tsv')
(out/'source_sha256.txt').write_text(''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+f.name+'\n' for f in [src,prev]))
print('PASS: all candidate scores and labels reproduced; v1.0.3 tables written')
