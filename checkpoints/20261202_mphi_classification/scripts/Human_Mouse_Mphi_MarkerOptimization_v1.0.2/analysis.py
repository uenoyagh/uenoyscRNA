import sys, zipfile, hashlib
from pathlib import Path
import pandas as pd, numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.stats import spearmanr
SRC=Path(sys.argv[1]); OUT=Path(sys.argv[2]); OUT.mkdir(parents=True,exist_ok=True)
Z=zipfile.ZipFile(SRC)
def read(name): return pd.read_csv(Z.open(next(n for n in Z.namelist() if n.endswith('/'+name))),sep='\t')
def save(d,n): d.to_csv(OUT/n,sep='\t',index=False,na_rep='NA')
I='IL1B TNF CCL2 CCL3 CCL4 CXCL2'.split(); R='GAS6 MERTK AXL ANXA1'.split(); repair='MRC1 MAF IGF1 FOLR2 CD163 HMOX1'.split(); resident='MARCO VSIG4 TIMD4 CD5L C1QA C1QB C1QC SLC40A1'.split(); mono='CCR2 S100A8 S100A9 VCAN SELL'.split(); lam='TREM2 GPNMB FABP5 LGALS3 SPP1'.split()
models={'Human':{'B_common':(I,R),'C_species':(I,'GAS6 MERTK ANXA1 MAF'.split()),'D_multiaxis':(I,'GAS6 MERTK ANXA1'.split()),'A_recomputed':(I+['NFKBIA','TNFAIP3'],'MERTK AXL GAS6 MFGE8 ANXA1 IL1RN'.split())},'Mouse':{'B_common':(I,R),'C_species':(I+'NLRP3 IRF5 CXCL10 PTGS2'.split(),['MERTK','AXL','IL10']+repair),'D_multiaxis':(I+'NLRP3 IRF5 CXCL10 PTGS2'.split(),['MERTK','AXL','IL10'])}}
qa=[]; maps=[]; scores=[]; comp=[]; transitions=[]; stability=[]; loo=[]; lodo=[]; valid=[]; corr=[]; definitions=[]; anchors=[]
# Exact recovery of disjoint frozen memberships from independently aggregated cluster and class tables.
# n, integer positive cells and weighted log expression verify unique solution.
def recover(d,view):
 rows=[]
 for donor,t in d.groupby('donor'):
  c=t[t.view.eq('Cluster')]; f=t[t.view.eq(view)]; ns=c.groupby('state').n_cells.first(); cl=list(ns.index); genes=sorted(c.gene.unique());
  p=c.pivot(index='state',columns='gene',values='pct').loc[cl,genes].to_numpy(); e=c.pivot(index='state',columns='gene',values='mean_expr').loc[cl,genes].to_numpy(); n=ns.to_numpy(); pos=np.rint(p*n[:,None]/100).astype(int)
  A=np.vstack([n,pos.T]); used=np.zeros(len(cl),dtype=bool)
  for label,g in f.groupby('state'):
   g=g.set_index('gene').loc[genes]; targetn=int(g.n_cells.iloc[0]); b=np.r_[targetn,np.rint(g.pct.to_numpy()*targetn/100).astype(int)]
   sol=milp(np.zeros(len(cl)),integrality=np.ones(len(cl)),bounds=Bounds(0,1),constraints=LinearConstraint(A,b,b),options={'time_limit':10})
   assert sol.success,(donor,view,label,sol.message)
   x=sol.x>.5; assert np.array_equal(A@x,b) and not any(used&x)
   # uniqueness: exclude exact binary vector
   a=np.where(x,1.,-1.); other=milp(np.zeros(len(cl)),integrality=np.ones(len(cl)),bounds=Bounds(0,1),constraints=[LinearConstraint(A,b,b),LinearConstraint(a,-np.inf,x.sum()-1)],options={'time_limit':10})
   assert other.status==2,(donor,view,label,'nonunique or unresolved',other.message)
   assert np.max(np.abs((e[x]*n[x,None]).sum(0)/targetn-g.mean_expr.to_numpy()))<1e-8
   used|=x; rows.extend((donor,k,label) for k in np.array(cl)[x])
  rows.extend((donor,k,'Unclassified') for k in np.array(cl)[~used])
 return pd.DataFrame(rows,columns=['donor','cluster',view])

def fit_transform(X,train):
 # standardize gene and program using unweighted eligible donor x cluster units; sample SD.
 mu=X.loc[train].mean(); sd=X.loc[train].std(ddof=1); assert (sd>0).all() and np.isfinite(sd).all()
 z=(X-mu)/sd; raw=z.mean(axis=1); m=raw.loc[train].mean(); s=raw.loc[train].std(ddof=1); assert s>0
 return (raw-m)/s,mu,sd,m,s

def labels(i,r,t):
 p=(i>=t)&(i-r>=t); a=(r>=t)&(r-i>=t); both=(i>=t)&(r>=t); low=(i<t)&(r<t)
 return pd.Series(np.select([p,a,both,low],['Pro-inflammatory','Resolution-dominant','Dual-active / Mixed','Double-low'],default='Boundary'),index=i.index)

def project(l,meta,eligible):
 l=l.copy(); l.loc[~eligible]='Unclassified'; l.loc[meta.LAM]='LAM/TREM2'; return l

def agreement(a,b,n,mask):
 return float(np.average((a[mask]==b[mask]).astype(float),weights=n[mask])) if mask.any() else np.nan

def add_comp(sp,model,t,meta,l,metric='PB'):
 frame=meta[['donor','stage','n_cells']].copy(); frame['label']=l
 v=frame.groupby(['donor','stage','label']).n_cells.sum().unstack(fill_value=0).reindex(columns=['Pro-inflammatory','Resolution-dominant','Dual-active / Mixed','Double-low','Boundary','LAM/TREM2','Unclassified','Monocyte-like/Transitional','LAM/TREM2 + Other'],fill_value=0)
 pct=v.div(v.sum(axis=1),axis=0)*100
 a=pct.stack().rename('pct_all_cells').reset_index(); a['species']=sp;a['model']=model;a['threshold']=t;a['metric']=metric; comp.append(a)
for sp in ['Human','Mouse']:
 d=read(sp+'_02_donor_state_cluster_expression.tsv'); d.gene=d.gene.str.upper(); c=d[d.view.eq('Cluster')].rename(columns={'state':'cluster'}).copy(); c.cluster=c.cluster.astype(str)
 oldview='FiveState' if sp=='Human' else 'FourState'; idview='Identity5' if sp=='Human' else 'SixState'
 m=recover(d,oldview).merge(recover(d,idview),on=['donor','cluster'],validate='one_to_one')
 meta=c[['donor','stage','cluster','n_cells','n_eligible']].drop_duplicates().merge(m,on=['donor','cluster'],validate='one_to_one').sort_values(['donor','cluster']).reset_index(drop=True); meta['species']=sp
 meta['LAM']=meta[idview].eq('Lipid-associated/TREM2_Mphi' if sp=='Human' else 'Lipid-associated/TREM2-Mphi')
 old=meta[oldview].replace({'Anti-inflammatory / Resolution':'Resolution-dominant','Anti-inflammatory/Resolution':'Resolution-dominant','Core inflammatory':'Pro-inflammatory','Double-low / Intermediate':'Double-low'})
 meta['old_label']=old
 elig=meta.n_cells.ge(20)
 if sp=='Human': elig &= ~((meta.cluster=='13')&meta.donor.isin(['LT3','LT7']))
 assert len(meta)==(112 if sp=='Human' else 144); assert meta.n_cells.sum()==(6720 if sp=='Human' else 17856); assert elig.sum()==(84 if sp=='Human' else 118)
 if sp=='Human': assert old.groupby(old).apply(lambda l:meta.loc[l.index,'n_cells'].sum()).to_dict()=={'Double-low':2513,'Dual-active / Mixed':142,'LAM/TREM2':501,'Pro-inflammatory':1144,'Resolution-dominant':2088,'Unclassified':332}
 meta['eligible_primary']=elig;maps.append(meta.copy());qa.append([sp,'Exact unique membership recovery + all-gene weighted mean check','PASS',len(meta)]);qa.append([sp,'Eligible original unit count','PASS',int(elig.sum())])
 add_comp(sp,'A_frozen',0.25,meta,old,'Frozen')
 def mat(metric): return c.pivot(index=['donor','cluster'],columns='gene',values=metric).reindex(pd.MultiIndex.from_frame(meta[['donor','cluster']])).reset_index(drop=True)
 X=mat('pb_log1p_CPM'); E=mat('pct_expected_1500'); det=mat('pct'); ex=mat('mean_expr'); dep=elig&meta.n_eligible.ge(20); weights=meta.n_cells
 for model,(ig,rg) in models[sp].items():
  for axis,gs in [('Inflammatory',ig),('Resolution',rg)]:
   assert set(gs)<=set(X.columns); definitions.extend([dict(species=sp,model=model,axis=axis,gene=g) for g in gs])
  i,mi,si,ai,bi=fit_transform(X[ig],elig);r,mr,sr,ar,br=fit_transform(X[rg],elig)
  for ax,mu,sd,pm,ps in [('I',mi,si,ai,bi),('R',mr,sr,ar,br)]:
   anchors.extend(dict(species=sp,model=model,axis=ax,gene=g,mean=mu[g],sd=sd[g],program_mean=pm,program_sd=ps) for g in mu.index)
  base=project(labels(i,r,.25),meta,elig); raw=labels(i,r,.25);raw.loc[~elig]='Unclassified'
  s=meta[['species','donor','stage','cluster','n_cells','n_eligible','old_label','LAM','eligible_primary']].copy();s['model']=model;s['I_z']=i.where(elig);s['R_z']=r.where(elig);s['functional_label']=raw;s['projected_label']=base
  for axis,gs in [('repair',repair),('resident',resident),('monocyte',mono),('LAM_identity',lam),('NFkB_feedback',['NFKBIA','TNFAIP3'])]:
   sc,*_=fit_transform(X[gs],elig);s[axis+'_z']=sc.where(elig)
  scores.append(s)
  for t in [.25,.5,.75]:
   ll=project(labels(i,r,t),meta,elig);add_comp(sp,model,t,meta,ll)
   stability.append(dict(species=sp,model=model,test='threshold',variant=str(t),n_units=int(elig.sum()),agreement_cell_weighted=agreement(base,ll,weights,elig&~meta.LAM)))
   q=meta[['donor','stage','n_cells','old_label']].copy();q['new_label']=ll;q['model']=model;q['threshold']=t;q['species']=sp;transitions.append(q.groupby(['species','model','threshold','donor','stage','old_label','new_label'],as_index=False).n_cells.sum())
  for ax,gs in [('I',ig),('R',rg)]:
   for g in gs:
    v,*_=fit_transform(X[[k for k in gs if k!=g]],elig); ll=project(labels(v if ax=='I' else i,v if ax=='R' else r,.25),meta,elig)
    mask=elig&~meta.LAM; loo.append(dict(species=sp,model=model,axis=ax,omitted=g,n_units=int(mask.sum()),agreement_cell_weighted=agreement(base,ll,weights,mask),agreement_unit=float((base[mask]==ll[mask]).mean())))
  for donor in meta.donor.unique():
   tr=elig&meta.donor.ne(donor);te=elig&meta.donor.eq(donor)&~meta.LAM
   ii,*_=fit_transform(X[ig],tr);rr,*_=fit_transform(X[rg],tr); ll=project(labels(ii,rr,.25),meta,elig)
   lodo.append(dict(species=sp,model=model,heldout=donor,n_units=int(te.sum()),n_cells=int(weights[te].sum()),agreement_cell_weighted=agreement(base,ll,weights,te),agreement_unit=float((base[te]==ll[te]).mean()) if te.any() else np.nan))
  # Depth proxy: gene-wise z of expected detection, recalibrated in same depth-eligible subset for both inputs.
  ii,*_=fit_transform(X[ig],dep);rr,*_=fit_transform(X[rg],dep); p0=project(labels(ii,rr,.25),meta,dep)
  di,*_=fit_transform(E[ig],dep);dr,*_=fit_transform(E[rg],dep); p1=project(labels(di,dr,.25),meta,dep)
  mask=dep&~meta.LAM;stability.append(dict(species=sp,model=model,test='depth_proxy',variant='PB vs expected1500 detection on identical units',n_units=int(mask.sum()),agreement_cell_weighted=agreement(p0,p1,meta.n_eligible,mask)))
  ss=meta[['species','donor','stage','cluster','n_cells','n_eligible']].copy();ss['model']=model;ss['PB_subset_label']=p0;ss['expected1500_label']=p1;ss['depth_eligible']=dep;save(ss,f'{sp}_{model}_depth_proxy.tsv')
  # held-out genes for each model; per-donor contrast weighted by cells across assigned units. No tests or automated selection.
  candidate=sorted(set(X.columns)-set(ig)-set(rg));
  for donor in meta.donor.unique():
   p=elig&meta.donor.eq(donor)&base.eq('Pro-inflammatory'); a=elig&meta.donor.eq(donor)&base.eq('Resolution-dominant')
   if p.any() and a.any():
    for g in candidate:
     valid.append(dict(species=sp,model=model,donor=donor,gene=g,delta_res_minus_pro=np.average(ex.loc[a,g],weights=weights[a])-np.average(ex.loc[p,g],weights=weights[p]),delta_detection_pct=np.average(det.loc[a,g],weights=weights[a])-np.average(det.loc[p,g],weights=weights[p]),n_pro=weights[p].sum(),n_res=weights[a].sum()))
  # relation to auxiliary scores; unit-level descriptive Spearman, no p-values.
  for ax in ['repair','resident','monocyte','LAM_identity','NFkB_feedback']:
   mask=elig&~meta.LAM; corr.append(dict(species=sp,model=model,axis=ax,rho_R=spearmanr(s.loc[mask,'R_z'],s.loc[mask,ax+'_z']).statistic,rho_I=spearmanr(s.loc[mask,'I_z'],s.loc[mask,ax+'_z']).statistic,overlap_R_genes=';'.join(sorted(set(rg)&set({'repair':repair,'resident':resident,'monocyte':mono,'LAM_identity':lam,'NFkB_feedback':['NFKBIA','TNFAIP3']}[ax])))))
 print(sp,'complete',flush=True)
for name,data in [('01_frozen_membership',maps),('02_model_scores',scores),('03_donor_composition',comp),('04_old_to_new',transitions)]: save(pd.concat(data,ignore_index=True),name+'.tsv')
for name,data in [('05_stability',stability),('06_leave_one_gene_out',loo),('07_leave_one_donor_out',lodo),('08_heldout_marker_donor',valid),('09_auxiliary_axis_correlation',corr),('10_model_spec',definitions),('11_scaling_anchors',anchors)]:save(pd.DataFrame(data),name+'.tsv')
v=pd.DataFrame(valid);v=v.groupby(['species','model','gene']).agg(n_pairs=('donor','size'),mean_delta=('delta_res_minus_pro','mean'),n_res_higher=('delta_res_minus_pro',lambda x:(x>0).sum()),n_pro_higher=('delta_res_minus_pro',lambda x:(x<0).sum())).reset_index();save(v,'12_heldout_marker_summary.tsv')
a=pd.concat(comp);stage=a.groupby(['species','model','threshold','metric','stage','label']).pct_all_cells.agg(['mean','min','max','count']).reset_index();save(stage,'13_stage_composition_DESCRIPTIVE.tsv')
save(pd.DataFrame(qa,columns=['species','check','status','detail']),'00_QA.tsv');(OUT/'source_sha256.txt').write_text(hashlib.sha256(SRC.read_bytes()).hexdigest()+'  '+SRC.name+'\n')
print('COMPLETE')
