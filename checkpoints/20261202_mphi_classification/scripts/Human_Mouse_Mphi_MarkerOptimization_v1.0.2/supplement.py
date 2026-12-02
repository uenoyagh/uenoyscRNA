import sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap,Normalize
src=Path(sys.argv[1]);out=Path(sys.argv[2]); z=zipfile.ZipFile(src)
def read(n):return pd.read_csv(out/n,sep='\t')
def save(x,n):x.to_csv(out/n,sep='\t',index=False,na_rep='NA')
meta=read('01_frozen_membership.tsv');scores=read('02_model_scores.tsv');spec=read('10_model_spec.tsv');stage=read('13_stage_composition_DESCRIPTIVE.tsv');stab=read('05_stability.tsv');loo=read('06_leave_one_gene_out.tsv');lodo=read('07_leave_one_donor_out.tsv'); held=read('12_heldout_marker_summary.tsv');
qa=read('00_QA.tsv');qa=qa[~qa['check'].isin(['A recalculated final projected labels vs frozen','All stage compositions sum to 100%','Model cell accounting'])].reset_index(drop=True); h=scores[scores.model.eq('A_recomputed')];assert len(h)==112 and (h.old_label==h.projected_label).all();qa.loc[len(qa)]=['Human','A recalculated final projected labels vs frozen','PASS',112]
assert stage.groupby(['species','model','threshold','metric','stage'])['mean'].sum().sub(100).abs().max()<1e-8;qa.loc[len(qa)]=['Both','All stage compositions sum to 100%','PASS',len(stage)]
assert scores.groupby(['species','model']).n_cells.sum().eq(scores.groupby('species').n_cells.sum().div(scores.groupby('species').model.nunique()).reindex(scores.groupby(['species','model']).n_cells.sum().index.get_level_values(0)).to_numpy()).all()
qa.loc[len(qa)]=['Both','Model cell accounting','PASS',len(scores)];save(qa,'00_QA.tsv')
# Same unit subsets; compare detection before/after sampling with identical selected-cell denominator.
def fit(X,m,w=None):
 if w is None: w=pd.Series(1.,index=X.index)
 w=w.loc[m];w=w/w.sum();a=X.loc[m];mu=a.mul(w,axis=0).sum();sd=np.sqrt((a-mu).pow(2).mul(w,axis=0).sum()/(1-(w*w).sum()));assert (sd>0).all();p=((X-mu)/sd).mean(axis=1);pm=(p[m]*w).sum();ps=np.sqrt(((p[m]-pm)**2*w).sum()/(1-(w*w).sum()));return (p-pm)/ps

def classify(i,r,t=.25):return pd.Series(np.select([(i>=t)&(i-r>=t),(r>=t)&(r-i>=t),(i>=t)&(r>=t),(i<t)&(r<t)],['Pro-inflammatory','Resolution-dominant','Dual-active / Mixed','Double-low'],default='Boundary'),index=i.index)

def agree(x,y,w,m):return float(np.average(x[m]==y[m],weights=w[m]))
extra=[]; cohort=[]; plotdata=[]
for sp in ['Human','Mouse']:
 d=pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/'+sp+'_02_donor_state_cluster_expression.tsv'))),sep='\t');d=d[d.view.eq('Cluster')].rename(columns={'state':'cluster'});d.gene=d.gene.str.upper();d.cluster=d.cluster.astype(str)
 m=meta[meta.species.eq(sp)].copy().reset_index(drop=True);m.cluster=m.cluster.astype(str); e=m.eligible_primary.astype(bool); non=~m.LAM.astype(bool); depth=e&m.n_eligible.ge(20); w=m.n_cells
 def mat(v):return d.pivot(index=['donor','cluster'],columns='gene',values=v).reindex(pd.MultiIndex.from_frame(m[['donor','cluster']])).reset_index(drop=True)
 X=mat('pb_log1p_CPM'); P=mat('pct_eligible_original'); Q=mat('pct_expected_1500')
 for model in spec[spec.species.eq(sp)].model.unique():
  g=spec[(spec.species==sp)&(spec.model==model)];ig=g[g.axis.eq('Inflammatory')].gene.tolist();rg=g[g.axis.eq('Resolution')].gene.tolist();base=classify(fit(X[ig],e),fit(X[rg],e)); a=classify(fit(P[ig],depth),fit(P[rg],depth)); b=classify(fit(Q[ig],depth),fit(Q[rg],depth));extra.append([sp,model,'Selected original detection vs expected detection, identical >=20 eligible cells',int((depth&non).sum()),agree(a,b,m.n_eligible,depth&non)])
  weights=1/m.donor.map(m[e].donor.value_counts());bb=classify(fit(X[ig],e,weights),fit(X[rg],e,weights));extra.append([sp,model,'Equal donor anchors vs equal unit anchors',int((e&non).sum()),agree(base,bb,w,e&non)])
  if sp=='Mouse':
   for name,ds in [('Disease',['STD','CDAHFD']),('Treatment',['Sham1','Sham20','Tx17','Tx5'])]:
    sub=e&m.donor.isin(ds);ll=classify(fit(X[ig],sub),fit(X[rg],sub));extra.append([sp,model,'Within-cohort anchor: '+name,int((sub&non).sum()),agree(base,ll,w,sub&non)])
    ll.loc[~sub]='Unclassified';ll.loc[m.LAM]='LAM/TREM2';
    for donor in ds:
     mm=m.donor.eq(donor)
     for lab in ['Pro-inflammatory','Resolution-dominant','Double-low','Dual-active / Mixed','Boundary','LAM/TREM2','Unclassified']:
      cohort.append([sp,model,name,donor,m.loc[mm,'stage'].iloc[0],lab,100*w[mm&ll.eq(lab)].sum()/w[mm].sum()])
  # donor-balanced dotplots from cluster-level sufficient statistics; absent group never zero
  s=scores[(scores.species==sp)&(scores.model==model)][['donor','cluster','projected_label']].copy();s.cluster=s.cluster.astype(str);dd=d.merge(s,on=['donor','cluster'],validate='many_to_one');dd=dd[dd.projected_label.ne('Unclassified')].copy();dd['n_pct']=dd.n_cells*dd.pct;dd['n_expr']=dd.n_cells*dd.mean_expr
  t=dd.groupby(['donor','stage','projected_label','gene'],as_index=False)[['n_cells','n_pct','n_expr']].sum();t=t[t.n_cells>=20].copy();t['pct']=t.n_pct/t.n_cells;t['expr']=t.n_expr/t.n_cells;t['species']=sp;t['model']=model;plotdata.append(t)
save(pd.DataFrame(extra,columns=['species','model','test','n_units_nonLAM','agreement_cell_weighted']),'14_additional_sensitivity.tsv');save(pd.DataFrame(cohort,columns=['species','model','anchor_cohort','donor','stage','label','pct_all_cells']),'15_mouse_within_cohort_composition.tsv');pdot=pd.concat(plotdata);save(pdot,'16_newclass_donor_marker_expression.tsv')
# Figures (vector PDF); neutral palette for bar summaries, red/blue for functional axes, fixed display cap for dotplot.
plt.rcParams.update({'pdf.fonttype':42,'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
colors={'A_frozen':'#444444','A_recomputed':'#444444','B_common':'#8b8b8b','C_species':'#d17b24','D_multiaxis':'#235ca5'}
with PdfPages(out/'Model_comparison_v1.0.2.pdf') as pdf:
 fig,axs=plt.subplots(2,2,figsize=(11.7,8.3),layout='constrained');
 for row,sp in enumerate(['Human','Mouse']):
  x=['NAS 0','NAS 2','NAS 4','NAS 6'] if sp=='Human' else ['STD','CDAHFD','Sham','Tx'];
  for col,lab in enumerate(['Pro-inflammatory','Resolution-dominant']):
   ax=axs[row,col];a=stage[(stage.species==sp)&stage.threshold.eq(.25)&stage.label.eq(lab)&~stage.model.eq('A_recomputed')];
   for model,t in a.groupby('model'):
    yy=t.set_index('stage').reindex(x)['mean'].values
    if sp=='Mouse':
     ax.plot([0,1],yy[:2],marker='o',color=colors[model],label=model.replace('_',' '));ax.plot([2,3],yy[2:],marker='o',color=colors[model])
    else: ax.plot(range(4),yy,marker='o',color=colors[model],label=model.replace('_',' '))
   ax.set_xticks(range(4),x);ax.set_ylim(0,100);ax.set_ylabel('% of all captured MΦ');ax.set_title(sp+' | '+lab);ax.legend(frameon=False,fontsize=8)
 fig.suptitle('Frozen versus alternative functional classifications (t = 0.25)\nDescriptive; human n=2/NAS; mouse n=1,1,2,2; mouse groups are separate experiments',fontsize=13);pdf.savefig(fig);plt.close(fig)
 fig,axs=plt.subplots(1,2,figsize=(11.7,5.7),layout='constrained');
 for ax,sp in zip(axs,['Human','Mouse']):
  t=stab[(stab.species==sp)&stab.test.eq('depth_proxy')].set_index('model').agreement_cell_weighted; a=loo[loo.species.eq(sp)].groupby('model').agreement_cell_weighted.min();b=lodo[lodo.species.eq(sp)].groupby('model').agreement_cell_weighted.mean();vals=pd.concat([a,b,t],axis=1);vals.columns=['Worst leave-one-gene','Mean leave-one-donor','PB vs 1500 detection'];vals.index=vals.index.str.replace('_',' ');vals.plot.barh(ax=ax,color=['#777777','#3175b8','#d18b35']);ax.set_xlim(0,1.05);ax.set_title(sp);ax.set_xlabel('Cell-weighted label agreement');ax.legend(frameon=False,fontsize=8)
 fig.suptitle('Sensitivity audit | descriptive, not external validation');pdf.savefig(fig);plt.close(fig)
 fig,axs=plt.subplots(1,2,figsize=(11.7,5.4),layout='constrained'); ct=pd.DataFrame(cohort,columns=['species','model','anchor_cohort','donor','stage','label','pct_all_cells']); x=['STD','CDAHFD','Sham','Tx']
 for ax,lab in zip(axs,['Pro-inflammatory','Resolution-dominant']):
  for model,t in ct[ct.label.eq(lab)].groupby('model'):
   yy=t.groupby('stage').pct_all_cells.mean().reindex(x).values;ax.plot([0,1],yy[:2],marker='o',color=colors[model],label=model.replace('_',' '));ax.plot([2,3],yy[2:],marker='o',color=colors[model])
  ax.set_xticks(range(4),x);ax.set_ylim(0,100);ax.set_ylabel('% of all captured MΦ');ax.set_title(lab);ax.legend(frameon=False)
 fig.suptitle('Mouse | separately calibrated disease and treatment cohorts\nSensitivity only; relative z scales are not directly comparable between cohorts');pdf.savefig(fig);plt.close(fig)
 for sp in ['Human','Mouse']:
  a=scores[(scores.species==sp)&scores.eligible_primary&~scores.LAM];fig,axs=plt.subplots(1,3,figsize=(12,4.7),layout='constrained')
  for ax,model in zip(axs,['B_common','C_species','D_multiaxis']):
   t=a[a.model.eq(model)];ax.scatter(t.I_z,t.R_z,s=np.sqrt(t.n_cells)*4,c=t.resident_z,cmap='coolwarm',vmin=-2,vmax=2,alpha=.8,edgecolor='grey',linewidth=.25);ax.axhline(.25,color='grey',ls='--',lw=.8);ax.axvline(.25,color='grey',ls='--',lw=.8);lim=max(abs(t.I_z).max(),abs(t.R_z).max())+.3;xx=np.linspace(-lim,lim,100);ax.plot(xx,xx+.25,'k:',lw=.7);ax.plot(xx,xx-.25,'k:',lw=.7);ax.set(xlim=(-lim,lim),ylim=(-lim,lim),xlabel='Inflammatory z',ylabel='Resolution z',title=model)
  fig.colorbar(axs[-1].collections[0],ax=axs,label='Resident identity z',shrink=.8);fig.suptitle(sp+' | donor × cluster unit; size reflects cell count');pdf.savefig(fig);plt.close(fig)
# Marker dotplots: candidate and validation markers, all donors and stage data in TSV.
genes=['IL1B','TNF','CCL2','CCL3','CCL4','CXCL2','NFKBIA','TNFAIP3','NLRP3','IRF5','CXCL10','PTGS2','GAS6','MERTK','AXL','ANXA1','IL10','IL1RN','MFGE8','MAF','MRC1','CD163','FOLR2','IGF1','HMOX1','MARCO','VSIG4','C1QA','TIMD4','TREM2','GPNMB','SPP1','FABP5','LGALS3']
levels=['Pro-inflammatory','Resolution-dominant','Double-low','Dual-active / Mixed','Boundary','LAM/TREM2'];cm=LinearSegmentedColormap.from_list('rwb',['blue','white','red'])
for cap in [2,1.5]:
 with PdfPages(out/f'New_classification_marker_DotPlot_Max{cap:.1f}.pdf') as pdf:
  for sp in ['Human','Mouse']:
   for model in ['B_common','C_species','D_multiaxis']:
    a=pdot[(pdot.species==sp)&(pdot.model==model)]; t=a.groupby(['projected_label','gene'],as_index=False).agg(expr=('expr','mean'),pct=('pct','mean'),n=('donor','nunique'));t=t[t.gene.isin(genes)];
    fig,ax=plt.subplots(figsize=(9.2,12.6),layout='constrained');xx=t.projected_label.map({k:i for i,k in enumerate(levels)});yy=t.gene.map({k:i for i,k in enumerate(genes[::-1])});sc=ax.scatter(xx,yy,s=t.pct*2.5,c=t.expr.clip(0,cap),cmap=cm,norm=Normalize(0,cap),edgecolor='#666666',linewidth=.3);
    for x,y,n in zip(xx,yy,t.n):
     if n==1:ax.text(x+.22,y,'1',fontsize=6,color='#555555',va='center')
    ax.set_xticks(range(len(levels)),levels,rotation=35,ha='right');ax.set_yticks(range(len(genes)),genes[::-1]);ax.set_xlim(-.55,len(levels)-.35);ax.set_ylim(-.65,len(genes)-.35);ax.grid(axis='y',lw=.3,color='#dddddd');ax.set_axisbelow(True);ax.set_title(f'{sp} | {model} | all donors\nDonor-equal; >=20 cells per donor/class; 1 = one donor; blank = missing');fig.colorbar(sc,ax=ax,label='Mean log1p(CP10k)',shrink=.35)
    for p in [10,25,50,100]:ax.scatter([],[],s=p*2.5,c='white',edgecolor='#666666',linewidth=.4,label=f'{p}%')
    ax.legend(title='RNA+ (%)',loc='lower left',bbox_to_anchor=(1.02,.06),frameon=False);pdf.savefig(fig);plt.close(fig)
print('Supplement QA and figures complete')
