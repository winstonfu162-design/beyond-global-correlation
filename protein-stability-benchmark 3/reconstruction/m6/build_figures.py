from pathlib import Path
import pandas as pd,numpy as np,matplotlib.pyplot as plt
R=Path(__file__).resolve().parent.parent; O=R/'m6'; S=O/'submission'; A=O/'support'
C=R/'scientific_correction/results'; D=R/'director_C1'; E=R/'external_validation/results'; P=R/'comparative_position/results'
plt.rcParams.update({'font.family':'Liberation Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8})
def save(f,i):
 from PIL import Image
 import io
 b=io.BytesIO();f.savefig(b,format='png',dpi=1200,bbox_inches=None);b.seek(0)
 with Image.open(b) as im: im.convert('CMYK').save(S/f'Figure{i}.tif',compression='tiff_lzw',dpi=(1200,1200))
 f.savefig(A/f'Figure{i}.pdf');f.savefig(A/f'Figure{i}.png',dpi=180);plt.close(f)
a=pd.read_csv(C/'duplicate_sensitivity_summary.csv').query("label=='consensus'").copy();a['cohort']='Abundance'
b=pd.read_csv(C/'missingness_sensitivity_summary.csv').query("label=='Tsuboyama_finite'").copy()
if b.empty: b=pd.read_csv(C/'missingness_sensitivity_summary.csv').query("label.str.contains('raw|original',case=False)",engine='python')
assert len(b)==1,b
b['cohort']='Folding (original)'
c=pd.read_csv(E/'Figure3_FoldX_paired_metrics.csv').groupby('predictor').agg(constructs=('pdb_id','nunique'),sites=('sites','sum'),variants=('variants','sum'),total=('total','mean'),between=('between_component','mean'),within=('within_component','mean'),rho=('mean_site_rho','mean'),grantham=('grantham_site_rho','mean'),delta=('paired_rho_delta','mean')).reset_index(); c['cohort']='Folding (Figure 3)'
q=pd.concat([a,b,c],ignore_index=True)
ci1=pd.read_csv(P/'cluster_bootstrap.csv').query("metric=='paired_rho_delta' and cluster=='family'").set_index('predictor')
ci2=pd.read_csv(E/'Original_source_bootstrap.csv').query("metric=='paired_rho_delta' and cluster=='edit_cluster' and mode=='Tsuboyama_original'").iloc[0]
ci3=pd.read_csv(E/'Figure3_FoldX_paired_bootstrap.csv').query("metric=='paired_rho_delta'").set_index('predictor')
for j,r in q.iterrows():
 z=ci1.loc[r.predictor] if r.cohort=='Abundance' else ci2 if r.cohort=='Folding (original)' else ci3.loc[r.predictor];q.loc[j,['lo','hi']]=z[['lo','hi']].astype(float).values
 assert abs(r['total']-r['between']-r['within'])<1e-12
q.to_csv(A/'Table1_cohort_metrics.csv',index=False)
labels=[f'{r.cohort.replace("(Figure 3)","(source Fig. 3)")}\n{r.predictor}' for r in q.itertuples()]
f,ax=plt.subplots(figsize=(7.2,3.55));y=np.arange(len(q));ax.barh(y,q.between,color='#31688e',label='Between positions');ax.barh(y,q.within,left=q.between,color='#e7a34a',label='Within positions');ax.set_yticks(y,labels);ax.invert_yaxis();ax.set_xlabel('Contribution to mean weighted Pearson r');ax.set_xlim(0,.73);ax.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,frameon=False);f.subplots_adjust(left=.29,right=.97,top=.86,bottom=.17);save(f,1)
f,ax=plt.subplots(figsize=(7.2,3.5));ax.axvline(0,color='.6',lw=1);ax.errorbar(q.delta,y,xerr=[q.delta-q.lo,q.hi-q.delta],fmt='o',color='#31688e',capsize=3);ax.set_yticks(y,labels);ax.invert_yaxis();ax.set_xlabel('Mean within-position Spearman difference (predictor − Grantham)');ax.set_xlim(-.20,.32);f.subplots_adjust(left=.29,right=.97,bottom=.18,top=.94);save(f,2)
s=pd.read_csv(D/'common_site_sensitivity.csv'); m=s.query('min_substitutions==10 and dataset!="Dutton"'); z=pd.read_csv(D/'independent_metrics.csv')
f,axs=plt.subplots(2,2,figsize=(7.2,6.1),sharex=True,sharey=True); 
for ax,(ds,pred,inp) in zip(axs.flat,[('Raw','RaSP','dom'),('Raw','RaSP','ext'),('Figure3','FoldX','dom'),('Figure3','FoldX','ext')]):
 h=z.query('dataset==@ds and predictor==@pred and input==@inp and sites>=10').pivot(index='pair',columns='endpoint',values='paired_rho_delta');ep='raw_y' if ds=='Raw' else 'y_ext'; h=h[['y_dom',ep]]
 for _,r in h.iterrows(): ax.plot([0,1],r.values,color='#656d73',alpha=.85,lw=.9,marker='o',ms=3)
 ax.plot([0,1],h.mean().values,color='#101010',lw=2.6,marker='o');ax.axhline(0,color='.55',ls='--',lw=.7);ax.set_xticks([0,1],['Abundance','Folding']);ax.set_xlim(-.15,1.15);ax.set_title(f'{pred} | {"abundance" if inp=="dom" else "folding"}-source scores',loc='left',fontsize=9);ax.text(.03,.94,f'n = {len(h)} pairs',transform=ax.transAxes,va='top',fontsize=8)
for ax,label in zip(axs.flat,'ABCD'):ax.text(-.15,1.05,label,transform=ax.transAxes,fontweight='bold')
f.supylabel('Within-position Spearman difference (predictor − Grantham)',x=.02,fontsize=9);f.subplots_adjust(left=.15,right=.97,bottom=.09,top=.91,hspace=.37,wspace=.22);save(f,3)
boot=pd.read_csv(D/'independent_bootstrap.csv').query("cluster=='family' and dataset!='Dutton'");lo=pd.read_csv(D/'leave_family_out.csv'); f,axs=plt.subplots(1,2,figsize=(7.2,3.8),gridspec_kw={'width_ratios':[1.15,1]})
for j,r in enumerate(boot.itertuples()):
 axs[0].errorbar(r.estimate,j,xerr=[[r.estimate-r.lo],[r.hi-r.estimate]],fmt='o',color='#31688e',capsize=3)
axs[0].set_yticks(range(len(boot)),[f'{"Original folding" if r.dataset=="Raw" else "Source Fig. 3"} / {r.predictor}\n{"abundance" if r.input=="dom" else "folding"}-source scores' for r in boot.itertuples()]);axs[0].invert_yaxis();axs[0].set_xlabel('Folding − abundance difference');axs[0].axvline(0,color='.5',lw=.7);axs[0].set_xlim(0,.58);axs[0].set_title('A  Exhaustive family bootstrap',loc='left',fontsize=9,fontweight='bold')
for inp,col in [('dom','#31688e'),('ext','#d17b24')]:
 h=s.query("dataset=='Raw' and input==@inp");axs[1].plot(h.min_substitutions,h.difference,marker='o',color=col,linestyle='-' if inp=='dom' else '--',label='abundance-source scores' if inp=='dom' else 'folding-source scores');v=lo.query("dataset=='Raw' and input==@inp").delta;axs[1].scatter(np.full(len(v),10)+(0.25 if inp=='ext' else -.25),v,marker='x',color=col,s=16)
axs[1].set_xticks([10,15,19]);axs[1].set_xlabel('Minimum substitutions per site');axs[1].set_ylabel('Folding − abundance difference');axs[1].set_ylim(.34,.48);axs[1].legend(frameon=False,fontsize=7,loc='lower right');axs[1].set_title('B  Original folding: RaSP',loc='left',fontsize=9,fontweight='bold');f.subplots_adjust(left=.285,right=.97,bottom=.17,top=.87,wspace=.58);save(f,4)
print(q.to_string(index=False))
