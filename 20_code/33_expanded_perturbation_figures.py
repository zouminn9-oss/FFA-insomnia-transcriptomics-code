from pathlib import Path
import os
import json,textwrap
import numpy as np,pandas as pd
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,ListedColormap,BoundaryNorm
from matplotlib.lines import Line2D
import networkx as nx
R=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));D=R/'10_virtual_KO/expanded_v2';O=R/'16_figures/virtual_expanded_v2';O.mkdir(exist_ok=True);(O/'source_tables').mkdir(exist_ok=True)
blue='#246A8D';orange='#C57935';olive='#747B35';ink='#243341';grey='#AAB3BA';light='#EBEFF2'
cm=LinearSegmentedColormap.from_list('response',[orange,'#FFFFFF',blue]);cm.set_bad(light)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':12,'axes.labelsize':10,'axes.titleweight':'bold','text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
short={'Macrophage_Monocyte':'Myeloid','Pericyte_SmoothMuscle':'Pericyte / SMC','Hair_shaft_IRS':'Hair shaft / IRS','T_NK':'T / NK'}
def sh(s):return short.get(s,s)
def read(p):return pd.read_csv(p,sep='\t')
s=read(D/'response_summary.tsv');c=read(D/'coverage.tsv');d=read(D/'donor_responses.tsv');checks=read(D/'model_checks.tsv');sel=read(D/'target_selection.tsv');conf=json.loads((D/'config.json').read_text());cts=conf['celltypes'];targets=conf['targets'];genes=read(D/'gene_responses.tsv.gz');paths=read(D/'pathway_responses.tsv.gz')
def source(df,name):df.to_csv(O/'source_tables'/f'{name}.tsv',sep='\t',index=False)
def save(fig,name,title,note):
 fig.suptitle(title,x=.055,y=.995,ha='left',fontsize=18,fontweight='bold');fig.text(.055,.012,note,ha='left',va='bottom',fontsize=9,color=ink)
 for ext in ['png','pdf','svg']:fig.savefig(O/f'{name}.{ext}',dpi=300,bbox_inches='tight')
 plt.close(fig);print('EXPORTED',name,flush=True)
def heat(ax,mat,title,label,limit=None,fs=9):
 vals=mat.values.astype(float);limit=limit or max(np.nanmax(np.abs(vals)),1e-9);im=ax.imshow(vals,cmap=cm,vmin=-limit,vmax=limit,aspect='auto');ax.set_yticks(range(len(mat)),mat.index,fontsize=fs);ax.set_xticks(range(len(mat.columns)),mat.columns,rotation=45,ha='right',fontsize=fs);ax.set_title(title,loc='left',pad=12);plt.colorbar(im,ax=ax,fraction=.032,pad=.025,label=label);return im
# V01 complete tested-space atlas. Zero is not missing.
fig,axs=plt.subplots(2,2,figsize=(19,17));fig.subplots_adjust(top=.95,bottom=.10,hspace=.3,wspace=.4)
cov=c.assign(testable=c.status=='OK').groupby(['gene','celltype']).testable.sum().unstack().reindex(index=targets,columns=cts).fillna(0);cov.columns=[sh(x) for x in cov.columns]
im=axs[0,0].imshow(cov,cmap=ListedColormap([light,'#D8E8EF','#A6CDDD','#6BA4BD',blue]),vmin=0,vmax=4,aspect='auto');axs[0,0].set_yticks(range(len(cov)),cov.index);axs[0,0].set_xticks(range(8),cov.columns,rotation=45,ha='right');axs[0,0].set_title('A  Model eligibility across the complete panel',loc='left',pad=12)
for i in range(len(cov)):
 for j in range(8):axs[0,0].text(j,i,str(int(cov.iloc[i,j])),ha='center',va='center',color='white' if cov.iloc[i,j]>=3 else ink,fontsize=8)
axs[0,0].set_xlabel('Number of disease donors with active outgoing edges; 0 = untestable')
flags=sel.set_index('gene')[['shared_DEG','shared_activity_TF','dual_gate_candidate']].astype(int).reindex(targets);im=axs[0,1].imshow(flags,cmap=ListedColormap([light,blue]),vmin=0,vmax=1,aspect='auto');axs[0,1].set_yticks(range(len(flags)),flags.index);axs[0,1].set_xticks(range(3),['Shared DEG','Shared TF activity','Original dual-gate candidate'],rotation=25,ha='right');axs[0,1].set_title('B  Evidence used to select targets',loc='left',pad=12);axs[0,1].set_xlabel('Filled = criterion met; activity evidence does not imply a shared DEG')
limit=np.nanmax(np.abs(s.loc[s.fold.isin([0,2]),'mean_rescue']))*100
for ax,fold,title in [(axs[1,0],0,'C  Knockout response'),(axs[1,1],2,'D  Twofold expression response')]:
 mat=s[s.fold==fold].pivot(index='gene',columns='celltype',values='mean_rescue').reindex(index=targets,columns=cts)*100;mat.columns=[sh(x) for x in mat.columns];heat(ax,mat,title,'Mean predicted distance rescue (%)',limit);ax.set_xlabel('Identical color scale for KO and OE; gray = untestable')
source(s,'V01_response_summary');source(c,'V01_coverage');save(fig,'V01_Target_cell_response_atlas','Expanded virtual perturbation atlas','24 candidates · 8 lineages · 4 disease donors per tested context · 32 held-out models. Predictions, not experimental interventions.\nPositive rescue means closer to the equal-donor control reference. No target–lineage–direction comparison passed matched-control FDR < 0.05.')
# V02 curves at prespecified abundance multipliers, 3 largest |KO| per lineage; all targets retained in source.
fig,axs=plt.subplots(4,2,figsize=(17,18));fig.subplots_adjust(top=.95,bottom=.09,hspace=.65,wspace=.28);chosen=[]
for ax,ct in zip(axs.ravel(),cts):
 top=s[(s.celltype==ct)&(s.fold==0)].assign(magnitude=lambda z:z.mean_rescue.abs()).nlargest(3,'magnitude').gene
 for g,color,marker in zip(top,[blue,orange,olive],['o','s','^']):
  z=s[(s.celltype==ct)&(s.gene==g)].sort_values('fold');chosen.append(z);ax.plot(z.fold,z.mean_rescue*100,color=color,marker=marker,lw=1.7,label=g);ax.fill_between(z.fold,z.min_rescue*100,z.max_rescue*100,color=color,alpha=.10)
 ax.axhline(0,color=ink,lw=.7);ax.axvline(1,color=grey,ls='--',lw=.9);ax.set_title(sh(ct),loc='left');ax.set(xlabel='Target abundance multiplier (0 = KO; 1 = sham)',ylabel='Predicted rescue (%)',xticks=[0,.5,1,1.5,2,3]);ax.legend(frameon=False,ncol=3,fontsize=9,loc='best')
source(pd.concat(chosen),'V02_displayed_dose_curves');save(fig,'V02_Dose_response_curves','Predicted responses across six expression levels','Three targets per lineage selected by largest absolute mean KO response, including detrimental responses. All targets remain in source data.\nPoints: donor means; shading: observed donor minimum–maximum, not a confidence interval. Vertical scales vary across lineages; no clinical dose interpretation.')
# V03 gene response mechanisms: original IRF1 context retained as a fixed anchor, not strongest winner.
anchor='IRF1';ct='T_NK';z=genes[(genes.target==anchor)&(genes.celltype==ct)&~genes.forced_target];ko=z[z.fold==0].set_index('gene');top=ko.mean_predicted_log_change.abs().nlargest(24).index
fig=plt.figure(figsize=(20,17));gs=fig.add_gridspec(2,2,hspace=.33,wspace=.4);axs=np.array([[fig.add_subplot(gs[0,0]),fig.add_subplot(gs[0,1])],[fig.add_subplot(gs[1,0]),fig.add_subplot(gs[1,1])]]);fig.subplots_adjust(top=.94,bottom=.12,left=.14,right=.96)
mat=z[z.gene.isin(top)].pivot(index='gene',columns='fold',values='mean_predicted_log_change').reindex(top);mat.columns=['KO','2x OE'];heat(axs[0,0],mat,'A  IRF1 downstream gene responses in T/NK cells','Predicted log-expression change',fs=9)
axs[0,0].set_yticks(range(len(top)),[f'{g}  ({ko.loc[g,"donor_sign_consistency"]:.0%})' for g in top],fontsize=8)
axs[0,0].set_ylabel('Gene (KO donor sign consistency)')
pairs=z.pivot(index='gene',columns='fold',values='mean_predicted_log_change').dropna();nz=(pairs.abs().max(axis=1)>1e-9);pairs=pairs[nz];axs[0,1].scatter(pairs[0],pairs[2],s=14,color=blue,alpha=.6);axs[0,1].axhline(0,c=grey,lw=.8);axs[0,1].axvline(0,c=grey,lw=.8)
for g in pairs.abs().max(axis=1).nlargest(5).index:axs[0,1].annotate(g,(pairs.loc[g,0],pairs.loc[g,2]),xytext=(5,5),textcoords='offset points',fontsize=8)
axs[0,1].set(title='B  Paired KO and OE downstream effects',xlabel='Mean KO predicted log-expression change',ylabel='Mean 2x OE predicted log-expression change')
pp=paths[(paths.target==anchor)&(paths.fold.isin([0,2]))].groupby(['celltype','pathway','fold']).mean_predicted_log_change.mean().reset_index();rank=pp[pp.fold==0].groupby('pathway').mean_predicted_log_change.apply(lambda x:x.abs().mean()).nlargest(15).index
lim=pp[pp.pathway.isin(rank)].mean_predicted_log_change.abs().max()
for ax,fold,title in [(axs[1,0],0,'C  IRF1 KO pathway response across lineages'),(axs[1,1],2,'D  IRF1 OE pathway response across lineages')]:
 mat=pp[(pp.fold==fold)&pp.pathway.isin(rank)].pivot(index='pathway',columns='celltype',values='mean_predicted_log_change').reindex(index=rank,columns=cts);mat.index=[textwrap.fill(x,28) for x in mat.index];mat.columns=[sh(x) for x in mat.columns];heat(ax,mat,title,'Mean predicted log-expression change',lim,8)
source(z,'V03_IRF1_TNK_gene_responses');source(pp,'V03_IRF1_pathway_responses');save(fig,'V03_Downstream_genes_pathways','Downstream genes and pathway responses','Fixed anchor: IRF1 in T/NK cells, retained from the original panel. Gene and pathway subsets are chosen by absolute predicted response.\nThe forced target is excluded. These are model-output summaries, not measured differential expression or enrichment p values.')
# V04 inferential checks and donor heterogeneity.
fig,axs=plt.subplots(2,2,figsize=(20,16));fig.subplots_adjust(top=.94,bottom=.13,hspace=.4,wspace=.4,left=.2,right=.95)
top=s[s.fold==0].nlargest(14,'mean_rescue').copy();top['label']=top.gene+' / '+top.celltype.map(sh);yy=np.arange(len(top));ax=axs[0,0]
ax.hlines(yy,top.null_low*100,top.null_high*100,color=grey,lw=4,alpha=.7,label='Matched TF 2.5–97.5% range');ax.scatter(top.null_median*100,yy,color=ink,marker='|',s=90,label='Matched median');ax.scatter(top.mean_rescue*100,yy,color=blue,s=40,label='Target mean');ax.set_yticks(yy,top.label,fontsize=9);ax.invert_yaxis();ax.axvline(0,color=ink,lw=.7);ax.set(title='A  Target response versus matched TF controls',xlabel='Predicted distance rescue (%)');ax.legend(frameon=False,fontsize=8,loc='lower right')
ax=axs[0,1];donorcolors={'FFA005':blue,'FFA007':orange,'FFA010':olive,'FFA011':'#AA6386'}
for i,(_,r) in enumerate(top.head(10).iterrows()):
 zz=d[(d.celltype==r.celltype)&(d.gene==r.gene)&(d.fold==0)].sort_values('donor');ax.plot(zz.relative_distance_rescue*100,np.full(len(zz),i),color=grey,lw=1)
 for _,rr in zz.iterrows():ax.scatter(rr.relative_distance_rescue*100,i,c=donorcolors[rr.donor],s=40,marker={'FFA005':'o','FFA007':'s','FFA010':'^','FFA011':'D'}[rr.donor])
ax.set_yticks(range(10),top.head(10).label,fontsize=9);ax.invert_yaxis();ax.axvline(0,color=ink,lw=.7);ax.set(title='B  Individual disease-donor responses',xlabel='Predicted distance rescue (%)');ax.legend(handles=[Line2D([0],[0],marker=m,color='none',markerfacecolor=donorcolors[g],markeredgecolor=donorcolors[g],label=g) for g,m in zip(donorcolors,['o','s','^','D'])],frameon=False,ncol=2,fontsize=8)
ax=axs[1,0]
for i,ct in enumerate(cts):
 zz=checks[checks.celltype==ct];ax.scatter(zz.relative_MSE_improvement*100,np.arange(len(zz))*.09-.135+i,color=blue,s=35);ax.plot([zz.relative_MSE_improvement.min()*100,zz.relative_MSE_improvement.max()*100],[i,i],c=blue,lw=1)
ax.axvline(0,color=ink,lw=.7);ax.set_yticks(range(8),[sh(x) for x in cts]);ax.set(title='C  Held-out observational reconstruction',xlabel='MSE improvement versus training-mean baseline (%)');ax.invert_yaxis()
sens=read(R/'10_virtual_KO/sensitivity_direction_comparison.tsv');sens=sens[sens.perturbation=='KO'].copy();sens['label']=sens.gene+' / '+sens.celltype.map(sh);mat=sens.pivot(index='label',columns='setting',values='mean_rescue_sensitivity')*100;heat(axs[1,1],mat,'D  Original one-factor sensitivity analyses','Predicted KO rescue (%)',fs=8)
source(sens,'V04_original_sensitivity');source(d,'V04_donor_responses');source(top,'V04_displayed_matched_comparisons');source(checks,'V04_reconstruction');save(fig,'V04_Controls_donors_robustness','Matched controls donor variation and robustness','Panels A–B display the largest positive mean KO responses, a descriptive selection. Matched pools retain the same TF across donors.\nAll 174 tested KO/OE comparisons remain nonsignificant after matched-TF FDR correction. Reconstruction evaluates observation, not intervention accuracy.')
# V05 network and compound integration, explicitly associative.
fig,axs=plt.subplots(2,2,figsize=(21,17));fig.subplots_adjust(top=.94,bottom=.13,hspace=.4,wspace=.38,left=.12,right=.96)
edges=read(D/'representative_network_edges.tsv.gz');e=edges[(edges.celltype=='T_NK')&edges.source.isin(['IRF1','STAT1','STAT4'])].copy();e=e.assign(magnitude=e.coefficient.abs()).sort_values('magnitude',ascending=False).head(20);tf=sorted(e.source.unique());end=sorted(set(e.target)-set(tf));pos={g:(0,i) for i,g in enumerate(tf)};pos.update({g:(1,i*(max(len(tf)-1,1))/max(len(end)-1,1)) for i,g in enumerate(end)});ax=axs[0,0]
for _,rr in e.iterrows():
 if rr.target not in pos:continue
 x1,y1=pos[rr.source];x2,y2=pos[rr.target];ax.plot([x1,x2],[y1,y2],c=blue if rr.coefficient>0 else orange,lw=.5+2*abs(rr.coefficient)/e.magnitude.max(),alpha=.65)
for g,(xx,yy) in pos.items():ax.scatter(xx,yy,s=130 if g in tf else 45,c=blue if g in tf else light,edgecolors=ink,lw=.6,zorder=3);ax.text(xx+(-.04 if xx==0 else .04),yy,g,ha='right' if xx==0 else 'left',va='center',fontsize=8)
ax.set_xlim(-.25,1.35);ax.set_ylim(-.12,max(len(tf)-1,1)+.12);ax.axis('off');ax.set_title('A  Fitted regulatory edges in one T/NK model',loc='left');ax.legend(handles=[Line2D([0],[0],c=blue,label='Positive coefficient'),Line2D([0],[0],c=orange,label='Negative coefficient')],loc='lower center',bbox_to_anchor=(.5,-.08),ncol=2,frameon=False,fontsize=8)
ali=read(D/'compound_KO_alignment_summary.tsv');ali['label']=ali.target+' / '+ali.celltype.map(sh);columns=ali.groupby('label').compound.nunique().sort_values(ascending=False,kind='stable').head(12).index;mat=ali[ali.label.isin(columns)].pivot(index='compound',columns='label',values='median_cosine').reindex(index=read(R/'12_virtual_drug/DrugReflector_top10.tsv').apply(lambda row: str(row.pert_iname).lower() if pd.notna(row.pert_iname) else row.compound_id,axis=1).tolist(),columns=columns);heat(axs[0,1],mat,'B  Compound and KO signature alignment','Median signed-signature cosine',1,8)
ax=axs[1,0];ctx=read(D/'compound_KO_alignment_contexts.tsv');ax.scatter(ctx.active_overlap,ctx.cosine,c=blue,s=16,alpha=.35);ax.axhline(0,c=ink,lw=.8);ax.set(title='C  Alignment and supporting gene overlap',xlabel='Active overlapping genes per LINCS context',ylabel='Drug–KO signature cosine')
gf=read(R/'08_deep_learning/geneformer_results/donor_perturbation_results.tsv');gf=gf[gf.group=='Disease'].groupby(['celltype','gene','mode']).control_similarity_change.mean().unstack();old=read(R/'10_virtual_KO/base_donor_summary.tsv').pivot(index=['celltype','gene'],columns='perturbation',values='mean_rescue');comp=old.join(gf);out=[]
for ix,rr in comp.iterrows():out.append(dict(label=ix[1]+' / '+sh(ix[0]),KO_agreement=int(np.sign(rr.KO)==np.sign(rr['delete'])),OE_agreement=int(np.sign(rr.OE)==np.sign(rr['rank_promote']))))
a2=pd.DataFrame(out).set_index('label');im=axs[1,1].imshow(a2,cmap=ListedColormap([light,blue]),vmin=0,vmax=1,aspect='auto');axs[1,1].set_yticks(range(len(a2)),a2.index);axs[1,1].set_xticks([0,1],['KO vs token deletion','OE vs rank promotion']);axs[1,1].set_title('D  Cross-model direction agreement in original contexts',loc='left',pad=12)
for i in range(len(a2)):
 for j in range(2):axs[1,1].text(j,i,'Agree' if a2.iloc[i,j] else 'Disagree',ha='center',va='center',color='white' if a2.iloc[i,j] else ink,fontsize=9)
source(ctx,'V05_LINCS_context_alignments');source(e,'V05_displayed_regulatory_edges');source(ali,'V05_compound_alignment');source(a2.reset_index(),'V05_original_cross_model_agreement');save(fig,'V05_Regulatory_compound_integration','Regulatory networks and cross-module comparisons','A: 20 largest absolute edges for the fixed IRF1/STAT1/STAT4 panel; first held-out T/NK model. Edges are fitted coefficients, not physical binding.\nB: 12 target–lineage contexts with greatest compound coverage; gray = unavailable. LINCS alignment is not target binding, efficacy or independent validation.\nD: original contexts only; expression propagation and embedding perturbation are different estimands. Rank promotion is not abundance OE.')
print('ALL FIVE FIGURES COMPLETE')
