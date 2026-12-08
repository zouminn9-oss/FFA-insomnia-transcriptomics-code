from pathlib import Path
import os
import pandas as pd,json
R=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[1]));O=R/'17_tables';O.mkdir(exist_ok=True)
def read(p):return pd.read_csv(R/p,sep='\t')
def table(name,df,source):
 df=df.copy();df.columns=[str(c) for c in df.columns];return {'name':name,'source':source,'columns':df.columns.tolist(),'rows':json.loads(df.to_json(orient='values',double_precision=15))}
cohorts=pd.DataFrame([
 ['GSE186075','FFA discovery',36,12,'Scalp','Raw counts','edgeR; annotation strata','Shared controls with LPP'],
 ['GSE208668','Insomnia discovery',17,25,'PBMC','Processed microarray','limma; age and sex','Recruitment source confounded with diagnosis'],
 ['GSE125733','FFA replication and initial discovery',7,7,'Scalp','Normalized RNA-seq','limma trend','Already inspected in initial null analysis'],
 ['GSE314972','FFA single-cell',4,4,'Scalp','Filtered10x counts','Donor pseudobulk','33522 retained cells; no significant candidate-celltype replication'],
 ['GSE97356','Initial PTSD discovery',81,201,'Blood','Raw counts','edgeR','42 past PTSD excluded'],
 ['GSE81761','Initial PTSD replication',39,27,'Blood','GCRMA microarray','limma; age and sex','Baseline only'],
 ['GSE39653','MDD contingency',21,24,'Blood','Microarray raw intensity','neqc and limma','1 shared gene;0 family-gate genes'],
 ['GSE328018','Bipolar contingency',10,13,'Choroid plexus','Raw counts','edgeR','0 shared genes'],
 ['GSE186075','LPP contingency',30,12,'Scalp','Raw counts','edgeR; annotation strata','Same12 controls as FFA']
],columns=['Accession','Role','Cases','Controls','Tissue','Input','Model','Limitation']);cohorts['Source_URL']='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+cohorts.Accession;cohorts.to_csv(O/'dataset_summary.tsv',sep='\t',index=False)
old=read('00_audit/dataset_inventory_original.tsv') if (R/'00_audit/dataset_inventory_original.tsv').exists() else read('00_audit/dataset_matrix.tsv');old.to_csv(R/'00_audit/dataset_inventory_original.tsv',sep='\t',index=False);old=old.merge(cohorts.groupby('Accession').agg(analysis_roles=('Role',lambda v:'; '.join(v)),case_counts=('Cases',lambda v:'; '.join(map(str,v))),control_counts=('Controls',lambda v:'; '.join(map(str,v))),limitations=('Limitation',lambda v:'; '.join(v))).reset_index(),left_on='accession',right_on='Accession',how='left');old.to_csv(R/'00_audit/dataset_matrix.tsv',sep='\t',index=False)
summary=json.loads((R/'05_shared_DEG/FFA_insomnia/summary.json').read_text());summary=pd.DataFrame([(k,v) for k,v in summary.items()],columns=['Metric','Value']);targets=read('17_tables/priority_gene_evidence.tsv');targetcols=['gene','logFC_hair','FDR_hair','logFC_psych','FDR_psych','six_pair_gene_FDR','logFC','validation_candidate_FDR','degree','DL_mean_context_shift_percentile','sc_min_candidate_FDR','evidence_tier'];path=read('06_enrichment/results/MSigDB_Hallmark_2020_shared_GSEA.tsv');path=path[path.shared_strict][['pathway','NES_hair','padj_hair','NES_psych','padj_psych']];dr=read('12_virtual_drug/DrugReflector_top10.tsv');drcols=['compound_id','pert_iname','aggregate_rank','hair_rank','shared_rank','bootstrap_rank_low','bootstrap_rank_high','bootstrap_top10_frequency','fold_aggregate_rank_sd']
main=[table('Datasets',cohorts,'GEO accession URLs in final column'),table('Overlap',summary,'05_shared_DEG/FFA_insomnia/summary.json'),table('Candidate evidence',targets[targetcols],'Independent modules; not a validated target score'),table('Shared pathways',path,'Both disease FDR<0.05 and concordant NES'),table('Virtual donor effects',read('10_virtual_KO/base_donor_summary.tsv'),'Four disease donors; exact tests'),table('Virtual composite',read('17_tables/VirtualPerturbationScore.tsv'),'PRIORITIZATION_FORMULAS.md; descriptive post-result composite'),table('Top compounds',dr[drcols],'DrugReflector; conditional200 donor bootstrap; not treatments')]
supp=[]
files=[('FFA full statistics','14_validation/hair_strata/ranked_statistics.tsv'),('Insomnia full statistics','15_statistics/contingency/insomnia/ranked_statistics.tsv'),('Common tested genes','05_shared_DEG/FFA_insomnia/common_gene_statistics.tsv'),('Shared concordant','05_shared_DEG/FFA_insomnia/Shared_Concordant.tsv'),('Shared discordant','05_shared_DEG/FFA_insomnia/Shared_Discordant.tsv'),('Six pair summary','15_statistics/contingency/pair_screen_summary.tsv'),('Hair replication','14_validation/FFA_insomnia_hair_replication.tsv'),('Full covariate sensitivity','15_statistics/insomnia_full_covariates/shared_gene_sensitivity.tsv'),('PPI centrality','07_PPI/centrality_all_shared_genes.tsv'),('All candidate priority','17_tables/all_shared_integrated_priority.tsv'),('Shared sc pseudobulk','09_single_cell/pseudobulk/shared_gene_localization_DE.tsv'),('Donor cell counts','09_single_cell/donor_celltype_counts.tsv'),('Geneformer gene contexts','08_deep_learning/geneformer_results/all_shared_gene_contextual_priority.tsv'),('Geneformer donor responses','08_deep_learning/geneformer_results/donor_perturbation_results.tsv'),('GRN donor responses','10_virtual_KO/base_donor_rescue.tsv'),('GRN sensitivity','10_virtual_KO/sensitivity_donor_summary.tsv'),('Matched TF null','10_virtual_KO/matched_TF_10000_resampling.tsv'),('GRN reconstruction','10_virtual_KO/base_reconstruction.tsv'),('Virtual pathways','10_virtual_KO/predicted_pathway_changes.tsv'),('Shared regulons','13_regulon/shared_TF_regulon_scores.tsv'),('Immune correlations','13_regulon/immune/target_immune_correlations.tsv'),('Full compound library','12_virtual_drug/DrugReflector_LINCS_comparison.tsv')]
for name,f in files:supp.append(table(name,read(f),f))
ora=[];gsea=[]
for f in sorted((R/'06_enrichment/results').glob('*')):
 if f.name.startswith('._') or f.suffix!='.tsv':continue
 if '_ORA_' in f.name:
  d=pd.read_csv(f,sep='\t');d.insert(0,'analysis',f.stem);ora.append(d)
 elif f.name.endswith('_shared_GSEA.tsv'):
  d=pd.read_csv(f,sep='\t');d.insert(0,'library',f.stem.replace('_shared_GSEA',''));gsea.append(d)
supp.extend([table('All ORA terms',pd.concat(ora,ignore_index=True),'06_enrichment/results; full tested terms'),table('All pathway comparisons',pd.concat(gsea,ignore_index=True),'06_enrichment/results; all measured shared pathway terms')])
for side in ['hair','psych']:
 d=[]
 for method in ['xCell','MCPcounter']:
  z=read(f'13_regulon/immune/{side}_{method}_group_comparison.tsv');z.insert(0,'method',method);d.append(z)
 supp.append(table(side+' immune scores',pd.concat(d,ignore_index=True),'13_regulon/immune; covariate-adjusted contrasts'))
notes=pd.DataFrame([['Missing values','Blank numeric cells mean unavailable, not zero.'],['Static result tables','Scientific statistics calculated by the retained R/Python scripts; no hidden Excel recomputation.'],['Primary cutoff','FDR<0.10 and absolute log2FC>=0.5; strict FDR<0.05.'],['Selection','Exploratory FFA-insomnia after preserved null FFA-PTSD analysis.'],['Causal boundary','Separate cohorts and cross-tissue expression; no causal or clinical efficacy inference.'],['Virtual null','Same null TF across donors; finite unique-TF p values,10000 resamples for display.'],['Full responses','Baseline and predicted donor-mean transcriptomes remain in10_virtual_KO/base_downstream_responses.tsv.gz.'],['Citation sources','GEO URLs, source/checkpoint manifests and verified reference table accompany the workbooks.']],columns=['Item','Definition'])
main.append(table('Methods and definitions',notes,'Supplementary Methods'));supp.append(table('Methods and definitions',notes,'Supplementary Methods'))
for name,tables in [('main_tables',main),('supplementary_tables',supp)]:
 (O/f'{name}.json').write_text(json.dumps(tables,ensure_ascii=False,allow_nan=False));print(name,len(tables),'sheets',sum(len(t['rows']) for t in tables),'rows')
