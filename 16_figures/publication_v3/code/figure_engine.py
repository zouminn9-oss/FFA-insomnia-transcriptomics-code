from pathlib import Path
import os
import json,textwrap,sys,math,warnings,re
import numpy as np,pandas as pd,networkx as nx
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,ListedColormap
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib import font_manager
O=Path(os.environ.get('FFA_INSOMNIA_WORKSPACE', Path(__file__).resolve().parents[3])) / '16_figures/publication_v3'
BLUE='#0072B2';ORANGE='#D55E00';TEAL='#009E73';GOLD='#E69F00';PINK='#CC79A7';INK='#253341';GRAY='#9DA8B2';LIGHT='#E8EDF1'
COLORS={'Disease':ORANGE,'Control':GRAY,'Up':ORANGE,'Down':BLUE,'Other':'#CFD5DA','Discordant':PINK,'Supported':BLUE}
CT={'Endothelial':BLUE,'Epithelial':ORANGE,'Fibroblast':TEAL,'Hair shaft/IRS':GOLD,'Myeloid':PINK,'Melanocyte':'#56B4E9','Pericyte/SMC':'#7A6A53','Sweat_gland':'#6D6D6D','T/NK':'#A64B69'}
SEM=[BLUE,ORANGE,TEAL,GOLD,PINK,'#56B4E9','#7A6A53','#6D6D6D','#A64B69']
cm=LinearSegmentedColormap.from_list('signed',[ORANGE,'#FFFFFF',BLUE]);cm.set_bad(LIGHT)
seq=LinearSegmentedColormap.from_list('magnitude',['#FFFFFF',BLUE]);seq.set_bad(LIGHT)
fontpath=Path(os.environ.get('FFA_INSOMNIA_ARIAL_FONT', 'Arial.ttf'))
if fontpath.exists():font_manager.fontManager.addfont(str(fontpath))
plt.rcParams.update({'font.family':'Arial' if fontpath.exists() else 'DejaVu Sans','font.size':7.5,'axes.labelsize':8,'axes.titlesize':8.5,'axes.titleweight':'bold','xtick.labelsize':7.5,'ytick.labelsize':7.5,'legend.fontsize':7.5,'text.color':INK,'axes.labelcolor':INK,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'lines.linewidth':1,'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
def wrap(s,n=26):return textwrap.fill(str(s).replace('_',' '),n,break_long_words=False)
def pal(g,i):return COLORS.get(str(g),CT.get(str(g),SEM[i%len(SEM)]))
def labels(ax,s):
 if s.get('xlabel'):ax.set_xlabel(wrap(s['xlabel'],42))
 if s.get('ylabel'):ax.set_ylabel(wrap(s['ylabel'],33))
def draw(ax,s,width=3):
 d=pd.read_csv(O/s['source']);kind=s['kind'];ax.set_title(wrap(s['title'],45 if width>4 else 29),loc='left',pad=17)
 if kind=='scatter':
  d=d.dropna(subset=['x','y']);group=s.get('group');groups=list(d[group].dropna().unique()) if group else ['all']
  if group=='group':groups=sorted(groups,key=lambda g:0 if g=='Other' else 1)
  for i,g in enumerate(groups):
   z=d[d[group]==g] if group else d
   if s.get('umap'):size=.25;alpha=.5
   else:size=3 if len(z)>1000 else 9;alpha=.5 if len(z)>1000 else .85
   ax.scatter(z.x,z.y,s=size,color=pal(g,i),alpha=alpha,rasterized=True,label=('Top 10' if g=='Supported' else 'Other compounds') if s['key']=='drug_scatter' else ('Replicated' if g=='Supported' else 'Not replicated') if s['key']=='replication' else shlabel(g),edgecolors='none',marker=['o','s','^','D','v','P','X','<','>'][i%9] if len(z)<1000 else 'o')
  if group:
   if s.get('umap') and group=='lineage':
    for i,g in enumerate(groups):
     z=d[d[group]==g];ax.text(z.x.median(),z.y.median(),{'Endothelial':'Endo','Epithelial':'Epi','Fibroblast':'Fib','Hair shaft/IRS':'Hair/IRS','Melanocyte':'Mel','Pericyte/SMC':'SMC','Sweat_gland':'SG'}.get(g,g),fontsize=7.5,ha='center',va='center',bbox=dict(facecolor='white',edgecolor='none',alpha=.82,pad=.4))
   else:ax.legend(frameon=False,markerscale=1.7,ncol=2,loc='best',handletextpad=.3,columnspacing=.6)
  if s.get('zero'):
   ax.axhline(0,c=GRAY,lw=.55,zorder=0);ax.axvline(0,c=GRAY,lw=.55,zorder=0)
  if s.get('volcano'):
   ax.axhline(1,c=INK,ls=':',lw=.6);ax.axvline(-.5,c=INK,ls=':',lw=.6);ax.axvline(.5,c=INK,ls=':',lw=.6)
  if s.get('log'):ax.set_xscale('log');ax.set_yscale('log')
  if s.get('umap'):ax.set_xticks([]);ax.set_yticks([]);ax.set_aspect('equal',adjustable='box')
  if 'label' in d and s['key']!='drug_scatter':
   z=d[d.label.notna() & (d.label.astype(str)!='')]
   for i,r in enumerate(z.head(4).itertuples()):
    if s['key'] in ['concordance','replication']:ax.annotate(r.label,(r.x,r.y),xytext=(.70,.93-i*.12),textcoords='axes fraction',fontsize=7.5,arrowprops=dict(arrowstyle='-',lw=.5,color=INK))
    else:ax.annotate(wrap(r.label,18),(r.x,r.y),xytext=(5,9+12*(i%2)),textcoords='offset points',fontsize=7.5,arrowprops=dict(arrowstyle='-',lw=.5,color=INK))

 elif kind=='heat':
  mat=d.set_index('label');mat=mat.apply(pd.to_numeric,errors='coerce')
  if len(mat)>32:mat=mat.T
  vals=mat.values;limit=s.get('limits');limit=([0,1] if s.get('binary') else limit);limit=([0,max(np.nanmax(vals),1e-9)] if limit is None and s.get('sequential') else limit);limit=limit or [-max(np.nanmax(abs(vals)),1e-9),max(np.nanmax(abs(vals)),1e-9)]
  cmap=ListedColormap([LIGHT,BLUE]) if s.get('binary') else seq if s.get('sequential') else cm
  im=ax.imshow(vals,cmap=cmap,vmin=limit[0],vmax=limit[1],aspect='auto',interpolation='nearest')
  ax.set_yticks(range(len(mat)),[wrap(x,25 if width>4 else 19) for x in mat.index]);ax.set_xticks(range(len(mat.columns)),[wrap(x,18) for x in mat.columns],rotation=90 if len(mat.columns)>8 else 45,ha='center' if len(mat.columns)>8 else 'right')
  if s.get('hide_x') or s.get('hide_ticks'):ax.set_xticks([])
  if s.get('hide_ticks'):ax.set_yticks([])
  if 'boundary' in s:ax.axvline(s['boundary'],c=INK,lw=1)
  if s.get('annotate'):
   for i in range(len(mat)):
    for j in range(len(mat.columns)):
     if np.isfinite(vals[i,j]):ax.text(j,i,f'{vals[i,j]:g}',ha='center',va='center',fontsize=7.5,color='white' if vals[i,j]>(limit[1]+limit[0])/2 else INK)
  if not s.get('binary'):
   cb=ax.figure.colorbar(im,ax=ax,fraction=.035,pad=.025,shrink=.75);cb.ax.tick_params(labelsize=7.5,width=.5,length=2)
 elif kind in ['lollipop','enrich','matched','interval']:
  yy=np.arange(len(d));values=d.value
  if kind in ['matched','interval']:
   ax.hlines(yy,d.low,d.high,color=GRAY,lw=3 if kind=='matched' else 1)
   if kind=='matched':ax.scatter(d['median'],yy,marker='|',color=INK,s=25)
   ax.scatter(values,yy,s=15,color=BLUE,zorder=3)
  else:
   ax.hlines(yy,0,values,color=GRAY,lw=.8)
   if kind=='enrich':ax.scatter(values,yy,s=12+3*np.sqrt(d.size_value),c=np.where(d.padj<.05,BLUE,GRAY));ax.axvline(-np.log10(.05),ls=':',c=INK,lw=.6)
   else:ax.scatter(values,yy,c=BLUE,s=15)
  ax.set_yticks(yy,[wrap(re.sub(r' \(GO:\d+\)$','',str(v)).replace('Positive Regulation','Positive reg.').replace('Positive regulation','Positive reg.'),34 if width>4 else 27) for v in d.label]);ax.invert_yaxis();ax.axvline(0,c=INK,lw=.5)
  if 'limits' in s:ax.set_xlim(*s['limits'])
  if kind=='lollipop' and len(d)<=6:
   for i,v in enumerate(values):ax.annotate(f'{v:.3g}',(v,i),xytext=(4,0),textcoords='offset points',va='center',fontsize=7.5)
  ax.margins(x=.16,y=.08)
 elif kind=='paired':
  yy=np.arange(len(d));ax.hlines(yy,d.x,d.y,color=GRAY,lw=.8);a,b=s.get('pair_labels',['FFA','Insomnia']);ax.scatter(d.x,yy,c=ORANGE,s=16,label=a);ax.scatter(d.y,yy,c=BLUE,s=16,marker='s',label=b);ax.set_yticks(yy,[wrap(v,29 if width>4 else 20) for v in d.label]);ax.set_ylim(len(d)-.5,-max(1.2,len(d)*.12));ax.legend(frameon=False,ncol=2,loc='upper right',handletextpad=.3,columnspacing=.5)
  if s.get('hide_y'):ax.set_yticks([])
 elif kind=='line':
  for i,(g,z) in enumerate(d.groupby('group',sort=False)):
   z=z.sort_values('x');color=CT.get(g,SEM[i%len(SEM)]);ax.plot(z.x,z.y,marker=['o','s','^'][i%3],markersize=3,color=color,label=g)
   if 'low' in z:ax.fill_between(z.x,z.low,z.high,color=color,alpha=.12)
  ax.axhline(0,c=GRAY,lw=.5);ax.legend(frameon=False,ncol=1,loc='upper right' if s['key']=='dose' else 'best');ax.set_xticks(sorted(d.x.unique()))
 elif kind=='box':
  cats=list(d.category.unique());groups=list(d['group'].unique());offset=np.linspace(-.16,.16,len(groups))
  for j,g in enumerate(groups):
   for i,c in enumerate(cats):
    z=d[(d.category==c)&(d['group']==g)].value.dropna();pos=i+offset[j]
    if len(z):
     ax.boxplot([z],positions=[pos],widths=.24,showfliers=False,patch_artist=True,boxprops=dict(facecolor='white',edgecolor=pal(g,j),lw=.7),medianprops=dict(color=pal(g,j)),whiskerprops=dict(color=pal(g,j),lw=.6),capprops=dict(color=pal(g,j),lw=.6))
     ax.scatter(pos+np.linspace(-.055,.055,len(z)),z,c=pal(g,j),s=10,marker='o' if j==0 else 's',zorder=3)
  ax.set_xticks(range(len(cats)),[wrap(c,15) for c in cats],rotation=60 if len(cats)>3 else 0,ha='right' if len(cats)>3 else 'center');ax.legend(handles=[Line2D([],[],marker='o' if j==0 else 's',color=pal(g,j),lw=0,label=g,markersize=3) for j,g in enumerate(groups)],frameon=False,ncol=2,loc='best')
 elif kind=='cohort':
  for i,r in enumerate(d.itertuples()):
   for j,col,color in [(0,'Disease',ORANGE),(1,'Control',GRAY)]:
    n=getattr(r,col);ax.scatter(j,i,c=color,s=18+3*n);ax.text(j,i,str(n),ha='center',va='center',fontsize=7.5,color='white' if n>15 else INK)
   ax.text(2,i,r.tissue+'\n'+r.type,ha='center',va='center',fontsize=7.5)
  ax.set_yticks(range(len(d)),d.label);ax.set_ylim(len(d)-.4,-.6);ax.set_xlim(-.5,2.7);ax.set_xticks([0,1,2],['Cases','Controls','Tissue / type']);ax.tick_params(axis='x',length=0);ax.set_xlabel('Biological donor counts')
 elif kind=='composition':
  p=d.pivot(index='donor',columns='lineage',values='fraction').fillna(0);bottom=np.zeros(len(p))
  for i,c in enumerate(p):ax.bar(range(len(p)),p[c],bottom=bottom,color=CT.get(c,SEM[i%9]),width=.85,label=c);bottom+=p[c].values
  ax.set_xticks(range(len(p)),p.index,rotation=60,ha='right');ax.set_ylabel('Recovered-cell fraction');ax.set_ylim(0,1);ax.legend(frameon=False,ncol=3,loc='upper center',bbox_to_anchor=(.5,-.45),fontsize=7.5,columnspacing=.5,handlelength=.8)
 elif kind=='dot':
  rows=list(d.row.unique());cols=list(d.col.unique())
  for z in d.itertuples():
   x=cols.index(z.col);y=rows.index(z.row)
   if not np.isfinite(z.value):ax.scatter(x,y,marker='x',s=12,c=GRAY,lw=.6)
   else:im=ax.scatter(x,y,s=3+55*z.size_value,c=[z.value],cmap=cm,vmin=-2,vmax=2,edgecolors=INK,linewidths=.25)
  ax.set_xticks(range(len(cols)),cols,rotation=60,ha='right');ax.set_yticks(range(len(rows)),[wrap(x,18) for x in rows]);ax.invert_yaxis();ax.figure.colorbar(im,ax=ax,fraction=.035,pad=.025,shrink=.7)
 elif kind=='network':
  G=nx.from_pandas_edgelist(d,'source','target',edge_attr='weight');G.remove_edges_from(nx.selfloop_edges(G))
  if s.get('bipartite'):
   left=list(d.source.unique());right=list(d.target.unique());pos={g:(0,i/max(1,len(left)-1)) for i,g in enumerate(left)};pos.update({g:(1,i/max(1,len(right)-1)) for i,g in enumerate(right)})
  else:pos=nx.spring_layout(G,seed=20260929,k=1/np.sqrt(max(len(G),1)),iterations=150)
  nx.draw_networkx_edges(G,pos,ax=ax,width=.5,alpha=.5,edge_color=GRAY);nx.draw_networkx_nodes(G,pos,ax=ax,node_size=[15+4*G.degree(x) for x in G],node_color=[ORANGE if x in s.get('highlight',[]) else BLUE for x in G],linewidths=.3,edgecolors='white')
  if s.get('bipartite'):
   for g,(x,y) in pos.items():ax.text(x+(-.04 if x==0 else .04),y,wrap(g,18),ha='right' if x==0 else 'left',va='center',fontsize=7.5)
   ax.set_xlim(-1.0,1.5)
  else:
   lab=sorted(G,key=lambda x:G.degree(x),reverse=True)[:5];lab=list(dict.fromkeys(lab+[g for g in s.get('highlight',[]) if g in G]))
   for side in [-1,1]:
    chosen=sorted([g for g in lab if (pos[g][0]<0)==(side<0)],key=lambda g:pos[g][1])
    for g,y in zip(chosen,np.linspace(-1,1,len(chosen))):ax.annotate(g,pos[g],xytext=(side*1.3,y),textcoords='data',ha='right' if side<0 else 'left',va='center',fontsize=7.5,arrowprops=dict(arrowstyle='-',lw=.5,color=GRAY))
   ax.set_xlim(-2,2);ax.set_ylim(-1.25,1.25)

  ax.margins(.16);ax.axis('off')
 elif kind=='flow':
  ax.axis('off');n=len(d)
  wide=width>4
  positions=[(.16,.77),(.5,.77),(.84,.77),(.84,.25),(.5,.25),(.16,.25)] if wide and n==6 else [(.5,1-(i+.5)/n) for i in range(n)]
  for i,r in enumerate(d.itertuples()):
   x,y=positions[i];txt=wrap(r.label,25 if wide else 37)
   if wide:ax.text(x,y,txt,ha='center',va='center',fontsize=7.5,transform=ax.transAxes,bbox=dict(facecolor='white',edgecolor=GRAY,boxstyle='square,pad=.25',lw=.6))
   else:
    ax.scatter([.03],[y],s=17,c=BLUE if not s.get('hypothesis') or i<4 else GRAY,transform=ax.transAxes,zorder=3)
    ax.text(.10,y,txt,ha='left',va='center',fontsize=7.5,transform=ax.transAxes)
   if i<n-1:
    xx,yy=positions[i+1];dx,dy=xx-x,yy-y
    if not wide:x=xx=.03;dx=0
    ax.annotate('',xy=(xx-.25*dx,yy-.28*dy),xytext=(x+.27*dx,y+.3*dy),xycoords='axes fraction',arrowprops=dict(arrowstyle='->',lw=.7,linestyle='--' if s.get('hypothesis') and i>=3 else '-',color=INK))
 labels(ax,s)
 if s['key'] in ['kooe','KO_null','OE_null']:
  ax.set_title(wrap(s['title'],45 if width>4 else 29)+'\n4 donors; min matched FDR = 0.819',loc='left',pad=17,fontsize=8)
 if s['key']=='drug_comparator':
  ax.text(.02,.97,s['note'].replace('; ','\n'),transform=ax.transAxes,va='top',fontsize=7.5,bbox=dict(facecolor='white',edgecolor='none',alpha=.85,pad=1))
 if s['key']=='pb_effect':
  ax.set_xlabel('log2FC; no candidate BH FDR < 0.05',fontsize=7.5)
 if kind=='heat' and not s.get('binary'):
  unit='FDR' if s['key']=='pb_fdr' else 'n' if s['key'] in ['ko_coverage','eligibility','gf_balance'] else 'Δlog' if s['key'] in ['downstream','pathways','KO_path','OE_path'] else '%' if s['key'] in ['KO_all','OE_all','sensitivity'] else 'z' if 'heat' in s['key'] else 'cosine' if s['key']=='drug_alignment' else 'log rank' if s['key']=='drug_control' else ''
  if unit:cb.ax.set_title(unit,fontsize=7.5,pad=5)
 return d

def shlabel(g):return 'Not selected' if g=='Other' else str(g)
def format_panel(ax,s,width):
 draw(ax,s,width)
 # Uniform letters sit above the plotting frame, never on data.
 ax.annotate(s['letter'],xy=(0,1),xycoords='axes fraction',xytext=(-17,17),textcoords='offset points',fontweight='bold',fontsize=11,ha='right',va='bottom')
 # Detailed interpretation and source citations belong in complete legends.

def export_fig(fig,folder,name,dpi=600):
 folder.mkdir(exist_ok=True,parents=True)
 for ext in ['pdf','svg','png','tiff']:
  kwargs={'dpi':dpi if ext=='tiff' else 160 if ext=='png' else 300}
  if ext=='tiff':kwargs['pil_kwargs']={'compression':'tiff_lzw'}
  fig.savefig(folder/f'{name}.{ext}',**kwargs)

def run(name):
 spec=json.loads((O/name/'spec.json').read_text());n=len(spec);supp='S' in name
 # Two-column composition with a larger evidence panel, not a repeated 2x2 grid.
 if n==9:
  slots=[(0,0,1,1),(0,1,1,1),(1,0,1,1),(1,1,1,1),(2,0,1,1),(2,1,1,1),(3,0,1,2),(4,0,1,1),(4,1,1,1)];nr=5
 elif n==7 and name in ['Figure1']:
  slots=[(0,0,1,2),(1,0,1,1),(1,1,1,1),(2,0,1,1),(2,1,1,1),(3,0,1,1),(3,1,1,1)];nr=4
 elif n==7 and name in ['Figure5','Figure7']:
  slots=[(0,0,1,1),(0,1,2,1),(1,0,1,1),(2,0,1,1),(2,1,1,1),(3,0,1,1),(3,1,1,1)];nr=4
 elif n==7:
  slots=[(0,0,1,1),(0,1,1,1),(1,0,1,2),(2,0,1,1),(2,1,1,1),(3,0,1,1),(3,1,1,1)];nr=4
 else:slots=[(i//2,i%2,1,1) for i in range(n)];nr=math.ceil(n/2)
 h=nr*(4.15 if name in ['FigureS9','FigureS10'] else 3.55 if name=='FigureS6' else 2.75)+.4
 fig=plt.figure(figsize=(180/25.4,h),layout='constrained');fig.get_layout_engine().set(w_pad=.07,h_pad=.16,wspace=.13,hspace=.12);gs=fig.add_gridspec(nr,2)
 for s,(row,col,rs,cs) in zip(spec,slots):
  slot=gs[row:row+rs,col:col+cs];ax=fig.add_subplot(slot.subgridspec(1,1)[0,0] if name=='Figure6' else slot);format_panel(ax,s,6 if cs==2 else 3)
 fig.suptitle(name+'  |  '+('Exploratory evidence' if not supp else 'Supplementary evidence'),fontsize=10,fontweight='bold',x=.015,ha='left')
 fig.canvas.draw();export_fig(fig,O/'double_column',name);plt.close(fig)
 # 85-mm compatible pages; one panel per page prevents undersized typography.
 out=O/'single_column'/name;out.mkdir(parents=True,exist_ok=True)
 with PdfPages(out/f'{name}.pdf') as pdf:
  for s in spec:
   df=pd.read_csv(O/s['source']);height=4.5 if (s['kind']=='heat' and max(df.shape)>18) or s['kind'] in ['network','flow','composition'] else 3.65
   f,ax=plt.subplots(figsize=(85/25.4,height),layout='constrained');f.get_layout_engine().set(w_pad=.08,h_pad=.2);format_panel(ax,s,3);f.suptitle(name,fontsize=9,x=.025,ha='left');f.canvas.draw();pdf.savefig(f)
   for ext in ['svg','tiff']:
    f.savefig(out/f'{name}{s["letter"]}.{ext}',dpi=600 if ext=='tiff' else 300,**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
   plt.close(f)
 print('EXPORTED',name,n,'panels',flush=True)
if __name__=='__main__':run(sys.argv[1])
