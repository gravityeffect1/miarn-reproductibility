from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from sklearn.metrics import roc_curve,roc_auc_score,balanced_accuracy_score
ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'results'/'revised'; B=ROOT/'results'/'baseline'; F=ROOT/'figures'; F.mkdir(exist_ok=True)
plt.rcParams.update({'figure.facecolor':'#101827','axes.facecolor':'#101827','axes.edgecolor':'#516176','axes.labelcolor':'#dbe6f5','xtick.color':'#b9c9de','ytick.color':'#b9c9de','text.color':'#edf5ff','font.family':'DejaVu Sans','font.size':10,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,'grid.color':'#34445c','grid.alpha':.45,'svg.fonttype':'none'})
cyan='#43e2d0'; coral='#ff8b93'; violet='#ad91ff'; blue='#62a9ff'; gold='#ffd17c'
def save(fig,name):
    fig.tight_layout(pad=2); fig.savefig(F/(name+'.png'),dpi=280,bbox_inches='tight'); fig.savefig(F/(name+'.svg'),bbox_inches='tight'); plt.close(fig)
p=pd.read_csv(R/'external_predictions.csv'); b=pd.read_csv(B/'external_GSE38167_predictions.csv'); b['prediction']=(b.probability>=.5).astype(int)
series=[('Original baseline',b,blue),('Literature-guided',p[p.arm=='literature'],violet),('Data-driven',p[p.arm=='data_driven'],cyan)]
# Paired median rank effect heatmap, not raw expression.
a=pd.read_csv(R/'paired_development.csv').merge(pd.read_csv(R/'paired_external.csv'),on='annotation',suffixes=('_dev','_ext')).sort_values('median_rank_difference_dev')
v=a[['median_rank_difference_dev','median_rank_difference_ext']].to_numpy(); lim=np.abs(v).max(); cmap=LinearSegmentedColormap.from_list('rna',[coral,'#202b42',cyan]); fig,ax=plt.subplots(figsize=(7,8)); im=ax.imshow(v,cmap=cmap,norm=TwoSlopeNorm(vmin=-lim,vcenter=0,vmax=lim),aspect='auto'); ax.set_xticks([0,1],['GSE45666 · 15 pairs','GSE38167 · 21 pairs']); ax.set_yticks(range(len(a)),a.annotation.str.replace('hsa-mir-','miR-',regex=False));
for i in range(len(a)):
 for j,k in enumerate(['q_dev','q_ext']):
  ax.text(j,i,f'{v[i,j]:+.3f}'+(' *' if a.iloc[i][k]<.05 else ''),ha='center',va='center',color='#101827' if abs(v[i,j])>lim*.65 else '#ffffff',fontsize=9)
ax.set_title('Paired molecular rank shifts\nTumour minus adjacent normal · * FDR q < 0.05',loc='left',pad=18); fig.colorbar(im,ax=ax,label='Median paired rank difference',shrink=.65); save(fig,'09_paired_rank_heatmap')
c=pd.read_csv(R/'data_driven_coefficients.csv').sort_values('coefficient'); fig,ax=plt.subplots(figsize=(8,10)); y=np.arange(len(c)); colors=np.where(c.coefficient>0,cyan,coral); ax.hlines(y,0,c.coefficient,color=colors,lw=2,alpha=.7); ax.scatter(c.coefficient,y,c=colors,s=55,edgecolors='#101827',linewidth=.6,zorder=3); ax.axvline(0,color='#899bb4',lw=1); ax.set_yticks(y,c.annotation.str.replace('hsa-mir-','miR-',regex=False)); ax.set_xlabel('Standardised logistic regression coefficient'); ax.set_title('30-feature molecular signature\nDirection and magnitude of fitted associations',loc='left',pad=16); ax.grid(axis='x'); save(fig,'10_signature_lollipop')
z=p[p.arm=='data_driven'].pivot(index='group',columns='label',values='probability').dropna(); z=z.assign(delta=z[1]-z[0]).sort_values('delta'); fig,ax=plt.subplots(figsize=(9,8)); y=np.arange(len(z)); cols=plt.cm.viridis(np.linspace(.25,.95,len(z))); ax.hlines(y,z[0],z[1],color=cols,lw=2.8,alpha=.85); ax.scatter(z[0],y,c=blue,s=46,label='Adjacent normal',zorder=3); ax.scatter(z[1],y,c=coral,s=46,label='Tumour',zorder=3); ax.axvline(.25,color=gold,ls='--',label='Development threshold'); ax.set_yticks(y,z.index); ax.set_xlabel('Predicted tumour score'); ax.set_title(f'Within-patient score landscape\n{(z.delta>0).sum()}/{len(z)} tumour scores above matched normal',loc='left',pad=16); ax.legend(loc='lower right',facecolor='#101827',labelcolor='white'); ax.grid(axis='x'); save(fig,'11_patient_score_landscape')
fig,ax=plt.subplots(figsize=(8,5.5));
for name,z,col in series:
 x,y,_=roc_curve(z.label,z.probability); ax.step(x,y,where='post',color=col,lw=2.6,label=f'{name}  ·  {roc_auc_score(z.label,z.probability):.3f}');
ax.plot([0,1],[0,1],ls='--',color='#66788f'); ax.set(xlim=(0,1),ylim=(0,1.04),xlabel='False positive rate',ylabel='True positive rate'); ax.set_title('Cross-cohort discrimination\nGSE38167 · 54 specimens',loc='left',pad=16); ax.grid(); ax.legend(loc='lower right',facecolor='#101827',labelcolor='white'); save(fig,'12_roc_neon')
fig,ax=plt.subplots(figsize=(10,5.6)); x=np.arange(4)
for i,(name,z,col) in enumerate(series):
 y=z.label.to_numpy(); h=z.prediction.to_numpy(); vals=[roc_auc_score(y,z.probability),balanced_accuracy_score(y,h),h[y==1].mean(),1-h[y==0].mean()]; bars=ax.bar(x+(i-1)*.24,vals,.21,color=col,label=name); ax.bar_label(bars,fmt='%.2f',fontsize=8,padding=3)
ax.set_xticks(x,['AUROC','Balanced accuracy','Sensitivity','Specificity']); ax.set_ylim(0,1.18); ax.set_ylabel('Score'); ax.set_title('External performance at fixed thresholds',loc='left',pad=16); ax.legend(loc='upper center',ncol=3,facecolor='#101827',labelcolor='white',fontsize=9); ax.grid(axis='y'); ax.set_axisbelow(True); save(fig,'13_performance_neon')
n=pd.read_csv(B/'null_random_panels.csv').random_panel_auc; observed=roc_auc_score(b.label,b.probability); fig,ax=plt.subplots(figsize=(8,5)); counts,edges,patches=ax.hist(n,bins=22,edgecolor='#101827');
for j,patch in enumerate(patches): patch.set_facecolor(plt.cm.plasma(.15+.7*j/max(1,len(patches)-1)))
ax.axvline(observed,color=cyan,lw=2.5,label=f'Original panel AUROC {observed:.3f}'); ax.set_xlabel('External AUROC'); ax.set_ylabel('Random panels'); ax.set_title(f'Original random-panel benchmark\n{len(n)} random panels · historical protocol',loc='left',pad=16); ax.legend(facecolor='#101827',labelcolor='white'); ax.grid(axis='y'); save(fig,'14_random_panel_distribution')
