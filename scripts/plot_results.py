from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve, roc_auc_score, balanced_accuracy_score, brier_score_loss
from sklearn.calibration import calibration_curve
BASE=Path(__file__).resolve().parents[1]
R=BASE/'results'/'revised'; B=BASE/'results'/'baseline'; F=BASE/'figures'; F.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':130,'savefig.dpi':300,'axes.titleweight':'bold','svg.fonttype':'none'})
p=pd.read_csv(R/'external_predictions.csv'); b=pd.read_csv(B/'external_GSE38167_predictions.csv'); b['prediction']=(b.probability>=.5).astype(int)
series={'Historical baseline':b,'Literature-guided':p[p.arm=='literature'],'Data-driven':p[p.arm=='data_driven']}
colors=['#64748b','#b77936','#166d77']
def save(fig,name):
    fig.tight_layout(); fig.savefig(F/(name+'.png'),bbox_inches='tight'); fig.savefig(F/(name+'.svg'),bbox_inches='tight'); plt.close(fig)
fig,ax=plt.subplots(figsize=(6.6,5.1))
for (name,z),c in zip(series.items(),colors):
    x,y,_=roc_curve(z.label,z.probability); ax.step(x,y,where='post',lw=2.2,color=c,label=f'{name} | AUC {roc_auc_score(z.label,z.probability):.3f}')
ax.plot([0,1],[0,1],'--',color='.75'); ax.set(xlabel='False positive rate',ylabel='True positive rate',title='Cross-cohort discrimination | GSE38167',xlim=(0,1),ylim=(0,1.025)); ax.legend(loc='lower right',frameon=False,fontsize=9); save(fig,'01_external_roc')
fig,ax=plt.subplots(figsize=(8,4.7)); x=np.arange(4)
for i,((name,z),c) in enumerate(zip(series.items(),colors)):
    y=z.label.to_numpy(); h=z.prediction.to_numpy(); vals=[roc_auc_score(y,z.probability),balanced_accuracy_score(y,h),h[y==1].mean(),1-h[y==0].mean()]; ax.bar(x+(i-1)*.24,vals,.23,label=name,color=c)
ax.set(xticks=x,xticklabels=['AUROC','Balanced accuracy','Sensitivity','Specificity'],ylim=(0,1.12),ylabel='Score',title='Discrimination and threshold transfer'); ax.legend(frameon=False,ncol=3,loc='upper center',fontsize=9); save(fig,'02_performance')
fig,ax=plt.subplots(figsize=(8,4.8)); rng=np.random.default_rng(2026)
for i,((name,z),c) in enumerate(zip(series.items(),colors)):
    for label,offset,marker in [(0,-.17,'o'),(1,.17,'^')]:
        q=z[z.label==label].probability; ax.scatter(i+offset+rng.uniform(-.075,.075,len(q)),q,s=23,alpha=.7,color=c,marker=marker,edgecolor='none')
    threshold={'Historical baseline':.5, 'Literature-guided':float(pd.read_csv(R/'external_metrics.csv').set_index('arm').loc['literature','threshold']), 'Data-driven':float(pd.read_csv(R/'external_metrics.csv').set_index('arm').loc['data_driven','threshold'])}[name]; ax.hlines(threshold,i-.36,i+.36,color='black',linestyles='--',linewidth=1.3)
ax.set(xticks=range(3),xticklabels=list(series),ylabel='Model score',title='External specimen scores and development-derived thresholds'); ax.scatter([],[],marker='o',color='.4',label='Adjacent normal'); ax.scatter([],[],marker='^',color='.4',label='Tumour'); ax.plot([],[],'k--',label='Decision threshold'); ax.legend(frameon=False,ncol=3,fontsize=9); save(fig,'03_score_distributions')
fig,ax=plt.subplots(figsize=(6.5,5));
for (name,z),c in zip(series.items(),colors):
    obs,pr=calibration_curve(z.label,z.probability,n_bins=5,strategy='quantile'); ax.plot(pr,obs,'o-',color=c,label=f'{name} | Brier {brier_score_loss(z.label,z.probability):.3f}')
ax.plot([0,1],[0,1],'--',color='.7'); ax.set(xlim=(0,1),ylim=(0,1),xlabel='Mean predicted probability',ylabel='Observed tumour fraction',title='External calibration (five quantile bins)'); ax.legend(frameon=False,fontsize=9); save(fig,'04_calibration')
fig,ax=plt.subplots(figsize=(6.3,5.5)); z=series['Data-driven'].pivot(index='group',columns='label',values='probability').dropna()
for _,row in z.iterrows(): ax.plot([0,1],[row[0],row[1]],color=colors[2],alpha=.5,lw=1.2)
ax.scatter(np.zeros(len(z)),z[0],color=colors[0],s=22); ax.scatter(np.ones(len(z)),z[1],color=colors[2],s=22); ax.set(xticks=[0,1],xticklabels=['Adjacent normal','Tumour'],xlim=(-.25,1.25),ylabel='Model score',title=f'Within-patient discrimination | {len(z)} matched pairs'); save(fig,'05_paired_scores')
a=pd.read_csv(R/'paired_development.csv').merge(pd.read_csv(R/'paired_external.csv'),on='annotation',suffixes=('_dev','_ext')); fig,ax=plt.subplots(figsize=(7,6)); ax.axhline(0,color='.8'); ax.axvline(0,color='.8'); sig=(a.q_dev<.05)&(a.q_ext<.05); ax.scatter(a.median_rank_difference_dev,a.median_rank_difference_ext,c=np.where(sig,colors[2],colors[0]),s=45)
for _,r in a.iterrows(): ax.annotate(r.annotation.replace('hsa-mir-','miR-'),(r.median_rank_difference_dev,r.median_rank_difference_ext),xytext=(4,4),textcoords='offset points',fontsize=7.5)
ax.set(xlabel='Development median paired rank difference',ylabel='External median paired rank difference',title='Paired expression changes across cohorts'); save(fig,'06_paired_expression')
c=pd.read_csv(R/'data_driven_coefficients.csv').sort_values('coefficient'); fig,ax=plt.subplots(figsize=(7,8)); ax.barh(c.annotation.str.replace('hsa-','',regex=False),c.coefficient,color=np.where(c.coefficient>0,colors[2],colors[1])); ax.axvline(0,color='.5',lw=.8); ax.set(xlabel='Standardised logistic coefficient',title='Final data-driven 30-feature signature'); save(fig,'07_coefficients')
f=pd.read_csv(R/'nested_folds.csv'); fig,ax=plt.subplots(figsize=(7,4.5));
for i,(arm,z) in enumerate(f.groupby('arm')): ax.plot(z.fold+1,z.auc,'o-',label=arm.replace('_',' '),color=colors[2-i])
ax.set(xticks=range(1,6),ylim=(.95,1.005),xlabel='Outer fold',ylabel='AUROC',title='Nested patient-grouped validation (zoomed axis)'); ax.legend(frameon=False); save(fig,'08_nested_folds')
