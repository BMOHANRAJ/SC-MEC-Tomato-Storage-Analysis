from pathlib import Path
import pandas as pd, numpy as np, matplotlib.pyplot as plt
from scipy.stats import kruskal, spearmanr
from statsmodels.stats.multitest import multipletests
from matplotlib.patches import FancyBboxPatch
BASE=Path(__file__).resolve().parent.parent
DATA=BASE/'data'
OUT=BASE/'supplementary'/'results'; FIG=BASE/'figures'; OUT.mkdir(parents=True,exist_ok=True); FIG.mkdir(parents=True,exist_ok=True)
RANDOM=DATA/'Dataframe_ML_complete.csv'; CONT=DATA/'Dataframe_continous.csv'
SENSORS=['MQ2','MQ3_1','MQ3_10','MQ4','MQ5','MQ6','MQ8','MQ9','MQ135','MQ136','MQ137','MQ138']
SCENS=['Tc','Trt','Trtd']; SC_LABEL={'Tc':'Cooled (Tc)','Trt':'Room temperature (Trt)','Trtd':'Room temperature + damaged (Trtd)'}
def load(path):
    d=pd.read_csv(path,sep=';'); d.columns=[x.strip() for x in d.columns]
    d['Sample ID']=d['Sample ID'].astype(str); d['Storage Scenario']=d['Storage Scenario'].astype(str)
    for c in ['Storage Day','minitial','mcurrent','L','a','b']+SENSORS: d[c]=pd.to_numeric(d[c],errors='coerce')
    d['WeightLoss_pct']=100*(d['minitial']-d['mcurrent'])/d['minitial']
    return d
A=load(RANDOM); B=load(CONT)
# Data integrity report
integrity=[]
for name,d in [('Independent random-sampling',A),('Repeated specimen measurements',B)]:
    integrity.append([name,len(d),d.shape[1],int(d.isna().sum().sum()),int(d.duplicated().sum()),d['Storage Scenario'].nunique(),d['Sample ID'].nunique(),int(d['Storage Day'].nunique())])
pd.DataFrame(integrity,columns=['dataset','rows','columns','missing_cells','duplicate_rows','scenario_count','sample_id_count','storage_day_count']).to_csv(OUT/'dataset_integrity.csv',index=False)
# day coverage
A.groupby(['Storage Scenario','Storage Day']).size().rename('n').reset_index().to_csv(OUT/'random_sampling_day_coverage.csv',index=False)
B.groupby(['Storage Scenario','Sample ID']).agg(n_observations=('Storage Day','size'),first_day=('Storage Day','min'),last_day=('Storage Day','max'),distinct_days=('Storage Day','nunique')).reset_index().to_csv(OUT/'continuous_trajectory_coverage.csv',index=False)
# Derived ΔE from first observed day for each trajectory
B['DeltaE76_from_day3']=np.nan
for (sc,sid),ix in B.groupby(['Storage Scenario','Sample ID']).groups.items():
    g=B.loc[ix].sort_values('Storage Day'); base=g.iloc[0][['L','a','b']].to_numpy(float)
    B.loc[g.index,'DeltaE76_from_day3']=np.sqrt(((g[['L','a','b']].to_numpy(float)-base)**2).sum(axis=1))
# KW pooled 16 tests
vars_=['WeightLoss_pct','L','a','b']+SENSORS; rows=[]
for v in vars_:
    gr=[A.loc[A['Storage Scenario']==s,v].dropna() for s in SCENS]
    H,p=kruskal(*gr); rows.append([v,H,p])
kw=pd.DataFrame(rows,columns=['variable','H_statistic','p_raw']); kw['p_BH']=multipletests(kw.p_raw,method='fdr_bh')[1]; kw['adjusted_significant']=kw.p_BH<.05
kw.to_csv(OUT/'random_sampling_scenario_KW_exploratory.csv',index=False)
# trajectory-level first-difference correlations and directional fractions
phys=[]; sensor=[]; direction=[]
for (sc,sid),g0 in B.groupby(['Storage Scenario','Sample ID']):
    g=g0.sort_values('Storage Day')
    dw=g['WeightLoss_pct'].diff()
    for y in ['L','a','b']:
        dy=g[y].diff(); ok=dw.notna()&dy.notna()
        phys.append([sc,sid,f'WeightLoss_pct vs {y}',int(ok.sum()),spearmanr(dw[ok],dy[ok]).statistic])
    for sn in SENSORS:
        for y in ['WeightLoss_pct','L','a','b']:
            dx=g[sn].diff().dropna(); dy=g[y].diff().dropna()
            sensor.append([sc,sid,sn,y,len(dx),spearmanr(dx,dy).statistic])
    for y in ['L','a','b']+SENSORS:
        dy=g[y].diff(); ok=dw.notna()&dy.notna()&(dw!=0)&(dy!=0)
        direction.append([sc,sid,f'WeightLoss_pct vs {y}',int(ok.sum()),float((np.sign(dw[ok])==np.sign(dy[ok])).mean()) if ok.sum() else np.nan])
phys=pd.DataFrame(phys,columns=['scenario','sample_id','pair','n_intervals','spearman_rho'])
sensor=pd.DataFrame(sensor,columns=['scenario','sample_id','sensor','outcome','n_intervals','spearman_rho'])
direction=pd.DataFrame(direction,columns=['scenario','sample_id','comparison','eligible_intervals','same_sign_fraction'])
phys.to_csv(OUT/'specimen_physical_optical_correlations.csv',index=False); sensor.to_csv(OUT/'specimen_sensor_interval_correlations.csv',index=False); direction.to_csv(OUT/'directional_agreement_by_specimen.csv',index=False)
sensor.groupby(['scenario','sensor','outcome']).agg(specimen_count=('sample_id','nunique'),mean=('spearman_rho','mean'),median=('spearman_rho','median'),std=('spearman_rho','std')).reset_index().to_csv(OUT/'scenario_sensor_correlation_summary.csv',index=False)
direction.groupby(['scenario','comparison']).agg(specimen_count=('sample_id','nunique'),mean=('same_sign_fraction','mean'),median=('same_sign_fraction','median'),std=('same_sign_fraction','std'),total_eligible_intervals=('eligible_intervals','sum')).reset_index().to_csv(OUT/'directional_agreement_summary.csv',index=False)
# Descriptive day summaries
B.groupby(['Storage Scenario','Storage Day'])[['WeightLoss_pct','L','a','b','DeltaE76_from_day3']+SENSORS].agg(['mean','std','count']).to_csv(OUT/'continuous_scenario_day_descriptives.csv')
# Figures
plt.rcParams.update({'font.family':'Tinos','font.size':12,'axes.titlesize':12,'axes.labelsize':12,
                     'xtick.labelsize':12,'ytick.labelsize':12,'legend.fontsize':12,'figure.dpi':300})
# F2 weight loss trajectories
fig,axs=plt.subplots(1,3,figsize=(13,4.5),sharey=True)
for ax,sc in zip(axs,SCENS):
    for sid,g in B[B['Storage Scenario']==sc].groupby('Sample ID'):
        g=g.sort_values('Storage Day');ax.plot(g['Storage Day'],g['WeightLoss_pct'],marker='o',lw=1,label=f'ID {sid}')
    ax.set_title(SC_LABEL[sc]);ax.set_xlabel('Storage day');ax.grid(alpha=.25)
axs[0].set_ylabel('Weight loss (%)');axs[-1].legend(fontsize=12);fig.tight_layout();fig.savefig(FIG/'Figure2_weight_loss_trajectories.png',bbox_inches='tight');plt.close(fig)
# F3 CIELAB
fig,axs=plt.subplots(1,3,figsize=(13,4.5))
for ax,v,title in zip(axs,['L','a','b'],['L* (lightness)','a* (red–green)','b* (yellow–blue)']):
    for sc in SCENS:
        gg=B[B['Storage Scenario']==sc]
        for sid,g in gg.groupby('Sample ID'):
            g=g.sort_values('Storage Day');ax.plot(g['Storage Day'],g[v],lw=.6,alpha=.35)
        m=gg.groupby('Storage Day')[v].mean();ax.plot(m.index,m.values,marker='o',lw=1.8,label=sc)
    ax.set_title(title);ax.set_xlabel('Storage day');ax.grid(alpha=.2)
axs[0].set_ylabel('CIELAB value');axs[-1].legend(fontsize=12);fig.tight_layout();fig.savefig(FIG/'Figure3_CIELAB_temporal.png',bbox_inches='tight');plt.close(fig)
# F4 12 channels
fig,axs=plt.subplots(4,3,figsize=(13,11),sharex=True)
for ax,sn in zip(axs.flat,SENSORS):
    for sc in SCENS:
        m=B[B['Storage Scenario']==sc].groupby('Storage Day')[sn].mean();ax.plot(m.index,m.values,marker='.',lw=1,label=sc)
    ax.set_title(sn);ax.grid(alpha=.2)
for ax in axs[-1,:]:ax.set_xlabel('Storage day')
for ax in axs[:,0]:ax.set_ylabel('Rs/R0')
axs[0,0].legend(fontsize=12);fig.tight_layout();fig.savefig(FIG/'Figure4_MQ_sensor_profiles.png',bbox_inches='tight');plt.close(fig)
# F5 physical-optical heatmap
pv=phys.pivot(index=['scenario','sample_id'],columns='pair',values='spearman_rho')
fig,ax=plt.subplots(figsize=(11,7));im=ax.imshow(pv.values,aspect='auto',vmin=-1,vmax=1,cmap='coolwarm');ax.set_xticks(range(3),['Weight loss vs L*','Weight loss vs a*','Weight loss vs b*'],rotation=20,ha='right');ax.set_yticks(range(len(pv)),[f'{s} / ID {i}' for s,i in pv.index]);ax.set_title('Specimen-level Spearman correlations of consecutive changes');fig.colorbar(im,ax=ax,label='Spearman ρ');fig.tight_layout();fig.savefig(FIG/'Figure5_physical_optical_heatmap.png',bbox_inches='tight');plt.close(fig)
# F6 sensor crossmodal
fig,axs=plt.subplots(1,3,figsize=(14,7),sharey=True)
for ax,sc in zip(axs,SCENS):
    z=sensor[sensor.scenario==sc].groupby(['sensor','outcome']).spearman_rho.mean().unstack().reindex(index=SENSORS,columns=['WeightLoss_pct','L','a','b'])
    im=ax.imshow(z.values,aspect='auto',vmin=-1,vmax=1,cmap='coolwarm');ax.set_title(sc);ax.set_xticks(range(4),['Weight loss','L*','a*','b*'],rotation=35,ha='right');ax.set_yticks(range(12),SENSORS)
axs[0].set_ylabel('MQ sensor');fig.colorbar(im,ax=axs.ravel().tolist(),label='Mean specimen-level Spearman ρ',shrink=.75);fig.suptitle('Sensor-wise cross-modal associations');fig.savefig(FIG/'Figure6_sensor_crossmodal_heatmap.png',bbox_inches='tight');plt.close(fig)
# F7 directional heatmap
fig,axs=plt.subplots(1,3,figsize=(13,8),sharey=True)
for ax,sc in zip(axs,SCENS):
    z=direction[direction.scenario==sc].groupby('comparison').same_sign_fraction.mean().reindex([f'WeightLoss_pct vs {v}' for v in ['L','a','b']+SENSORS]);im=ax.imshow(z.values[:,None],aspect='auto',vmin=0,vmax=1,cmap='viridis');ax.set_title(sc);ax.set_xticks([0],['Fraction']);ax.set_yticks(range(len(z)),[q.split(' vs ')[-1] for q in z.index]);
    for j,val in enumerate(z.values):ax.text(0,j,f'{val:.2f}',ha='center',va='center',fontsize=12,color='white' if val<.45 else 'black')
fig.colorbar(im,ax=axs.ravel().tolist(),label='Mean same-sign fraction',shrink=.75);fig.suptitle('Directional same-sign fractions');fig.savefig(FIG/'Figure7_directional_fraction_heatmap.png',bbox_inches='tight');plt.close(fig)
# F8 conceptual analytical coverage map
fig,ax=plt.subplots(figsize=(11,5));ax.axis('off');tbl=ax.table(cellText=[['Weight-loss trajectory','L*, a*, b* trajectories','12 Rs/R0 channels','Specimen correlations\nand sign fractions'] for _ in SCENS],rowLabels=SCENS,colLabels=['Physical evidence','Optical evidence','E-nose evidence','Cross-modal examination'],cellLoc='center',loc='center',colWidths=[.22,.22,.22,.32]);tbl.auto_set_font_size(False);tbl.set_fontsize(12);tbl.scale(1,2.2);ax.set_title('SC-MEC storage-condition-aware evidence organization\n(coverage map; not a freshness score)',pad=15);fig.savefig(FIG/'Figure8_integrated_evidence_map.png',bbox_inches='tight');plt.close(fig)
print('Completed. Rows:',len(A),len(B),'KW significant:',int(kw.adjusted_significant.sum()),'corr:',len(sensor),'directional:',len(direction))
