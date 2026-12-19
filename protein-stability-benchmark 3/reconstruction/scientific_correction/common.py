import numpy as np,pandas as pd
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'scientific_correction/results'
SEED=20261217
# Same estimand as frozen analysis: equal position weights within construct, equal construct weights.


def site_stats(data,p):
 z=data[['domain_ID','position','y',p,'Grantham']].copy().rename(columns={p:'x'})
 z['n']=1;z['xx']=z.x*z.x;z['yy']=z.y*z.y;z['xy']=z.x*z.y
 k=['domain_ID','position'];group=z.groupby(k,sort=False)
 for c in ['x','y','Grantham']:
  z['r'+c]=group[c].rank(method='average')
 for v in ['rx','ry','rGrantham']:
  z[v+'2']=z[v]**2
 z['rxy']=z.rx*z.ry;z['rgy']=z.rGrantham*z.ry
 a=z.groupby(k,sort=False).mean(numeric_only=True);a['n']=group.size()
 a['vx']=(a.xx-a.x*a.x).clip(lower=0);a['vy']=(a.yy-a.y*a.y).clip(lower=0);a['cov']=a.xy-a.x*a.y
 with np.errstate(divide='ignore',invalid='ignore'):
  a['rankrho']=(a.rxy-a.rx*a.ry)/np.sqrt((a.rx2-a.rx**2)*(a.ry2-a.ry**2))
  a['grantham_rho']=(a.rgy-a.rGrantham*a.ry)/np.sqrt((a.rGrantham2-a.rGrantham**2)*(a.ry2-a.ry**2))
 a.loc[~np.isfinite(a.rankrho),'rankrho']=np.nan;a.loc[~np.isfinite(a.grantham_rho),'grantham_rho']=np.nan
 a['rank_delta']=a.rankrho-a.grantham_rho
 return a.reset_index()[['domain_ID','position','n','x','y','vx','vy','cov','rankrho','grantham_rho','rank_delta']]
def metrics(s):
 x=s.x.to_numpy();y=s.y.to_numpy();vx=s.vx.mean();vy=s.vy.mean();cv=s['cov'].mean()
 bx=np.var(x);by=np.var(y);bc=np.mean((x-x.mean())*(y-y.mean()));den=np.sqrt((bx+vx)*(by+vy))
 def div(a,b): return a/b if b>1e-14 else np.nan
 return dict(sites=len(s),variants=int(s.n.sum()),total=div(bc+cv,den),between_component=div(bc,den),within_component=div(cv,den),between_r=div(bc,np.sqrt(bx*by)),within_r=div(cv,np.sqrt(vx*vy)),observed_position_variance=div(by,by+vy),predicted_position_variance=div(bx,bx+vx),mean_site_rho=s.rankrho.mean(),grantham_site_rho=s.grantham_rho.mean(),paired_rho_delta=s.rank_delta.mean(),rank_sites=int(s.rankrho.notna().sum()),paired_rank_sites=int(s.rank_delta.notna().sum()))
def summarize(d, label, preds, minimum=10, coverage=True):
    d=d[np.isfinite(d[preds+['y']]).all(axis=1)].copy()
    d=d[d.groupby(['domain_ID','position']).y.transform('size')>=minimum]
    if coverage:
        c=d.groupby('domain_ID').position.nunique()
        l=d.groupby('domain_ID').length.first()
        d=d[d.domain_ID.isin(c[(c>=30)&(c>=.5*l)].index)]
    res=[]
    for p in preds:
        s=site_stats(d,p)
        for k,h in s.groupby('domain_ID'):
            res.append(dict(label=label,predictor=p,domain_ID=k,**metrics(h)))
    return pd.DataFrame(res),d
def write_summary(r,name):
    r.to_csv(OUT/(name+'_construct.csv'),index=False)
    v=r.groupby(['label','predictor']).agg(constructs=('domain_ID','nunique'),sites=('sites','sum'),variants=('variants','sum'),total=('total','mean'),between=('between_component','mean'),within=('within_component','mean'),rho=('mean_site_rho','mean'),grantham=('grantham_site_rho','mean'),delta=('paired_rho_delta','mean')).reset_index()
    v.to_csv(OUT/(name+'_summary.csv'),index=False);print(v.to_string(index=False),flush=True)
