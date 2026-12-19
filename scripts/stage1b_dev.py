"""Development-only look at the already-seen 295 controls: which statistic gives most power at 1% and lower false alarm rates?
Statistics: dchi2, F, dchi2_jit; with/without robust weights. Pair injections use the exact conditional split of the real light curve."""
import sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
from pathlib import Path
R=str(Path(__file__).resolve().parent.parent); sys.path[:0]=[R+"/src",R+"/scripts"]
import dr4io, varstro
from pathlib import Path
from stage1_fit import renorm_flux_err
R=Path(R); rng=np.random.default_rng(11); rows=[]
def stats3(d,w,F,fe):
    a=(d.t.values,d.psi.values,d.pf.values,w,d.sig.values,F,fe)
    r=varstro.fit_linear(*a); h=varstro.fit_linear(*a,robust="huber")
    t=d.t.values; o=np.argsort(t); half=np.zeros(len(t),bool); half[o[:len(t)//2]]=True
    v=[]
    for m in (half,~half):
        try:
            q=varstro.fit_linear(*[x[m] for x in a]); v.append((q["jit_vx"],q["jit_vy"],q["cov1_jit"][5:7,5:7]))
        except Exception: v.append(None)
    cons=np.nan; cosang=np.nan
    if None not in v:
        dv=np.array(v[0][:2])-np.array(v[1][:2]); cons=float(dv@np.linalg.solve(v[0][2]+v[1][2],dv))
        cosang=float(np.dot(v[0][:2],v[1][:2])/np.hypot(*v[0][:2])/np.hypot(*v[1][:2]))
    return dict(dchi2=r["dchi2"],F=r["F"],dj=r["dchi2_jit"],Fh=h["F"],djh=h["dchi2_jit"],cons=cons,cosang=cosang,amp=r["jit_vim_amp"],pa=r["jit_vim_pa_deg"],uwe=np.sqrt(r["chi2_0"]/r["dof0"]))
for f in sorted((R/"data/control_epochs").glob("*.csv")):
    a=pd.read_csv(f); p=pd.read_csv(R/"data/control_phot"/f.name); d=dr4io.load_transits(a)
    p=p[(p.g_n_obs>0)&np.isfinite(p.g_flux)&(p.g_flux>0)&np.isfinite(p.g_flux_error)&(p.g_flux_error>0)]
    d=d.merge(p[["transit_id","g_flux","g_flux_error","g_mag"]].rename(columns={"g_mag":"g_mag_t"}),on="transit_id")
    d=d[np.isfinite(d.w)&np.isfinite(d.sig)].reset_index(drop=True)
    if len(d)<25: continue
    F=d.g_flux.values; fe=renorm_flux_err(F,d.g_flux_error.values,d.g_mag_t.values); t=d.t.values; psi=d.psi.values
    base=dict(sid=f.stem,g=np.median(d.g_mag_t),n=len(d),rms=np.sqrt(max(np.var(F)-np.mean(fe**2),0))/F.mean())
    rows.append(dict(base,sep=0,q=0,**stats3(d,d.w.values,F,fe)))
    try: tau,s=varstro.fit_drw(t,F/F.mean(),fe/F.mean())
    except Exception: continue
    Fs=varstro.smooth_flux(t,F,fe,tau=tau,sigma=s*F.mean()) if s>0 else F   # estimated true total flux
    for sep in (50,100,150,200):
        for q in (0.1,0.3,1.0):
            fa,fb=1/(1+q),q/(1+q); s2=s**2/(fa**2+fb**2)
            K=s2*np.exp(-np.abs(t[:,None]-t[None,:])/tau)
            C=K*(fa*fb)**2/(fa**2+fb**2)+1e-12*np.eye(len(t))
            x=Fs/F.mean()-1; B=fb+fb**2/(fa**2+fb**2)*x+np.linalg.cholesky(C)@rng.standard_normal(len(t))
            frac=np.clip(B/(1+x),0,1); pa=rng.uniform(0,360)
            w=d.w.values+sep*frac*(np.sin(np.radians(pa))*np.sin(psi)+np.cos(np.radians(pa))*np.cos(psi))
            rows.append(dict(base,sep=sep,q=q,pa_in=pa,**stats3(d,w,F,fe)))
D=pd.DataFrame(rows); D.to_csv(R/"results/stage1b_dev/dev_injections.csv",index=False)
c=D[D.sep==0]; i=D[D.sep>0]
print("controls",len(c),"rms median",c.rms.median().round(3))
for k in ("dchi2","F","dj","Fh","djh"):
    for far in (.01,.003):
        th=c[k].quantile(1-far); print(k,far,"thr",round(th,2),(i[k]>th).groupby([i.sep,i.q]).mean().unstack().round(2).to_dict("index"))
print("controls top by F"); print(c.sort_values("F",ascending=False).head(12)[["sid","g","n","rms","dchi2","F","dj","Fh","djh","cons","cosang","amp","uwe"]].round(2).to_string())
