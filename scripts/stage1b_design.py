"""Stage 1b planning: size and expected yield of a search restricted to noisy quasars (RUWE cut).
Uses the already-seen development controls and gaia_source catalogue values only; no new epoch data.
Run from the repository root after stage1b_dev.py."""
import sys; sys.path.insert(0,"scripts")
import numpy as np, pandas as pd, glob, pyarrow.dataset as ds, time
import bench_fetch as B
S="results/stage1b_dev/"
q=ds.dataset(glob.glob("data/bulk/QsoCandidates/data/**/*.parquet",recursive=True)); names=[f.name for f in q.schema]
print("qso rows",q.count_rows(),[n for n in names if "red" in n or "z" in n.lower()][:12])
z=q.to_table(columns=["source_id","redshift_qsoc"]).to_pandas()
crf=ds.dataset(glob.glob("data/bulk/GaiaCrf4/data/*.parquet")).to_table(columns=["source_id","in_crf4"]).to_pandas(); crf=crf[crf.in_crf4]
m=crf.merge(z,on="source_id",how="left"); print("crf4",len(m),"with z",m.redshift_qsoc.notna().mean().round(3),"z>1",(m.redshift_qsoc>1).mean().round(3))
ids=crf.source_id.sample(40000,random_state=100).tolist(); P=[]; t0=time.time()
for i in range(0,len(ids),2000):
    s="SELECT source_id,phot_g_mean_mag AS g,ruwe,ipd_frac_multi_peak AS mp,b FROM gaiadr4.gaia_source WHERE source_id IN ("+",".join(map(str,ids[i:i+2000]))+")"
    for k in range(3):
        try: P.append(B.svc.run_sync(s,maxrec=5000).to_table().to_pandas()); break
        except Exception as e: print("retry",str(e)[:80],flush=True); time.sleep(10)
    if time.time()-t0>400: print("time limit"); break
t=pd.concat(P).merge(z,on="source_id",how="left"); t.to_csv(S+"crf4_random40000.csv",index=False); N=len(crf)/len(t); print("sample",len(t))
D=pd.read_csv(S+"dev_injections.csv"); c=D[D.sep==0]; inj=D[D.sep>0].copy(); inj["det"]=(inj.djh>35)&(inj.cosang>.5)
A=6.2e-4*0.3/(3**.3-.3**.3); lo=A*.3**-.7*.15; hi=A/.3*(.2**.3-.05**.3)
for G in (19,19.5,20):
    a=t[(t.g<G)&(t.b.abs()>20)&(t.redshift_qsoc>1)&(t.mp<=2)]
    for r in (1.2,1.3,1.4):
        k=(a.ruwe>r).sum(); s=inj[(inj.g<G)]; e=(s.det&(s.uwe>r)).mean()
        print(f"G<{G} RUWE>{r}: n_in_sample {k} -> {int(k*N)} quasars; parent {int(len(a)*N)}; pairs in parent {len(a)*N*lo:.0f}-{len(a)*N*hi:.0f}; eff {e:.2f}; findable {len(a)*N*lo*e:.1f}-{len(a)*N*hi*e:.1f}")
w=inj[(inj.g<19.5)&inj.sep.between(100,200)&(inj.q<.5)]; print("dev recovery 100-200mas q .1-.3 G<19.5 T=35:",w.det.mean().round(3),"per sid n",w.sid.nunique())
d=w[w.det]; e=np.abs((d.pa-d.pa_in+180)%360-180); print("dir err median",e.median().round(1),"frac<30",(e<30).mean().round(2))
cc=c.merge(pd.read_csv("data/control_quasars.csv")[["source_id","ruwe"]],left_on="sid",right_on="source_id"); print("ruwe vs uwe corr",np.corrcoef(cc.ruwe,cc.uwe)[0,1].round(2),"dev controls RUWE>1.4:",(cc.ruwe>1.4).sum(),"RUWE>1.2:",(cc.ruwe>1.2).sum(),"uwe/ruwe med",(cc.uwe/cc.ruwe).median().round(2)); print(cc[cc.ruwe>1.2][["sid","g_x" if "g_x" in cc else "g","ruwe","uwe","djh"]].round(2).to_string())
