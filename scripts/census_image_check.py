"""EXPLORATORY image check of the flagged census source against 22 ordinary quasars nearby (Legacy Surveys DR10).
One-point fits per band: offset of the image centre from the Gaia position, in mas. Writes results/census/followup_image.csv."""
import sys, io, requests, warnings, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import shift
from scipy.optimize import least_squares
warnings.filterwarnings("ignore")
B="https://www.legacysurvey.org/viewer"
def get(ra,dec):
    q=f"ra={ra}&dec={dec}&layer=ls-dr10&bands=griz"
    for k in range(4):
        try:
            h=fits.open(io.BytesIO(requests.get(f"{B}/cutout.fits?{q}&size=80&subimage",timeout=120).content)); p=fits.open(io.BytesIO(requests.get(f"{B}/coadd-psf/?{q}",timeout=120).content)); return h,p
        except Exception as e: err=e
    raise err
def prep(ra,dec,n=10):
    h,p=get(ra,dec); out={}
    im={}
    for x in h[1:]: im.setdefault(x.header["BAND"],[]).append(x)
    for x in p:
        b=x.header["BAND"]
        if b not in im: continue
        a,iv=im[b][0],im[b][1]; w=WCS(a.header); cx,cy=w.all_world2pix(ra,dec,0); ix,iy=int(round(float(cx))),int(round(float(cy)))
        s=np.s_[iy-n:iy+n+1,ix-n:ix+n+1]; psf=x.data/x.data.sum(); c=psf.shape[0]//2
        if a.data[s].shape!=(2*n+1,2*n+1) or (iv.data[s]>0).mean()<.9: continue
        pix=abs(w.wcs.cd[1,1])*3600 if w.wcs.has_cd() else .262
        out[b]=(a.data[s].astype(float),iv.data[s].astype(float),psf.astype(float),c,float(cx)-ix,float(cy)-iy,pix)
    return out
def stamp(psf,c,n,dx,dy): return shift(psf,(dy,dx),order=3,mode="constant")[c-n:c+n+1,c-n:c+n+1]
def chi(D,pos,flux=False,n=10,floor=0.01):
    r=[];fl=[]
    for b,(a,iv,psf,c,ox,oy,pix) in D.items():
        T=np.array([stamp(psf,c,n,ox-x/pix,oy+y/pix).ravel() for x,y in pos]+[np.ones((2*n+1)**2)])   # x east, y north in arcsec
        sg=np.sqrt(1/np.maximum(iv.ravel(),1e-12)+(floor*np.maximum(a.ravel(),0))**2); W=1/sg; k=iv.ravel()>0
        co=np.linalg.lstsq((T*W)[:,k].T,(a.ravel()*W)[k],rcond=None)[0]; r.append(((a.ravel()-co@T)*W)[k]); fl.append(co[:-1])
    return (np.concatenate(r),np.array(fl)) if flux else np.concatenate(r)
def fit(D):
    o=least_squares(lambda p:chi(D,[p]),[0,0],diff_step=1e-2,x_scale=.1); c1=2*o.cost; best=None
    for pa in np.radians(range(0,180,30)):
        for s in(.4,.8):
            d=s/2*np.array([np.sin(pa),np.cos(pa)]); q=least_squares(lambda p:chi(D,[p[:2],p[2:]]),[*(o.x+d),*(o.x-d)],diff_step=1e-2,x_scale=.1,max_nfev=60)
            if best is None or q.cost<best.cost: best=q
    r,fl=chi(D,[best.x[:2],best.x[2:]],True); p=best.x; d=p[2:]-p[:2]; br=fl[:,0].sum()>=fl[:,1].sum(); d=d if br else -d; fr=(fl[:,1]/fl[:,0] if br else fl[:,0]/fl[:,1])
    J=best.jac; cov=np.linalg.pinv(J.T@J)*max(1,2*best.cost/len(r)); g=np.array([-d[0],-d[1],d[0],d[1]])/np.hypot(*d); 
    return dict(bands="".join(D),one_pos=o.x.round(3),chi1=round(c1/len(r),2),chi2=round(2*best.cost/len(r),2),sep=round(float(np.hypot(*d)),3),sep_err=round(float(np.sqrt(abs(g@cov@g))),3),pa=round(float(np.degrees(np.arctan2(*d))%360),1),ratio=dict(zip(D,fr.round(2))),bright=(p[:2] if br else p[2:]).round(3),faint=(p[2:] if br else p[:2]).round(3))
import numpy as np, pandas as pd, pyvo, re, requests
from concurrent.futures import ThreadPoolExecutor
ra0,de0=9.897821,-26.543981
t=pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap").run_sync(f"SELECT TOP 22 s.source_id,s.ra,s.dec,s.phot_g_mean_mag AS g,s.bp_rp,s.ruwe,DISTANCE(POINT(s.ra,s.dec),POINT({ra0},{de0})) AS d FROM gaiadr4.gaia_source AS s JOIN gaiadr4.qso_candidates AS q ON q.source_id=s.source_id WHERE 1=CONTAINS(POINT(s.ra,s.dec),CIRCLE({ra0},{de0},2.0)) AND s.phot_g_mean_mag BETWEEN 19.2 AND 20.1 AND s.ruwe<1.2 AND q.classprob_dsc_combmod_quasar>0.9 ORDER BY d").to_table().to_pandas()
print(len(t),"comparison quasars")
def trac(ra,dec):
    x=requests.get(f"{B}/ls-dr10/cat.json?ralo={ra-.0004}&rahi={ra+.0004}&declo={dec-.0003}&dechi={dec+.0003}",timeout=90).text
    g=lambda n:(re.search(rf"<th>{n}</th>\s*<td>(.*?)</td>",x,re.S) or [0,""])[1].strip()
    d=[float(v) for v in re.findall(r"[\d.]+(?:e[+-]?\d+)?",g("dchisq"))]
    f=lambda v: float(v) if v else np.nan
    return dict(type=g("type"),rc_g=f(g("rchisq_g")),rc_r=f(g("rchisq_r")),rc_z=f(g("rchisq_z")),ext=(max(d[1:])-d[0])/d[0]*1e4 if len(d)>1 else np.nan)
def one(r):
    import time; time.sleep(4)
    try:
        D=prep(r.ra,r.dec); o={}
        for b in "griz":
            if b in D:
                q=least_squares(lambda p:chi({b:D[b]},[p]),[0,0],diff_step=1e-2,x_scale=.1); o[b+"_dx"],o[b+"_dy"]=q.x*1000; o[b+"_chi"]=2*q.cost/len(q.fun)
        return dict(id=r.source_id,g=r.g,bprp=r.bp_rp,ruwe=r.ruwe,**o,**trac(r.ra,r.dec))
    except Exception as e: return dict(id=r.source_id,err=str(e)[:60])
tgt=pd.DataFrame([dict(source_id=2343526055836615168,ra=ra0,dec=de0,g=19.74,bp_rp=.38,ruwe=1.70)])
with ThreadPoolExecutor(1) as ex: R=pd.DataFrame(list(ex.map(one,list(tgt.itertuples())+list(t.itertuples()))))
pd.set_option("display.width",260); R.to_csv(__import__("pathlib").Path(__file__).resolve().parent.parent/"results/census/followup_image.csv",index=False); print(R.drop(columns=["id"]).round(2).to_string())
