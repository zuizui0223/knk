"""Fixed-effort spatial grouping and past-response transfer in NEON-derived vegetation data."""
import argparse,itertools,json,math
from collections import defaultdict
from datetime import date
from pathlib import Path
import numpy as np
from benchmarks import probe_ahif_neon_spatial as src
SEED=2026112928;N=128
MODELS=("zero","random3","near3","far3","composition3","site6")
GEOMS=("near","far","neutral")
def matchings(seq):
    if not seq:
        yield ()
        return
    i=seq[0]
    for j in seq[1:]:
        for rest in matchings(tuple(k for k in seq[1:] if k!=j)):
            yield ((i,j),)+rest
M=np.array(list(matchings(tuple(range(6)))),dtype=int)
assert M.shape==(15,3,2)
I,J=M[:,:,0],M[:,:,1]
def geographic(coords):
    r=np.deg2rad(coords);lat,lon=r.T
    a=np.sin((lat[:,None]-lat[None,:])/2)**2+np.cos(lat[:,None])*np.cos(lat[None,:])*np.sin((lon[:,None]-lon[None,:])/2)**2
    return 2*6371008.8*np.arcsin(np.sqrt(np.clip(a,0,1)))
def bc(x):
    num=np.abs(x[:,None,:]-x[None,:,:]).sum(-1)
    den=x.sum(-1);den=den[:,None]+den[None,:]
    # Both recorded zero vectors have identical recorded composition by convention.
    return np.divide(num,den,out=np.zeros_like(num),where=den>0)
def dot(x):
    return x@x.T
def matching_mean(x):
    return x[I,J].mean(1)
def avg(vals):return np.mean(vals,axis=0)
def select(ev,coords,prior):
    win,valid,drift=src.candidates(ev,coords)
    best={}
    for (site,year),p in sorted(win.items()):
        if site not in best or (-len(p),year)<(-len(best[site][1]),best[site][0]):best[site]=(year,p)
    got=[{"site":s,"start_year":y,"n_plots":len(p)} for s,(y,p) in sorted(best.items())]
    assert got==prior["best_window_by_site"]
    best={s:(y,p) for s,(y,p) in sorted(best.items()) if len(p)>=12}
    assert len(best)==28 and sum(len(p) for y,p in best.values())==743
    return best,valid
def site_arrays(ev,valid,s,y,p):
    ids=sorted(p);names=set()
    for i in ids:
        _,sub,ds=p[i]
        for d in ds:names.update(ev[s,i,sub,d])
    names=sorted(names);tax={n:i for i,n in enumerate(names)}
    a=np.zeros((len(ids),3,len(names)));dates=np.empty((len(ids),3),dtype=int)
    for i,key in enumerate(ids):
        span,sub,ds=p[key]
        assert tuple(d.year for d in ds)==(y,y+1,y+2)
        for j,d in enumerate(ds):
            dates[i,j]=date(2000,d.month,d.day).timetuple().tm_yday
            for sp,v in ev[s,key,sub,d].items():a[i,j,tax[sp]]=v
        assert dates[i].max()-dates[i].min()<=30
    xy=np.array([valid[s,k] for k in ids])
    return ids,a,dates,geographic(xy),len(names)
def fold(a,dates,D,tr,he,BC0,BC1):
    old=a[:,1]-a[:,0];target=a[he,2]-a[he,1]
    d=D[np.ix_(he,tr)];c=BC0[np.ix_(he,tr)]
    # Stable order for tied distances; same fixed six candidate training plots.
    near=np.argsort(d,axis=1,kind="stable")[:,:3]
    far=np.argsort(-d,axis=1,kind="stable")[:,:3]
    comp=np.argsort(c,axis=1,kind="stable")[:,:3]
    x=old[tr]
    p=np.stack([np.zeros_like(target),np.broadcast_to(x[:3].mean(0),target.shape),
        x[near].mean(1),x[far].mean(1),x[comp].mean(1),np.broadcast_to(x.mean(0),target.shape)])
    e=p-target[None,:,:]
    dg=np.einsum("msk,mtk->mst",e,e)
    single=np.diagonal(dg,axis1=1,axis2=2).mean(1)
    # Each matching covers the exact same six physical held plots.
    cross=dg[:,I,J].mean(2).T
    assert cross.shape==(15,len(MODELS))
    paired=((e[:,I,:]+e[:,J,:])/2)
    actual=np.sum(paired*paired,axis=-1).mean(2).T
    pred=.5*(single[None,:]+cross)
    maxerr=float(np.max(np.abs(actual-pred)/(1+np.abs(actual))))
    assert maxerr<1e-10
    dist=matching_mean(D[np.ix_(he,he)])
    date_gap=np.abs(dates[he,None,:]-dates[None,he,:])
    gaps=date_gap[I,J].max(axis=(1,2))
    gapmean=date_gap[I,J].mean(axis=(1,2))
    prev=old[he];prev_energy=np.sum(prev*prev,axis=1).mean()
    prev_cross=matching_mean(dot(prev))
    cov0=matching_mean(BC0[np.ix_(he,he)])
    cov1=matching_mean(BC1[np.ix_(he,he)])
    def pack(idx):
        # Geometry statistics use averages over selected matchings (one or all).
        idx=np.array(idx,int)
        return {"distance":float(dist[idx].mean()),"date_gap_mean":float(gapmean[idx].mean()),
            "date_gap_max_mean":float(gaps[idx].mean()),"BC_year1":float(cov0[idx].mean()),
            "BC_year2":float(cov1[idx].mean()),"old_cross":float(prev_cross[idx].mean()),
            "cross":cross[idx].mean(0),"loss":actual[idx].mean(0)}
    def geom(eligible):
        lo=min(eligible,key=lambda i:(dist[i],i));hi=min(eligible,key=lambda i:(-dist[i],i))
        if dist[hi]<=dist[lo]:return None
        return {"near":pack([lo]),"far":pack([hi]),"neutral":pack(eligible)}
    main=geom(list(range(15)))
    season_idx=np.flatnonzero(gaps<=30).tolist()
    season=geom(season_idx) if len(season_idx)>=2 else None
    assert main is not None,"All held distances tied; geometry unavailable"
    aux={"target_energy":float(single[0]),"old_energy":float(prev_energy),"single":single,"maxerr":maxerr,
        "local_training_distance":float(np.take_along_axis(d,near,axis=1).mean()),
        "far_training_distance":float(np.take_along_axis(d,far,axis=1).mean()),
        "random_training_distance":float(d[:,:3].mean()),
        "composition_training_BC":float(np.take_along_axis(c,comp,axis=1).mean()),
        "geographic_training_BC":float(np.take_along_axis(c,near,axis=1).mean()),
        "random_training_BC":float(c[:,:3].mean()),
        "zero_target_energy":int(single[0]==0)}
    return aux,main,season
def summarize(records):
    n=len(records);assert n
    aux=[x[0] for x in records];den=float(avg([q["target_energy"] for q in aux]));old_den=float(avg([q["old_energy"] for q in aux]))
    if den<=0:return {"status":"STOP_ZERO_SITE_TARGET_ENERGY","n_draws":n}
    single=avg([q["single"] for q in aux])/den
    ret={"status":"SCORED_DESCRIPTIVE","n_draws":n,"zero_target_energy_draws":sum(q["zero_target_energy"] for q in aux),
        "target_energy":den,"old_energy":old_den,"singleton_loss":dict(zip(MODELS,single.tolist())),
        "max_squared_loss_identity_error":max(q["maxerr"] for q in aux),
        "training_geometry":{k:float(avg([q[k] for q in aux])) for k in ("local_training_distance","far_training_distance","random_training_distance","composition_training_BC","geographic_training_BC","random_training_BC")},
        "geometry":{}}
    for g in GEOMS:
        v=[r[1][g] for r in records]
        x=avg([q["loss"] for q in v])/den;c=avg([q["cross"] for q in v])/den
        assert np.max(np.abs(x-.5*(single+c)))<1e-10
        old_r=float(avg([q["old_cross"] for q in v])/old_den) if old_den>0 else None
        assert abs(c[0])<=1+1e-10 and (old_r is None or abs(old_r)<=1+1e-10)
        ret["geometry"][g]={"loss":dict(zip(MODELS,x.tolist())),
            "residual_cross_product":dict(zip(MODELS,c.tolist())),"target_cochange_R":float(c[0]),
            "old_cochange_R":old_r,"gain_vs_zero":dict(zip(MODELS,(x[0]-x).tolist())),
            "gain_vs_random3":dict(zip(MODELS,(x[1]-x).tolist())),
            **{k:float(avg([q[k] for q in v])) for k in ("distance","date_gap_mean","date_gap_max_mean","BC_year1","BC_year2")}}
    near,far=ret["geometry"]["near"],ret["geometry"]["far"]
    ret["near_minus_far"]={k:near[k]-far[k] for k in ("distance","date_gap_mean","date_gap_max_mean","BC_year1","BC_year2","target_cochange_R")}
    ret["near_minus_far"]["old_cochange_R"]=None if near["old_cochange_R"] is None else near["old_cochange_R"]-far["old_cochange_R"]
    for k in ("loss","gain_vs_zero","gain_vs_random3","residual_cross_product"):
        ret["near_minus_far"][k]={m:near[k][m]-far[k][m] for m in MODELS}
    for m in MODELS:
        q=ret["near_minus_far"]
        assert abs(q["loss"][m]-.5*q["residual_cross_product"][m])<1e-10
        assert abs(q["gain_vs_random3"][m]-.5*(q["residual_cross_product"]["random3"]-q["residual_cross_product"][m]))<1e-10
    return ret
def run_site(ev,valid,s,y,p,seed):
    ids,a,dates,D,K=site_arrays(ev,valid,s,y,p)
    BC0=bc(a[:,0]);BC1=bc(a[:,1]);rng=np.random.default_rng(seed)
    main=[];season=[];seen=set()
    for _ in range(N):
        z=rng.permutation(len(ids));tr,he=z[:6],z[6:12]
        assert not set(tr)&set(he)
        seen.update(tr.tolist()+he.tolist())
        aux,m,t=fold(a,dates,D,tr,he,BC0,BC1)
        main.append((aux,m))
        if t is not None:season.append((aux,t))
    assert len(main)==N
    return {"start_year":y,"candidate_plots":len(ids),"distinct_used_plots":len(seen),"recorded_taxon_names":K,
      "primary":summarize(main),"season_constrained":{"status":"STOP_FEWER_THAN_32_GEOMETRY_DRAWS","n_draws":len(season)} if len(season)<32 else summarize(season)}
def summary(sites,lane):
    rec=[r[lane] for r in sites.values() if r[lane]["status"]=="SCORED_DESCRIPTIVE"]
    if not rec:return {"n_sites":0}
    def stats(v):
        v=np.asarray([x for x in v if x is not None],float)
        if len(v)==0:return None
        return {"mean":float(v.mean()),"median":float(np.median(v)),"n_positive":int((v>1e-12).sum()),"n_negative":int((v< -1e-12).sum()),"n_tie":int((np.abs(v)<=1e-12).sum()),"n_sites":len(v)}
    out={"n_sites":len(rec),"n_draws":sum(r["n_draws"] for r in rec),
        "max_squared_loss_identity_error":max(r["max_squared_loss_identity_error"] for r in rec),
        "near_minus_far":{k:stats([r["near_minus_far"][k] for r in rec]) for k in ("target_cochange_R","old_cochange_R","distance","BC_year1","BC_year2","date_gap_mean","date_gap_max_mean")},
        "geometry":{}}
    for geom in GEOMS:
        out["geometry"][geom]={k:stats([r["geometry"][geom][k] for r in rec]) for k in ("target_cochange_R","old_cochange_R","distance","BC_year1","BC_year2","date_gap_mean")}
        for k in ("loss","gain_vs_zero","gain_vs_random3"):
            out["geometry"][geom][k]={m:stats([r["geometry"][geom][k][m] for r in rec]) for m in MODELS}
    for k in ("loss","gain_vs_zero","gain_vs_random3"):
        out["near_minus_far"][k]={m:stats([r["near_minus_far"][k][m] for r in rec]) for m in MODELS}
    out["singleton_loss"]={m:stats([r["singleton_loss"][m] for r in rec]) for m in MODELS}
    return out
def selftest():
    # Verify identity and exact matching roster.
    assert all(sorted(m.ravel().tolist())==list(range(6)) for m in M)
    x=np.array([[1.,0],[1.,0],[0,1],[0,1],[-1,0],[-1,0]])
    z=matching_mean(dot(x));assert z.max()>z.min()
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    selftest()
    prior=json.loads(Path("validation/ahif_v1/neon_spatial_source_gate_20261129.json").read_text())["audit"]
    ev,coord,audit=src.load();assert all(prior[k]==v for k,v in audit.items())
    best,valid=select(ev,coord,prior)
    sites={}
    for i,(s,(y,plots)) in enumerate(best.items()):
        sites[s]=run_site(ev,valid,s,y,plots,SEED+i)
        print("NEON_SITE_SPATIAL_RESULT",s,json.dumps(sites[s],allow_nan=False),flush=True)
    result={"status":"OBSERVATIONAL_FIXED_EFFORT_SPATIAL_TRANSFER_NOT_INTERACTION_NOT_META","source_replay":True,"seed":SEED,"n_draws_per_site":N,"n_train":6,"n_held":6,"n_pair_members":2,"n_matchings":15,
        "n_sites_candidate":len(sites),"candidate_plots":sum(v["candidate_plots"] for v in sites.values()),"sites":sites,
        "summary":{"primary":summary(sites,"primary"),"season_constrained":summary(sites,"season_constrained")}}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("NEON_SPATIAL_RESULT",json.dumps({k:v for k,v in result.items() if k!="sites"},allow_nan=False),flush=True)
if __name__=="__main__":main()
