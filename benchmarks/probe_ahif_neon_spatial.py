"""Pinned NEON-derived 1m² plant cover archive. Metadata/design gate only."""
import argparse,csv,hashlib,io,json,math,re,urllib.request
from collections import Counter,defaultdict
from pathlib import Path
from datetime import date
REF="1831bbfa8bf51724fd626728af43e88dba176946"
BASE="https://raw.githubusercontent.com/genophenoenvo/neon-datasets/"+REF+"/"
FILES={"plant_cover/plant_cover.csv":("33c5dcc8090c0300ec36213fccdfdcd90b5bbdab",37789819),"plant_cover/curate_data.R":("306115e348f7bfc578e141441a111103c8e0e397",2967)}
def get(path):
    sha,size=FILES[path]
    with urllib.request.urlopen(urllib.request.Request(BASE+path,headers={"User-Agent":"AHIF academic reproducibility"}),timeout=120) as r:b=r.read(size+1)
    assert len(b)==size and hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==sha,path
    return b
def parse_id(v):
    # Site, full plot ID, then the local subplot label.
    m=re.fullmatch(r"([A-Z0-9]{4})_([A-Z0-9]{4}_[A-Za-z0-9]+)_(.+)",v)
    assert m and m[2].startswith(m[1]+"_"),("unrecognized plot key",v)
    return m[1],m[2],m[3]
def load():
    b=get("plant_cover/plant_cover.csv");s=get("plant_cover/curate_data.R")
    assert b'div_1m2Data-basic' in s and b'taxonRank == "species"' in s
    receipt={p:{"git_blob":FILES[p][0],"bytes":len(x),"sha256":hashlib.sha256(x).hexdigest()} for p,x in zip(FILES,(b,s))}
    rd=csv.DictReader(io.StringIO(b.decode("utf-8-sig")));assert set(rd.fieldnames)=={"species","lat","lon","sitename","date","canopy_cover","uid"},rd.fieldnames
    events=defaultdict(dict);coords=defaultdict(set);uid=set();bad=Counter();bad_ev=set();row_n=0;dups=Counter();taxa=set()
    for r in rd:
        row_n+=1
        site,plot,sub=parse_id(r["sitename"])
        try:dt=date.fromisoformat(r["date"][:10])
        except ValueError:raise ValueError(("invalid survey date",r["date"]))
        key=(site,plot,sub,dt)
        if r["uid"] in uid:bad["duplicate_uid"]+=1;bad_ev.add(key)
        uid.add(r["uid"])
        xy=(float(r["lat"]),float(r["lon"]))
        assert all(math.isfinite(x) for x in xy) and 25<xy[0]<50 and -140<xy[1]<0
        coords[site,plot].add(xy)
        sp=r["species"].strip();assert sp
        taxa.add(sp)
        d=events[key]
        if sp in d:dups["species_event_duplicate_rows"]+=1;bad_ev.add(key)
        try:x=float(r["canopy_cover"])
        except ValueError:x=float("nan")
        if not math.isfinite(x) or not 0<=x<=100:bad["missing_or_invalid_cover"]+=1;bad_ev.add(key)
        d[sp]=x
    good={k:v for k,v in events.items() if k not in bad_ev}
    # No use of species cover magnitudes for trajectory eligibility.
    return good,coords,{"source_files":receipt,"rows":row_n,"uid_unique":len(uid),"taxon_names":len(taxa),"all_events":len(events),"eligible_numeric_unique_events":len(good),"invalid_events":len(bad_ev),"bad_rows":dict(bad),"duplicate_rows":dict(dups),"plots":len(coords),"sites":len({x[0] for x in coords})}
def candidates(events,coords):
    import itertools
    import numpy as np
    by=defaultdict(lambda:defaultdict(list))
    for site,p,sub,d in events:by[site,p,sub][d.year].append(d)
    # Fixed plot coordinates: median coordinate across unique reported values,
    # reject plot if any reported location drifts >10m from median.
    valid={};drift={}
    for k,v in coords.items():
        a=np.array(sorted(v));mid=np.median(a,axis=0);dif=(a-mid)*np.array([111195.,111195.*np.cos(np.deg2rad(mid[0]))])
        m=float(np.linalg.norm(dif,axis=1).max());drift[k]=m
        if m<=10:valid[k]=mid.tolist()
    # Select closest calendar-season triple; >= three consecutive years, DOY span <=30.
    # Use month/day projected to leap year 2000 to avoid leap-year shift.
    def day(d):return date(2000,d.month,d.day).timetuple().tm_yday
    win=defaultdict(dict)
    for (site,p,sub),ys in by.items():
        if (site,p) not in valid:continue
        for yr in sorted(ys):
            if yr+1 not in ys or yr+2 not in ys:continue
            best=None
            for ds in itertools.product(*[sorted(ys[t]) for t in (yr,yr+1,yr+2)]):
                days=[day(x) for x in ds];span=max(days)-min(days)
                if span>30:continue
                z=(span,sub,tuple(ds))
                if best is None or z<best:best=z
            if best is None:continue
            k=(site,yr)
            if p not in win[k] or best<win[k][p]:win[k][p]=best
    return win,valid,drift
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    ev,coords,audit=load();win,valid,drift=candidates(ev,coords)
    windows=[{"site":site,"start_year":yr,"n_plots":len(v)} for (site,yr),v in sorted(win.items())]
    best={}
    for w in windows:
        site=w["site"]
        if site not in best or (-w["n_plots"],w["start_year"])<(-best[site]["n_plots"],best[site]["start_year"]):best[site]=w
    audit.update(coordinate_drift_gt10m=sum(v>10 for v in drift.values()),coordinate_drift_max_m=max(drift.values()),valid_coords=len(valid),windows=windows,best_window_by_site=list(best.values()),n_sites_ge12=sum(v["n_plots"]>=12 for v in best.values()),n_sites_ge16=sum(v["n_plots"]>=16 for v in best.values()),eligible_plots_ge12=sum(v["n_plots"] for v in best.values() if v["n_plots"]>=12))
    z={"status":"SOURCE_DESIGN_ONLY_NO_OUTCOME_SCORE","audit":audit}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(z,indent=2,allow_nan=False)+"\n")
    print("NEON_SOURCE_GATE_RESULT",json.dumps(z,allow_nan=False),flush=True)
if __name__=="__main__":main()
