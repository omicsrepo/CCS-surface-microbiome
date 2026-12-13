"""Aligned data, station-weighted analogue kernels and paired compositional endpoints."""

from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import itertools
import math
import warnings
from functools import lru_cache
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.special import logsumexp
from scipy.sparse import csr_matrix
from sklearn.covariance import LedoitWolf

OUT = Path("results/climate")
PRE = Path("data/climate")
GCM = ["CESM2", "GFDL-ESM4", "IPSL-CM6A-LR", "NorESM2-LM"]
VAR = ["chl","dfe","mlotst","no3","po4","si","so","thetao"]
YKEY = ["16S","MAG"]
SEED, NBOOT, NPERM = 20261126, 1000, 999
EPS, METRIC_DELTA, HQ_MIN = 1e-12, 1e-7, 1e-6
ENV, CV, PROJ, COMM, IND, FUNC, NULL, UNC, ROB = (
    OUT / name for name in (
        "01_environment", "02_cross_validation", "03_anchored_projection",
        "04_community_reorganization", "05_indicator_MAG_projection",
        "06_functional_projection", "07_null_simulations", "08_uncertainty", "09_robustness",
    )
)
METHODS = ["All-source","Within-source","Source-balanced","Arithmetic mean","CLR geometric mean",
           "Same-source mean","Random mixture"]
PENALTY = 0.15
DISTANCE_TESTS = [
    ("Mahalanobis",dict(metric="Mahalanobis")),("K3",dict(k=3)),("K5",dict(k=5)),("K7",dict(k=7)),
    ("PCA90",dict(metric="PCA90")),("Smoothing0.05",dict(penalty=.05)),("Smoothing0.45",dict(penalty=.45)),
    ("Within-source",dict(source="within")),("Source-balanced",dict(source="balanced")),
    ("Include_self",dict(exclude=False)),
]
ANCHOR_TESTS = ["Quarter minimum","Positive anchor","Recruitment 1%","Clip ln4",
                "Lambda0","Lambda0.25","Lambda0.5","Lambda0.75","Legacy feature universe"]

def read(p, idx=None):
    return pd.read_csv(p,sep="\t",index_col=idx,low_memory=False)

def write(frame,p,index=False):
    p.parent.mkdir(parents=True,exist_ok=True)
    frame.to_csv(p,sep="\t",index=index,float_format="%.10g",na_rep="NA")


def close(arr):
    a=np.asarray(arr)
    denominator=a.sum(axis=-1,keepdims=True,dtype=np.float64)
    return np.divide(a,denominator,out=np.full(a.shape,np.nan,dtype=np.float64),where=denominator>0)

def clr(arr,delta=METRIC_DELTA):
    a=np.asarray(arr)
    zeros=a==0
    d=np.asarray(delta)
    if d.ndim: d=d[...,None]
    x=np.log(np.where(zeros,d,a*(1-zeros.sum(-1,keepdims=True)*d)))
    return x-x.mean(-1,keepdims=True)

def log_geom(arr,delta):
    v=clr(arr,delta).mean(0)
    return np.exp(v-logsumexp(v))

def delta(p,fraction=.5):
    positive=np.min(np.where(p>0,p,np.inf),axis=(-2,-1))
    return np.minimum(fraction*positive,.5/p.shape[-1])

def support_delta(current,future,train_delta,supported):
    dz=clr(future,train_delta)-clr(current,train_delta)
    dz=np.where(supported,dz,0)
    # Give donor-structural zeros a neutral multiplier and retain the supported log-ratios.
    return dz

def anchored(observed,perturbation):
    base=np.asarray(observed)
    lp=np.full(base.shape,-np.inf)
    np.log(base,out=lp,where=base>0)
    zz=lp+perturbation
    return np.exp(zz-logsumexp(zz,axis=-1,keepdims=True))

def positive_anchor(p,dd):
    dz=np.asarray(dd)[...,None]
    return np.where(p==0,dz,p*(1-(p==0).sum(-1,keepdims=True)*dz))


class Data:
    def __init__(self):
        self.meta=read(PRE/"00_input_audit/sample_metadata.tsv",0)
        self.ids=self.meta.index.to_numpy()
        self.region=self.meta.Region.to_numpy()
        self.study=self.meta.SourceStudy.to_numpy()
        self.month=self.meta.SamplingMonth.to_numpy()
        self.stations, self.block=np.unique(self.meta.BootstrapStation,return_inverse=True)
        self.members=[np.flatnonzero(self.block==i) for i in range(len(self.stations))]
        self.block_n=np.array(list(map(len,self.members)))
        self.first=np.array([z[0] for z in self.members])
        self.region_names=["CCS"]+sorted(set(self.region)-{"CCS"})
        self.studies=np.unique(self.study)
        self.ccs=self.region=="CCS"
        self.yframe={k:read(PRE/"02_model_training"/f"observed_{k}.tsv",0).loc[self.ids] for k in YKEY}
        self.y={k:self.yframe[k].to_numpy() for k in YKEY}
        self.features={k:z.columns.to_numpy() for k,z in self.yframe.items()}
        self.ind=read(PRE/"00_input_audit/indicator_MAG_ID_audit.tsv",0)
        self.quality=read(PRE/"00_input_audit/HQ_MAG_ID_audit.tsv",0).loc[self.features["MAG"]]
        self.hqid=self.quality.index[self.quality.Completeness_percent.ge(90)&self.quality.Contamination_percent.lt(5)]
        self.hqidx=self.quality.index.get_indexer(self.hqid)
        self.indidx=self.quality.index.get_indexer(self.ind.index)
        self.ishqind=self.hqid.isin(self.ind.index)
        self.ko=read(PRE/"02_model_training/MAG_KO.tsv",0).loc[self.hqid]
        self.modules=read(PRE/"02_model_training/MAG_Module.tsv",0).loc[self.hqid]
        self.marker=read(PRE/"13_Supplementary_Tables/verified_marker_KO_map.tsv").drop_duplicates()
        self.mdefs=read(PRE/"13_Supplementary_Tables/module_definitions.tsv").set_index("Module_ID").loc[self.modules.columns]
        self.hq_annotations=np.column_stack([self.ko,self.modules,(self.modules==1)])
        self.fnums=[self.ko.shape[1],self.modules.shape[1]]
        self.e0,self.e1,self.raw={},{},{}
        for g in GCM:
            env=[read(PRE/"01_environment"/f"{g}_{period}.tsv",0).loc[self.ids,VAR].to_numpy() for period in ("current","future")]
            self.raw[g]=np.array(env)
            for values in env:
                if not np.isfinite(values).all() or (values[:,:3]<=0).any():
                    raise ValueError(f"Non-finite/non-positive log predictor in archive for {g}. Review extraction before fitting.")
            self.e0[g]=np.column_stack([np.log(env[0][:,:3]),env[0][:,3:]])
            self.e1[g]=np.column_stack([np.log(env[1][:,:3]),env[1][:,3:]])
        self.row_w=1/self.block_n[self.block]
        self.partition={k:np.flatnonzero(self.region==k) for k in self.region_names}
        self.selected={k:read(PRE/"00_input_audit"/f"{k}_filter_audit.tsv").set_index("Feature").loc[self.features[k],"Eligible_full"].to_numpy(bool) for k in YKEY}
        self.taxa={}
        for k in YKEY:
            self.taxa[k]={}
            for rank,idx in {"Phylum":1,"Class":2,"Family":4,"Genus":5}.items():
                paths=self.features[k] if k=="16S" else self.quality.GTDB_taxonomy.to_numpy()
                groups=[]
                for value in paths:
                    a=str(value).split(";")[:idx+1]
                    if len(a)<=idx or a[-1].startswith(("(","uncultured","unclassified","metagenome")) or not a[-1] or a[-1].endswith("__"):
                        a=[value for value in a if value and not (value.startswith(("(","uncultured","unclassified","metagenome")) or value.endswith("__"))]
                        a.append(f"Unclassified_{rank}")
                    groups.append(";".join(a))
                levels, ids=np.unique(groups,return_inverse=True)
                matrix=csr_matrix((np.ones(len(ids)),(ids,np.arange(len(ids)))),shape=(len(levels),len(ids)))
                self.taxa[k][rank]=(levels,matrix)

@lru_cache(maxsize=1)
def dataset():
    return Data()

def metric_space(train,targets,station_weight,metric):
    mass=station_weight.sum()
    mu=station_weight@train/mass
    z=train-mu
    sd=np.sqrt(station_weight@(z*z)/max(mass-1,1))
    sd=np.where(sd>1e-12,sd,1)
    z,q=z/sd,(targets-mu)/sd
    if metric=="Mahalanobis":
        # Use all distinct weighted stations as effective observations.
        v=z*np.sqrt(station_weight[:,None]*len(z)/mass)
        precision=LedoitWolf(assume_centered=True).fit(v).precision_
        return cdist(q,z,"mahalanobis",VI=precision),precision,z,q
    if metric=="PCA90":
        _,s,v=np.linalg.svd(z*np.sqrt(station_weight[:,None]),full_matrices=False)
        keep=1+np.searchsorted(np.cumsum(s*s)/np.sum(s*s),.90)
        z,q=z@v[:keep].T,q@v[:keep].T
    return cdist(q,z),None,z,q

def weights(g, train, targets, multiplicity=None, source="all", metric="Euclidean",
            k=None, penalty=PENALTY, target_ids=None):
    d=dataset()
    mult=np.ones(len(d.members)) if multiplicity is None else multiplicity
    rwt=mult[d.block[train]] * d.row_w[train]
    ok=rwt>0
    train,rwt=train[ok],rwt[ok]
    distances,_,_,_=metric_space(d.e0[g][train],targets,rwt,metric)
    a=rwt/(distances**2+penalty**2)
    if source=="within":
        a*=d.study[train][None,:]==d.study[np.asarray(target_ids)][:,None]
    if k is not None:
        b=d.block[train]
        ub=np.unique(b)
        for i in range(len(a)):
            nearest=np.array([min(distances[i,b==t]) if np.any(a[i,b==t]>0) else np.inf for t in ub])
            chosen=ub[np.argsort(nearest,kind="stable")[:k]]
            a[i,~np.isin(b,chosen)]=0
    if source=="balanced":
        for name in d.studies:
            p=d.study[train]==name
            if np.any(p): a[:,p]=close(a[:,p])
    w=close(a)
    result=np.zeros((len(targets),len(d.ids)))
    result[:,train]=w
    dd=np.full_like(result,np.nan)
    dd[:,train]=distances
    block_weight=np.stack([result[:,idx].sum(1) for idx in d.members],axis=1)
    neff=1/np.sum(block_weight**2,axis=-1)
    return result,dd,neff

def paired(g,mult=None,exclude=True,**opts):
    d=dataset()
    W=np.zeros((2,len(d.ids),len(d.ids)))
    D=np.zeros_like(W)
    N=np.zeros((2,len(d.ids)))
    used=np.ones(len(d.members)) if mult is None else mult
    for j,idx in enumerate(d.members):
        train=np.flatnonzero((used[d.block]>0) & (d.block!=j if exclude else True))
        w,dist,n=weights(g,train,np.concatenate([d.e0[g][idx],d.e1[g][idx]]),multiplicity=mult,
                         target_ids=np.tile(idx,2),**opts)
        W[:,idx]=w.reshape(2,len(idx),-1)
        D[:,idx]=dist.reshape(2,len(idx),-1)
        N[:,idx]=n.reshape(2,len(idx))
    return W,D,N

def evaluate_pair(w,y,observed=None,fraction=.5,anchor_mode="zero",lam=1.,clip=None):
    support=np.any(w>0,axis=0)
    fit=w@y
    mask=(support.astype(np.float32)@(y>0).astype(np.float32))>0
    # Target-specific training replacement using minimum positive donor component.
    row_min=np.min(np.where(y>0,y,np.inf),axis=-1)
    dd=np.minimum(fraction*np.min(np.where(support,row_min,np.inf),axis=-1),.5/y.shape[-1])
    z=support_delta(fit[0],fit[1],dd,mask)
    if observed is None: observed=y
    if anchor_mode=="positive":
        base=positive_anchor(observed,dd)
    elif anchor_mode=="recruit":
        base=.99*observed+.01*fit[0]
    else:
        base=observed
    if clip is not None: z=np.clip(z,-clip,clip)
    out=anchored(base,z*lam)
    return fit,out,z,mask,dd

def normalized_hq(y):
    r=y[...,dataset().hqidx]
    total=r.sum(-1,keepdims=True,dtype=float)
    return np.divide(r,total,out=np.full(r.shape,np.nan),where=total>=HQ_MIN)

def region_weights(mult=None,subset=None):
    d=dataset()
    m=np.ones(len(d.members)) if mult is None else mult
    w=d.row_w*m[d.block]
    if subset is not None: w=w*np.asarray(subset)
    return close(np.stack([w*(d.region==name) for name in d.region_names]))

def aggregate(weights,y):
    return weights@y

def group_centers(y,w):
    return aggregate(w,y),aggregate(w,clr(y))

def distances(a,b,metric):
    return np.abs(a-b).sum(-1)/2 if metric=="Bray" else np.linalg.norm(a-b,axis=-1)

def ci(x):
    x=np.asarray(x)
    n=np.isfinite(x).sum(axis=0)
    safe=np.where(n>0,n,np.nan)
    return dict(Median=np.nanmedian(x,axis=0),Low=np.nanquantile(x,.025,axis=0),
                High=np.nanquantile(x,.975,axis=0),P_up=(x>EPS).sum(axis=0)/safe,
                P_down=(x<-EPS).sum(axis=0)/safe,N=n)

def bh(x):
    p=np.asarray(x,dtype=float)
    q=np.full_like(p,np.nan)
    valid=np.flatnonzero(np.isfinite(p))
    order=valid[np.argsort(p[valid])]
    if len(order):
        s=p[order]*len(order)/np.arange(1,len(order)+1)
        q[order]=np.minimum(1,np.minimum.accumulate(s[::-1])[::-1])
    return q

def r2(o,p):
    ss=np.sum((o-p)**2,axis=0)
    d=np.sum((o-o.mean(0))**2,axis=0)
    return 1-np.divide(ss,d,out=np.full(ss.shape,np.nan),where=d>1e-24)

def make_rng(stage, *idx):
    return np.random.default_rng(np.random.SeedSequence([SEED,stage,*idx]))

def pool_groups():
    d=dataset()
    f=d.meta.iloc[d.first][["Region","SourceStudy","SamplingMonth"]].copy()
    f["Block_size"]=d.block_n
    f["Block_index"]=np.arange(len(d.members))
    return f

def batch_primary_weights(g,multiplicity):
    """Vectorized evaluation of the main fold-wise standardized Euclidean kernel."""
    d=dataset()
    a=d.row_w*multiplicity[:,d.block]
    same=d.block[:,None]==d.block[None,:]
    t=a[:,None,:]*~same
    n=t.sum(-1)
    if np.any(n<=1): raise ValueError("Insufficient resampled donor stations")
    x=d.e0[g]
    mu=(t@x)/n[...,None]
    r=t@(x*x)-n[...,None]*mu**2
    var=np.maximum(r/(n[...,None]-1),0)
    var=np.where(var>1e-24,var,1)
    output=[]
    for target in (x,d.e1[g]):
        diff=target[:,None,:]-x[None,:,:]
        ds=np.einsum("stj,bsj->bst",diff**2,1/var,optimize=True)
        output.append(close(t/(ds+PENALTY**2)))
    return np.stack(output,axis=1)

def batch_anchor(w,y):
    """Batched pairs. Donor structural zeros and training replacements match evaluate_pair."""
    fit=w@y
    support=fit[:,0]>0
    if y.ndim==2:
        minrow=np.min(np.where(y>0,y,np.inf),axis=-1)
        m=np.min(np.where(w[:,0]>0,minrow,np.inf),axis=-1)
    else:
        minrow=np.min(np.where(y>0,y,np.inf),axis=-1)
        m=np.min(np.where(w[:,0]>0,minrow[:,None,:],np.inf),axis=-1)
    dz=support_delta(fit[:,0],fit[:,1],np.minimum(.5*m,.5/fit.shape[-1]),support)
    return fit,dz

d = dataset()
REG_NAMES=d.region_names
PAIR=list(combinations(range(5),2))
BOTH="Future vs future"
ICE="Future CCS vs current reference"

def reduce_mean(value,weight):
    return (weight*value[...,None,:]).sum(-1)

def with_west(weights,mult=None):
    names=list(REG_NAMES)
    extra=[]
    m=np.ones(len(d.members)) if mult is None else mult
    station=d.row_w*m[...,d.block]
    possible=weights.sum(-1)>0
    for ids,label in [([i for i,r in enumerate(REG_NAMES) if r.startswith(("Amundsen","Bellingshausen"))],"AS + BS"),
                      ([i for i,r in enumerate(REG_NAMES) if r.startswith(("Amundsen","Bellingshausen","Ross"))],"AS + BS + RS")]:
        valid=np.isfinite(weights[...,ids,:]).all(axis=(-2,-1))
        for scheme,a in [("Region-equal",np.mean(weights[...,ids,:],axis=-2)),
                         ("Station-equal",close(station*(weights[...,ids,:].sum(-2)>0)))]:
            extra.append(np.where(valid[...,None],a,np.nan))
            names.append(f"{label} ({scheme})")
    return np.concatenate([weights,np.stack(extra,axis=-2)],axis=-2), names

def community(y0,y1,w,multiplicity=None,extra=True):
    """Return keyed point and paired draw endpoints. Inputs may carry a leading draw axis."""
    ww,names=with_west(w,multiplicity) if extra else (w,REG_NAMES)
    results={}
    z0,z1=clr(y0),clr(y1)
    for metric,a,b in [("Bray",y0,y1),("Aitchison",z0,z1)]:
        c0,c1=ww@a,ww@b
        all0=[]; all1=[]
        for i,j in PAIR:
            u=distances(c0[...,i,:],c0[...,j,:],metric)
            v=distances(c1[...,i,:],c1[...,j,:],metric)
            results[("Between",BOTH,f"{names[i]} | {names[j]}",metric)]=(u,v)
            all0.append(u)
            all1.append(v)
        results[("Between",BOTH,"All ten regional pairs",metric)]=(np.mean(all0,axis=0),np.mean(all1,axis=0))
        for j in range(1,len(names)):
            u=distances(c0[...,0,:],c0[...,j,:],metric)
            v=distances(c1[...,0,:],c0[...,j,:],metric)
            results[("West" if j>=5 else "CCS comparison",ICE,names[j],metric)]=(u,v)
            if j>=5:
                results[("West",BOTH,names[j],metric)]=(u,distances(c1[...,0,:],c1[...,j,:],metric))
        for j,name in enumerate(REG_NAMES):
            a0=distances(a,c0[...,j,None,:],metric)
            a1=distances(b,c1[...,j,None,:],metric)
            results[("Dispersion","Distance to own centroid",name,metric)]=((a0*w[...,j,:]).sum(-1),(a1*w[...,j,:]).sum(-1))
            move=distances(a,b,metric)
            site=(move*w[...,j,:]).sum(-1)
            center=distances(c0[...,j,:],c1[...,j,:],metric)
            results[("Displacement","Station mean",name,metric)]=(site*0,site)
            results[("Displacement","Centroid",name,metric)]=(center*0,center)
    for method,fn in [("Shannon",lambda x: -np.sum(x*np.log(np.maximum(x,1e-250)),axis=-1)),
                      ("Simpson",lambda x: 1-np.sum(x*x,axis=-1))]:
        a,b=reduce_mean(fn(y0),w),reduce_mean(fn(y1),w)
        for i,name in enumerate(REG_NAMES):
            results[("Alpha","Regional mean",name,method)]=(a[...,i],b[...,i])
    return results

def community_table(M,**meta):
    return pd.DataFrame([dict(**meta,Endpoint=q,Contrast=v,Reference=r,Metric=m,Current=x,Future=y,Delta=y-x)
                         for (q,v,r,m),(x,y) in M.items()])

def community_delta(result):
    return np.stack([y-x for x,y in result.values()],axis=-1)

def sitepair_distance(y0,y1,mult=None):
    w=region_weights(mult)
    rows=[]
    for metric,a,b in [("Bray",y0,y1),("Aitchison",clr(y0),clr(y1))]:
        m="cityblock" if metric=="Bray" else "euclidean"
        scale=.5 if metric=="Bray" else 1
        d0=cdist(a,a,m)*scale
        dfc=cdist(b,a,m)*scale
        dff=cdist(b,b,m)*scale
        for i,j in PAIR:
            u=w[i]@d0@w[j]
            v=w[i]@dff@w[j]
            rows.append((BOTH,f"{REG_NAMES[i]} | {REG_NAMES[j]}",metric,u,v,v-u))
            if i==0:
                v=w[0]@dfc@w[j]
                rows.append((ICE,REG_NAMES[j],metric,u,v,v-u))
    return pd.DataFrame(rows,columns=["Contrast","Reference","Metric","Current","Future","Delta"])

def functional_weights(m0,m1,w):
    """Region means of paired, individually HQ-normalized observed and future weights."""
    q0,q1=normalized_hq(m0),normalized_hq(m1)
    valid=np.isfinite(q0).all(-1)&np.isfinite(q1).all(-1)
    v=close(w*valid[...,None,:])
    return v@np.nan_to_num(q0,nan=0), v@np.nan_to_num(q1,nan=0)

def indicator_group(y,w):
    m=y[...,d.indidx].sum(-1)
    return reduce_mean(m,w)

def fold_change(c,f):
    return np.log2((f+EPS)/(c+EPS))

def direction_table(frame, keys, change="Delta", min_effect=1e-8):
    z=frame.pivot_table(index=keys,columns="GCM",values=change).reindex(columns=GCM)
    signs=np.sign(z).where(z.abs()>min_effect,0)
    plus=signs.eq(1).sum(1)
    minus=signs.eq(-1).sum(1)
    total=z.notna().sum(1)
    average=z.mean(1)
    typ=np.select([total<4,plus==4,minus==4,plus==3,minus==3,plus+minus==0],
                  ["Incomplete GCM support","4/4 increase","4/4 decrease","3/4 increase","3/4 decrease","Near-zero"],
                  default="Mixed directions")
    return z.assign(N_GCM=total,N_increase=plus,N_decrease=minus,Direction=typ,GCM_mean=average,
                    GCM_min=z.min(1),GCM_max=z.max(1)).reset_index()

def primary(g):
    return np.load(PROJ/"scenario_arrays"/f"{g}.npz",allow_pickle=False)

def supported_w(g):
    dd=read(ENV/"applicability_domain.tsv")
    z=dd[dd.GCM.eq(g)].set_index("SampleID").loc[d.ids]
    supported=z.Station_in_domain.to_numpy(bool)
    rw=region_weights(subset=supported)
    station_count=np.array([np.unique(d.block[(d.region==r)&supported]).size for r in REG_NAMES])
    rw[station_count<2]=np.nan
    return rw,supported,station_count


def validate_analogue():
    """Evaluate direct analogue predictions on held-out observed station blocks."""

    d=dataset()
    RANDOM_CV=39
    schemes={
        "LO_station":(d.block,np.ones(30,bool),"sample"),
        "CCS_LO_station":(d.block,d.ccs,"sample"),
        "LO_region":(d.region,np.ones(30,bool),"region"),
        "LO_study":(d.study,np.ones(30,bool),"study"),
    }

    def endpoint_pairs(label,obs,pred,ref):
        if label=="16S":
            yield "Taxonomy path",obs,pred,ref
            for rank in ("Family","Genus"):
                m=d.taxa[label][rank][1]
                yield rank, obs@m.T, pred@m.T, ref@m.T
            return
        yield "All280 MAG",obs,pred,ref
        for name,ids in [("Indicator102",d.indidx),("HQ102",d.hqidx)]:
            # Preserve the full catalogue denominator by assigning the rest to Other.
            def group(x):
                s=x[:,ids]
                return np.column_stack([s,1-s.sum(1)]).clip(0)
            yield name,group(obs),group(pred),group(ref)
        def total(x):
            return x[:,d.indidx].sum(1,keepdims=True)
        yield "Indicator total",total(obs),total(pred),total(ref)
        def func(x):
            return normalized_hq(x)@d.hq_annotations
        f,fp,fb=map(func,(obs,pred,ref))
        i,j=d.fnums
        yield "HQ KO", f[:,:i],fp[:,:i],fb[:,:i]
        yield "HQ Module",f[:,i:i+j],fp[:,i:i+j],fb[:,i:i+j]

    def score(o,p,base,ww,composition,feature_detail=True):
        a=np.isfinite(o).all(1)&np.isfinite(p).all(1)&np.isfinite(base).all(1)
        if not a.any():
            return dict(N=0)
        o,p,b=o[a],p[a],base[a]
        w=ww[a]/ww[a].sum()
        mse=w@((p-o)**2).mean(1)
        mae=w@np.abs(p-o).mean(1)
        tss=w@((o-w@o)**2).mean(1)
        bmse=w@((b-o)**2).mean(1)
        if composition:
            br=np.abs(p-o).sum(1)/2
            at=np.linalg.norm(clr(o)-clr(p),axis=1)
            # 1 minus half the L1 distance for closed profiles.
            br,at=w@br,w@at
            ba=w@(np.abs(b-o).sum(1)/2)
            aa=w@np.linalg.norm(clr(o)-clr(b),axis=1)
        else:
            br=at=ba=aa=np.nan
        result=dict(N=int(a.sum()),CV_R2=(1-mse/tss if tss>1e-24 else np.nan),RMSE=np.sqrt(mse),MAE=mae,
                    Bray=br,Aitchison=at,Renkonen=1-br,MSE_skill_vs_arithmetic=1-mse/bmse if bmse>1e-24 else np.nan,
                    Bray_skill_vs_arithmetic=1-br/ba if ba>1e-12 else np.nan,
                    Aitchison_skill_vs_arithmetic=1-at/aa if aa>1e-12 else np.nan)
        if feature_detail:
            rs=r2(o,p)
            rs=rs[np.isfinite(rs)]
            result.update(Feature_R2_median=np.median(rs) if len(rs) else np.nan,
                          Feature_R2_Q1=np.quantile(rs,.25) if len(rs) else np.nan,
                          Feature_R2_Q3=np.quantile(rs,.75) if len(rs) else np.nan,
                          Feature_R2_positive=np.mean(rs>0) if len(rs) else np.nan,
                          Feature_R2_N=len(rs))
        return result

    def perm_map(train,rng):
        take=np.arange(30)
        units=np.unique(d.block[train])
        for n in np.unique(d.block_n[units]):
            group=units[d.block_n[units]==n]
            for a,b in zip(group,rng.permutation(group)):
                take[d.members[a]]=d.members[b]
        return take

    def fit(g,key,scheme):
        y=d.y[key]
        fold,eligible,_=schemes[scheme]
        estimates={m:np.full_like(y,np.nan) for m in METHODS}
        random=np.full((RANDOM_CV,)+y.shape,np.nan)
        rng=make_rng(1,GCM.index(g),list(schemes).index(scheme))
        for block in np.unique(fold[eligible]):
            at=np.flatnonzero((fold==block)&eligible)
            train=np.flatnonzero(fold!=block)
            w0=None
            for mode,source in [("All-source","all"),("Within-source","within"),("Source-balanced","balanced")]:
                w,_,_=weights(g,train,d.e0[g][at],source=source,target_ids=at)
                estimates[mode][at]=w@y
                if mode=="All-source": w0=w
            x=d.row_w[train]
            estimates["Arithmetic mean"][at]=(x@ y[train])/x.sum()
            z=clr(y[train],delta(y[train]))
            v=x@z/x.sum()
            estimates["CLR geometric mean"][at]=np.exp(v-logsumexp(v))
            for r in at:
                subset=train[d.study[train]==d.study[r]]
                if len(subset):
                    coef=d.row_w[subset]
                    estimates["Same-source mean"][r]=coef @ y[subset]/coef.sum()
            perms=np.stack([perm_map(train,rng) for _ in range(RANDOM_CV)])
            random[:,at]=np.einsum("sn,rnf->rsf",w0,y[perms],optimize=True)
        return estimates,random

    def spatial():
        rows=[]
        for g in GCM:
            for ia,aat in enumerate(d.members):
                for ib,bat in enumerate(d.members):
                    if ia==ib or d.study[aat[0]]!=d.study[bat[0]]: continue
                    train=np.flatnonzero((d.block!=ia)&(d.block!=ib))
                    for a in aat:
                        for b in bat:
                            w,*_=weights(g,train,d.e0[g][[a,b]])
                            for k in YKEY:
                                y=d.y[k]
                                yt=w@y
                                dz=support_delta(yt[0],yt[1],delta(y[train]),(y[train]>0).any(0))
                                ap=anchored(y[a],dz)
                                for name,p in [("Anchor unchanged",y[a]),("Direct analogue",yt[1]),("Spatial anchored transfer",ap)]:
                                    rows.append([g,k,d.study[a],d.ids[a],d.ids[b],d.stations[ia],d.stations[ib],
                                                 name,np.abs(y[b]-p).sum()/2,np.linalg.norm(clr(y[b])-clr(p))])
        write(pd.DataFrame(rows,columns=["GCM","Matrix","Study","Anchor","Target","Anchor_station","Target_station",
                                         "Method","Bray","Aitchison"]),CV/"spatial_transfer_diagnostic.tsv")

    detail,pool,paired_skill,feature_rows=[],[],[],[]
    for g in GCM:
        for key in YKEY:
            y=d.y[key]
            for scheme,(fold,eligible,leg) in schemes.items():
                estimates,rand=fit(g,key,scheme)
                np.savez_compressed(CV/f"{g}_{key}_{scheme}_observed_prediction_vectors.npz",
                                    **{m:p.astype(np.float32) for m,p in estimates.items() if m!="Random mixture"},
                                    Random_mixture_draws=rand.astype(np.float32),SampleID=d.ids.astype(str),
                                    Feature=d.features[key].astype(str))
                eligible_idx=np.flatnonzero(eligible)
                base=estimates["Arithmetic mean"]
                for method in METHODS:
                    is_rand=method=="Random mixture"
                    p=estimates[method] if not is_rand else rand[0]
                    # Compute pooled random baseline as the mean score across independently matched mixtures.
                    series=range(RANDOM_CV) if is_rand else range(1)
                    for block,idx in [("Pooled",eligible_idx)]+[(str(b),np.flatnonzero((fold==b)&eligible)) for b in np.unique(fold[eligible])]:
                        for endpoint,oo,pp,bb in endpoint_pairs(key,y[idx],p[idx],base[idx]):
                            is_comp=endpoint not in ["Indicator total","HQ KO","HQ Module"]
                            r=score(oo,pp,bb,d.row_w[idx],is_comp,block=="Pooled")
                            if is_rand:
                                other=[score(a,b,c,d.row_w[idx],is_comp,block=="Pooled")
                                       for draw in list(series)[1:] for name,a,b,c in endpoint_pairs(key,y[idx],rand[draw,idx],base[idx]) if name==endpoint]
                                df=pd.DataFrame([r]+other)
                                r={k:(int(df[k].iloc[0]) if k=="N" else df[k].mean()) for k in r}
                            pool.append(dict(GCM=g,Matrix=key,Scheme=scheme,Fold=block,Method=method,Endpoint=endpoint,**r))
                    if not is_rand:
                        for i in eligible_idx:
                            a,b=y[i],p[i]
                            rr=np.abs(a-b)
                            detail.append([g,key,scheme,str(fold[i]),method,d.ids[i],d.stations[d.block[i]],d.region[i],d.study[i],
                                           float(np.sqrt(np.mean(rr**2))),float(rr.mean()),float(rr.sum()/2),
                                           float(np.linalg.norm(clr(a)-clr(b))),1-float(rr.sum()/2)])
                    if method=="All-source":
                        valid=eligible & np.isfinite(p).all(1)
                        fr=r2(y[valid],p[valid])
                        feature_rows.append(pd.DataFrame(dict(GCM=g,Matrix=key,Scheme=scheme,Feature=d.features[key],CV_R2=fr)))
                for endpoint,_,_,_ in endpoint_pairs(key,y,y,y):
                    comp=endpoint not in ["Indicator total","HQ KO","HQ Module"]
                    for bname in [m for m in METHODS if m!="All-source"]:
                        basep=estimates[bname] if bname!="Random mixture" else rand[0]
                        pr=estimates["All-source"]
                        idx=np.flatnonzero(eligible & np.isfinite(basep).all(1) & np.isfinite(pr).all(1))
                        for n,o,p0,b0 in endpoint_pairs(key,y[idx],pr[idx],basep[idx]):
                            if n!=endpoint: continue
                            r=score(o,p0,b0,d.row_w[idx],comp,False)
                            if bname=="Random mixture":
                                # Compare expected random loss rather than the error of an averaged prediction.
                                scores=[]
                                for draw in rand:
                                    for nn,_,bb,_ in endpoint_pairs(key,y[idx],draw[idx],draw[idx]):
                                        if nn==endpoint:
                                            scores.append(score(o,bb,bb,d.row_w[idx],comp,False))
                                sq=np.mean([s.get("RMSE",np.nan)**2 for s in scores])
                                br=np.mean([s.get("Bray",np.nan) for s in scores])
                                at=np.mean([s.get("Aitchison",np.nan) for s in scores])
                                r.update(MSE_skill_vs_arithmetic=1-r["RMSE"]**2/sq if sq>0 else np.nan,
                                         Bray_skill_vs_arithmetic=1-r.get("Bray",np.nan)/br if br>0 else np.nan,
                                         Aitchison_skill_vs_arithmetic=1-r.get("Aitchison",np.nan)/at if at>0 else np.nan)
                            paired_skill.append(dict(GCM=g,Matrix=key,Scheme=scheme,Endpoint=endpoint,Baseline=bname,**r))
    full=pd.DataFrame(pool)
    write(full,CV/"blocked_CV_metrics.tsv")
    write(full[full.Scheme.eq("CCS_LO_station")],CV/"CCS_specific_validation.tsv")
    write(full[(full.Matrix=="16S")],CV/"taxonomy_level_validation.tsv")
    write(full[full.Endpoint.str.startswith("Indicator")],CV/"indicator_MAG_validation.tsv")
    write(full[full.Endpoint.str.startswith("HQ")],CV/"HQ_functional_validation.tsv")
    skill=pd.DataFrame(paired_skill).rename(columns={k:k.replace("_vs_arithmetic","_vs_baseline") for k in
                              ["MSE_skill_vs_arithmetic","Bray_skill_vs_arithmetic","Aitchison_skill_vs_arithmetic"]})
    write(skill,CV/"model_skill_summary.tsv")
    write(skill[skill.Baseline.eq("Same-source mean")],CV/"source_only_baseline_comparison.tsv")
    write(pd.concat(feature_rows),CV/"feature_R2.tsv")
    write(pd.DataFrame(detail,columns=["GCM","Matrix","Scheme","Fold","Method","SampleID","BootstrapStation","Region","SourceStudy",
                                        "RMSE","MAE","Bray","Aitchison","Renkonen"]),CV/"station_level_predictions.tsv")
    spatial()


def project_communities():
    """Generate the primary paired scenarios, donor audit, applicability and sensitivities."""
    d=dataset()
    for p in ["direct_current_composition","direct_future_composition","anchored_future_composition","environmental_CLR_perturbation",
              "scenario_arrays"]:
        (PROJ/p).mkdir(exist_ok=True)

    def domain(g,w,dist,neff):
        rows=[]
        for j,at in enumerate(d.members):
            tr=np.flatnonzero(d.block!=j)
            bk=np.unique(d.block[tr])
            ds,precision,cal,z=metric_space(d.e0[g][tr],d.e1[g][at],d.row_w[tr],"Mahalanobis")
            cov0=np.sqrt(np.einsum("ij,jk,ik->i",z,precision,z))
            nn0=[];md0=[];ne0=[]
            for b in bk:
                h=np.flatnonzero(d.block==b)
                t=tr[d.block[tr]!=b]
                dd,cv,_,zt=metric_space(d.e0[g][t],d.e0[g][h],d.row_w[t],"Mahalanobis")
                md0.extend(np.sqrt(np.einsum("ij,jk,ik->i",zt,cv,zt)))
                _,e,n=weights(g,t,d.e0[g][h])
                nn0.extend(np.nanmin(e,axis=1))
                ne0.extend(n)
            md95,nn95,ne5=np.quantile(md0,.95),np.quantile(nn0,.95),np.quantile(ne0,.05)
            x=d.e0[g][tr]
            mi,ma=x.min(0),x.max(0)
            width=np.maximum(ma-mi,1e-12)
            for jj,i in enumerate(at):
                fut=d.e1[g][i]
                extent=np.minimum((fut-mi)/width,(ma-fut)/width)
                rank=(x<=fut).mean(0)
                mess=np.where(extent<=0,100*extent,200*np.minimum(rank,1-rank))
                nn=np.nanmin(dist[1,i])
                outside=extent.min() < -1e-12
                novel=cov0[jj]>md95
                far=nn>nn95
                concentrated=neff[1,i]<max(3,min(ne5,5))
                strong=np.maximum(-extent,0).sum()>=.25 or cov0[jj]>1.25*md95 or nn>1.25*nn95
                status="Strong extrapolation" if strong else "Limited support" if outside or novel or far or concentrated else "In-domain"
                rows.append([g,d.ids[i],d.stations[j],d.region[i],d.study[i],mess.min(),VAR[int(mess.argmin())],
                             outside,float(np.maximum(-extent,0).sum()),cov0[jj],md95,novel,nn,nn95,far,neff[1,i],ne5,concentrated,status])
        return rows

    dom,details,sourcereg,baseline,mask_records,sens_summary=[],[],[],[],[],[]
    for g in GCM:
        w,distance,n=paired(g)
        zero_w=w.copy()
        zero_w[1]=zero_w[0]
        dom.extend(domain(g,w,distance,n))
        for period, ww, dd, nn in zip(("Current","Future"),w,distance,n):
            for i, k in enumerate(d.ids):
                ww0=ww[i]
                for j in np.flatnonzero(ww0>0):
                    details.append([g,period,k,d.stations[d.block[i]],d.ids[j],d.stations[d.block[j]],d.region[j],
                                    d.study[j],dd[i,j],ww0[j],ww0[d.block==d.block[j]].sum(),nn[i]])
                for typ,grp in [("Region",d.region),("Study",d.study)]:
                    for cat in sorted(set(grp)):
                        sourcereg.append([g,period,k,typ,cat,ww0[grp==cat].sum(),nn[i]])
        archive={"Weight":w,"Distance":distance,"Effective_donors":n,"SampleID":d.ids.astype(str)}
        for key in YKEY:
            y=d.y[key]
            xy,proj,dz,support,pseudo=evaluate_pair(w,y)
            no= evaluate_pair(zero_w,y)
            assert np.max(abs(no[2]))==0 and np.max(abs(no[1]-y))<5e-12
            assert np.max(abs(anchored(y,dz*0)-y))<5e-12
            assert np.isfinite(proj).all() and np.allclose(proj.sum(-1),1) and (proj[y==0]==0).all()
            for dr,tab in [("direct_current_composition",xy[0]),("direct_future_composition",xy[1]),
                           ("anchored_future_composition",proj),("environmental_CLR_perturbation",dz)]:
                write(pd.DataFrame(tab,index=pd.Index(d.ids,name="SampleID"),columns=d.features[key]),PROJ/dr/f"{g}_{key}.tsv",True)
            baseline.append([g,key,max(abs(proj.sum(1)-1)),float(np.max(abs(no[1]-y))),
                             int(((y==0)&(proj>0)).sum()), int((~support).sum()),int(((y>0)&~support).sum()),
                             float(y[d.ccs][:,d.indidx].sum(1).mean()) if key=="MAG" else np.nan])
            ii,jj=np.nonzero(~support)
            mask_records.append(pd.DataFrame(dict(GCM=g,Matrix=key,SampleID=d.ids[ii],Feature=d.features[key][jj],
                                                  Observed_fraction=y[ii,jj],Neutral_delta=dz[ii,jj])))
            archive[f"{key}_primary"]=proj
            archive[f"{key}_direct"]=xy
            archive[f"{key}_dz"]=dz
            archive[f"{key}_supported"]=support
            archive[f"{key}_delta"]=pseudo
            for name,opts in DISTANCE_TESTS:
                alt,*_=paired(g,**opts)
                archive[f"{key}_{name}"]=evaluate_pair(alt,y)[1]
            archive[f"{key}_Quarter minimum"]=evaluate_pair(w,y,fraction=.25)[1]
            archive[f"{key}_Positive anchor"]=evaluate_pair(w,y,anchor_mode="positive")[1]
            archive[f"{key}_Recruitment 1%"]=evaluate_pair(w,y,anchor_mode="recruit")[1]
            archive[f"{key}_Clip ln4"]=anchored(y,np.clip(dz,-np.log(4),np.log(4)))
            for lam in [0,.25,.5,.75]:
                archive[f"{key}_Lambda{lam:g}"]=anchored(y,dz*lam)
            active=d.selected[key]
            old_y=close(y[:,active])
            old_proj=evaluate_pair(w,old_y)[1]
            padded=y.copy()
            padded[:,active]=old_proj*y[:,active].sum(1,keepdims=True)
            archive[f"{key}_Legacy feature universe"]=padded
            for spec in ANCHOR_TESTS:
                p=archive[f"{key}_{spec}"]
                shift=np.abs(p-y).sum(1)/2
                sens_summary.extend([dict(GCM=g,Matrix=key,Spec=spec,SampleID=s,Bray_displacement=b,
                                          New_nonzero=int(k),Missing_mass_retained=bool(np.all(a[~active]==c[~active])) if spec=="Legacy feature universe" else np.nan)
                                     for s,b,k,a,c in zip(d.ids,shift,((p>0)&(y==0)).sum(1),p,y)])
        np.savez_compressed(PROJ/"scenario_arrays"/f"{g}.npz",**archive)
    dd=pd.DataFrame(dom,columns=["GCM","SampleID","BootstrapStation","Region","SourceStudy","MESS","MESS_limiting_variable",
                                 "Out_of_range","Normalized_range_violation","Mahalanobis","Training_Mahalanobis_P95","Novel_covariance",
                                 "Nearest_distance","Training_Nearest_P95","Distant_analogue","Effective_donors","Training_Effective_P05",
                                 "Concentrated_weight","Status"])
    dd["Station_in_domain"]=dd.groupby(["GCM","BootstrapStation"]).Status.transform(lambda x:x.eq("In-domain").all())
    write(dd,ENV/"applicability_domain.tsv")
    write(dd.groupby(["GCM","Region","Status"]).size().rename("N_samples").reset_index(),ENV/"domain_by_GCM_region.tsv")
    write(dd[dd.Region.eq("CCS")],ENV/"CCS_applicability.tsv")
    write(pd.DataFrame(details,columns=["GCM","Period","SampleID","Target_station","Donor","Donor_station","Donor_region","Donor_study",
                                         "Distance","Weight","Donor_station_total_weight","Effective_donor_count"]),PROJ/"donor_weight_summary.tsv")
    write(pd.DataFrame(sourcereg,columns=["GCM","Period","SampleID","Group_type","Group","Total_weight","Effective_donors"]),
          PROJ/"donor_source_region_contributions.tsv")
    write(pd.DataFrame(baseline,columns=["GCM","Matrix","Max_closure_error","No_environment_change_max_error","Zero_to_positive",
                                         "Unsupported_feature_site_pairs","Positive_anchor_unsupported","Observed_CCS_indicator_fraction"]),
          PROJ/"baseline_preservation_audit.tsv")
    write(pd.concat(mask_records,ignore_index=True),PROJ/"neutral_unsupported_donor_features.tsv")
    ss=pd.DataFrame(sens_summary)
    write(ss[~ss.Spec.str.startswith("Lambda")],PROJ/"anchor_zero_handling_sensitivity.tsv")
    write(ss[ss.Spec.str.startswith("Lambda")],PROJ/"perturbation_strength_sensitivity.tsv")
    env=[]
    for g in GCM:
        for i,s in enumerate(d.ids):
            for j,v in enumerate(VAR):
                env.append([g,s,d.region[i],v,d.raw[g][0,i,j],d.raw[g][1,i,j],d.raw[g][1,i,j]-d.raw[g][0,i,j]])
    write(pd.DataFrame(env,columns=["GCM","SampleID","Region","Variable","Current","Future","Difference"]),ENV/"environment_change.tsv")


def summarize_communities():
    """Compare paired community outcomes across regions."""
    r0=region_weights()
    reg,cp,pair_prec,baseline,sample_qc=[],[],[],[],[]
    for g in GCM:
        a=primary(g)
        dom,sup,ns=supported_w(g)
        for key in YKEY:
            o,y=d.y[key],a[f"{key}_primary"]
            sample_qc.append(pd.DataFrame(dict(GCM=g,Matrix=key,SampleID=d.ids,Region=d.region,
                                                Bray_displacement=distances(o,y,"Bray"),
                                                Aitchison_displacement=distances(clr(o),clr(y),"Aitchison"))))
            for scope,w in [("All sites",r0),("In-domain only",dom)]:
                df=community_table(community(o,y,w),GCM=g,Matrix=key,Scope=scope)
                if scope=="In-domain only":
                    df["Supported_region_station_counts"]="|".join(f"{r}:{n}" for r,n in zip(REG_NAMES,ns))
                cp.append(df)
                if scope=="All sites":
                    h=sitepair_distance(o,y)
                    h.insert(0,"Matrix",key);h.insert(0,"GCM",g)
                    pair_prec.append(h)
                for rank,(names,mask) in d.taxa[key].items():
                    c=(w@o) @ mask.T
                    f=(w@y) @ mask.T
                    reg.append(pd.DataFrame(dict(GCM=g,Matrix=key,Scope=scope,Rank=rank,
                         Region=np.repeat(REG_NAMES,len(names)),Taxon=np.tile(names,5),Current=c.ravel(),
                         Future=f.ravel(),Delta_pp=(100*(f-c)).ravel(),Log2FC=fold_change(c,f).ravel())))
            for mode,zero,one in [
                ("Observed baseline",o,o),
                ("Direct analogue",a[f"{key}_direct"][0],a[f"{key}_direct"][1]),("Anchored analogue",o,y)]:
                c=community_table(community(zero,one,r0),GCM=g,Matrix=key,Method=mode)
                baseline.append(c[c.Endpoint.eq("Between")])
    cat=pd.concat(reg,ignore_index=True)
    write(cat,COMM/"regional_taxonomic_composition.tsv")
    direction=direction_table(cat,["Matrix","Scope","Rank","Region","Taxon"],"Delta_pp",1e-6)
    write(direction,COMM/"taxonomic_GCM_directions.tsv")
    dat=pd.concat(cp,ignore_index=True)
    write(dat,COMM/"all_community_endpoints.tsv")
    write(dat[dat.Endpoint.eq("Alpha")],COMM/"regional_alpha_diversity.tsv")
    write(dat[dat.Endpoint.eq("Dispersion")],COMM/"regional_dispersion.tsv")
    write(dat[dat.Endpoint.eq("Displacement")],COMM/"regional_current_future_displacement.tsv")
    write(dat[dat.Endpoint.eq("CCS comparison")],COMM/"CCS_vs_current_regions.tsv")
    same=dat[dat.Endpoint.eq("Between") & dat.Reference.str.startswith("CCS |")]
    write(same,COMM/"CCS_vs_future_regions.tsv")
    write(pd.concat([same,dat[dat.Endpoint.eq("CCS comparison")]]),COMM/"CCS_region_distance_change.tsv")
    write(dat[dat.Endpoint.eq("West")],COMM/"West_Antarctic_convergence.tsv")
    write(dat[dat.Endpoint.eq("Between")],COMM/"interregional_distance_change.tsv")
    write(pd.concat(pair_prec,ignore_index=True),COMM/"regional_pair_mean_distance_sensitivity.tsv")
    write(pd.concat(sample_qc,ignore_index=True),COMM/"individual_displacement.tsv")
    base=pd.concat(baseline,ignore_index=True)
    write(base,COMM/"direct_vs_anchored.tsv")
    z=dat[dat.Endpoint.isin(["Between","CCS comparison","West"])].pivot(index=["GCM","Matrix","Scope","Endpoint","Contrast","Reference"],columns="Metric",values="Delta").reset_index()
    z["Sign_agrees"]=np.where(z[["Bray","Aitchison"]].notna().all(axis=1),np.sign(z.Bray)==np.sign(z.Aitchison),np.nan)
    write(z,COMM/"Bray_Curtis_Aitchison_agreement.tsv")


def summarize_indicators():
    """Summarize response of every MAG under the fixed 280-reference denominator."""
    r=region_weights()
    rows,tot,sample,grp,source=[],[],[],[],[]
    o=d.y["MAG"]
    for g in GCM:
        z=primary(g)
        f=z["MAG_primary"]
        for scope,w in [("All sites",r),("In-domain only",supported_w(g)[0])]:
            cc,ff=w@o,w@f
            rows.append(pd.DataFrame(dict(GCM=g,Scope=scope,Region=np.repeat(REG_NAMES,280),MAG_ID=np.tile(d.features["MAG"],5),
                      Current=cc.ravel(),Future=ff.ravel(),Delta_pp=100*(ff-cc).ravel(),Log2FC=fold_change(cc,ff).ravel(),
                      Very_low_current=(cc<1e-6).ravel(),In_indicator=np.tile(np.isin(d.features["MAG"],d.ind.index),5),
                      In_HQ=np.tile(np.isin(d.features["MAG"],d.hqid),5))))
        w=r
        x,y=z["MAG_direct"]
        modes={"Observed current":o,"Direct current":x,"Direct future":y,"Anchored future":f}
        for mode,p in modes.items():
            v=p[:,d.indidx].sum(1)
            logbal=np.log2((v+EPS)/(1-v+EPS))
            for i,name in enumerate(REG_NAMES):
                tot.append([g,name,mode,(r@v)[i],(r@logbal)[i]])
            sample.append(pd.DataFrame(dict(GCM=g,SampleID=d.ids,Region=d.region,Method=mode,Indicator_fraction=v,
                                            Indicator_vs_other_log2_balance=logbal,Detected_indicators=(p[:,d.indidx]>0).sum(1),
                                            Detected_count_type="Observed" if mode=="Observed current" else "Model support only")))
        mask=np.isin(d.features["MAG"],d.ind.index)
        for rank,(levels,mp) in d.taxa["MAG"].items():
            a=((r@o)*mask)@mp.T
            b=((r@f)*mask)@mp.T
            grp.append(pd.DataFrame(dict(GCM=g,Rank=rank,Region=np.repeat(REG_NAMES,len(levels)),Taxon=np.tile(levels,5),
                                         Current=a.ravel(),Future=b.ravel(),Delta_pp=100*(b-a).ravel())))
        for spec in ["primary","Within-source","Source-balanced"]:
            a=(r@o)[0,d.indidx]; b=(r@z[f"MAG_{spec}"])[0,d.indidx]
            source.append(pd.DataFrame(dict(GCM=g,Spec=spec,MAG_ID=d.ind.index,Current=a,Future=b,Delta_pp=(b-a)*100,
                                             Log2FC=fold_change(a,b))))
    m=pd.concat(rows,ignore_index=True)
    write(m,IND/"all280_MAG_future_changes.tsv")
    ii=m[m.In_indicator].merge(d.ind.rename_axis("MAG_ID").reset_index(),on="MAG_ID",validate="many_to_one")
    write(ii,IND/"indicator102_MAG_future_changes.tsv")
    tot=pd.DataFrame(tot,columns=["GCM","Region","Method","Indicator_fraction","Indicator_vs_other_log2_balance"])
    write(tot,IND/"indicator_MAG_total_representation.tsv")
    write(pd.concat(sample,ignore_index=True),IND/"indicator_vs_nonindicator_balance.tsv")
    write(pd.concat(grp,ignore_index=True),IND/"indicator_MAG_taxonomic_summary.tsv")
    write(pd.concat(source,ignore_index=True),IND/"indicator_MAG_source_sensitivity.tsv")
    focus=ii[ii.Scope.eq("All sites")&ii.Region.eq("CCS")]
    dr=direction_table(focus,["MAG_ID"],"Delta_pp",1e-6)
    write(dr,IND/"indicator_MAG_GCM_direction.tsv")
    cross=read(PRE/"13_Supplementary_Tables/indicator_MAG_16S_genus_mapping.tsv").drop(columns="Response_group",errors="ignore")
    tax=read(COMM/"regional_taxonomic_composition.tsv")
    tax=tax[(tax.Matrix=="16S")&(tax.Rank=="Genus")&(tax.Scope=="All sites")&(tax.Region=="CCS")][["GCM","Taxon","Delta_pp","Log2FC"]]
    tax=tax.rename(columns={"Taxon":"16S_path","Delta_pp":"16S_Delta_pp","Log2FC":"16S_Log2FC"})
    merge=focus[["GCM","MAG_ID","Delta_pp","Log2FC"]].merge(cross,on="MAG_ID").merge(tax,on=["GCM","16S_path"],how="left")
    merge["Direction_agrees"]=np.where(merge["16S_Delta_pp"].notna(),np.sign(merge.Delta_pp)==np.sign(merge["16S_Delta_pp"]),np.nan)
    write(merge,IND/"indicator_MAG_16S_concordance.tsv")


def project_functions():
    """Calculate HQ-based potential and reconcile contributions on the common denominator."""
    d=dataset()
    r=region_weights()
    m0=d.y["MAG"]
    cns,colnames=d.fnums,d.hq_annotations
    i0,i1=cns[0],sum(cns)
    names=np.concatenate([d.ko.columns,d.modules.columns,d.modules.columns])
    types=["KO"]*i0+["Module"]*cns[1]+["Complete module carrier"]*cns[1]
    keys=pd.DataFrame({"Type":types,"Feature":names})
    carrier=np.where(np.asarray(types)=="KO",np.r_[d.ko.sum().to_numpy(),np.zeros(38)],np.nan)
    states={"KO_current_future_potential":[],"Module_current_future_potential":[]}
    all_,denoms,parts,nparts,individualmod,individualko,extra,qp,summary_tax=[],[],[],[],[],[],[],[],[]
    mat=d.hq_annotations
    ko_status=read(PRE/"00_input_audit/MAG_KO_Module_matching.tsv").query("Type=='KO'").set_index("Feature").Status
    for g in GCM:
        a=primary(g)
        f=a["MAG_primary"]
        p=np.stack([m0,f])
        total=p[:,:,d.hqidx].sum(-1)
        weighted=np.stack([normalized_hq(z)@mat for z in p])
        denoms.append(pd.DataFrame({"GCM":g,"SampleID":d.ids,"Region":d.region,"Observed_HQ_catalogue_fraction":total[0],
                                     "Future_HQ_catalogue_fraction":total[1],"Reliable_both":(total>=HQ_MIN).all(0)}))
        for tab,part,cols in [("KO_current_future_potential",weighted[:,:,:i0],d.ko.columns),
                              ("Module_current_future_potential",weighted[:,:,i0:],list(d.modules.columns)+[f"{m}_complete" for m in d.modules.columns])]:
            for date,x in zip(["Observed","Future"],part):
                # Observations are identical across GCMs and need one stored row per site.
                if date=="Observed" and g!=GCM[0]: continue
                df=pd.DataFrame(x,columns=cols)
                df.insert(0,"SampleID",d.ids);df.insert(0,"Period",date);df.insert(0,"GCM",g if date=="Future" else "Observed")
                states[tab].append(df)
        for scope,w in [("All sites",r),("In-domain only",supported_w(g)[0])]:
            u,v=functional_weights(m0,f,w)
            diff=v-u
            c,t=u@mat,v@mat
            indicator=diff[:,d.ishqind]@mat[d.ishqind]
            others=diff[:,~d.ishqind]@mat[~d.ishqind]
            np.testing.assert_allclose(indicator+others,t-c,atol=1e-12,equal_nan=True)
            raw0,raw1=w@m0[:,d.hqidx],w@f[:,d.hqidx]
            full=raw1@mat-raw0@mat
            # Exact product decomposition at each site, then paired station/region aggregation.
            reliable=(total>=HQ_MIN).all(0)
            paired_w=close(w*reliable)
            scale_component=(paired_w @ np.nan_to_num((total[1]-total[0])[:,None]*(weighted[1]+weighted[0])/2))
            inner_component=(paired_w @ np.nan_to_num((total[1]+total[0])[:,None]*(weighted[1]-weighted[0])/2))
            paired_full=(paired_w @ (p[1][:,d.hqidx]-p[0][:,d.hqidx])) @ mat
            np.testing.assert_allclose(scale_component+inner_component,paired_full,atol=2e-12,equal_nan=True)
            for j,region in enumerate(REG_NAMES):
                base=keys.assign(GCM=g,Scope=scope,Region=region,Current=c[j],Future=t[j],Delta_pp=100*(t[j]-c[j]),
                                 Log2FC=fold_change(c[j],t[j]),HQ_carrier_count=carrier)
                base["KO_status"]=base.Feature.map(ko_status)
                all_.append(base)
                parts.append(keys.assign(GCM=g,Scope=scope,Region=region,Contribution_pp=100*indicator[j],Total_delta_pp=100*(t[j]-c[j])))
                nparts.append(keys.assign(GCM=g,Scope=scope,Region=region,Contribution_pp=100*others[j],Total_delta_pp=100*(t[j]-c[j])))
                extra.append(keys.assign(GCM=g,Scope=scope,Region=region,Dynamic_HQ_change_pp=100*(t[j]-c[j]),
                           Full_catalogue_annotated_HQ_change_pp=100*full[j],Difference_pp=100*((t[j]-c[j])-full[j]),
                           Paired_full_catalogue_change_pp=100*paired_full[j],HQ_representation_component_pp=100*scale_component[j],
                           HQ_internal_reweighting_component_pp=100*inner_component[j]))
                qp.append(pd.DataFrame(dict(GCM=g,Scope=scope,Region=region,MAG_ID=d.hqid,
                             Indicator=d.ishqind,Current_HQ_weight=u[j],Future_HQ_weight=v[j],Delta_HQ_weight=diff[j])))
                if scope=="All sites":
                    v0=(100*diff[j,:,None]) * d.modules.to_numpy()
                    individualmod.append(pd.DataFrame(dict(GCM=g,Region=region,MAG_ID=np.repeat(d.hqid,cns[1]),
                                              Module_ID=np.tile(d.modules.columns,len(d.hqid)),Contribution_pp=v0.ravel(),
                                              Indicator=np.repeat(d.ishqind,cns[1]))))
                if scope=="All sites" and region=="CCS":
                    ri,ki=np.nonzero(d.ko.to_numpy())
                    individualko.append(pd.DataFrame(dict(GCM=g,Region=region,MAG_ID=d.hqid[ri],
                                              KO=d.ko.columns[ki],Contribution_pp=100*diff[j,ri],Indicator=d.ishqind[ri])))
                    for rank,(levels,mask) in d.taxa["MAG"].items():
                        if rank not in ("Phylum","Class","Genus"): continue
                        tax=mask[:,d.hqidx].toarray()
                        # Exact sums across jointly annotated carrier genomes.
                        sel=np.flatnonzero(tax.sum(1)>0)
                        ff=(tax[sel]*diff[j])@mat
                        for ii,taxon in zip(sel,ff):
                            p1=keys.assign(GCM=g,Rank=rank,Taxon=levels[ii],Contribution_pp=100*taxon)
                            summary_tax.append(p1[(p1.Type=="Module")|p1.Feature.isin(d.marker.Feature)])
    z=pd.concat(all_,ignore_index=True)
    for label,ts in states.items(): write(pd.concat(ts,ignore_index=True),FUNC/f"{label}.tsv")
    write(z[z.Type.eq("KO")],FUNC/"KO_change_summary.tsv")
    write(z[~z.Type.eq("KO")],FUNC/"Module_change_summary.tsv")
    write(pd.concat(denoms,ignore_index=True),FUNC/"HQ_catalogue_denominators.tsv")
    write(pd.concat(parts,ignore_index=True),FUNC/"indicator_HQ_functional_contribution.tsv")
    write(pd.concat(nparts,ignore_index=True),FUNC/"nonindicator_HQ_functional_contribution.tsv")
    im=pd.concat(individualmod,ignore_index=True)
    annot=d.quality.GTDB_taxonomy.rename("GTDB_taxonomy").rename_axis("MAG_ID").reset_index()
    assert im.MAG_ID.isin(d.hqid).all()
    write(im.merge(annot,on="MAG_ID",validate="many_to_one"),FUNC/"individual_MAG_Module_contribution.tsv")
    write(pd.concat(individualko,ignore_index=True),FUNC/"individual_MAG_KO_contribution.tsv")
    write(pd.concat(qp,ignore_index=True),FUNC/"HQ_MAG_weight_decomposition.tsv")
    write(pd.concat(summary_tax,ignore_index=True),FUNC/"functional_carrier_taxonomic_summary.tsv")
    write(pd.concat(extra,ignore_index=True),FUNC/"functional_denominator_sensitivity.tsv")
    mark=z[z.Type.eq("KO")].merge(d.marker,on="Feature")
    write(mark,FUNC/"marker_KO_response_summary.tsv")
    write(direction_table(z,["Type","Scope","Region","Feature"],"Delta_pp",1e-6),FUNC/"functional_GCM_directions.tsv")
    np.testing.assert_allclose(im.groupby(["GCM","Region","Module_ID"]).Contribution_pp.sum().sort_index().to_numpy(),
                               z[z.Type.eq("Module")&z.Scope.eq("All sites")].set_index(["GCM","Region","Feature"]).Delta_pp.sort_index().to_numpy(),
                               atol=2e-12,equal_nan=True)


def bootstrap_uncertainty():
    """Paired station resampling and spatial-residual sensitivity."""

    d=dataset()
    B = NBOOT
    DEST = UNC / "paired_draw_arrays"
    DEST.mkdir(exist_ok=True)
    BATCH=25
    RHO=[0.,.5,.9]
    methods=["Donor_and_regional","Donor_only","Regional_only","Residual_rho0","Residual_rho0.5","Residual_rho0.9",
             "No_forcing_residual_rho0","No_forcing_residual_rho0.5","No_forcing_residual_rho0.9","In_domain_combined"]
    r0=region_weights()
    N=len(d.members)
    dimo=list(community(d.y["16S"],d.y["16S"],r0))
    method_index={k:i for i,k in enumerate(methods)}
    strata=[x.Block_index.to_numpy() for k,x in pool_groups().groupby(["Region","SourceStudy"])]
    bs=np.zeros((2,B,N),dtype=np.int8)
    err=np.zeros((2,B,N),dtype=np.uint8)
    for b in range(B):
        for j in range(2):
            rng=make_rng(6,b,j)
            for a in strata:
                bs[j,b,a]=np.bincount(rng.choice(a,len(a),replace=True),minlength=N)[a]
            for z in np.unique(d.study):
                a=np.flatnonzero(d.study[d.first]==z)
                err[j,b,a]=rng.choice(a,len(a),replace=True)

    def residuals(g,key):
        f=np.load(CV/f"{g}_{key}_LO_station_observed_prediction_vectors.npz")
        x=clr(d.y[key])-clr(f["All-source"].astype(float))
        row=np.stack([x[q].mean(0) for q in d.members])
        for z in d.studies:
            a=d.study[d.first]==z
            row[a]-=row[a].mean(0)
        return row

    def safe_agg(x,weights):
        return weights@x

    def calc(g,lo,hi):
        target=DEST/f"{g}_{lo+1:04}_{hi:04}.npz"
        if target.exists():
            with np.load(target) as f:
                if len(f["Draw"])==hi-lo: return
        curr=primary(g)
        wdom,indom,nvalid=supported_w(g)
        train,reg=bs[:,lo:hi]
        wmain=batch_primary_weights(g,train.astype(float))
        rw=np.stack([region_weights(x) for x in reg])
        wd=np.stack([region_weights(x,indom) for x in reg])
        wd[:,nvalid<2,:]=np.nan
        archive=dict(Draw=np.arange(lo+1,hi+1),Donor_multiplicity=train,Regional_multiplicity=reg,Residual_station_indices=err[:,lo:hi],
                     Station=d.stations.astype(str),SampleID=d.ids.astype(str),Method=np.array(methods),Regional_name=np.array(REG_NAMES),
                     Community_endpoint=np.array(["|".join(x) for x in dimo]))
        residual_i=err[:,lo:hi][:,:,d.block]
        for key in YKEY:
            y=d.y[key]
            direct,z=batch_anchor(wmain,y)
            p=anchored(y,z)
            archive[f"{key}_future"]=p.astype(np.float32)
            archive[f"{key}_direct"]=direct.astype(np.float32)
            del direct
            r=residuals(g,key)
            y0=y
            outcomes=[p,p,curr[f"{key}_primary"]]
            wout=[rw,r0,rw]
            m=[reg,None,reg]
            re1,re2=r[residual_i[0]],r[residual_i[1]]
            for rho in RHO:
                dz=(rho-1)*re1+np.sqrt(1-rho*rho)*re2
                outcomes.append(anchored(y,z+dz)); wout.append(rw); m.append(reg)
            for rho in RHO:
                dz=(rho-1)*re1+np.sqrt(1-rho*rho)*re2
                outcomes.append(anchored(y,dz)); wout.append(rw); m.append(reg)
            outcomes.append(p); wout.append(wd); m.append(reg)
            cm,rm,ft,bal=[],[],[],[]
            for k,p1,ww,mm in zip(methods,outcomes,wout,m):
                a=community(y0,p1,ww,mm)
                cm.append(np.broadcast_to(community_delta(a),(hi-lo,len(dimo))))
                if key=="MAG":
                    b0,b1=ww@y0,ww@p1
                    b0=np.broadcast_to(b0,b1.shape)
                    rm.append(np.stack([b0,b1],axis=1).astype(np.float32))
                    q0,q1=functional_weights(y0,p1,ww)
                    ft.append(np.stack([q0,q1],axis=1).astype(np.float32))
                    h0,h1=(100*np.sum(b0[...,d.indidx],axis=-1)),(100*np.sum(b1[...,d.indidx],axis=-1))
                    bal.append(np.stack([h0,h1],axis=1))
                if k in ("Donor_and_regional","In_domain_combined"):
                    archive[f"{key}_{k}_regional_pair"]=np.stack([ww@y0,ww@p1],axis=1).astype(np.float32)
            archive[f"{key}_community_delta"]=np.stack(cm,axis=1).astype(np.float32)
            if key=="MAG":
                archive["MAG_regional_pair"]=np.stack(rm,axis=1)
                archive["HQ_regional_pair"]=np.stack(ft,axis=1)
                archive["Indicator_total_pp_pair"]=np.stack(bal,axis=1).astype(np.float32)
        tmp=target.with_suffix(".working.npz")
        np.savez_compressed(tmp,**archive)
        tmp.replace(target)

    w0=batch_primary_weights(GCM[0],np.ones((1,N)))[0]
    np.testing.assert_allclose(w0,paired(GCM[0])[0],atol=2e-13)
    for g in GCM:
        for lo in range(0,B,BATCH):
            calc(g,lo,min(lo+BATCH,B))

    def keyframes(s,shape,prefix=""):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",RuntimeWarning)
            return {f"{prefix}{k}":v.reshape(shape).ravel() for k,v in ci(s).items()}

    def summarize(g):
        d=dataset()
        files=sorted(DEST.glob(f"{g}_*.npz"))
        fields=["16S_community_delta","MAG_community_delta","MAG_regional_pair","HQ_regional_pair","Indicator_total_pp_pair",
                "16S_Donor_and_regional_regional_pair","16S_In_domain_combined_regional_pair","MAG_Donor_and_regional_regional_pair","MAG_In_domain_combined_regional_pair"]
        buffers={k:[] for k in fields}
        for f in files:
            with np.load(f) as obj:
                for k in fields:
                    buffers[k].append(obj[k])
        assert len(files)==40
        b={k:np.concatenate(v) for k,v in buffers.items()}
        meta=pd.DataFrame(dimo,columns=["Endpoint","Contrast","Reference","Metric"])
        res={k:[] for k in ["comm","tax","mag","ind","function","contributions","individual","balance"]}
        p0=sum(d.fnums)
        fn=np.concatenate([d.ko.columns,d.modules.columns,d.modules.columns])
        types=np.repeat(["KO","Module","Complete module carrier"],[d.fnums[0],d.fnums[1],d.fnums[1]])
        for j,method in enumerate(methods):
            for k in YKEY:
                vals=b[f"{k}_community_delta"][:,j]
                res["comm"].append(meta.assign(GCM=g,Matrix=k,Uncertainty=method,**keyframes(vals,-1)))
            ip=b["Indicator_total_pp_pair"][:,j]
            ilog=np.log2((ip+EPS)/(100-ip+EPS))
            res["ind"].append(pd.DataFrame(dict(GCM=g,Uncertainty=method,Region=REG_NAMES,
                                **keyframes(ip[:,1]-ip[:,0],-1))))
            res["balance"].append(pd.DataFrame(dict(GCM=g,Uncertainty=method,Region=REG_NAMES,
                                **keyframes(ilog[:,1]-ilog[:,0],-1))))
            if method.startswith("No_forcing"): continue
            mags=b["MAG_regional_pair"][:,j].astype(float)
            dfmag=100*(mags[:,1]-mags[:,0])
            lfc=fold_change(mags[:,0],mags[:,1])
            res["mag"].append(pd.DataFrame(dict(GCM=g,Uncertainty=method,Region=np.repeat(REG_NAMES,280),
                Feature=np.tile(d.features["MAG"],5),**keyframes(dfmag,-1),**keyframes(lfc,-1,"Log2FC_"))))
            hq=b["HQ_regional_pair"][:,j].astype(float)
            hd=100*(hq[:,1]-hq[:,0])
            for start in range(0,len(fn),256):
                ix=slice(start,min(start+256,len(fn)))
                functions=d.hq_annotations[:,ix]
                cc,ff=hq[:,0]@functions,hq[:,1]@functions
                z=100*(ff-cc)
                kwargs=dict(GCM=g,Uncertainty=method,Region=np.repeat(REG_NAMES,len(fn[ix])),
                            Type=np.tile(types[ix],5),Feature=np.tile(fn[ix],5))
                res["function"].append(pd.DataFrame(kwargs|keyframes(z,-1)|keyframes(fold_change(cc,ff),-1,"Log2FC_")))
                if method in ["Donor_and_regional","In_domain_combined"]:
                    for sub,mask in [("Indicator HQ",d.ishqind),("Nonindicator HQ",~d.ishqind)]:
                        sub_delta=hd[...,mask]@functions[mask]
                        res["contributions"].append(pd.DataFrame(kwargs|dict(Group=sub)|keyframes(sub_delta,-1)))
            if method=="Donor_and_regional":
                contribution=hd[...,None]*d.modules.to_numpy()[None,None,:,:]
                res["individual"].append(pd.DataFrame(dict(GCM=g,Region=np.repeat(REG_NAMES,len(d.hqid)*d.modules.shape[1]),
                    MAG_ID=np.tile(np.repeat(d.hqid,len(d.modules.columns)),5),
                    Module_ID=np.tile(d.modules.columns,5*len(d.hqid)),**keyframes(contribution,-1))))
        for scope in ["Donor_and_regional","In_domain_combined"]:
            for k in YKEY:
                p=b[f"{k}_{scope}_regional_pair"]
                for rank,(taxes,mask) in d.taxa[k].items():
                    x=(mask@p.reshape(-1,p.shape[-1]).T).T.reshape(B,2,5,-1)
                    res["tax"].append(pd.DataFrame(dict(GCM=g,Matrix=k,Uncertainty=scope,Rank=rank,Region=np.repeat(REG_NAMES,len(taxes)),
                        Taxon=np.tile(taxes,5),**keyframes(100*(x[:,1]-x[:,0]),-1),
                        **keyframes(fold_change(x[:,0],x[:,1]),-1,"Log2FC_"))))
        for name,items in res.items():
            write(pd.concat(items,ignore_index=True),UNC/f"{g}_{name}_intervals.tsv")

    for g in GCM:
        key=UNC/f"{g}_tax_intervals.tsv"
        if not key.exists(): summarize(g)


def simulate_null_models():
    """Refit anchored scenarios under constrained station shuffles and dependency controls."""

    P = NPERM
    G = GCM
    work = NULL / "null_draw_arrays"
    work.mkdir(exist_ok=True)
    strata_df=pool_groups()
    groupcols=["SourceStudy","Region","SamplingMonth","Block_size"]
    grouping=[v.Block_index.to_numpy() for _,v in strata_df.groupby(groupcols)]
    random_grouping=[v.Block_index.to_numpy() for _,v in strata_df.groupby("Block_size")]
    moved=np.zeros(len(d.members),bool)
    for a in grouping:
        if len(a)>1: moved[a]=True
    groups=strata_df.assign(Movable=moved)
    groups["Stratum_size"]=groups.groupby(groupcols).Block_index.transform("size")
    write(groups,NULL/"permutation_strata.tsv",True)
    # Each target uses a permutation of eligible donors only. Rankings are shared across targets,
    # GCMs and both biological matrices, and ties are excluded by using the same fixed seed.
    def permutations(groups,stage):
        base=np.broadcast_to(np.arange(len(d.ids),dtype=np.uint8),(30,30))
        retained=[]
        seen={base.tobytes()}
        rng=make_rng(7,stage)
        while len(retained)<P:
            keys=rng.random(len(d.members))
            q=base.copy()
            for own,rows in enumerate(d.members):
                for b in groups:
                    sel=b[b!=own]
                    if len(sel)<=1: continue
                    perm=sel[np.argsort(keys[sel])]
                    source=np.concatenate([d.members[s] for s in sel])
                    target=np.concatenate([d.members[s] for s in perm])
                    q[np.ix_(rows,source)]=target
            code=q.tobytes()
            if code not in seen:
                retained.append(q)
                seen.add(code)
        return np.stack(retained)

    # Distinct rank orders exceed the required draw count under the observed design.
    assert math.prod(math.factorial(len(a)) for a in grouping if len(a)>=3)>P
    map_env=permutations(grouping,1)
    map_random=permutations(random_grouping,2)
    maps={"Constrained environment":map_env,"Random matched mixture":map_random}
    reference=list(community(d.y["16S"],d.y["16S"],region_weights()))
    sel_keys=[i for i,(a,b,ref,m) in enumerate(reference) if a in ("Between","West","CCS comparison")]
    r=region_weights()
    threshold={"All MAG log2FC":np.log2(1.5),"Indicator log2FC":np.log2(1.5),"KO":.01,"Module":.01}
    carrier=d.ko.to_numpy(bool)
    var_ko=(carrier.sum(0)>0)&(carrier.sum(0)<len(carrier))
    var_module=d.modules.nunique().to_numpy()>1
    real_rows,summary,count_rows,smoothing=[],[],[],[]
    diff_weights=[]
    observed_effect=[]
    for g in G:
        a=primary(g)
        o=d.y["MAG"]
        f=a["MAG_primary"]
        u,v=functional_weights(o,f,r)
        diff_weights.append(v[0]-u[0])
        observed_effect.append((v[0]-u[0])@carrier[:,var_ko])
        z=a["Weight"]
        for method,mapping in maps.items():
            prefix="env" if method=="Constrained environment" else "random"
            stores={k:[] for k in ["16S_anchored","MAG_anchored","16S_direct","MAG_direct","MAG_current_future","HQ_delta"]}
            for start in range(0,P,35):
                hi=min(start+35,P)
                fname=work/f"{prefix}_{g}_{start+1:04}_{hi:04}.npz"
                if not fname.is_file():
                    m=mapping[start:hi]
                    b=np.empty((len(m),)+z.shape,dtype=float)
                    np.put_along_axis(b,np.broadcast_to(m[:,None],b.shape),np.broadcast_to(z,b.shape),axis=-1)
                    ar=dict(Draw=np.arange(start+1,hi+1),Target_station_library_permutation=m)
                    for key in YKEY:
                        y=d.y[key]
                        fitted,dz=batch_anchor(b,y)
                        anchored_future=anchored(y,dz)
                        cq=community(y,anchored_future,r)
                        cq_direct=community(fitted[:,0],fitted[:,1],r)
                        ar[f"{key}_anchored"]=np.stack([np.stack(np.broadcast_arrays(*cq[reference[i]]),axis=-1) for i in sel_keys],axis=1)
                        ar[f"{key}_direct"]=np.stack([np.stack(cq_direct[reference[i]],axis=-1) for i in sel_keys],axis=1)
                        if key=="MAG":
                            ar["MAG_current_future"]=np.stack([np.broadcast_to(r@y,(len(m),5,280)),r@anchored_future],axis=-2)
                            w0,w1=functional_weights(y,anchored_future,r)
                            ar["HQ_delta"]=w1-w0
                    tmp=fname.with_suffix(".working.npz")
                    np.savez_compressed(tmp,**ar)
                    tmp.replace(fname)
                with np.load(fname) as ar:
                    for k in stores: stores[k].append(ar[k])
            ar={n:np.concatenate(v) for n,v in stores.items()}
            for key in YKEY:
                t=community(d.y[key],a[f"{key}_primary"],r)
                td=community(*a[f"{key}_direct"],r)
                for i,j in enumerate(sel_keys):
                    ep,con,ref,m=reference[j]
                    signal=float(t[reference[j]][1]-t[reference[j]][0])
                    direc=float(td[reference[j]][1]-td[reference[j]][0])
                    ds=ar[f"{key}_anchored"][:,i,1]-ar[f"{key}_anchored"][:,i,0]
                    ds_direct=ar[f"{key}_direct"][:,i,1]-ar[f"{key}_direct"][:,i,0]
                    ix={"GCM":g,"Null":method,"Matrix":key,"Endpoint":ep,"Contrast":con,"Reference":ref,"Metric":m}
                    for sim,(xx,dd,df) in enumerate(zip(ds,ds_direct,ar[f"{key}_direct"][:,i,0]),1):
                        real_rows.append(ix|dict(Simulation=sim,Anchored_delta=xx,Direct_delta=dd,Direct_current=df))
                    summary.append(ix|dict(Real=signal,Direct_real=direc,Null_median=np.median(ds),
                        Null_low=np.quantile(ds,.025),Null_high=np.quantile(ds,.975),
                        Empirical_P=(1+(np.abs(ds)>=abs(signal)-1e-12).sum())/(P+1) if np.ptp(ds)>EPS else np.nan))
                    if method=="Random matched mixture":
                        smoothing.append(ix|dict(True_observed_current=t[reference[j]][0],
                            Real_direct_current=td[reference[j]][0],Null_direct_current_median=np.median(ar[f"{key}_direct"][:,i,0]),
                            Real_anchored_change=signal,Null_anchored_change_median=np.median(ds)))
            vv=ar["MAG_current_future"][:,0]
            fm0,fm1=vv[:,0],vv[:,1]
            qdiff=ar["HQ_delta"][:,0]
            c0,c1=(r@o)[0],(r@f)[0]
            dx=fold_change(fm0,fm1)
            do=fold_change(c0,c1)
            rr=[]
            for name,actual,sim,features,eligible in [
                ("All MAG log2FC",do,dx,d.features["MAG"],c0>0),
                ("Indicator log2FC",do[d.indidx],dx[:,d.indidx],d.ind.index,c0[d.indidx]>0),
                ("KO",diff_weights[-1]@carrier,qdiff@carrier,d.ko.columns,var_ko),
                ("Module",diff_weights[-1]@d.modules.to_numpy(),qdiff@d.modules.to_numpy(),d.modules.columns,var_module),
                ("Indicator total",np.array([c1[d.indidx].sum()-c0[d.indidx].sum()]),
                 (fm1[:,d.indidx].sum(1)-fm0[:,d.indidx].sum(1))[:,None],np.array(["Indicator total"]),np.array([True]))]:
                varied=np.ptp(sim,axis=0)>EPS
                eligible=np.asarray(eligible)&varied
                pv=np.where(eligible,(1+(np.abs(sim)>=np.abs(actual)-EPS).sum(0))/(P+1),np.nan)
                rr.append(pd.DataFrame(dict(GCM=g,Null=method,Type=name,Feature=features,Real_effect=actual,
                    Null_median=np.median(sim,axis=0),Null_low=np.quantile(sim,.025,axis=0),Null_high=np.quantile(sim,.975,axis=0),
                    Eligible=eligible,Empirical_P=pv,BH_q=bh(pv))))
                if name in threshold:
                    tr=threshold[name]
                    n0=int(((np.abs(actual)>=tr)&eligible).sum())
                    ns=((np.abs(sim)>=tr)&eligible).sum(1)
                    count_rows.append(dict(GCM=g,Null=method,Type=name,Threshold=tr,Eligible=int(eligible.sum()),Observed=n0,
                        Null_median=np.median(ns),Null_low=np.quantile(ns,.025),Null_high=np.quantile(ns,.975),
                        Real_RMS=np.sqrt(np.mean(actual[eligible]**2)) if eligible.any() else np.nan,
                        Null_median_RMS=np.median(np.sqrt(np.mean(sim[:,eligible]**2,axis=1))) if eligible.any() else np.nan,
                        Empirical_P=(1+(ns>=n0).sum())/(P+1) if eligible.any() and np.ptp(ns)>0 else np.nan))
            write(pd.concat(rr,ignore_index=True),work/f"{prefix}_{g}_feature_tests.tsv")

    # Curveball chains retain both margins exactly. Chain is continued across draws.
    rng=make_rng(7,3)
    x=carrier[:,var_ko].copy()
    row,col=x.sum(1),x.sum(0)
    original_margins=x.copy()
    draws=[]
    mix_diag=[]
    fixed_path=work/"fixed_margin_packed.npz"
    if fixed_path.exists():
        f=np.load(fixed_path)
        draws=f["Effects"]
        mix_diag=f["Hamming"].tolist()
    else:
        packed=[]
        for step in range(P):
            for i,j in rng.integers(0,len(x),size=(len(x)*(50 if step==0 else 5),2)):
                if i==j: continue
                positions=np.flatnonzero(x[i]^x[j])
                k=int(x[i,positions].sum())
                if k<=0 or k==len(positions): continue
                mix=rng.permutation(positions)
                x[i,positions]=False
                x[j,positions]=False
                x[i,mix[:k]]=True
                x[j,mix[k:]]=True
            assert np.array_equal(x.sum(0),col) and np.array_equal(x.sum(1),row)
            mix_diag.append(np.count_nonzero(original_margins!=x)/x.size)
            draws.append(np.asarray(diff_weights)@x)
            packed.append(np.packbits(x,axis=1))
        np.savez_compressed(fixed_path,Effects=np.stack(draws),Packed=np.stack(packed),
                            Hamming=np.array(mix_diag),MAG_ID=d.hqid.to_numpy(dtype=str),
                            KO_ID=d.ko.columns[var_ko].to_numpy(dtype=str))
    draws=np.asarray(draws)
    fix=[]
    for i,g in enumerate(G):
        real=observed_effect[i]
        sim=draws[:,i]
        e=np.ptp(sim,axis=0)>EPS
        pv=np.where(e,(1+(np.abs(sim)>=np.abs(real)-EPS).sum(0))/(P+1),np.nan)
        feature=pd.DataFrame(dict(GCM=g,Null="Fixed margin KO",Type="KO",Feature=d.ko.columns[var_ko],
            Real_effect=real,Null_median=np.median(sim,axis=0),Null_low=np.quantile(sim,.025,axis=0),Null_high=np.quantile(sim,.975,axis=0),
            Eligible=e,Empirical_P=pv,BH_q=bh(pv)))
        write(feature,work/f"fixed_{g}_feature_tests.tsv")
        n=(np.abs(sim)>=.01).sum(1)
        no=(np.abs(real)>=.01).sum()
        for b,m in enumerate(n):
            fix.append([g,b+1,m,np.sqrt(np.mean(sim[b]**2)),mix_diag[b]])
        count_rows.append(dict(GCM=g,Null="Fixed margin KO",Type="KO",Threshold=.01,Eligible=int(e.sum()),Observed=no,
              Null_median=np.median(n),Null_low=np.quantile(n,.025),Null_high=np.quantile(n,.975),
              Real_RMS=np.sqrt(np.mean(real**2)),Null_median_RMS=np.median(np.sqrt(np.mean(sim**2,axis=1))),
              Empirical_P=(1+(n>=no).sum())/(P+1)))
    write(pd.DataFrame(fix,columns=["GCM","Simulation","KO_changes_ge_0.01","RMS","Packed_matrix_Hamming_vs_real"]),NULL/"KO_fixed_margin_null.tsv")
    raw=pd.DataFrame(real_rows)
    write(raw[raw.Null.eq("Constrained environment")],NULL/"environmental_association_null.tsv")
    write(raw[raw.Null.eq("Random matched mixture")],NULL/"random_analogue_smoothing_null.tsv")
    write(pd.DataFrame(smoothing),NULL/"direct_vs_anchored_smoothing_diagnostic.tsv")
    s=pd.DataFrame(summary)
    s["BH_q"]=s.groupby(["Null","Matrix","GCM","Metric"]).Empirical_P.transform(bh)
    write(s,NULL/"community_distance_null_summary.tsv")
    counts=pd.DataFrame(count_rows)
    counts["BH_q"]=counts.groupby("Null").Empirical_P.transform(bh)
    write(counts,NULL/"apparent_change_count_summary.tsv")
    ft=pd.concat([read(t) for t in sorted(work.glob("*_feature_tests.tsv"))],ignore_index=True)
    write(ft[ft.Type.str.startswith("Indicator")],NULL/"indicator_MAG_null_summary.tsv")
    write(ft[ft.Type.eq("All MAG log2FC")],NULL/"all_MAG_null_summary.tsv")
    write(ft[ft.Type.isin(["KO","Module"])],NULL/"KO_Module_null_summary.tsv")
    rrows=[]
    for g in G:
        a=primary(g)
        ww=a["Weight"].copy()
        ww[1]=ww[0]
        for key in YKEY:
            y=d.y[key]
            z,p,dz,_,_=evaluate_pair(ww,y)
            assert np.max(abs(z[0]-z[1]))==0 and np.max(abs(dz))==0 and np.max(abs(y-p))<5e-12
            rrows.append(dict(GCM=g,Matrix=key,Max_delta_CLR=abs(dz).max(),Max_anchor_difference=abs(p-y).max(),Passed=True))
    write(pd.DataFrame(rrows),NULL/"no_environment_change_audit.tsv")
    diff=[]
    for g in G:
        a=primary(g)
        y=d.y["MAG"]
        fut=a["MAG_primary"]
        raw=y*np.exp(a["MAG_dz"])
        h0=y[:,d.hqidx].sum(1)
        h1=fut[:,d.hqidx].sum(1)
        for j,s in enumerate(d.ids):
            for k,feature in enumerate(d.features["MAG"]):
                diff.append([g,s,d.region[j],feature,y[j,k],fut[j,k],a["MAG_dz"][j,k],raw[j,k],
                    raw[j].sum(),h0[j],h1[j],a["MAG_Quarter minimum"][j,k],a["MAG_Positive anchor"][j,k]])
    write(pd.DataFrame(diff,columns=["GCM","SampleID","Region","MAG_ID","Observed","Anchored","Raw_CLR_perturbation",
                                         "Unclosed_intermediate","Closure_denominator","Observed_HQ","Future_HQ",
                                         "Quarter_minimum_fraction","Positive_anchor_fraction"]),NULL/"closure_denominator_diagnostics.tsv")


def expand_uncertainty():
    """Expand exact individual binary-carrier intervals and taxonomic residual sensitivity."""

    root=UNC/"paired_draw_arrays"
    hq,tax=[],[]
    for g in GCM:
        files=sorted(root.glob(f"{g}_*.npz"))
        q=[]
        y=d.y["16S"]
        cv=np.load(CV/f"{g}_16S_LO_station_observed_prediction_vectors.npz")
        cv_error=clr(y)-clr(cv["All-source"].astype(float))
        residual=np.stack([cv_error[idx].mean(0) for idx in d.members])
        for name in d.studies:
            mask=d.study[d.first]==name
            residual[mask]-=residual[mask].mean(0)
        b={k:[] for k in (0,.5,.9)}
        for file in files:
            with np.load(file) as a:
                q.append(a["HQ_regional_pair"][:,0,:])
                f=a["16S_future"].astype(float)
                w=np.stack([region_weights(m) for m in a["Regional_multiplicity"]])
                idx=a["Residual_station_indices"][:,:,d.block]
                e1,e2=residual[idx[0]],residual[idx[1]]
                for rho in b:
                    p=anchored(f,(rho-1)*e1+np.sqrt(1-rho*rho)*e2)
                    b[rho].append((w@(p-y)).astype(np.float32))
        qm=np.concatenate(q)
        c=ci(100*(qm[:,1]-qm[:,0]))
        hq.append(pd.DataFrame(dict(GCM=g,Region=np.repeat(REG_NAMES,len(d.hqid)),MAG_ID=np.tile(d.hqid,5),
                                     **{k:v.ravel() for k,v in c.items()})))
        for rho,rows in b.items():
            t=np.concatenate(rows).reshape(NBOOT*5,-1)
            for rank,(ids,mp) in d.taxa["16S"].items():
                ds=(mp@t.T).T.reshape(NBOOT,5,len(ids))
                c=ci(100*ds)
                tax.append(pd.DataFrame(dict(GCM=g,Region=np.repeat(REG_NAMES,len(ids)),Taxon=np.tile(ids,5),Rank=rank,
                         Rho=rho,**{k:v.ravel() for k,v in c.items()})))
    q=pd.concat(hq,ignore_index=True)
    write(q,UNC/"HQ_MAG_weight_change_intervals.tsv")
    write(pd.concat(tax,ignore_index=True),UNC/"taxonomy_spatial_residual_intervals.tsv")
    target=FUNC/"individual_MAG_KO_contribution.tsv"
    p=read(target).drop(columns=list(c),errors="ignore")
    write(p.merge(q,on=["GCM","Region","MAG_ID"],validate="many_to_one"),target)


def index_validation():
    """Index held-out vectors and add station-level expected losses for random mixtures."""
    t=read(CV/"station_level_predictions.tsv")
    t=t[t.Method.ne("Random mixture")].copy()
    rows=[]
    for file in sorted(CV.glob("*_observed_prediction_vectors.npz")):
        stem=file.stem.removesuffix("_observed_prediction_vectors")
        g,k,scheme=stem.split("_",2)
        pred=np.load(file)["Random_mixture_draws"].astype(float)
        mask=np.isfinite(pred).all(axis=(0,2))
        u=t[(t.GCM==g)&(t.Matrix==k)&(t.Scheme==scheme)&t.Method.eq("All-source")].set_index("SampleID")
        for i in np.flatnonzero(mask):
            a=d.y[k][i]
            b=pred[:,i]
            e=np.abs(b-a)
            br=e.sum(1).mean()/2
            s=u.loc[d.ids[i]].to_dict()|dict(SampleID=d.ids[i],Method="Random mixture",
                      RMSE=np.sqrt((e*e).mean(1)).mean(),MAE=e.mean(),Bray=br,
                      Aitchison=np.linalg.norm(clr(b)-clr(a),axis=1).mean(),Renkonen=1-br)
            rows.append(s)
    t=pd.concat([t,pd.DataFrame(rows)],ignore_index=True)
    t["Prediction_array"]=[f"{g}_{m}_{s}_observed_prediction_vectors.npz" for g,m,s in zip(t.GCM,t.Matrix,t.Scheme)]
    t["Prediction_key"]=t.Method.where(t.Method.ne("Random mixture"),"Random_mixture_draws")
    t["Sample_row_zero_based"]=t.SampleID.map(dict(zip(d.ids,range(len(d.ids)))))
    write(t,CV/"station_level_predictions.tsv")


def summarize_robustness():
    """Integrate point-model sensitivity, uncertainty, validation, domain and null evidence."""
    d=dataset()
    rw=region_weights()
    base="primary"
    spec=[base]+[s for s,x in DISTANCE_TESTS]+ANCHOR_TESTS
    fnames=np.concatenate([d.ko.columns,d.modules.columns])
    ctype=["KO"]*d.fnums[0]+["Module"]*d.fnums[1]
    marker=d.ko.columns.isin(d.marker.Feature)
    co,indiv,tots,fu,taxa=[],[],[],[],[]
    for g in GCM:
        a=primary(g)
        for s in spec:
            for lbl in YKEY:
                y0,y1=d.y[lbl],a[f"{lbl}_{s}"]
                t=community_table(community(y0,y1,rw),GCM=g,Spec=s,Matrix=lbl)
                t=t[t.Endpoint.isin(["Between","West","CCS comparison"])]
                co.append(t)
                if lbl=="16S":
                    for rank in ["Family","Genus"]:
                        names,mp=d.taxa[lbl][rank]
                        z=100*((rw@(y1-y0))[0]@mp.T)
                        taxa.append(pd.DataFrame(dict(GCM=g,Spec=s,Rank=rank,Taxon=names,Delta_pp=z)))
                if lbl!="MAG": continue
                start,end=rw@y0,rw@y1
                v0,v1=start[0,d.indidx],end[0,d.indidx]
                indiv.append(pd.DataFrame(dict(GCM=g,Spec=s,MAG_ID=d.ind.index,Current=v0,Future=v1,Delta_pp=100*(v1-v0),
                         Log2FC=fold_change(v0,v1))))
                tots.append([g,s,v0.sum(),v1.sum(),100*(v1-v0).sum()])
                u,v=functional_weights(y0,y1,rw)
                cf=(v[0]-u[0])@d.hq_annotations
                fu.append(pd.DataFrame(dict(GCM=g,Spec=s,Type=ctype,Feature=fnames,Delta_pp=100*cf[:len(fnames)])))
    co=pd.concat(co,ignore_index=True)
    indiv=pd.concat(indiv,ignore_index=True)
    fu=pd.concat(fu,ignore_index=True)
    tots=pd.DataFrame(tots,columns=["GCM","Spec","Current","Future","Delta_pp"])
    tx=pd.concat(taxa,ignore_index=True)
    for frame,name in [(co,"community"),(indiv,"indicator"),(tots,"indicator_total"),(fu,"function"),(tx,"CCS_16S_taxonomy")]:
        write(frame,ROB/f"{name}_specification_sensitivity.tsv")

    def concat(suffix):
        return pd.concat([read(UNC/f"{g}_{suffix}_intervals.tsv") for g in GCM],ignore_index=True)
    commu=concat("comm")
    taxu=concat("tax")
    magu=concat("mag")
    funu=concat("function")
    indu=concat("ind")
    indbal=concat("balance")
    group_u=concat("contributions")
    indi_module=concat("individual")
    mask=lambda t: t[t.Uncertainty.isin(["Donor_and_regional","In_domain_combined"])]
    def with_ci(file,values,ids):
        a=read(file)
        if "Scope" in a and "Scope" not in values:
            values=values.assign(Scope=values.Uncertainty.map({"Donor_and_regional":"All sites","In_domain_combined":"In-domain only"}))
        # Allow safe reruns against already joined output.
        a=a.drop(columns=[k for k in values if k not in ids and k in a],errors="ignore")
        v=a.merge(values.drop(columns="Uncertainty",errors="ignore"),on=ids,how="left",validate="one_to_one")
        write(v,file)
        return v
    ci_cols=["Median","Low","High","P_up","P_down","N"]
    allcomm=with_ci(COMM/"all_community_endpoints.tsv",mask(commu),["GCM","Matrix","Scope","Endpoint","Contrast","Reference","Metric"])
    parts={
        "regional_alpha_diversity":allcomm.Endpoint.eq("Alpha"),
        "regional_dispersion":allcomm.Endpoint.eq("Dispersion"),
        "regional_current_future_displacement":allcomm.Endpoint.eq("Displacement"),
        "CCS_vs_current_regions":allcomm.Endpoint.eq("CCS comparison"),
        "CCS_vs_future_regions":allcomm.Endpoint.eq("Between")&allcomm.Reference.str.startswith("CCS |"),
        "West_Antarctic_convergence":allcomm.Endpoint.eq("West"),
        "interregional_distance_change":allcomm.Endpoint.eq("Between")}
    parts["CCS_region_distance_change"]=parts["CCS_vs_current_regions"]|parts["CCS_vs_future_regions"]
    for key,idx in parts.items(): write(allcomm[idx],COMM/f"{key}.tsv")
    with_ci(COMM/"regional_taxonomic_composition.tsv",mask(taxu),["GCM","Matrix","Scope","Rank","Region","Taxon"])
    mag_intervals = mask(magu).rename(columns={"Feature": "MAG_ID"})
    for name in ["all280_MAG_future_changes", "indicator102_MAG_future_changes"]:
        with_ci(IND/f"{name}.tsv",mag_intervals,["GCM","Scope","Region","MAG_ID"])
    for f,k in [("KO_change_summary","KO"),("Module_change_summary","Module")]:
        with_ci(FUNC/f"{f}.tsv",mask(funu)[mask(funu).Type.eq(k) if k=="KO" else ~mask(funu).Type.eq("KO")],
                ["GCM","Scope","Region","Type","Feature"])
    for name,grp in [("indicator_HQ_functional_contribution","Indicator HQ"),("nonindicator_HQ_functional_contribution","Nonindicator HQ")]:
        x=group_u[group_u.Group.eq(grp)].drop(columns="Group")
        with_ci(FUNC/f"{name}.tsv",x,["GCM","Scope","Region","Type","Feature"])
    with_ci(FUNC/"individual_MAG_Module_contribution.tsv",indi_module,["GCM","Region","MAG_ID","Module_ID"])
    write(indu,IND/"indicator_total_bootstrap_intervals.tsv")
    write(indbal,IND/"indicator_balance_bootstrap_intervals.tsv")
    mag=read(IND/"indicator102_MAG_future_changes.tsv")
    domain=read(ENV/"applicability_domain.tsv")
    coverage=domain.groupby(["GCM","Region"]).Station_in_domain.sum().rename("N_domain").reset_index()
    write(coverage,ROB/"in_domain_coverage.tsv")
    cv=read(CV/"model_skill_summary.tsv")
    gates=[]
    for lbl,ep in [("16S","Taxonomy path"),("MAG","All280 MAG")]:
        t=cv[(cv.Matrix==lbl)&(cv.Endpoint==ep)]
        for scheme in t.Scheme.unique():
            x=t[t.Scheme.eq(scheme)&t.Baseline.eq("Arithmetic mean")]
            y=t[t.Scheme.eq(scheme)&t.Baseline.eq("Same-source mean")]
            good=(x.CV_R2>0)&(x.Bray_skill_vs_baseline>0)&(x.Aitchison_skill_vs_baseline>0)&(x.MSE_skill_vs_baseline>0)
            same=(y.Bray_skill_vs_baseline>0)&(y.Aitchison_skill_vs_baseline>0)&(y.MSE_skill_vs_baseline>0)&(y.N==x.N.max())
            gates.append(dict(Matrix=lbl,Scheme=scheme,N_GCM_pass_arithmetic=int(good.sum()),N_GCM_pass_same_source=int(same.sum()),
                             Predictive_support=(int(good.sum())>=3 and (int(same.sum())>=3 if scheme=="CCS_LO_station" else True))))
    gate=pd.DataFrame(gates)
    write(gate,ROB/"validation_evidence_gate.tsv")
    nco=read(NULL/"community_distance_null_summary.tsv").query("Null=='Constrained environment'")
    nmag=read(NULL/"indicator_MAG_null_summary.tsv").query("Null=='Constrained environment'")
    nfun=read(NULL/"KO_Module_null_summary.tsv").query("Null=='Constrained environment'")
    ignored=["Lambda0","primary"]
    check_specs=[s for s in spec if s not in ignored]
    def matrix(frame, bpoint, variability, groups, matrix_type, effect, boot_ids, q):
        rows=[]
        for idvals,sub in frame.groupby(groups,sort=False):
            ii=np.atleast_1d(idvals)
            z=sub.pivot(index="GCM",columns="Spec",values=effect).reindex(index=GCM,columns=spec)
            point=z["primary"].to_numpy()
            sign=np.sign(np.where(abs(point)>1e-8,point,0))
            pi=tuple(ii)
            psub=bpoint.get(pi)
            vv=variability.get(pi)
            qq=q.get(pi)
            supp_gate=gate[(gate.Matrix==matrix_type)&gate.Scheme.isin(["LO_region","LO_study"])].Predictive_support.all()
            mean_sign=1 if (sign>0).sum()>(sign<0).sum() else -1 if (sign>0).sum()<(sign<0).sum() else 0
            agree=np.sign(z[check_specs]).eq(sign,axis=0)
            boot_dir=np.full(4,np.nan)
            if psub is not None:
                boot_dir=np.where(sign>0,psub.P_up,np.where(sign<0,psub.P_down,np.nan))
            model_pct=agree.to_numpy().mean()
            made=int((sign==mean_sign).sum()) if mean_sign else 0
            valid_dom=0
            if vv is not None:
                tied=np.abs(vv.Future-vv.Current)>1e-12
                valid_dom=int((tied & ((np.sign(vv.Future-vv.Current))==sign)).sum())
            null_pass=0 if qq is None else int((qq<.05).sum())
            val=made>=3 and model_pct>=.75 and (boot_dir>=.8).sum()>=3 and valid_dom>=2
            tier=("Tier 1 – predictively supported" if val and supp_gate and null_pass>0
                  else "Tier 2 – conditional scenario" if val and null_pass>0 else "Tier 3 – exploratory/unresolved")
            def rate(col):
                return float(agree[col].mean())
            rows.append(dict(zip(groups,ii))|dict(Matrix=matrix_type,Tier=tier,Blocked_transfer_support=bool(supp_gate),
                       GCM_agree=made,Direction_sign=mean_sign,Same_sign_sensitivity_fraction=model_pct,
                       Within_source_agreement=rate("Within-source"),Source_balanced_agreement=rate("Source-balanced"),
                       Mahalanobis_agreement=rate("Mahalanobis"),K3_agreement=rate("K3"),K5_agreement=rate("K5"),
                       K7_agreement=rate("K7"),Positive_anchor_agreement=rate("Positive anchor"),
                       Quarter_minimum_agreement=rate("Quarter minimum"),Residual_direction_envelope_GCMs=int(
                           (np.where(sign>0,psub.Res_up,np.where(sign<0,psub.Res_down,np.nan))>=.8).sum()) if psub is not None and "Res_up" in psub else 0,
                       Point_mean=float(np.nanmean(point)),Between_GCM_min=float(np.nanmin(point)),Between_GCM_max=float(np.nanmax(point)),
                       Bootstrap80_GCMs=int((boot_dir>=.8).sum()),Bootstrap95_GCMs=int((boot_dir>=.95).sum()),
                       Domain_direction_agreement_GCMs=valid_dom,Null_q05_GCMs=null_pass))
        return pd.DataFrame(rows)
    def groupmap(df,ids,kind="frame"):
        out={}
        for ar,t in df.groupby(ids):
            kk=ar if isinstance(ar,tuple) else (ar,)
            t=t.set_index("GCM").reindex(GCM)
            out[kk] = t.BH_q if kind=="q" else t
        return out
    def residual_merge(t,ids):
        mid=t[t.Uncertainty.eq("Residual_rho0.5")][["GCM",*ids,"P_up","P_down"]].rename(columns={"P_up":"Res_up","P_down":"Res_down"})
        out=t[t.Uncertainty.eq("Donor_and_regional")].merge(mid,on=["GCM",*ids],how="left",validate="one_to_one")
        return groupmap(out,ids)
    all_blocks=[]
    for lbl in YKEY:
        ids=["Endpoint","Contrast","Reference","Metric"]
        p=commu[commu.Matrix.eq(lbl)]
        dom=allcomm[allcomm.Matrix.eq(lbl)&allcomm.Scope.eq("In-domain only")]
        q=nco[nco.Matrix.eq(lbl)]
        x=matrix(co[co.Matrix.eq(lbl)],residual_merge(p,ids),groupmap(dom,ids),ids,lbl,"Delta",ids,groupmap(q,ids,"q"))
        x["Analysis"]="Community"
        all_blocks.append(x)
    magpoint=magu[magu.Feature.isin(d.ind.index)&magu.Region.eq("CCS")].rename(columns={"Feature":"MAG_ID"})
    qi=nmag[nmag.Type.eq("Indicator log2FC")].rename(columns={"Feature":"MAG_ID"})
    x=matrix(indiv,residual_merge(magpoint,["MAG_ID"]),groupmap(mag[mag.Scope.eq("In-domain only")&mag.Region.eq("CCS")],["MAG_ID"]),
             ["MAG_ID"],"MAG","Delta_pp",["MAG_ID"],groupmap(qi,["MAG_ID"],"q"))
    write(x,IND/"indicator_MAG_evidence_strength.tsv")
    x["Analysis"]="Indicator MAG"
    all_blocks.append(x)
    tt=tots.assign(Feature="Indicator total")
    tdom=mag[(mag.Scope=="In-domain only")&mag.Region.eq("CCS")].groupby("GCM")[["Current","Future"]].sum(min_count=1).reset_index().assign(Feature="Indicator total")
    ip=indu[indu.Region.eq("CCS")].assign(Feature="Indicator total")
    q=nmag[nmag.Type.eq("Indicator total")]
    x=matrix(tt,residual_merge(ip,["Feature"]),groupmap(tdom,["Feature"]),["Feature"],"MAG","Delta_pp",["Feature"],groupmap(q,["Feature"],"q"))
    x["Analysis"]="Indicator total"
    all_blocks.append(x)
    fp=funu[funu.Region.eq("CCS")&~funu.Type.eq("Complete module carrier")]
    fd=pd.concat([read(FUNC/f"{q}_change_summary.tsv") for q in ["KO","Module"]],ignore_index=True)
    fd=fd[fd.Scope.eq("In-domain only")&fd.Region.eq("CCS")&~fd.Type.eq("Complete module carrier")]
    ids=["Type","Feature"]
    x=matrix(fu,residual_merge(fp,ids),groupmap(fd,ids),ids,"MAG","Delta_pp",ids,groupmap(nfun,ids,"q"))
    x["Analysis"]="Function"
    all_blocks.append(x)
    rb=pd.concat(all_blocks,ignore_index=True)
    write(rb,ROB/"robustness_matrix.tsv")


if __name__ == "__main__":
    for folder in (ENV, CV, PROJ, COMM, IND, FUNC, NULL, UNC, ROB):
        folder.mkdir(parents=True, exist_ok=True)
    validate_analogue()
    index_validation()
    project_communities()
    summarize_communities()
    summarize_indicators()
    project_functions()
    bootstrap_uncertainty()
    expand_uncertainty()
    simulate_null_models()
    summarize_robustness()
