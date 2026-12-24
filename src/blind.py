import struct
import numpy as np
import pandas as pd
K='cohort_stay_id'
F=[K,'window_idx','scr_mg_dl','urine_output_ml','net_fluid_balance_ml','map_mmhg']
def require(test):
    if not test:raise ValueError('constraint')
def unpack(buf):
    require(type(buf) is bytes and len(buf)==352)
    s=np.array(struct.unpack('<44d',buf)); require(np.isfinite(s).all())
    b=s[:22];f=s[22:38].reshape(4,4);p=s[38:41];q=s[41:]
    require(np.array_equal(np.sort(p),[1,2,3]) and np.array_equal(q[p.astype(int)-1],[1,2,3]))
    require((f[:,0]<=f[:,1]).all() and (f[:,3]>0).all() and (b[10:14]!=0).all() and (b[15::2]!=0).all())
    return b,f,p.astype(int)-1
def check(d):
    require(list(d)==F and not d.duplicated(F[:2]).any() and d.window_idx.isin(range(6)).all())
    require(all(pd.api.types.is_numeric_dtype(d[v]) for v in d))
    k=d[K].to_numpy(dtype=float)
    require(np.isfinite(k).all() and (np.abs(k)<2**53).all() and np.array_equal(np.floor(k),k))
    require(not np.isinf(d[F[2:]].to_numpy(dtype=float)).any())
def score(d,s):
    check(d);b,f,p=unpack(s)
    a=d.dropna(how='all',subset=F[2:]).sort_values(F[:2])
    if not len(a):return np.empty((0,4))
    ids,ix=np.unique(a[K].to_numpy(),return_inverse=True)
    x=a[F[2:]].to_numpy(dtype=float,copy=True)
    x[:,0]=np.log(np.maximum(.05,x[:,0]));x[:,1]=np.log1p(np.maximum(0,x[:,1]))
    x[:,2]=np.arcsinh(x[:,2]/500)
    y=(np.clip(x,f[:,0],f[:,1])-f[:,2])/f[:,3]*[1,-1,1,-1]
    z=(y-b[14::2])/b[15::2]
    t=a.window_idx.to_numpy()[:,None]/6
    mu=np.r_[0,b[2:4]]+t*b[4:7]+t*t*b[7:10]
    # Integrate the common N(0,1) intercept with Woodbury, omitting class-constant log determinants.
    w=np.isfinite(z)/b[10:14]**2
    def agg(v):return np.bincount(ix,weights=np.sum(v,axis=1))
    den=1+agg(w);ll=[]
    for g,prior in enumerate([*b[:2],0.]):
        r=np.where(w!=0,z-mu[:,[g]],0.)
        ll.append(prior-.5*(agg(w*r*r)-agg(w*r)**2/den))
    L=np.array(ll).T
    v=np.exp(L-L.max(axis=1,keepdims=True))
    v/=v.sum(axis=1,keepdims=True)
    require(np.isfinite(v).all() and (v>=0).all() and (v<=1).all() and np.max(abs(v.sum(axis=1)-1))<1e-8)
    return np.column_stack((ids,v))
def modal(prob,order):
    return prob[:,order].argmax(axis=1)+1
def run(d,s):
    check(d)
    _,_,p=unpack(s)
    m=score(d,s)
    # Candidate keys missing all observations are deliberately unassigned.
    ids=np.sort(d[K].unique())
    result=np.zeros((len(ids),3),dtype='<i8')
    result[:,0]=ids
    if len(m):
        idx=np.searchsorted(ids,m[:,0])
        require(np.array_equal(ids[idx],m[:,0]) and len(set(idx))==len(idx))
        require(np.max(abs(m[:,1:].sum(1)-1))<=1e-8)
        result[idx,1]=1
        result[idx,2]=modal(m[:,1:],p)
    return result
