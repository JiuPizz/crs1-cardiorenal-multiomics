import numpy as np, pandas as pd
from cohort import K
flag='v3_lm72_icu_only_'
markers=['scr_mg_dl','urine_output_ml','net_fluid_balance_ml','map_mmhg']
units=['mg/dL','mL/12 h','mL/12 h','mmHg']
feat='age_years gender baseline_ckd_flag has_cardiogenic_shock base_scr_strict non_renal_sofa_w0 baseline_lactate_mmol_l'.split()
def need(ok):
    if not ok:raise ValueError('invariant')
def equal(a,b):
    return bool((a.isna()&b.isna()|a.eq(b).fillna(False)).all())
def eligible(d):
    return d.icu_los_hours.gt(72)&~(d.death_in_hosp.eq(1)&d.in_hosp_death_hr_from_icu.le(72))&d[flag+'at_risk'].eq(1)&d.traj_class.notna()
def band(n):
    return 'Withheld' if n<10 else '10–49' if n<50 else '50–99' if n<100 else '100–249' if n<250 else '250 or more'
def small(n):return 0<n<10
def denominator(n,N):
    if small(n) or small(N-n):return ['Withheld','Withheld']
    return [str(n),str(N-n)]
def quart(a,digits=2):
    a=a.dropna()
    if len(a)<10:return []
    need(np.isfinite(a.to_numpy(dtype=float)).all())
    return [float(round(float(q),digits)) for q in a.quantile([.25,.50,.75],interpolation='linear')]
def baseline(x,i):
    y=x[feat[i]]
    if i==1:
        z=x.sex0
        y=z.map({'m':1,'male':1,'f':0,'female':0})
        if 'Withheld' in denominator(int(y.notna().sum()),len(y)):
            # Only the historical M indicator among all stays, never the residual split.
            k=int(x.gender.eq('M').sum())
            return [['Withheld','Withheld'],[k,round(k*100/len(y),2)] if min(k,len(y)-k)>=10 else []]
    if i==6:need(equal(y.isna(),x.lactate_missing_flag.eq(1)))
    counts=denominator(int(y.notna().sum()),len(y))
    if i in (1,2,3):
        need(y.dropna().isin([0,1]).all())
        k=int(y.eq(1).sum()); n=int(y.notna().sum())
        return [counts,[] if 'Withheld' in counts or n<10 or min(k,n-k)<10 else [k,round(k*100/n,2)]]
    bounds={0:(18,130),4:(.1,25),5:(0,20),6:(.1,35)}
    need(y.dropna().between(*bounds[i]).all())
    return [counts,quart(y)]
def compose(row):
    # No events or marginal totals in this function. Intervals use class denominators.
    n=sum(row); hidden='Withheld'
    if n<10:return [hidden]*4
    out=[band(n)]
    # Release only if all three cells and complements are safe. Otherwise permit
    # one broad majority statement if both arms are well supported. No residual split.
    if min(row)<10 or n<50:
        return out+['Majority' if j==0 and k>n/2+9 and min(k,n-k)>=10 else hidden for j,k in enumerate(row)]
    for k in row:
        t=int(4*k//n);lo=t*25
        low=max(10,(n*t+3)//4)
        high=min(n-20,(n*(t+1)+3)//4-1)
        if high-low<9:
            out.append('Below 50%' if k*2<n else 'At least 50%')
        else:out.append(f'{lo}–<{lo+25}%')
    return out
def window_ok(f):
    w=f.window_idx
    need(w.isin(range(6)).all() and f.window_start_hr.eq(w*12).all() and f.window_end_hr.eq(w*12+12).all())
    need(not f.duplicated([K,'window_idx']).any())
def fluid_ok(f):
    v=f.fluid_in_ml;o=f.fluid_out_ml;y=f.net_fluid_balance_ml
    need(y.isna().eq(v.isna()&o.isna()).all())
    need(((y-(v.fillna(0)-o.fillna(0))).abs().fillna(0)<=.011).all())
def sofa_ok(f,x):
    s=f.loc[f.window_idx.eq(0)].set_index(K).loc[x[K]].reset_index()
    z=s[['sofa_resp','sofa_coag','sofa_liver','sofa_cardio','sofa_cns']].sum(axis=1,min_count=5)
    need(equal(s.non_renal_sofa,z) and equal(z,x.non_renal_sofa_w0))
def one_marker(f,i,unit):
    need(unit==units[i])
    if i==2:fluid_ok(f)
    y=f[markers[i]].dropna()
    need(np.isfinite(y).all())
    if i==0:need(y.between(.1,25).all())
    res=[]
    for g in [1,2,3]:
        for w in range(6):
            z=f.loc[f.traj_class.eq(g)&f.window_idx.eq(w),markers[i]]
            q=quart(z,[2,0,0,1][i])
            res.append([g,w,band(int(z.count())),q])
    return res
