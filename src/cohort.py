import numpy as np, pandas as pd, math, itertools
import staging as h
K='cohort_stay_id'
def require(ok):
    if not ok: raise ValueError('cohort invariant')
P=['uo_only','scr_only','both','scr_stage_uo_not_assessable','uo_stage_scr_not_assessable']
CN=['仅尿量','仅肌酐','两者','肌酐达标且尿量不可评','尿量达标且肌酐不可评']
T=['稳定','恢复','恶化']
NAN=float('nan')
def first(*xs):
    return min((x for x in xs if pd.notna(x)),default=NAN)

def boundary(x,which,old=False):
    # Independent scalar event list, explicit competing cause retained.
    a=which=='A'
    died=x.death_in_hosp==1
    t=x.in_hosp_death_hr_from_icu if died else NAN
    L=x.icu_los_hours
    end=L if a else x.v3_eff_disch_hr
    idx=x.krt_idx_hr
    # V3 L481,687 rounds minute-derived KRT onset to 3 decimals before selecting events.
    icu=round(x.krt_icu_hr,3) if old else x.krt_icu_hr
    if old:idx=round(idx,3)
    pre=(icu if a else idx) if old else first(idx,x.krt_later_hr)
    if not end>72 or t<=72 or pre<=72: return (-1,NAN,'排除','')
    cand=[(672.,3,'行政','')]
    if a:
        tol=0 if old else 1
        if t<=L+tol: cand.append((t,1,'死亡',''))
        else: cand.append((L,2,'离开',''))
        if icu<=L+(0 if old else 1e-6):
            cand.append((icu,0,'KRT','首次'))
    else:
        if died: cand.append((t,1,'死亡',''))
        else: cand.append((end,2,'离开',''))
        cand.append((idx,0,'KRT','首次'))
        if not old: cand.extend([(x.krt_later_hr,0,'KRT','后续'),(x.icd_after_icu_12_hr,0,'KRT','日期')])
    t,order,cause,source=min(z for z in cand if 72<z[0]<=672)
    return ([1,2,2,0][order], max(t-72,.05),cause,source)

def join(d,x):
    require(x[K].notna().all() and x[K].is_unique and set(x[K])==set(d[K]))
    v=d.merge(x,on=K,how='left',sort=False,validate='one_to_one')
    require(list(v[K])==list(d[K]))
    return v

def presence(q):
    return '存在，数量受保护' if q.any() else '未见'
def boundary_e(d,m):
    L=d.icu_los_hours
    cap=np.minimum(L,d.raw_disch_hr)
    dead=d.death_in_hosp.eq(1)
    death=d.in_hosp_death_hr_from_icu.where(dead)
    bad=(d.no_origin|d.adm.isna()|d.adm.gt(0)|d.raw_disch_hr.isna()|d.raw_disch_hr.le(0)|L.isna()|L.le(0)|
         d.died.isna()|d.died.ne(d.death_in_hosp)|d.uncertain.gt(0)|
         (dead&(death.isna()|death.le(0)|death.gt(d.raw_disch_hr+.000501))))
    if not m:
        bad|=d.unitdeath.isna()|(d.unitdeath.eq(1)&~dead)
        death=death.where(~d.unitdeath.eq(1),np.minimum(L,death))
    stop=np.fmin(cap,death)
    a=~bad.fillna(True)&stop.gt(72)&~d.krt_idx_hr.le(72)&~d.krt_later_hr.le(72)
    d['rsA72']=a.astype(int)
    d['A72_tm'],d['A72_st']=h._cr(72,d.krt_icu_hr.where(d.krt_icu_hr<=stop),[stop],a)
    d['hosp_end_hr']=stop
    return bad.fillna(True)
KD='base_scr_strict scr72_last uo72_rate_mean kd72s scr_eval uo_eval kd72s_pathway_dir'.split()
def version(orig,raw,m,v,notes):
    d=orig.copy();s=raw['scr'];u=raw['uo'];w=raw['wt']
    if 'P' in v:
        for k in ['idx','icu','later']:d['krt_'+k+'_hr']=d['sec_'+k]
        d['icu_los_hours']=d.raw_los
        d['in_hosp_death_hr_from_icu']=d.sec_death.where(d.sec_death.notna(),d.sec_disch.where(d.death_in_hosp.eq(1)))
        d['raw_disch_hr']=d.sec_disch
        d['v3_eff_disch_hr']=d.sec_disch.where(d.sec_disch.gt(0)).fillna(d.raw_los).fillna(672)
        s=s.assign(t=s.exact_t);u=u.assign(t=u.exact_t)
    if v=='V':
        s=s[s.exact_t.le(72)&s.avail.between(s.exact_t,72)].copy()
        u=u[u.early_ml.notna()].copy();u['ml']=u.early_ml
        if m:w=join(w,d[[K,'early_wt']]).assign(weight_kg=lambda x:x.early_wt)
        d['baseline_lactate_imputed']=d.vis_lac
        d['lactate_missing_flag']=d.vis_lac.isna().astype(int)
    end=d.in_hosp_death_hr_from_icu.where(d.death_in_hosp.eq(1)).fillna(d.v3_eff_disch_hr)
    if 'E' in v:
        bad=boundary_e(d,m);end=d.hosp_end_hr
        notes[v+'·边界状态未知，排除']=presence(bad)
        u=u[u.t.le(u[K].map(d.set_index(K).hosp_end_hr))]
    inp=dict(scr=s,uo=u,wt=w)
    kd=h.derive_strict_kdigo_v5(d,inp,end,v)
    if v=='H':
        kd6=h.derive_v6_per_stay_kdigo_and_post72_scr(d,inp,end,v)
        require(kd6[K].tolist()==kd[K].tolist())
        for col in KD:require((kd[col].eq(kd6[col])|(kd[col].isna()&kd6[col].isna())).all())
    d=join(d,kd)
    if 'E' not in v:
        d=h.build_risk_sets_v5(d)
        check=[boundary(x,'A') for x in d.itertuples(index=False)]
        require(np.array_equal(d.A72_st,[x[0] for x in check]) and np.allclose(d.A72_tm,[x[1] for x in check],equal_nan=True,atol=1e-9,rtol=0))
    a=d.rsA72.eq(1);ev=d.A72_st.eq(1)
    target=a&d.kd72s.eq(3)
    d['path']=d.kd72s_pathway_dir.map({p:i for i,p in enumerate(P[:3],1)}).fillna(0).where(target,0).astype(int)
    D=d.path.gt(0)
    require(D.eq(target&d.scr_eval.eq(1)&d.uo_eval.eq(1)).all())
    require(d.loc[a,'A72_st'].isin([0,1,2]).all() and d.loc[a,'A72_tm'].between(.05,600).all())
    notes['early']=bool((a&d.A72_st.eq(0)&d.A72_tm.lt(600)).any())
    d['gap']=(d.krt_icu_hr-72 if m else (d.firstmin-4320)/60).where(ev)
    require(d.loc[ev,'gap'].between(0,600,inclusive='right').all() and np.allclose(d.loc[ev,'gap'].clip(lower=.05),d.loc[ev,'A72_tm']))
    require(d.loc[a,'person'].notna().all())
    if not m: require(d.loc[target,'hospitalid'].notna().all())
    notes[v+'·同人重复进入A']=presence(d.loc[a,'person'].duplicated())
    notes[v+'·A中住院先结束']=presence(a&d.raw_disch_hr.lt(d.icu_los_hours))
    notes[v+'·事件晚于出院']=presence(ev&d.krt_icu_hr.gt(d.raw_disch_hr))
    notes[v+'·D事件晚于出院']=presence(D&ev&d.krt_icu_hr.gt(d.raw_disch_hr))
    notes[v+'·事件并列出科或死亡']=presence(ev&(d.krt_icu_hr.eq(d.icu_los_hours)|d.krt_icu_hr.eq(d.in_hosp_death_hr_from_icu)))
    notes[v+'·间隔小于模型下限']=presence(ev&d.gap.lt(.05))
    d['ver']=v;d['db']='M' if m else 'U'
    return d

def near(a,b):
    return np.isclose(a,b,rtol=0,atol=1e-9,equal_nan=True)
def rederive(q,m,clock=False,clean=False):
    d=q.copy()
    if clock:d['icu_los_hours']=d.native
    if clean:
        for k,s in [('idx','cleanidx'),('icu','cleaninside'),('later','cleanlate')]:d['krt_'+k+'_hr']=d[s]
    r=h.build_risk_sets_v5(d)
    ck=[boundary(v,'A') for v in r.itertuples(index=False)]
    require(np.array_equal(r.A72_st,[k[0] for k in ck]) and near(r.A72_tm,[k[1] for k in ck]).all())
    r['cause']=[k[2] for k in ck]
    r['path']=r.kd72s_pathway_dir.map({p:i for i,p in enumerate(P[:3],1)}).fillna(0).where(r.rsA72.eq(1)&r.kd72s.eq(3),0).astype(int)
    return r
