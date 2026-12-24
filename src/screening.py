from pathlib import Path
import numpy as np, pandas as pd
import staging as h
from cohort import K, join, require, near
root=Path(__file__).resolve().parents[1]
def script(db,a,b):
    lines=(root/'sql'/db/'01_cohort_selection.sql').read_text().splitlines()
    return '\n'.join(lines[a-1:b])
def base(c,db):
    m=db=='mimic'
    prefix=script(db,18,94) if m else script(db,15,150)
    stage=script(db,95,155) if m else script(db,151,222)
    # Original pre-exclusion is retained for every stay. An independent copy of the renal flag removes only pr.
    part=stage.split(' AS has_esrd_or_prior_rrt,')[0].rsplit('CASE',1)[-1]
    extra='CASE'+part.replace('OR COALESCE(pr.has_pre_icu_rrt, 0) = 1','')+' AS non_tx,'
    require('pr.' not in extra and 'dx.' in extra)
    stage=stage.replace(' AS has_esrd_or_prior_rrt,',' AS has_esrd_or_prior_rrt,\n'+extra)
    stage=stage.replace("TRY_CAST(pat.dod AS DATE) AS pat_dod","NULL AS pat_dod")
    c.execute(prefix);c.execute(stage)
    if m:
        select=script(db,196,203).split(' AS\n',1)[1]
        select=select.replace('SELECT cohort_stay_id','SELECT cohort_stay_id,patient_id,hosp_stay_id,gender,icu_los_hours,has_esrd_or_prior_rrt AS prior,1 AS hospitalid')
    else:
        select=script(db,225,232).split(' AS\n',1)[1]
        select=select.replace('SELECT cohort_stay_id, hospitalid','SELECT cohort_stay_id,patient_id,hosp_stay_id,gender,icu_los_hours,has_esrd_or_prior_rrt AS prior,hospitalid')
    require('non_tx' not in select and 'prior,' in select)
    c.execute('create table pool as '+select.replace('AND has_esrd_or_prior_rrt = 0','AND non_tx = 0'))
    if not m:
        q=script(db,234,279).replace('_eicu_step5_candidates','pool')
        q=q.split('SELECT\n    hospitalid,\n    CASE WHEN SUM')[0]
        require(q.rstrip().endswith(')'))
        c.execute(q+' select cohort_stay_id,has_scr_72h as u_scr,has_uo_72h as u_uo from per_stay')
def tokens(c,m):
    if m:
        c.execute("""create table term as select i.stay_id as sid,cast(pe.starttime as timestamp) as ts,
           date_diff('minute',cast(i.intime as timestamp),cast(pe.starttime as timestamp)) as delta,
           cast(pe.starttime as timestamp)<=cast(i.intime as timestamp) as le,
           cast(pe.starttime as timestamp)<cast(i.intime as timestamp) as neg,
           cast(pe.starttime as timestamp)=cast(i.intime as timestamp) as zero_t,
           pe.itemid<>225436 as post,true as pre,false as amb
           from mimic_icu.icustays i join mimic_icu.procedureevents pe on i.stay_id=pe.stay_id""")
    else:
        pre=script('eicu',144,148).split('WHERE',1)[1]
        pat="access|catheter|fistula|graft|line placement|cannul"
        cancel="cancel|not performed|declin|refus|withheld|not given|discontinu|not done"
        c.execute(f"""create table term as with src as (
           select patientunitstayid as sid,treatmentstring,lower(coalesce(treatmentstring,'')) as tstr,
            try_cast(treatmentoffset as double) as delta,try_cast(treatmentoffset as bigint)<=0 as le
           from eicu.treatment), t as (
           select sid,delta,le,delta<0 as neg,delta=0 as zero_t,{pre} as pre,{h.EICU_DEFINITE_KRT_SQL} as post,
           contains(tstr,'dialysis') as dial,contains(tstr,'c v v h') as spaced,
           contains(tstr,'ultrafiltration') as uf,contains(tstr,'crrt') as crrt,
           contains(tstr,'cvvh') as cvvh,contains(tstr,'sled') as sled,
           regexp_matches(tstr,'{pat}') as device,regexp_matches(tstr,'{cancel}') as cancelled
           from src)
           select sid,delta,le,neg,zero_t,pre,post,dial,spaced,uf,crrt,cvvh,sled,device,cancelled,
              (device or cancelled) as amb from t where pre or post or device or cancelled""")
def clinical(c,m):
    # No free text traverses the database boundary.
    d=c.execute("""select p.cohort_stay_id,p.patient_id,p.hosp_stay_id,p.icu_los_hours,p.gender,p.hospitalid,p.prior,
        coalesce(bool_or(t.le and t.pre),false) as hit,
        coalesce(bool_or(t.le and t.post),false) as narrow,
        coalesce(bool_or(t.le and t.post and not t.amb),false) as ext
        from pool p left join term t on p.cohort_stay_id=t.sid group by all""").df()
    require(d[K].is_unique and d.prior.eq(d.hit.astype(int)).all())
    if not m:
        f=c.execute('select cohort_stay_id,u_scr,u_uo from _eicu_hosp_qualification').df()
        d=join(d,f)
    return d
def hospital(d,m,ok):
    f=d.loc[ok]
    if m:return {1},set(f[K])
    g=f.groupby('hospitalid')[['u_scr','u_uo']].max()
    good=set(g.index[g.u_scr.eq(1)&g.u_uo.eq(1)])
    return good,set(f.loc[f.hospitalid.isin(good),K])
def sets(d,m):
    valid=~d.hit
    cases={'H':valid,('M−' if m else 'e−'):~(d.hit & d.narrow)}
    if not m:cases['Q']=valid & ~d.ext
    return {n:(set(d.loc[b,K]),*hospital(d,m,b)) for n,b in cases.items()}
def timing(c,m):
    if m:
        q="""with ix as (
           select b.cohort_stay_id,cast(i.intime as timestamp) as ti,cast(i.outtime as timestamp) as tx,i.hadm_id
             from pool b join mimic_icu.icustays i on b.cohort_stay_id=i.stay_id),
           attempts as (
            select b.cohort_stay_id, b.ti, b.tx,t.ts, i.stay_id=b.cohort_stay_id as idx,
            date_diff('minute',b.ti,t.ts)/60.0 as hr
            from ix b join mimic_icu.icustays i on i.hadm_id=b.hadm_id
             join term t on t.sid=i.stay_id and t.post
            where (i.stay_id=b.cohort_stay_id and t.ts>b.ti)
              or (i.stay_id<>b.cohort_stay_id and cast(i.intime as timestamp)>b.ti)),
           atime as (
            select cohort_stay_id,min(hr) filter(idx) as index0,
             min(hr) filter(idx and ts<=tx) as inside0,
             min(hr) filter(not idx) as later0,min(hr) filter(idx and ts>tx) as outside0,
             min(hr) filter(idx and ts=tx) as tie0,
             bool_or(idx and hr=0) as crossed0
            from attempts group by cohort_stay_id)
           select b.cohort_stay_id,date_diff('minute',b.ti,b.tx)/60.0 as native,
           t.index0,t.inside0,t.later0,t.outside0,t.tie0,t.crossed0 from ix b left join atime t using(cohort_stay_id)"""
    else:
        q="""with ix as (
           select b.cohort_stay_id, p.patienthealthsystemstayid as stay,
               try_cast(p.hospitaladmitoffset as double) as ho,try_cast(p.unitdischargeoffset as double) as finish
           from pool b join eicu.patient p on b.cohort_stay_id=p.patientunitstayid),
           attempts as (
           select b.cohort_stay_id, b.finish, t.delta, t.amb, t.sid=b.cohort_stay_id as idx,
               case when t.sid=b.cohort_stay_id then t.delta else t.delta+(b.ho-try_cast(p.hospitaladmitoffset as double)) end as minute
           from ix b join eicu.patient p on b.stay=p.patienthealthsystemstayid
             join term t on t.sid=p.patientunitstayid and t.post
           where t.sid=b.cohort_stay_id or b.ho-try_cast(p.hospitaladmitoffset as double)>0),
           atime as (
           select cohort_stay_id,min(minute) filter(idx)/60 as index0,
             min(minute) filter(idx and (finish is null or minute<=finish))/60 as inside0,
             min(minute) filter(not idx)/60 as later0,min(minute) filter(idx and minute>finish)/60 as outside0,
             min(minute) filter(idx and minute=finish)/60 as tie0,
             min(minute) filter(idx and not amb)/60 as cleanidx,
             min(minute) filter(not idx and not amb)/60 as cleanlate,
             min(minute) filter(idx and (finish is null or minute<=finish) and not amb)/60 as cleaninside,
             bool_or(not idx and delta<=0 and minute<=4320) as crossed0
            from attempts where minute>0 group by cohort_stay_id)
           select b.cohort_stay_id,b.finish/60 as native,t.index0,t.inside0,t.later0,t.outside0,t.tie0,
                 t.crossed0,t.cleanidx,t.cleanlate,t.cleaninside
           from ix b left join atime t using(cohort_stay_id)"""
    return c.execute(q).df()
def mask(n,den=None):
    n=int(n)
    if n==0:return '零'
    if n<10 or (den is not None and 0<den-n<10):return '受保护'
    return '检出（不列数）'
def weightdata(c,m):
    if m:
        c.execute("""create or replace temp table wt_priority as with w as (
        select b.cohort_stay_id,1 as pr,cast(ce.charttime as timestamp) as ts,try_cast(ce.valuenum as double) as kg
        from m_base b join mimic_icu.chartevents ce on ce.stay_id=b.cohort_stay_id
        where ce.itemid in (226512,224639) and try_cast(ce.valuenum as double) between 25 and 300
         and cast(ce.charttime as timestamp)<=b.intime+interval 72 hour
        union all select b.cohort_stay_id,2,cast(ie.starttime as timestamp),try_cast(ie.patientweight as double)
        from m_base b join mimic_icu.inputevents ie on ie.stay_id=b.cohort_stay_id
        where try_cast(ie.patientweight as double) between 25 and 300 and cast(ie.starttime as timestamp)<=b.intime+interval 72 hour)
        select cohort_stay_id,pr,kg from w qualify dense_rank() over(partition by cohort_stay_id order by pr,ts)=1""")
        return c.execute("""select b.cohort_stay_id,coalesce(min(w.pr),4) as src72,
          coalesce(list(distinct w.kg) filter(w.kg is not null),[case when b.gender='M' then 78. else 66. end]) as vals
          from m_base b left join wt_priority w using(cohort_stay_id) group by b.cohort_stay_id,b.gender""").df()
    return c.execute("""with inf as (
        select b.cohort_stay_id, avg(try_cast(i.patientweight as double)) as kg from e_base b
        join eicu.infusionDrug i on i.patientunitstayid=b.cohort_stay_id
        where try_cast(i.patientweight as double) between 25 and 300 and try_cast(i.infusionoffset as double)<=4320
        group by b.cohort_stay_id)
        select b.cohort_stay_id,case when b.adm_wt between 25 and 300 then 1 when inf.kg is not null then 2 else 4 end as src72,
        [coalesce(case when b.adm_wt between 25 and 300 then b.adm_wt end,inf.kg,case when b.gender='M' then 78. else 66. end)] as vals
        from e_base b left join inf using(cohort_stay_id)""").df()
def verify_wt(q,raw,m):
    require('independent_src' in q and q.src72.eq(q.independent_src).all() and q.src72.isin([1,2,4]).all())
    require(all(np.any(np.isclose(np.asarray(a,dtype=float),w,rtol=0,atol=1e-9)) for a,w in zip(q.vals,q.weight_kg)))
    ties=q.vals.map(len)>1
    out={'source':'来源和入选值一致','ties':mask(ties.sum(),len(q))}
    if not m:return out
    bad=ties & ~near(q.again,q.weight_kg)
    require((q.again.isna()==q.src72.eq(4)).all())
    changes=set();dynamic=set();routes=set()
    subset=q.loc[ties]
    for i,x in subset.iterrows():
        u=raw['uo'];u=u.loc[u[K].eq(x[K])&u.t.le(72)].sort_values('t',kind='stable')
        for w in x.vals:
            a=h.uo_channel_v5(u.t.to_numpy(),u.ml.to_numpy(),float(w),72)
            if a['uo_eval']!=x.uo_eval or (x.uo_eval and a['uo_stage']!=x.kd72s_uo_only):changes.add(i)
            hit=x.scr_eval==1 and a['uo_eval']==1 and (x.kd72s_scr_only==3 or a['uo_stage']==3)
            newpath=(3 if x.kd72s_scr_only==3 and a['uo_stage']==3 else (2 if x.kd72s_scr_only==3 else 1)) if hit else 0
            if x.rsA72==1 and newpath!=x.path:routes.add(i)
            if not near(float(a['uo_rate_mean']),float(x.uo72_rate_mean)):dynamic.add(i)
    a=q.rsA72.eq(1);d=q.path.gt(0)
    for label,group in [('A',a),('D',d)]:
        for key,flag in [('同级同刻异值',ties),('同优先重放不同',bad),('可变尿量分期',q.index.isin(changes)),('可变动态率',q.index.isin(dynamic)),('可变D或途径',q.index.isin(routes))]:
            out[label+key]=mask((group&flag).sum(),group.sum())
    out['stageStable']=not bool(routes)
    return out
