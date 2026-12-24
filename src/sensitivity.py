import numpy as np, pandas as pd
import staging as h
import cohort as G
from cohort import K, P, require
PRE=" (\n    LOWER(COALESCE(treatmentstring, '')) LIKE '%dialysis%'\n    OR LOWER(COALESCE(treatmentstring, '')) LIKE '%c v v h%'\n    OR LOWER(COALESCE(treatmentstring, '')) LIKE '%ultrafiltration%'\n)\n"
def flags(c):
 # Use 06B terms, with an explicit cessation extension. The original pre expression
 # is combined with its original integer offset condition below.
 pre=PRE
 c.execute(f"""create table tx as with src as (
 select patientunitstayid sid,treatmentstring, lower(coalesce(treatmentstring,'')) tstr,
  treatmentoffset,try_cast(treatmentoffset as double) delta from eicu.treatment),
 b as (select sid, delta, (({pre}) and try_cast(treatmentoffset as bigint)<=0) pre, {h.EICU_DEFINITE_KRT_SQL} post,
   regexp_matches(tstr,'access|catheter|fistula|graft|line placement|cannul') dev,
   regexp_matches(tstr,'cancel|not performed|declin|refus|withheld|not given|discontinu|not done|stop(ped|ping)?|cessation|ceas(ed|ing)') veto,
   regexp_matches(tstr,'crrt|cvvh|c v v h|continuous renal|continuous venovenous|sled|hemodialysis|haemodialysis|peritoneal dialysis') modality
  from src)
 select sid,delta,pre,post,case when veto then 3 when dev and modality then 2 when dev then 1 else 0 end kind
 from b where pre or post""")
def term(c,mixed):
 c.execute('''create or replace temp table term as select sid,delta,delta<=0 le,pre,post,
   kind not in ('''+('0,2' if mixed else '0')+') as amb from tx')
def recalc(q,base,selection,extra,full):
 x=base.copy()
 if full:
  if extra is not None:
   a=extra[extra[K].isin(selection)].copy()
   a['raw_hospital']=a.hospitalid
   a['rownum']=len(x)+np.arange(1,len(a)+1)
   x=pd.concat([x,a],ignore_index=True,sort=False)
  require(x[K].is_unique)
  x['hospitalid']=x.raw_hospital.rank(method='dense')
 else:
  x['cleanidx']=x.krt_idx_hr;x['cleanlate']=x.krt_later_hr
 d=G.rederive(x,False,clean=True)
 if not full:require(np.array_equal(q.path,d.path) and np.array_equal(q.rsA72,d.rsA72))
 require(set(q.loc[q.path.gt(0),K])<=set(d.loc[d.path.gt(0),K]))
 return d
def band(x,n):
 if n<50 or x<10 or n-x<10:return 'Withheld'
 return ['0–<25%','25–<50%','50–<75%','75–100%'][int(4*x/n)]
def grouped(seq,levels):
 a=[int((seq==k).sum()) for k in levels]
 require(sum(a)==len(seq))
 b=[band(k,len(seq)) for k in a]
 if b.count('Withheld')==1:
  possible=[j for j in range(len(b)) if b[j]!='Withheld']
  b[min(possible,key=lambda j:a[j])]='Withheld'
 return b
def describe(q):
 d=q[q.path.gt(0)].copy()
 av=d.recent_scr_eval_48_72+d.recent_uo_eval_60_72
 require(av.eq(0).equals(d.current_aki_stage_72h.isna()))
 d['recent']=np.where(av.eq(0),2,np.where(d.current_aki_stage_72h.eq(3),0,1))
 d['single']=av.eq(1)
 require(d.cause.isin(['死亡','离开','行政','KRT']).all() and not (d.A72_st.eq(0)&d.A72_tm.lt(600)).any())
 a={}
 for i in range(4):
  x=d if not i else d[d.r1==i]
  a[str(i)]={'recent':grouped(x.recent,[0,1,2]),'one':band(int(x.single.sum()),len(x)),
   'events':grouped(x.cause,['KRT','死亡','离开','行政'])}
 return {'status':'done','rows':a}
def zero(q,raw):
 x=q.copy();end=q.in_hosp_death_hr_from_icu.where(q.death_in_hosp.eq(1)).fillna(q.v3_eff_disch_hr)
 k=h.derive_v6_per_stay_kdigo_and_post72_scr(q,raw,end,'zero')
 require(np.array_equal(k[K],q[K]) and G.near(k.kd72s_strict_anuria,q.kd72s_strict_anuria).all())
 ok=q.rsA72.eq(1)&k.scr_eval.eq(1)&k.uo_eval.eq(1)&k.kd72s_strict_anuria.eq(3)
 x['path']=k.kd72s_strict_anuria_pathway_dir.map(dict(zip(P[:3],[1,2,3]))).where(ok,0).astype(int)
 require(x.path.gt(0).eq(ok).all() and not (ok & q.path.eq(0)).any())
 return x
