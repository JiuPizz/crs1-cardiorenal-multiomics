import staging as h
import numpy as np, pandas as pd, math, itertools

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
def gap(mask):
    return max((sum(1 for _ in v) for flag,v in itertools.groupby(mask) if not flag),default=0)
def urine(rows,w):
    # rows are exact time aggregates, sorted in historical minute order, not 12 h totals.
    rows=[r for r in rows if 0<r.t<=72 and r.exact_t<=72]
    raw=np.zeros(72,bool)
    for r in rows:raw[math.ceil(r.exact_t)-1]=1
    prev=None
    hits=np.zeros(72,int)
    amount=np.zeros(72)
    cap=False
    firstlen=0
    valid=math.isfinite(w) and w>0
    for r in rows if valid else []:
        end=math.ceil(r.t)
        start=math.floor(prev if prev is not None else max(0,r.t-6))
        cap |= end-start>12
        start=max(end-12,start)
        if prev is None: firstlen=end-start
        prev=r.t
        if end<=start:continue
        hits[start:end]+=1
        amount[start:end]+=max(0,r.ml)/(end-start)
    mask=hits>0
    amount[~mask]=np.nan
    # Independently check coverage by counting valid consecutive windows.
    windows={}
    for n in (6,12,24):
        q=np.lib.stride_tricks.sliding_window_view(amount,n)
        windows[n]=q[np.isfinite(q).all(axis=1)]
    f6,f12,f24=(len(windows[n])>0 for n in [6,12,24])
    rates={n:q.mean(axis=1)/w if len(q) else np.array([]) for n,q in windows.items()}
    p=bool((rates[12]<.05).any())
    z=bool((windows[12].sum(axis=1)==0).any())
    o=bool((rates[24]<.3).any())
    mild=2 if (rates[12]<.5).any() else 1 if (rates[6]<.5).any() else 0 if f6 else -1
    total=lambda k:sum(getattr(r,k) for r in rows)
    pos=np.flatnonzero(raw)
    return dict(nraw=total('nr'),points=len(rows),rawhours=int(raw.sum()),
        front=int(pos[0]) if len(pos) else 72,back=71-int(pos[-1]) if len(pos) else 72,
        rawgap=gap(raw),alloc=int(mask.sum()),allocgap=gap(mask),f6=f6,f12=f12,f24=f24,
        zero=total('nz')>0,flush=total('irr')>0,cancel=any(r.irr and r.ml==0 for r in rows),
        negative=any(r.ml<0 for r in rows),allocatedzero=bool((amount==0).any()),
        multi=total('nr')>len(rows),dup=total('dup')>0,bad=total('bad')>0,unk=total('unk')>0,
        cap=cap,fraction=any(r.t%1 for r in rows),overlap=bool((hits>1).any()),firstlen=firstlen,
        zerowt=not valid,proxy=p,strict=z,oligo=o,us=3 if p or o else mild,
        us0=3 if z or o else mild,allocated_ml=float(np.nansum(amount)) if mask.any() else NAN)
def creat(rows,end):
    # First fallback after 6 h uses the first value, including historical tie order.
    cap=min(72,end) if pd.notna(end) else 72
    rows=[r for r in rows if -168<=r.t<=0 or 0<r.t<=cap]
    post=[r for r in rows if r.t>0]
    bytime={}
    for r in rows:bytime.setdefault(r.t,set()).add(r.v)
    group=None
    for k,(lo,hi) in enumerate([(-169,0),(0,6),(6,24)]):
        sub=[r for r in rows if lo<r.t<=hi]
        if sub:
            value=min(q.v for q in sub) if k<2 else sub[0].v
            group=[r for r in sub if r.v==value] if k<2 else [r for r in sub if r.t==sub[0].t and r.v==value]
            break
    def sid(r):return str(r.spec) if pd.notna(r.spec) and str(r.spec).strip() else None
    def later(b):
        if b is None:return -1
        future=[r for r in post if r.t>max(0,b.t)]
        if any(sid(b) and sid(r) and sid(b)!=sid(r) for r in future):return 2
        if any(not sid(b) or not sid(r) for r in future):return 1
        return 0
    b=group[0] if group else None
    status=later(b)
    last=later(group[-1]) if group else -1
    scores=[]
    if b:
        for r in post:
            rate=r.v/b.v
            rise=r.v-min(q.v for q in rows if r.t-48<=q.t<=r.t)
            score=3 if rate>=3 or (r.v>=4 and (rise>=.3 or rate>=1.5)) else 2 if rate>=2 else int(rate>=1.5 or rise>=.3)
            scores.append((r,score))
    peak=max((s for _,s in scores),default=-1)
    peaks=[r.t for r,s in scores if s==peak]
    after=[r for r,s in scores if s==3 and r.t>max(0,b.t)]
    ids=[sid(r) for r in rows if sid(r)]
    return dict(base=b.v if b else NAN,base_src=['pre_icu_7d','icu_0_6h','icu_6_24h'][k] if b else 'missing',
        base_t=b.t if b else NAN,ss=peak,rep=status,rep_last=last,tie_change=(status>0)!=(last>0),
        base_tie=bool(group and group[-1].t!=b.t),reuse=bool(b and b.t>0),
        sole=bool(b and len(post)==1 and b.t>0),earlier=bool(b and any(r.t<b.t for r in post)),
        equalvalue=len(bytime)<len(rows),multivalue=any(len(v)>1 for v in bytime.values()),
        specdup=len(ids)!=len(set(ids)),peakrel='不明' if not peaks else '之前' if b.t<min(peaks) else '之后' if b.t>min(peaks) else '同刻',
        later3=bool(after),later3spec=any(sid(b) and sid(r) and sid(b)!=sid(r) for r in after),
        unitmiss=any(pd.isna(r.uom) or not r.uom for r in rows),
        unitbad=any(pd.notna(r.uom) and r.uom and r.uom not in ['mg/dl','mg/dl.','mg%'] for r in rows))
def support(n,counts):
    # counts contains (stable, recovering, worsening) for every pathway.
    if n<20:return '总数不足，历史程序拒算'
    usable=sum(a>=2 and c>=2 for a,b,c in counts)
    if any(a+b+c==0 for a,b,c in counts):return '途径缺失，原三层目标不可直接估计'
    if usable==3:return '三层达到程序最低人数，精度仍受限'
    reason='正权重层缺组' if any(not a or not c for a,b,c in counts) else '正权重层组内人数不足'
    return reason+('，历史可能仅用两层，原目标暂停' if usable==2 else '，历史拒算')
def cell(n,e):
    return '组内无人' if not n else '有人无事件' if not e else '有事件，精度待核'
