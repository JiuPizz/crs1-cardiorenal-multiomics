"""Offline checks only. No extraction or fitting. Run from the candidate root."""
import sys, struct, ast, symtable, builtins
from types import SimpleNamespace as Row
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent/"src"
sys.path.insert(0,str(ROOT))
import numpy as np
import pandas as pd
import duckdb
import staging as st
import blind, screening, checks02, cohort, descriptive as ds, sensitivity as vs

def globals_used(t):
    return set.union({s.get_name() for s in t.get_symbols() if s.is_referenced() and s.is_global()},
                     *(globals_used(o) for o in t.get_children()))
def main():
    if not __debug__: raise RuntimeError("Run without optimization")
    for f in ROOT.glob("*.py"):
        mod=ast.parse(f.read_text())
        t=symtable.symtable(f.read_text(),f.name,"exec")
        assert not globals_used(t)-set(dir(builtins))-{"__file__"}-{s.get_name() for s in t.get_symbols() if s.is_assigned() or s.is_imported()}
        assert not any(isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id in ("exec","eval","open") for n in ast.walk(mod))
    scr=st.scr_channel_v5(np.array([0.,72.,73.]),np.array([9.,3.,4.]),1.)
    assert scr["scr_stage"]==3 and scr["scr_n_in_window"]==1 and scr["recent_scr_eval"]==1
    def u(n,ml):
        times=np.arange(1.,n+1)
        return st.uo_channel_v5(times,np.full(n,ml,dtype=float),70.)
    assert u(12,1)["uo_stage"]==3 and u(12,1)["uo_stage_strict_anuria"]==2
    assert u(12,0)["uo_anuria_exact_zero_12h"] and not u(11,0)["uo_anuria_exact_zero_12h"]
    assert u(24,10)["uo_stage_strict_anuria"]==3 and u(23,10)["uo_stage_strict_anuria"]==2
    rr=[Row(t=j,exact_t=j,ml=1.,nr=1,nz=0,irr=0,dup=0,bad=0,unk=0) for j in range(1,13)]
    ck=checks02.urine(rr,70.)
    assert ck["proxy"] and not ck["strict"] and ck["us"]==3
    print("PASS imports, source checks, staging clocks, proxy, exact zero and oliguria")
    for e,los,death,expect in [(72,800,0,-1),(72.01,800,0,1),(672,800,0,1),(673,800,0,0),(120,100,0,2),(120,120,120,1),(121,122,120,2)]:
        x=Row(icu_los_hours=los,death_in_hosp=int(death>0),in_hosp_death_hr_from_icu=death,
              krt_idx_hr=e,krt_later_hr=np.nan,krt_icu_hr=e)
        for fn in [cohort.boundary,checks02.boundary]:
            r=fn(x,"A")
            assert r[0]==expect and (e!=72.01 or r[1]==.05)
    assert 225436 not in st.MIMIC_DEFINITE_KRT_ITEMIDS
    print("PASS independent event boundaries, competing events, ties and time floor")
    with duckdb.connect(":memory:",config={"enable_external_access":"false"}) as con:
        scripts=sorted(ROOT.parent.glob("sql/*/*.sql"))
        assert len(scripts)==6
        for f in scripts: assert con.extract_statements(f.read_text())
        assert screening.script("eicu",144,148).split("WHERE",1)[1].strip()==vs.PRE.strip()
        con.execute("create schema eicu")
        con.execute("create table eicu.treatment(patientunitstayid integer,treatmentstring varchar,treatmentoffset integer)")
        con.executemany("insert into eicu.treatment values (?,?,?)",
                        [(i+1,k,1) for i,k in enumerate(("dialysis","dialysis catheter","crrt catheter","crrt stopped","dialysis cancelled"))])
        vs.flags(con)
        for mixed,n in [(False,4),(True,3)]:
            vs.term(con,mixed)
            assert con.execute("select count(*) from term where amb").fetchone()[0]==n
    print("PASS six upstream SQL parses and ambiguity rules on an in-memory fixture")
    assert ds.compose([1,1,1])==["Withheld"]*4 and ds.denominator(19,20)==["Withheld"]*2
    assert not ds.quart(pd.Series(range(9)))
    assert ds.quart(pd.Series(range(11)))==[2.5,5.,7.5]
    assert vs.grouped(pd.Series([0]*50+[1]*42+[2]*8),[0,1,2]).count("Withheld")==2
    df=pd.DataFrame({blind.K:[1]*6,"window_idx":range(6),"window_start_hr":np.arange(6)*12,
        "window_end_hr":np.arange(1,7)*12,"fluid_in_ml":[50]*6,"fluid_out_ml":[10]*6,"net_fluid_balance_ml":[40]*6})
    ds.window_ok(df)
    ds.fluid_ok(df)
    print("PASS masked summaries, six-window grid and fluid arithmetic")
    # No trained state. Symmetric artificial coefficients imply uniform posterior.
    toy=np.zeros(22)
    toy[10:14]=1.
    toy[15::2]=1.
    order=[1.,2.,3.]
    buf=struct.pack("<44d",*toy,*([-10.,10.,0.,1.]*4),*order,*order)
    d=pd.DataFrame([[1,0,1.,1.,0.,1.],[2,1,np.nan,np.nan,np.nan,np.nan]],columns=blind.F)
    assert np.allclose(blind.score(d,buf)[:,1:],1/3)
    assert blind.run(d,buf)[:,1].tolist()==[1,0]
    for q in (d.assign(window_idx=6),pd.concat([d,d])):
        try: blind.check(q)
        except ValueError: continue
        raise AssertionError("invalid panel accepted")
    print("PASS blind assignment symmetry, missing measurements and input rejection")
if __name__=="__main__": main()
