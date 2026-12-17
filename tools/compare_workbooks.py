"""Compare baseline and candidate workbook values (not XLSX metadata)."""
import argparse, math, json
from openpyxl import load_workbook

def compare(a,b,atol=0.0,ignore=()):
    left=load_workbook(a,read_only=True,data_only=True);right=load_workbook(b,read_only=True,data_only=True)
    findings=[];ignored=set(ignore);l=set(left.sheetnames)-ignored;r=set(right.sheetnames)-ignored
    if l!=r: findings.append(f'Sheet mismatch: {sorted(l-r)} vs {sorted(r-l)}')
    for name in sorted(l&r):
        x=list(left[name].values);y=list(right[name].values)
        if len(x)!=len(y): findings.append(f'{name}: row count {len(x)} != {len(y)}')
        for i,(xr,yr) in enumerate(zip(x,y),1):
            if len(xr)!=len(yr): findings.append(f'{name} row {i}: column count differs')
            for j,(v,w) in enumerate(zip(xr,yr),1):
                equal=(v==w)
                if isinstance(v,(float,int)) and not isinstance(v,bool) and isinstance(w,(float,int)) and not isinstance(w,bool): equal=math.isclose(v,w,rel_tol=0,abs_tol=atol)
                if not equal: findings.append(f'{name} R{i}C{j}: {v!r} != {w!r}')
    left.close();right.close();return findings
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('baseline');p.add_argument('candidate');p.add_argument('--atol',type=float,default=0.0);p.add_argument('--ignore-sheet',action='append',default=[]);a=p.parse_args()
    if not math.isfinite(a.atol) or a.atol<0: p.error('Tolerance must be finite and non-negative')
    diff=compare(a.baseline,a.candidate,a.atol,a.ignore_sheet);print(json.dumps({'ignored_sheets':a.ignore_sheet,'atol':a.atol,'differences':diff},indent=2));raise SystemExit(bool(diff))
