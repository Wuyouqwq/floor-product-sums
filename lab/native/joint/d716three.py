"""在 d716four 的基础上复核两列的三项加强。"""
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import subprocess

root=Path(__file__).resolve().parent
P=run_path(str(root/'d716four.py'))

# 四项定理中已经使用三个分子的各行
def prior(h):
    return any(m%1000==111 and P['applies'](m,A,h,t)
               for t,L in ((False,P['tests']),(True,P['remaining']))
               for m,c,pat,A in L)

# 模 11 表为空表示不用该素数。常数的千位表示 (56h+35)/7 模 7 的非零值。
rows=[
    (111,27,'133n3n3n3n3',[4,7,19,22,34,37],[]),
    (3111,27,'15n5n5n5',[27],[]),
    (3111,115,'15n5n5n5',[1],[]),
    (7111,35,'13n3n3n3n33',[9,24,39],[]),
    (111,1035,'133n3s3n3n33',[9,24,39],[]),
    (111,2035,'133n3n3n3n3',[9,24,39],[]),
    (111,3035,'133n3n3n3n3',[9,24,39],[]),
    (111,4035,'133n3n3n3n3',[9,24,39],[]),
    (111,5035,'135s3n3n333',[9,24,39],[]),
    (111,6035,'133n3n3n3n3',[9,24,39],[]),
    (3111,27,'157n5tn5t5t',[12,42],[1,2,3,5,8]),
    (9111,27,'137n3tn3tn3t3t3t',[16,31,10,25,40,13,28,43],[1,2,3,5,8]),
    (9111,83,'137n3tn3tn3t3t3t',[0,15,30,12,42],[0,1,2,4,7]),
]

def fits(row,h):
    m,c,pat,A,B=row
    if c%1000==35 and (h+5)%7!=c//1000:return False
    return h%45 in A and (not B or h%11 in B)

def check_row(row,h):
    m,c,pat,A,B=row
    n=56*h+c%1000
    assert n>0 and n%8==3
    if c%1000==35:
        assert n%49==7*(c//1000)
        assert (m==7111)==(n%49==0)
        if m==7111:n//=49
        assert n%3==2 and n%5 in (1,4)
    elif m==9111:
        assert n%3==2 and n%7 in (3,5,6) and (-n)%11 in (1,3,4,5,9)
    else:
        (P['check_extra'] if B else P['check'])(m,c,h)

def coverage():
    L={h for h in range(3465) if prior(h)}
    assert len(L)==219*7
    for row in rows:
        H={h for h in range(3465) if fits(row,h)}
        assert H
        for h in H:check_row(row,h)
        L.update(H)
    assert all((h in L)==(h%495 in L) for h in range(3465))
    assert len(L)==411*7
    print('covered',len(L)//7)
    return L

def check_one(exe,row):
    m,c,pat,A,B=row
    print('case',m,c,pat,flush=True)
    out=subprocess.check_output([str(exe),str(m),str(c),pat],text=True)
    print('end',out.splitlines()[0])
    norms=P['finish'](out.splitlines(),True,m==3111)
    k=49 if m==7111 else 9 if m==3111 and not B else 1
    extra=set()
    for n in norms:
        h,r=divmod(n*k-c%1000,56)
        if not r and h>=0 and fits(row,h):
            extra.add(h)
    print('extra',sorted(extra))
    return extra

def main():
    assert __debug__
    coverage()
    exc=set()
    with TemporaryDirectory() as td:
        for other,stem in [(False,'d716four'),(True,'d716four.lines')]:
            exe=Path(td)/(stem+'.exe')
            subprocess.run(['g++','-std=c++17','-O3',str(root/(stem+'.cpp')),'-o',exe.name],cwd=exe.parent,check=True)
            for row in rows:
                if bool(row[4])==other:exc.update(check_one(exe,row))
    for h in sorted(exc):
        b1,b6=[P['small'](h,j) for j in (1,6)]
        for j,b in ((1,b1),(6,b6)):
            a,r=divmod(sum(b),7)
            assert r==j and all(y>=0 for y in b) and len(b)<=3
            assert 7*a*(a-1)//2+a*j-sum(x*y//7 for i,y in enumerate(b)for x in b[:i])==h
        print(h,b1,b6)
    print('checked',len(exc),max(exc))

if __name__=='__main__':main()
