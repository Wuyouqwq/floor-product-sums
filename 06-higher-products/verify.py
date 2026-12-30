"""复核公式、计算器和已审阅的文内证书。只使用 Python 标准库。"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
import re
import subprocess
import sys

import orders
import triple

ROOT = Path(__file__).resolve().parent
LAB = ROOT.parent / "lab"

# 逐个核对代码块，文稿变化时拒绝自动执行未经检查的新代码。
APPROVED = {
    'power_binomial': '3d64b202a8020a1e199c749e7b36df480b9676f645ad260871090633f5ebae47',
    'quadratic_edges': '2db3b7cbccb03fdc8c2e359f9a8e4906a1664aadc70338279caf2ad49e67b846',
    'star_fixed_second': '163ef2e84953b0c1dd41fa37b8989fc8effd449cc7a6cd3268c5504f93823407',
    'star_return': '64a9c33ffa94f9b202d33fd608fde4d265d793e048a51ae2becb18bfa20b44a9',
    'id_two': '996aff58114e4b0bb975a58ed1c1928a7437dd411e2700dbf72d508af226d6d5',
    'iid_two_focus': '88ef1e02c7dbe11a020ee0d44f9d8ce489b2de110371f051e4861432308b01c9',
    'power_high': '6b4bb23ba2db5144cc62b11d4f923e7bac3d59aef689c3b4cd3dc96a4aa7f07e',
    'power_low': '6ddaa344316770733ce0db36894c92609685b2aeed5e193ae334170a0036a52d',
    'power_near_one': 'a6af2fc92651f2cbacc7205379f035fd411fb42bdbfcf66c3586ea7df05b3816',
    'id_lattice': 'f257650c929561bd92b3a886a125aa9acc6296aa6e13d53da613d231da71ed81',
    'id_mixed': '5c258d291b4e88a27f0bf32a416345a14af5929661ff572bdc2109dad64e45c8',
    'id_oneside': 'defc1d6b33e9403891e7cdeabb8e93d1f85707c0b6759894efca8f430d09b437',
    'id_single': '27af07a7a3d0243f09e81cd38f36f4fbd741997db75cae33895357ecda0dfd3d',
    'id_tensor': 'a0b948d7f0a0f30ff4523247c16d5c39145a41f3d3daa181e226774d93ad1e66',
    'iid_high': 'df6a0974da5f00d14997a2106c8cf050fff5e9e80e20a3c0fc753169d4bbbce9',
    'iid_low': '9a78e5b0a10daea50175e2804f323791a38928decdbd3cfdd20f00f4bc9ef674',
    'iid_small': '9803f29257bf5fda6e1a28ff218463675866513581aed902e8fff2814f083e2a',
    'all_two_middle': '21c0fc7e599dadccb6db7f68efd9bf8b42e6fe3e1d3cd58fec370c643be39aee',
    'all_two_odd': 'a0dac9b4173b87b37fdf9bdcb42ff2ce9ece4078234332bf73d50a31d5ef63e6',
    'all_two_six': '1d00171aaa52d70c2114998cdaa4a3201a841444f2172fa9cf2ffdf8882fd414',
    'critical_law': 'cdcb64f2985a6b821a0f8f37f81f332941c0463233a2693ffab433e006da2d33',
    'high_order': '5489bed67722fc311b7a43f7e03b628211f7f99be9acd5f71ad3ab1ded9ab408',
    'dense_half': '6b53cfddfaf3342580950e9638dde8e93798f89579ab043ea91a28fd00b2dc75',
    'linear_saddle': '41e53d537f2ee130901f5fec4504478f640ac55ab376d73cd8e4700fc177f22a',
    'odd_barrier': 'fc21707218c0fbdbe4bccae83f44dbabfae3f240f6540df0923aaecd2de13ada',
    'one_gaps': 'bd4218c08d881e9e19304321a2dabc0aec449ba55d6fc7f04893f0f43bfc7500',
    'order_limit': '77f020ac407de89589736a37db9867f16a0a655957e300225d43245aca85055c',
    'pair_duality': 'e2a2c90d1afbf897ff1c0b29f2d6a89635e3c48cea8d61052525e1d3d7b930ee',
    'quartic_14': '31d3478cae7102a3528e0efcee6f4565eb5b91887a1931d4b1231779895e12d7',
    'quartic_2': 'adc7afb008d81f2ef509ac6b44df82cc72a361c754be06959da1125a62b7e07b',
    'quartic_3': 'b2b223e2bcf788844590ceda9a4c07b1261e00196f5c8e23c3d88596d908e194',
    'quartic_56': '87a0dfc421126168faf5f3bcfaff0980043f0c57f0e442f2aa5a8b3bc06e13ff',
    'triple': '787ea82dffc5fae57b8a8bb6db6e83c585b20f7d30e582cf4b55fb8f04e7a5bd',
    'triple_five': 'b3880e2738a4bbc98b48f5db87c167dfd00dd878d57980d685617dfa3c984fed',
    'triple_four': 'ad0d0169fece067b7b4e02926d06767a0273a0f21f479bfe08d2861d2561101e',
    'triple_one': '8d3cfa07352bc2a1d90c04ded0181ac17e20c46cd6fb808f76d73faff2e818df',
    'triple_three': '93262007b46d7a6864ba8fae613ace23c2a200079aa3a5cfbdf8e3c799eebda9',
    'triple_two': '9a55526b2b2dc4e634aa6b746aa0bdced256976e7305c05752cd3959d93f7b32',
}


def vetted_blocks():
    vetted = {}
    for key, expected in APPROVED.items():
        raw = (ROOT/"zh"/"proofs"/(key+".md")).read_text("utf8")
        blocks = re.findall(r"(?ms)^(?:\x60{3}|~~~)python\n(.*?)^(?:\x60{3}|~~~)", raw)
        if sha256("\n".join(blocks).encode()).hexdigest() != expected:
            raise ValueError("脚本内容已改动，须先逐段复核 "+key)
        vetted[key] = blocks
    return vetted


def certificates():
    src = vetted_blocks()
    def run(key, body, path=False):
        if path:
            body = "import sys\nsys.path.insert(0,"+repr(str(LAB))+")\n"+body
        result = subprocess.run([sys.executable,"-I","-B","-X","utf8","-"],
                                input=body,encoding="utf8",capture_output=True,
                                cwd=ROOT,timeout=600)
        if result.returncode:
            raise AssertionError(key+"\n"+result.stdout[-600:]+"\n"+result.stderr[-1200:])
        s = result.stdout.strip()
        print("通过",key,(" · "+s.splitlines()[-1][:95] if s else ""),flush=True)
        return s
    for item in ("pair_duality","one_gaps","critical_law","order_limit","dense_half",
                 "triple_one","triple_four","triple_five","triple",
                 "quartic_14","quartic_56"):
        for i,script in enumerate(src[item]):
            out=run(item+"."+str(i+1),script,item=="pair_duality")
            if item=="dense_half":
                assert out.splitlines()==["0 [(0, 3, 0)]","1 [(1, 4, 0)]",
                                          "2 [(0, 3, 1), (0, 5, 1)]","3 []"]
    run("linear_saddle", "\n".join(src["linear_saddle"]))
    run("triple_three + quartic_3","\n".join(src["triple_three"]+src["quartic_3"]))
    two = src["triple_two"][0]
    prefix, jobs = two.split("jobs = ",1)
    suffix = jobs[jobs.index("for s,delta,r,tests in jobs:"):]
    new = src["all_two_middle"][0].strip()
    out = run("triple_two + all_two_middle",two+"\n"+new+"\n"+suffix)
    assert "915 -2 [('113', 0), ('122', 0)]" in out
    assert "829 -28 [('113', 0), ('33333', 0)]" in out
    run("quartic_2",prefix+src["quartic_2"][0])
    upper,loop=src["odd_barrier"]
    marker="            a = L[i]*L[j]//(2*D*D)"
    assert prefix.count(marker)==1 and prefix.count("2*(r>=829)")==1
    modified=prefix.replace(marker,upper+marker).replace("2*(r>=829)","0")
    out=run("odd_barrier",modified+"\n"+loop)
    assert "1 ['033333', '33333']" in out
    assert "0 ['01', '0113', '0133', '023', '03', '033333', '1', '113', '133', '23', '33333']" in out
    out=run("high_order + all_two_odd + all_two_six",
            "\n".join([prefix]+src["high_order"]+src["all_two_odd"]+src["all_two_six"]))
    assert out.endswith("264")
    for case, expected in {
        'id_lattice': ("3476", "[225346, 15351, 95268, 2500] 26"),
        'id_mixed': ("(5329, 33)", "(6, 4)", "(10554, 22)", "(311, 21)"),
        'id_single': ("[1900, 5191, 3625, 20, 22, 371, 596, 549]",),
        'id_tensor': ("[(4, 140), (5, 428), (6, 120), (7, 87), (8, 35), (9, 4)] 814",),
        'iid_high': ("3 [577, 3326, 16154, 48794]", "4 [202, 5354, 19523, 47292]",
                    "5 [665, 4865, 17923, 94750]", "6 [6060, 13102, 67762, 133000]"),
        'iid_low': ("97","257","38"),
        'iid_small': (),
    }.items():
        assert len(src[case])==1
        out=run(case,src[case][0])
        assert out.splitlines()==list(expected), (case,out)
    assert run("quadratic_edges",src["quadratic_edges"][0])==""
    assert run("star_fixed_second",src["star_fixed_second"][0]).startswith("93 ")
    assert run("star_return",src["star_return"][0]).splitlines()[-1].startswith("0.31379333354")
    assert run("id_two",src["id_two"][0]).startswith("286 2 2266631/3375000000 ")
    assert run("iid_two_focus",src["iid_two_focus"][0]).splitlines()==["45208","905","5"]
    assert run("power_high",src["power_high"][0]).splitlines()==[
        "3 265 1502 6","4 265 1415 20603","5 265 1886 34664"]
    assert run("power_near_one",src["power_near_one"][0])=="[0, 1079, 1432, 32] 26"
    counts=[76,46,39,250,158,128,109,100,90,83,77,71,68,2853]
    assert run("power_low",src["power_low"][0]).splitlines()==[
        f"{k} {v}" for k,v in enumerate(counts,3)]
    one,two=src["power_binomial"]
    assert run("power_binomial.1",one)=="35 intervals and both reversals OK"
    assert run("power_binomial.2",two)=="asymptotic signs OK"
    first,second=src["id_oneside"]
    assert run("id_oneside.1",first).splitlines()[-1].startswith("1828 ")
    assert [a.split()[:-1] for a in run("id_oneside.2",second).splitlines()]==[
        ["quadratic"],["1.6","2108"],["1.2","2757"],["0.8","3457"]]
    print(f"已复核 {len(src)} 篇的 {sum(map(len,src.values()))} 段 Python。")


def direct(q,r,terms):
    """独立枚举下标组合，terms 是每项的十二次方。"""
    total=0
    for row in combinations(terms,r):
        z=prod(row)/q**(12*(r-1))
        low=0
        while (low+1)**12 <= z:
            low += 1
        total += low
    return total


def fixed():
    marks=[sum(len(rows) for rows in triple.ROWS.values()),0,0]
    tests=0
    for (q,s), entries in triple.ROWS.items():
        previous = -1
        for e in entries:
            budget = sum(orders.floor_radical(x,12,60)
                         for x in e.powers) - ((q*e.offset+s)<<60)
            assert budget > previous
            previous = budget
        for a,b in zip(entries,entries[1:]):
            marks[1+(a.delta==b.delta)] += 1
        for r in range(3,10):
            for y in orders.terms(q,s,r):
                v,ps,poly=orders.fixed_data(q,y)
                assert v%q==s
                k=4
                assert direct(q,r,ps+(Q(q**12),)*k)==orders.coefficient(k,r,poly)
                tests+=1
    assert marks==[59,22,18]
    for r in range(3,31):
        for j in range(0,221,2):
            def value(m):
                n=(j-2*m)//4
                return 4*comb(n,r)+2*m*comb(n,r-1)+comb(m,2)*comb(n,r-2)
            m=orders.split_count(r,j)
            assert 0<=2*m<=j and (j-2*m)%4==0
            assert value(m)==max(value(a) for a in range((j//2)%2,j//2+1,2))
    print("固定表直接计分",tests,"次。普通构造、斜率跳、常数跳",marks,"。平分行 3,108 次。")


def moving():
    """每种可变构造按实际选中的各类数目计分，不使用增量公式。"""
    count=0
    for kind in (1,2,3,4):
        q = 1 if kind==1 else 2
        y = {1:(),2:("1",),3:("4/√10",)+("√10",)*3,4:("√10",)*6}[kind]
        v,ps,poly=orders.fixed_data(q,y)
        for j in range(1,9):
            if kind==1 and j<3: continue
            r0 = j+(3 if kind>=3 else 0)
            n0 = 19
            degree = 12*j
            mult = [Q(2),Q(3,2),None,None][kind-1]
            power = mult**12 if mult else Q(128,125)**6
            for r in range(max(3,r0),min(r0+5,18)):
                total=0
                for k in range(len(ps)+1):
                    for sub in combinations(ps,k):
                        h=(prod(sub,start=Q(1))/Q(q)**(12*(k-1)))**j
                        for m in range(j+1):
                            if 0<=r-k-m<=n0-j:
                                z=h*power**m
                                a=0
                                while (a+1)**degree<=z: a+=1
                                total+=a*comb(j,m)*comb(n0-j,r-k-m)
                gain=orders.choose(n0-j,r-r0)
                if kind==4: gain=20*gain+6*orders.choose(n0-j,r-r0-2)
                assert total==orders.coefficient(n0,r,poly)+gain,(kind,j,r)
                count+=1
    print("按重数枚举可变门槛构造",count,"次。")


def samples():
    r=3
    for a in (Q(0),Q(9,10),Q(1),Q(412,100),Q(5),Q(5002,1000),Q(1000125,1000),
              Q(10**51+12345,1000)):
        res=orders.solve(r,a,all_branches=True)
        if a>=r:
            for row in triple.solve(a):
                assert any(x["q"]==row["q"] and x["score"]==row["score"] for x in res["rows"])
    for r,n in product(range(3,11),range(0,23)):
        value=orders.solve(r,Q(n),all_branches=True)
        assert value["exact"] and value["rows"][0]["score"]==comb(n,r)
    for k in (2,3,5,12,79):
        for n in (0,1,2,6789,10**83+21):
            assert triple.root(n**k,k)==n
            if n: assert triple.root(n**k-1,k)==n-1
    assert len(triple.integer_text(10**4500))==4501
    assert orders.solve(3,10**4500)["rows"][0]["score"]==comb(10**4500,3)
    assert orders.solve(3,Q(499999,100000))["rows"][0]["score"]==7
    assert orders.solve(3,Q(5))["rows"][0]["score"]==10
    c=orders.solve(1000,Q(5600,3))
    assert not c["exact"] and c["rows"][0]["score"]==comb(1866,1000)+comb(1862,1000)
    assert max(x["score"] for x in c["rows"] if x["q"])==comb(1866,1000)
    candidate=orders.solve(1000,Q("23099.92"),all_branches=True)["rows"][0]
    assert candidate["q"]==2 and candidate["extra"]==10 and candidate["j"]==46167
    assert candidate["score"]==2*comb(23083,1000)+comb(23083,999)+comb(23073,990)
    print("已核对整数点、低阶与千阶反例、十项进位、超长整数和精确开方。")


def small_gaps():
    sys.path.insert(0,str(LAB))
    from math_ai.theory.prices import query, compare
    rows=[query(i)[2] for i in range(1,501)]
    # 每格把同一平方类归并，完全按代数数比较。
    eq=[]
    for m in range(2,101):
        for k in range(m,401):
            t=Counter(dict(rows[m-1]))
            t.update(dict(rows[k-1]))
            t[1]-=2
            rhs=tuple(sorted((s,c) for s,c in t.items() if c))
            cmp=compare(rows[m+k-2],rhs)
            assert cmp<=0
            if cmp==0:
                eq.append((m,k))
    assert eq==[(3,3)]
    for k,m in enumerate((4,6,10,15,18,25,30),2):
        end=((1,Q(2-2*k)),(2,Q(2*k)))
        assert compare(rows[m-1],end)<0<=compare(rows[m],end)
    for n in range(1,16):
        def a(r,t):return 2*comb(r+t,r)-1
        x=n-1
        assert 16*a(4,n)-a(4,2*n+2)==5+40*x+30*comb(x,2)+8*comb(x,3)
        assert 27*a(3,n)-a(3,3*n+3)==22+52*x+18*comb(x,2)
        assert 7*a(2,n)-a(2,2*n+2)==6+16*x+6*comb(x,2)
        if n>=2:
            y=n-2
            assert 9*a(3,n)-a(3,2*n+2)==4+18*y+10*comb(y,2)+2*comb(y,3)
            z=2*n+Q(5,3)
            assert 81*(8*a(3,n)-((z+1)*(z+2)*(z+3)/3-1))==433+792*y+216*comb(y,2)
    print("原项目 52 族核验 34,650 个目标对和 7 处覆盖临界点，等号",eq)


def outside_barrier():
    """十项进位。用短乘积比较 r=10^16 的成绩，以及两道相邻代数根。"""
    def psi(c,j):
        z=1/(c-1)
        return (2+z+c**(-j))*(1+z)**11-3-7*z-6*z*z
    for j,v in [(10,23080170133815255935),(360,23080170133814620572)]:
        assert psi(Q(v,10**18),j)>0>psi(Q(v+1,10**18),j)
    def falling(v,j):
        return prod(range(v-j+1,v+1))
    def rising(v,j):
        return prod(range(v,v+j))
    r,n=10**16,230801701338150000
    y=n-27
    terms=[2*comb(11,i)+orders.choose(11,i-1)-[3,7,6][i] if i<=2
           else 2*comb(11,i)+comb(11,i-1) for i in range(13)]
    assert terms==[-1,16,115,385,825,1254,1386,1122,660,275,77,13,1]
    g=sum(a*Q(falling(r,i),rising(y-r+1,i)) for i,a in enumerate(terms))
    j=Q((y+1)*falling(r,10),rising(y-r+1,11))
    previous=Q(falling(r,360),falling(y,349)*rising(y-r+1,11))
    assert previous<Q(1,22**360) and g+previous<0
    assert -22547<g*10**18<-22546 and 15403<(g+j)*10**18<15404

    for x,floors in [(Q(0),(0,-3199591,-7606848,-12798364,-18573051)),
                     (Q("0.91195"),(91195,-3017201,-7333263,-12433584,-18117076))]:
        for q,v in enumerate(floors,1):
            h=Q(q-1,q+1)
            a=sum(2*h**(2*i+1)/(2*i+1) for i in range(85))/r
            b=a+2*h**171/(171*(1-h*h)*r)
            assert q*10**5*(x-b*(n+x))//1==v
            assert q*10**5*(x+(-a+b*b/2)*(n+x))//1==v
    assert 2*(1+Q(82798,2000000))**10>3
    assert 2*(1+Q(82843,1800000))**9<3
    def portion(d,poly):
        return sum(a*Q(falling(r,i)*falling(n-r,d-i),falling(n,d))
                   for i,a in enumerate(poly))
    for cap,rows in [
        (100200, [(2,[1,2,2])]),
        (100683, [(26,[2,20,93,215,340,294,151,31]),(23,[2,15,50,70,60,19])]),
        (99300, [(27,[3,4,2]),(27,[3,5,3]),(28,[3,9,11,4,1])]),
        (100300, [(36,[4,16,28]),(36,[4,17,30,20,15]),(36,[4,18,36]),(33,[4,7,4])]),
        (99800, [(39,[5,9,5,1]),(38,[5,5,1]),(38,[5,6,2]),
                 (40,[5,17,22,8,2]),(38,[5,8,4])])]:
        assert all(portion(d,poly)*10**5<cap for d,poly in rows)
    assert 100686<portion(27,[3,7,6])*10**5<100687
    print("十项进位严格胜出，复核 r=10^16 的两端相位、16 个竞争值与两道代数门槛。")


def main():
    triple.output_encoding()
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--certificates",action="store_true",help="再按依赖关系运行文稿中核过摘要的代码块")
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("须启用 Python 断言，不能使用 -O。")
    fixed()
    moving()
    samples()
    small_gaps()
    outside_barrier()
    if args.certificates:
        certificates()


if __name__=="__main__":
    main()
