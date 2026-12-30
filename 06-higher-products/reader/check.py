"""核对离线读本、两套精确算法的一致性、图形数据和典型跳点。"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction as Q
from html.parser import HTMLParser
import json
from math import comb, isqrt
from random import Random
import re
import subprocess

import build

from math_ai.theory.prices import compare, query
import orders


def capture(cmd, data=b"", timeout=300):
    result = subprocess.run(cmd,input=data,capture_output=True,timeout=timeout)
    if result.returncode:
        raise RuntimeError(result.stderr.decode("utf8","replace")[-1600:])
    return result.stdout.decode("utf8")


class CheckHTML(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids=set()
        self.refs=[]
        self.starts=Counter()
    def handle_starttag(self,tag,attrs):
        self.starts[tag]+=1
        d=dict(attrs)
        if "id" in d:
            assert d["id"] not in self.ids,d["id"]
            self.ids.add(d["id"])
        if tag=="a" and d.get("href","").startswith("#"):
            self.refs.append(d["href"][1:])
        assert "src" not in d,(tag,d)


def library():
    text=build.OUTPUT.read_text("utf8")
    data=re.search(r'<script id="library" type="application/json">(.*?)</script>',text,re.S)[1]
    book=json.loads(data)
    js=re.search(r'<script>(.*?)</script>',text,re.S)[1]
    assert js==(build.HERE/"calculator.js").read_text("utf8")+"\n"+(build.HERE/"app.js").read_text("utf8")
    capture(["node","--check","-"],js.encode())
    parser=CheckHTML()
    parser.feed(text.replace(data,"").replace(js,""))
    assert parser.starts["script"]==2
    for item in re.findall(r'\$\("([A-Za-z0-9_-]+)"\)',js):
        assert item in parser.ids,item
    assert parser.starts["h2"]==5
    keys=set(["location","lab"]+["lab/"+str(i) for i in range(1,6)])
    expected=build.manifest()
    assert [p["key"] for p in book["pages"]]==[p["key"] for p in expected]
    for p in book["pages"]:
        keys.add(p["key"])
        parser.feed(p["html"])
        tokens=build.TOKEN.findall(p["html"])
        assert len(tokens)==p["count"]
        assert all(0<=int(i)<len(book["formula"]) for i in tokens)
    assert parser.starts["h1"]==len(book["pages"])+1
    assert not set(parser.refs)-keys,set(parser.refs)-keys
    assert all(t.startswith("<math ") and t.endswith("</math>") and "<merror" not in t for t in book["formula"])
    print(f"页面清单、脚本、控件、公式索引与内链通过，共 {len(book['pages'])} 篇。")
    return book["tables"]


NODE=r"""
const fs=require("node:fs"),path=require("node:path"),assert=require("node:assert/strict");
const input=JSON.parse(fs.readFileSync(0,"utf8"));
const calc=require(path.join(input.dir,"calculator.js"))(input.tables);
const fig=require(path.join(input.dir,"app.js"));
const trials=input.trials.map(([r,t])=>{
  const sol=calc.solve(r,t);
  assert(sol.rows.every((v,i)=>v.score>=0n && (!i || v.score<=sol.rows[i-1].score)));
  return [sol.exact,String(sol.rows[0].score),sol.rows[0].tag,
          sol.rows.filter(x=>x.j!==undefined).map(x=>[x.q,String(x.j),String(x.score),String(x.extra)])];
});
const targets=input.targets.map(v=>{
  const z=calc.price(BigInt(v));
  return [z.cost,String(z.end),z.wait,z.detail];
});
for(const [r,t] of [[1,"2"],[2.1,"3"],[1201,"4"],[2,"-1"],[2,"1/0"],[2,"1e20"],[2,"5/2/3"],[2,"8".repeat(97)]])
  assert.throws(()=>calc.solve(r,t));
assert.equal(calc.solve(2,".5／.25").rows[0].score,1n);
for(const j of [2,3,4,12,199,1000]){
  const base=(1n<<38n)+123345n;
  for(const d of [-1n,0n,1n])assert.equal(calc.root(base**BigInt(j)+d,j),d<0n?base-1n:base);
}
const sample=fig.cloud(120000);
for(let i=0;i<4;i++)assert(Math.abs(sample.freq[i]/sample.count-fig.atoms[i].mass)<.001);
for(let i=0;i<sample.count;i++){
  const x=sample.points[2*i],y=sample.points[2*i+1],s=x+y;
  assert(x>.207 && x<.915 && y>.207 && y<.915);
  assert((s>.5731 && s<.91422)||Math.abs(s-.943375673)<1e-8||(s>1.19538 && s<1.52073));
}
const phaseRates=[.29124586010,.17859518813,.11282893153,.08398137093,.07314489226,.07537086933,.07413651028,.07149989639,.06835279662];
let lastRate=1;
for(let k=2;k<=1000;k++){
  const model=fig.starModel(k),[p,one,two,three]=model.freq;
  assert(p>0 && one>0 && Math.abs(p-one-two-three)<2e-14);
  assert.equal(two>0,k>=8);assert.equal(three>0,k>=6);
  assert.equal(p>lastRate,k===7);lastRate=p;
  if(k<=10)assert(Math.abs(p-phaseRates[k-2])<6e-12);
  const {X,R,b,G}=model;
  if(k>=6)assert(Math.abs(p-(b-1)*(X/R+X*Math.min(1,3/R)-2)/(G-X*b))<1e-13);
  if(k>=10)assert(Math.abs(two-three)<1e-13);
}
for(const k of [2,6,7,8,9,10,20,100,1000]){
  const m=fig.starModel(k),h=fig.starScan(m,1000000,60000);
  for(let i=0;i<4;i++)assert(Math.abs(h[i]/60000-m.freq[i])<.002);
  assert(h[0]===h[1]+h[2]+h[3]);
  for(let n=1000000;n<1000500;n++){
    const row=fig.starState(m,n,true),bits=row.bars.map(x=>x>0?"N":"S").join("");
    const idx=bits.indexOf("N");
    assert(idx>=1 && idx<=4 && row.h===Math.floor(m.y*n)+idx-3);
    assert(bits.slice(idx).startsWith(["NNNN","NSNN","NNSN","NSSN"][row.kind]));
  }
}
assert.equal(fig.starState(fig.starModel(8),1000022),3);
assert.throws(()=>fig.starModel(1));assert.throws(()=>fig.starModel(1001));
const cross=[];
let previous=2;
for(const k of [...Array.from({length:999},(_,i)=>i+2),Infinity]){
  const c=fig.crossing(k),t=fig.tail(k,c);
  assert(c<previous && Math.abs(t.plus-t.minus)<2e-14);
  assert(Math.abs((1-t.m)**2/(t.m*(1-t.m/k))-c)<3e-14);
  for(const C of [.01,1,1.6,2,3.4]){
    const z=fig.tail(k,C);
    assert(z.p<z.upper && ((z.plus>z.minus)===(C>c)));
  }
  previous=c;cross.push(c);
}
assert(Math.abs(cross[0]-1.642062481213234)<2e-14 && Math.abs(previous-1.225969002353334)<2e-14);
assert(Math.abs(fig.tail(Infinity,2*Math.log(2)).p+1-1.2788135258772513)<2e-14);
for (const svg of [fig.starSVG(fig.starState(fig.starModel(8),1000022,true)),fig.phaseSVG(Infinity,previous),fig.phaseSVG(2,1),fig.steps(Array.from({length:61},(_,j)=>calc.price(j+1).value-2),30n)]){
  assert(svg.startsWith("<svg ") && svg.endsWith("</svg>") && !/NaN|undefined|Infinity/.test(svg));
}
process.stdout.write(JSON.stringify({trials,targets,freq:sample.freq}));
"""


def parse_surd(raw):
    coeff=Counter()
    for term in raw.replace(" − "," + -").split(" + "):
        parts=term.split("/")
        a,*b=parts[0].split("√")
        coeff[int(b[0]) if b else 1]+=Q(int(a or 1),int(parts[1]) if len(parts)>1 else 1)
    return tuple(sorted((x,y) for x,y in coeff.items() if y))


def formulas(tables):
    rand=Random(613)
    pairs=["0","1","2","4","8.9","73/10","20.00000000000000001","999.999","173205080756887729/100000000000000000"]
    for b in (2,3,5,6,7):
        n=isqrt(b*10**80)
        pairs.extend(f"{23*(n+j)}/1{'0'*40}" for j in (0,1))
    pairs.extend(str(Q(rand.randrange(150,5000),rand.randint(1,50))) for i in range(90))
    trials=[[2,t] for t in pairs]+[[3,"4.95"],[3,"4.99999"],[3,"5"],[1000,"5600/3"],[1000,"23099.92"]]
    for r in (3,4,5,6,7,9,13,30,100,359,360,361,1200):
        offsets=["0","-1/4","1/3","1","5/4","9/5","23/10","99/20"]
        if r<100:
            offsets.extend(str(Q(rand.randrange(0,100000),997)) for _ in range(20))
        for dt in offsets:
            trials.append([r,str(r+Q(dt))])
    targets=[*range(1,241),2713,58324,10**16+1,10**30,10**62-1]
    data=dict(tables=tables,dir=str(build.HERE),trials=trials,targets=list(map(str,targets)))
    got=json.loads(capture(["node","-e",NODE],json.dumps(data,ensure_ascii=False).encode()))
    checks=0
    for (r,t),(exact,score,tag,rows) in zip(trials,got["trials"],strict=True):
        t=Q(t)
        z=int(score)
        if r==2:
            b=((1,t),)
            assert exact and (z==0 or compare(query(z)[2],b)<=0) and compare(query(z+1)[2],b)>0,(t,z)
        else:
            py=orders.solve(r,t,all_branches=True)
            assert (py["exact"],py["rows"][0]["score"])==(exact,z),(r,t,py["rows"][0],exact,z)
            if t.denominator!=1:
                want=[[x["q"],str(x["j"]),str(x["score"]),str(x["extra"])] for x in py["rows"] if "j" in x]
                assert sorted(rows)==sorted(want),(r,t,rows,want)
                checks+=len(want)
        if r==2 and t==Q("8.9"):assert z==30
        if r==3 and t in (Q("4.95"),Q("4.99999"),Q(5)):
            assert exact and z=={Q("4.95"):6,Q("4.99999"):7,Q(5):10}[t]
        if (r,t)==(1000,Q("5600/3")):
            assert not exact and tag=="同步升阶" and z==comb(1866,1000)+comb(1862,1000)
        if (r,t)==(1000,Q("23099.92")):
            assert not exact and tag=="额外进位" and z==2*comb(23083,1000)+comb(23083,999)+comb(23073,990)
    for m,(cost,end,wait,detail) in zip(targets,got["targets"],strict=True):
        _,right,want,_=query(m)
        assert int(end)==right and parse_surd(cost)==want,(m,cost,end,want)
        delta=Counter(dict(want));delta[1]-=2
        assert parse_surd(wait)==tuple(sorted((s,z) for s,z in delta.items() if z)),(m,wait)
        if m==31:assert cost=="4√5" and wait=="4√5 − 2"
        if m==213:assert "105" in detail,detail
    print(f"总和查询 {len(trials)} 个，含二阶 {len(pairs)} 个，逐支比对 {checks} 行。")
    print(f"最低成本与最坏等待 {len(targets)} 个，已含第 213 分和超大整数。")
    print("999 个有限样本数及泊松交点、回归频率、4500 个八层样例和 12 万相位点通过。四条线和其余点的计数为",got["freq"])


if __name__=="__main__":
    orders.output_encoding()
    if not __debug__:
        raise SystemExit("请保持 Python 断言启用。")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--current",action="store_true",help="另用 Pandoc 比较当前文稿和成品的每个字节。")
    args=parser.parse_args()
    if args.current:
        assert build.OUTPUT.read_bytes()==build.compile_book(),"请先运行 reader/build.py 更新读本。"
    formulas(library())
