"""r 重乘积取整。用初始精确式、连续上界和大总和表，逐个给出可核验的构造。"""
from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb, isqrt, lcm, prod

from triple import ROWS, LIMIT, froot, power, root, integer_text, input_total, output_encoding

LIMIT_HIGH = tuple(map(Q, ("0","22/25","1","93/100","3/4","23/50","1/8")))
FIXED = {key: [item.tail for item in row] for key, row in ROWS.items()}
THETA2 = Q(128,125)  # (32 / (√10)^3)^2
SPECIAL = {
    "2θ": 2**12 * THETA2**6, "2√θ": 2**12 * THETA2**3,
}


def label_power(label: str) -> Q:
    return SPECIAL[label] if label in SPECIAL else power(label)


def choose(n: int, j: int) -> int:
    return comb(n,j) if 0 <= j <= n else 0


@lru_cache(maxsize=96)
def fixed_data(q: int, labels: tuple[str, ...]):
    """尾部整数总量、十二次幂和未归一化生成多项式。"""
    xs = tuple(map(label_power, labels))
    coeff = [q]
    for j in range(1,len(xs)+1):
        denom = q**(12*(j-1))
        coeff.append(sum(froot(prod(group)/denom) for group in combinations(xs,j)))
    return (coeff[1] if xs else 0), xs, tuple(coeff)


def coefficient(n: int, r: int, poly: tuple[int, ...]) -> int:
    return sum(v*choose(n,r-j) for j,v in enumerate(poly))


def terms(q: int, s: int, r: int) -> list[tuple[str,...]]:
    """固定表按预算排列。四列延伸门槛另作对数次比较。"""
    pool = list(FIXED[q,s])
    if r >= 4:
        if (q,s) == (5,1):
            pool[0] = ("4",)*4
        if (q,s) == (2,1):
            extra = [pool[3]+("2θ",)]
            if r >= 5:
                extra = [("32/25",)+("√10",)*4, pool[3]+("2√θ",)*2] + extra
            pool[4:4] = extra
    return pool


def floor_radical(x: Q, d: int, bits: int = 0) -> int:
    if d == 1:
        return (x.numerator << bits)//x.denominator
    return root((x.numerator << (bits*d))//x.denominator,d)


@dataclass(frozen=True)
class Budget:
    r: int
    q: int
    t: Q
    price_power: Q
    j: int

    @classmethod
    def from_sum(cls, r: int, q: int, t: Q):
        x = t**r*q**(r-1)
        return cls(r,q,t,x,floor_radical(x,r))

    @lru_cache(maxsize=128)
    def dyadic(self, bits: int) -> int:
        return floor_radical(self.price_power,self.r,bits)

    def fits(self, rational: int, radicals: list[tuple[int,Q,int]]) -> bool:
        """比较 rational + Σ c x^(1/d) ≤ t q^((r−1)/r)，全程只有整数和有理数。"""
        if not radicals:
            return rational <= self.j
        if rational > self.j:
            return False
        if rational == 0 or self.q == 1:
            # 和为有理数只可能在各实际坐标分别为有理数的情形。
            value = Q(rational)
            for c,x,d in radicals:
                b = lcm(d,self.r) if self.q != 1 else d
                y = x**(b//d) / self.q**((self.r-1)*b//self.r)
                a1,a2 = root(y.numerator,b),root(y.denominator,b)
                if a1**b != y.numerator or a2**b != y.denominator:
                    break
                value += Q(c*a1,a2)
            else:
                return value <= self.t
        # 若 q>1 且有普通项，q≤6<2^r，实际普通项必为无理数。
        bits = 36
        while True:
            v = self.dyadic(bits)
            lower = rational << bits
            width = 0
            for c,x,d in radicals:
                a = floor_radical(x,d,bits)
                lower += c*a
                if a**d*x.denominator != x.numerator << (d*bits):
                    width += c
            if lower > v:
                return False
            if lower+width <= v:
                return True
            bits *= 2


def minimum_index(lo,hi,predicate):
    if lo > hi or not predicate(hi):
        return None
    while lo < hi:
        mid = (lo+hi)//2
        if predicate(mid):
            hi = mid
        else:
            lo = mid+1
    return lo


def split_count(r: int, j: int) -> int:
    a,b = r-2,r-3
    rhs = j//2-2*a
    m = 0 if rhs <= 0 else (b+isqrt(b*b+4*a*rhs))//(2*a)
    if a*m*m-b*m < rhs:
        m += 1
    return m+(j//2-m)%2


def make_row(b: Budget, score, ordinary, tail=(), extra=0, label="", tag="固定表"):
    return dict(q=b.q, j=b.j, s=b.j%b.q, score=score, count=ordinary, tail=tail,
                extra=extra, label=label, tag=tag)


def branch(r: int, t: Q, q: int) -> dict | None:
    b = Budget.from_sum(r,q,t)
    j = b.j
    n,s = divmod(j,q)
    cap = (LIMIT if r==3 else LIMIT_HIGH)[q]
    if b.price_power >= (j+cap)**r:
        return None
    if q == 4 and j%2 == 0:
        m = split_count(r,j)
        main = (j-2*m)//4
        if main < 0:
            return None
        z = 4*choose(main,r)+2*m*choose(main,r-1)+comb(m,2)*choose(main,r-2)
        return make_row(b,z,main,extra=m,label="2",tag="平分")
    candidates = []
    for tail in terms(q,s,r):
        v,xs,poly = fixed_data(q,tail)
        k,residue = divmod(v,q)
        assert residue == s
        n0 = n-k
        roots = [(1,x,12) for x in xs]
        if n0 < 0 or not b.fits(q*n0,roots):
            continue
        base = coefficient(n0,r,poly)
        candidates.append(make_row(b,base,n0,tail))
        # 每列门槛严格下降。多枚举旧段的可行见证，只会改善小总和下界。
        if q == 1 and not tail:
            lo,hi,scale,deg,kind = 3,r,Q(2),1,"2"
        elif q == 2 and tail == ("1",):
            # 预算越过五个 √10 的门槛后，继续保留这批原表没有选中的可行构造。
            lo,hi,scale,deg,kind = 2,r,Q(3,2),1,"3/2"
        elif q == 2 and tail in (("4/√10",)+("√10",)*3, ("√10",)*6):
            lo,hi,scale,deg,kind = 1,r-3,THETA2,2,"θ"
        else:
            continue

        def enough(m):
            return b.fits(q*(n0-m),roots+[(q*m,scale,deg*m)])

        m = minimum_index(lo,min(hi,n0),enough)
        if m is None:
            continue
        gain = choose(n0-m,r-m)
        if kind == "θ":
            gain = choose(n0-m,r-m-3)
            if len(tail)==6:
                gain = 20*gain+6*choose(n0-m,r-m-5)
        desc = ("" if q==1 else f"{q}×")+f"({kind})^(1/{m})"
        tag = "额外进位" if kind=="3/2" and m<360 else "递减门槛"
        candidates.append(make_row(b,base+gain,n0-m,tail,m,desc,tag))
    return max(candidates,key=lambda row:row["score"],default=None)


def first_steps(r: int, t: Q) -> list[dict]:
    """最早两段的见证。超过第二段时也可保留作下界。"""
    def make(value,detail):
        return dict(q=0,score=value,detail=detail,tag="初段")
    if t < r:
        return [make(0,"只有一项 t 即可")]
    z = (t/r)**r
    ans = [make(1,f"{r} 个 1")]
    for factor in (1,2):
        if factor == 2 and t < r+1:
            continue
        # m 对应的门槛单调递增，保留能取得的最大 m。
        def threshold(m):
            return factor * m**(m-1)*z.denominator <= z.numerator*(m-1)**(m-1)
        lo,hi = 1,r+2
        while lo+1 < hi:
            mid = (lo+hi)//2
            if threshold(mid):
                lo = mid
            else:
                hi = mid
        m = lo
        if m >= 2:
            tag = f"a = ({factor}×({m}/{m-1})^{m-1})^(1/{r})"
            ans.append(make((factor-1)*(r+1)+m,
                            f"{r+1-m} 个 a，{m} 个 ({m-1}/{m})a，{tag}"))
    if t**r >= 2*Q(2*r+1,2)**r:
        ans.append(make(r+2,f"{r} 个 a 和一个 a/2，a = 2^(1/{r})"))
    if r <= 5 and z >= Q(5,3)**3:
        ans.append(make(10,f"{r-3} 个 a，5 个 3a/5，a = (5/3)^(3/{r})"))
    return ans


def dense_candidate(r: int,t: Q) -> dict | None:
    """同步升阶时另一批可行见证。h 个小项保证全部 r 元组至少一分。"""
    n = int(t)
    if not r < n < 2*r:
        return None
    budget = Budget.from_sum(r,2,t/2)
    h = minimum_index(1,n-r,lambda j: budget.fits(n-j,[(j,Q(1,2),j)]))
    if h is None:
        return None
    return dict(q=0,score=comb(n,r)+comb(n-h,r),
                detail=f"{n-h} 个 a，{h} 个 a×2^(−1/{h})，a = 2^(1/{r})",
                tag="同步升阶")


def solve(r: int, t: Q, *, all_branches: bool = False) -> dict:
    if type(r) is not int or r < 3:
        raise ValueError("阶数至少为 3")
    t = Q(t)
    if t < 0:
        raise ValueError("总和必须非负")
    n = int(t)
    baseline = dict(q=1,score=choose(n,r),detail=f"{integer_text(n)} 个 1" if n else "一项 t",tag="整数基线")
    early = t < r+1 or (t < r+3 and t**r <= 2*(r+1)**r)
    if t.denominator == 1 and not all_branches:
        return dict(exact=True,reason="整数总和",rows=[baseline])
    if t < r:
        return dict(exact=True,reason="总和小于阶数",rows=first_steps(r,t))
    rows = [baseline]
    if early or n < r+3:
        rows.append(max(first_steps(r,t),key=lambda x:x["score"]))
    if all_branches or not early:
        extra = dense_candidate(r,t)
        if extra is not None:
            rows.append(extra)
        for q in range(1,7 if r<=5 else 6):
            row = branch(r,t,q)
            if row is not None:
                rows.append(row)
    if any("j" in z and z["q"]==1 and z["score"]>=baseline["score"] for z in rows):
        rows.remove(baseline)
    rows.sort(key=lambda x:-x["score"])
    reason = ""
    if early:
        reason="初始两段的精确公式"
    elif t.denominator == 1:
        reason="整数总和"
    elif n.bit_length() > 10**7*r**6:
        reason="已过显式起算点"
    elif choose(n+1,r) <= rows[0]["score"]+1:
        reason="整数右端上界"
    else:
        # 只需检验广义二项式 < 当前分数+1，不构造任何浮点数。
        bound = Q(1)
        for i in range(r):
            bound *= (t-i)/(i+1)
        if int(bound) == rows[0]["score"]:
            reason="达到连续上界的整数部分"
    return dict(exact=bool(reason),reason=reason or "构造下界，未证明该输入达到最大值",rows=rows)


def describe(row):
    if "detail" in row:
        return row["detail"]
    counts = Counter(row["tail"])
    counts[str(row["q"])] += row["count"]
    counts[row["label"]] += row["extra"]
    parts = "，".join(f"{integer_text(c)} 个 {k}" for k,c in counts.items() if c)
    return (parts or "空向量")+f"。各项再乘 {row['q']}^(1/r−1)"


def main():
    output_encoding()
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("r",type=int)
    cli.add_argument("t",type=input_total,help="整数、小数、分数都可")
    cli.add_argument("--all",action="store_true",help="同时列出各支候选")
    a = cli.parse_args()
    if a.r < 3 or a.t < 0:
        cli.error("请输入 r≥3 和 t≥0")
    info=solve(a.r,a.t,all_branches=a.all)
    print(("精确 · " if info["exact"] else "")+info["reason"])
    print("取最上方构造即可。剩余预算可补给任一项。u=∛9，w=∛32，θ=32/(√10)^3。")
    for item in info["rows"] if a.all else info["rows"][:1]:
        branch_name=f"第 {item['q']} 支 · {item['tag']}" if "j" in item else item["tag"]
        print(branch_name, integer_text(item["score"]), "分", describe(item))


if __name__ == "__main__":
    main()
