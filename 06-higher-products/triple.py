"""三阶取整乘积的大总和公式。仅使用标准库，所有门槛都作精确比较。"""
from __future__ import annotations

import argparse
import sys
from decimal import Decimal, InvalidOperation
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from math import comb, isqrt, prod

def integer_text(n: int, groups: bool = False) -> str:
    """按块输出超长整数，不改解释器的全局安全设置。"""
    if n < 0:
        return "-"+integer_text(-n,groups)
    if n.bit_length() < 2048:
        return format(n, ",d" if groups else "d")
    chunks = []
    while n:
        n,block = divmod(n,10**600)
        chunks.append(f"{block:0600d}")
    raw = "".join(reversed(chunks)).lstrip("0")
    if not groups:
        return raw
    a = (len(raw)-1)%3+1
    return ",".join([raw[:a]]+[raw[i:i+3] for i in range(a,len(raw),3)])


def input_total(value: str) -> Q:
    """读取整数、小数或分数，避免超长的十进制串转 int。"""
    try:
        p,slash,q = value.partition("/")
        return Q(Decimal(p)) / (Q(Decimal(q)) if slash else 1)
    except (InvalidOperation, ValueError, OverflowError, ZeroDivisionError):
        raise argparse.ArgumentTypeError("总和应为有限实数，分母须非零") from None


def output_encoding():
    if hasattr(sys.stdout,"reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")


# 用第十二次幂储存正单项式，三重积的取整只需一次整数开方。
def root(u: int, k: int) -> int:
    """非负整数的 k 次方根向下取整。"""
    if k <= 0 or u < 0:
        raise ValueError("开方参数超出范围")
    if u < 2:
        return u
    if k == 1:
        return u
    if k == 2:
        return isqrt(u)
    if k == 12:
        return isqrt(isqrt(root(u, 3)))
    if u.bit_length() > 128*k:
        shift = (u.bit_length()-1)//k - 64
        a = (root(u >> (k*shift),k)+1) << shift
        while True:
            b = ((k-1)*a+u//a**(k-1))//k
            if b >= a:
                return a
            a = b
    lo, hi = 0, 1 << ((u.bit_length() + k - 1) // k)
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**k > u:
            hi = mid
        else:
            lo = mid
    return lo


def as_rational(u: Q) -> Q | None:
    a, b = root(u.numerator, 12), root(u.denominator, 12)
    if a**12 == u.numerator and b**12 == u.denominator:
        return Q(a, b)
    return None


def fits(powers: tuple[Q, ...], budget: Q) -> bool:
    """比较一组非负十二次根之和与有理数。共轭的三角不等式排除隐式等号。"""
    irrational = []
    for u in powers:
        value = as_rational(u)
        if value is None:
            irrational.append(u)
        else:
            budget -= value
    if not irrational:
        return budget >= 0
    if budget <= 0:
        return False
    bits = 48
    while True:
        lo = sum(root((u.numerator << (12*bits)) // u.denominator, 12)
                 for u in irrational)
        b = budget * (1 << bits)
        if lo >= b:
            return False
        if lo + len(irrational) <= b:
            return True
        bits *= 2


POW = {
    "√2": Q(2)**6, "√5": Q(5)**6, "√6": Q(6)**6, "√10": Q(10)**6,
    "3/√5": Q(3)**12/Q(5)**6, "4/√10": Q(4)**12/Q(10)**6,
    "∛2": Q(2)**4, "u": Q(9)**4, "3/u": Q(3)**12/Q(9)**4,
    "w": Q(32)**4, "4/w": Q(4)**12/Q(32)**4,
    "2w/5": Q(2,5)**12*Q(32)**4, "10/w": Q(10)**12/Q(32)**4,
    "√(32/√10)": Q(32)**6/Q(10)**3,
    **{f"{n}/√2": Q(n)**12/Q(2)**6 for n in (2,3,6)},
}
LIMIT = tuple(map(Q, ("0","9/10","1","47/50","4/5","53/100","1/4")))


def power(label: str) -> Q:
    return POW[label] if label in POW else Q(label)**12


def froot(u: Q) -> int:
    return root(int(u), 12)


@dataclass(frozen=True)
class Entry:
    delta: int
    correction: int
    tail: tuple[str, ...]
    offset: int
    powers: tuple[Q, ...]


def table() -> dict[tuple[int, int], tuple[Entry, ...]]:
    """依门槛从小到大列出尾部。门槛等于尾部各坐标的小数部分之和。"""
    rows = {}

    def put(q, s, *data):
        result = []
        for delta, correction, labels in data:
            tail = tuple(labels.split())
            a = tuple(map(power, tail))
            k, residue = divmod(sum(map(froot, a)), q)
            if residue != s:
                raise ValueError((q, s, labels, "余类有误"))
            for arity, expected in [
                (2, q*comb(k,2) + s*k + delta),
                (3, q*comb(k,3) + s*comb(k,2) + k*delta + correction),
            ]:
                actual = sum(froot(prod(group)/q**(12*(arity-1)))
                             for group in combinations(a, arity))
                if actual != expected:
                    raise ValueError((q, s, labels, arity, expected, actual))
            result.append(Entry(delta, correction, tail, k, a))
        rows[q,s] = tuple(result)

    put(1, 0, (0,0,""), (0,1,"∛2 ∛2 ∛2"), (1,-9,"3/√5 √5 √5"), (1,-2,"√2 √2"))
    put(2, 0, (0,0,""), (1,-9,"4/√10 √10 √10 √10"),
        (1,-8,"4/w w w w"), (1,-1,"√2 √2"), (3,-55,"√10 "*6))
    put(2, 1, (0,0,"1"), (1,-28,"√10 "*5), (1,-2,"√2 √2 3"),
        (2,-21,"4/√10 √10 √10 √10 √10"), (2,-20,"2w/5 10/w w w w"),
        (2,-19,"4/√10 √10 √10 √(32/√10) √(32/√10)"),
        (2,-18,"4/√10 √10 √10 √10 16/5"), (2,-17,"4/w w w w w"))
    put(3, 0, (0,0,""), (0,1,"u u u"), (1,-1,"3/2 2"),
        (2,-5,"2/√2 3/√2 3/√2 6/√2"))
    put(3, 1, (0,0,"1"), (1,-3,"3/2 2 2 2"), (1,-2,"3/u u u u"), (1,-1,"√6 √6"))
    put(3, 2, (0,0,"2"), (1,-1,"3/2 2 2"))
    put(4, 1, (0,0,"1"), (1,-6,"4/3 3 3 3 3"), (2,-10,"8/3 3 3 3 3 3"))
    put(4, 3, (0,0,"3"), (1,-1,"4/3 3 3"), (2,-3,"8/3 3 3 3"))
    put(5, 0, (1,-1,"2 3"), (2,-3,"5/2 4 4"))
    put(5, 1, (0,0,"1"), (0,1,"25/8 4 4"), (1,-10,"5/4 4 4 4 4 4"),
        (1,-1,"√10 √10"), (2,-4,"2 √10 √10 √10"))
    put(5, 2, (0,0,"2"), (1,-6,"5/4 4 4 4 4"), (1,-1,"√5 √5 3"), (2,-10,"5/2 4 4 4 4 4"))
    put(5, 3, (0,0,"3"), (1,-3,"5/4 4 4 4"), (1,-1,"2 √10 √10"), (2,-6,"5/2 4 4 4 4"))
    put(5, 4, (0,0,"4"), (0,1,"25/12 3 4"), (1,-1,"5/4 4 4"),
        (1,0,"10/3 3 3"), (2,-1,"√10 √10 √10"))
    for s, (r, labels) in enumerate(zip((-3,0,0,-1,0,2),
            ("2 3 3 4","3 3 3 4","3 3 4 4","2 3 4","3 3 4","3 3 3 4 4"))):
        put(6, s, (2 if s == 0 else 1, r, labels))
    return rows


ROWS = table()


def feasible(t: Q, q: int, n: int, row: Entry) -> bool:
    """比较实际总和 q^(-2/3) (qn + Σy) 和 t，此处 n 为普通项数。"""
    if n < 0:
        return False
    return fits(tuple(x/q**8 for x in ((q*n)**12*Q(1), *row.powers)), t)


def solve(t: Q) -> list[dict]:
    """返回所有有资格且可构造的分支，按得分降序排列。"""
    t = Q(t)
    if t < 0:
        raise ValueError("总和必须非负")
    result = []
    for q in range(1, 7):
        t3 = t**3 * q**2
        j = root(int(t3), 3)
        n, s = divmod(j, q)
        if t3 >= (j + LIMIT[q])**3:
            continue
        if q == 4 and j % 2 == 0:
            b = max(0, j//2 - 2)
            m = isqrt(b)
            m += int(m*m < b)
            m += (j//2 - m) % 2
            large = (j - 2*m)//4
            score = 4*comb(large,3)+2*m*comb(large,2)+comb(m,2)*large
            result.append(dict(q=q,j=j,s=s,score=score,count=large,half=m,tail=()))
            continue
        candidates = [
            dict(q=q,j=j,s=s,score=q*comb(n,3)+s*comb(n,2)+n*row.delta+row.correction,
                 count=n-row.offset,delta=row.delta,correction=row.correction,tail=row.tail)
            for row in ROWS[q,s] if feasible(t,q,n-row.offset,row)
        ]
        if candidates:
            result.append(max(candidates,key=lambda row:row['score']))
    return sorted(result, key=lambda row: (-row["score"],row["q"]))


def summary(row: dict) -> str:
    q = row['q']
    counts = Counter(row['tail'])
    counts[str(q)] += row['count']
    counts["2"] += row.get('half', 0)
    parts = "，".join(f"{integer_text(c)} 个 {label}" for label,c in counts.items() if c) or "空向量（可另加单项 t）"
    return f"q={q}，J={integer_text(row['j'])}，得 {integer_text(row['score'],True)} 分。用 {parts}，整体再乘 {q}^(-2/3)。"


def main():
    output_encoding()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("t",type=input_total, help="可输入整数、小数或分数")
    args=ap.parse_args()
    if args.t < 0:
        ap.error("总和必须非负")
    rows=solve(args.t)
    den = "" if args.t.denominator==1 else "/"+integer_text(args.t.denominator)
    print("三重乘积逐项取整，给定总和", integer_text(args.t.numerator)+den)
    print("整数点已精确证明。" if args.t.denominator==1 else ("已过显式起算点，首行给出精确最高分。" if int(args.t).bit_length()>7290000000 else
          "这是六支查表的可行下界。全局充分界为 2^7290000000，初始两段和连续上界的检查请用 orders.py。"))
    print("下列构造如有余量，可补给任一项。u=∛9，w=∛32。")
    for row in rows:
        print(summary(row))


if __name__ == "__main__":
    main()
