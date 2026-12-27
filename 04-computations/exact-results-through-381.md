# Minimum sums and counts of exact optimizers for targets 1 through 381

**For $1\le M\le381$, $g$ has 91 plateaus with 1,454 exact optimizers in total. Every target is attained exactly at the minimum sum.** We allow nonnegative real vectors of arbitrary finite dimension and disregard permutations and zeros. If we include $M=0$ separately, the minimum sum is zero and the only solution is the empty vector.

**Each row corresponds to one plateau.** The second column gives the minimum sum $g(M)$ subject to $\Phi(x)\ge M$. The third gives the counts $N(M)$ of exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, in the same order as the targets in the first column. Select a target to see the coordinates and the contribution of each pair.

If $M$ lies on the plateau $[L,R]$, the number of optimizers satisfying $T(x)=g(M)$ and $\Phi(x)\ge M$ is $\sum_{m=M}^{R}N(m)$. For example, $g(214)=g(215)=g(216)=49/\sqrt5$ and the three respective counts of exact optimizers are 11, 11 and 6. Hence $\Phi\ge214$ and $\Phi\ge215$ admit $11+11+6=28$ and $11+6=17$ optimizers, respectively.

[Filter by count](../reader.html#compare) · [Exhaustive proof for nonnegative real vectors](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md) · [Query larger targets](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md)

## Selected entries

- **$M=17,18$** lie on the same plateau with four exact optimizers each. Restricting to the $1/\sqrt3$ lattice misses two solutions at $M=17$. At $M=31$ one solution also requires a finer lattice.
- **$M=38$** is the first target requiring at least four distinct positive values. Its unique solution has exactly four. **$M=59,60$** both have minimum sum 12 and nine exact optimizers each.
- **$M=213$** has a unique optimizer, all of whose coordinates are rational multiples of the square root of 105 and hence lie in a single square class. Its sum is strictly less than that of the old table's candidate with two square classes. **$M=216$** is the first right endpoint with $N(M)=6$.
- **$M=381$** is the first target for which an optimizer must have coordinates in two square classes. The [smallest right endpoint is 785](../03-unrestricted-dimension/02-counts-and-inverse-questions/counting-exact-optimizers.md) among those satisfying $N(M)=3$.

## $1\le M\le36$

| Targets $M$ on the same plateau | Minimum sum $g(M)$ | Exact optimizer counts $N(M)$ |
|---|---:|---|
| [1](../reader.html#score/1) | $2$ | 1 |
| [2](../reader.html#score/2) | $2\sqrt{2}$ | 2 |
| [3](../reader.html#score/3) | $3$ | 1 |
| [4](../reader.html#score/4) | $5/\sqrt{2}$ | 1 |
| [5](../reader.html#score/5), [6](../reader.html#score/6) | $4$ | 1, 1 |
| [7](../reader.html#score/7) | $8/\sqrt{3}$ | 2 |
| [8](../reader.html#score/8) | $2\sqrt{6}$ | 1 |
| [9](../reader.html#score/9) | $7/\sqrt{2}$ | 1 |
| [10](../reader.html#score/10) | $5$ | 1 |
| [11](../reader.html#score/11), [12](../reader.html#score/12) | $4\sqrt{2}$ | 1, 2 |
| [13](../reader.html#score/13), [14](../reader.html#score/14), [15](../reader.html#score/15) | $6$ | 1, 1, 1 |
| [16](../reader.html#score/16) | $9/\sqrt{2}$ | 1 |
| [17](../reader.html#score/17), [18](../reader.html#score/18) | $4\sqrt{3}$ | 4, 4 |
| [19](../reader.html#score/19), [20](../reader.html#score/20), [21](../reader.html#score/21) | $7$ | 1, 1, 1 |
| [22](../reader.html#score/22) | $13/\sqrt{3}$ | 2 |
| [23](../reader.html#score/23), [24](../reader.html#score/24), [25](../reader.html#score/25) | $11/\sqrt{2}$ | 2, 2, 1 |
| [26](../reader.html#score/26), [27](../reader.html#score/27), [28](../reader.html#score/28) | $8$ | 1, 1, 1 |
| [29](../reader.html#score/29), [30](../reader.html#score/30) | $6\sqrt{2}$ | 1, 2 |
| [31](../reader.html#score/31) | $4\sqrt{5}$ | 2 |
| [32](../reader.html#score/32), [33](../reader.html#score/33), [34](../reader.html#score/34), [35](../reader.html#score/35), [36](../reader.html#score/36) | $9$ | 4, 2, 1, 1, 1 |

## $37\le M\le100$

| Targets $M$ on the same plateau | Minimum sum $g(M)$ | Exact optimizer counts $N(M)$ |
|---|---:|---|
| [37](../reader.html#score/37) | $29/3$ | 1 |
| [38](../reader.html#score/38) | $4\sqrt{6}$ | 1 |
| [39](../reader.html#score/39), [40](../reader.html#score/40) | $17/\sqrt{3}$ | 3, 2 |
| [41](../reader.html#score/41), [42](../reader.html#score/42) | $7\sqrt{2}$ | 1, 2 |
| [43](../reader.html#score/43), [44](../reader.html#score/44), [45](../reader.html#score/45) | $10$ | 1, 1, 1 |
| [46](../reader.html#score/46), [47](../reader.html#score/47), [48](../reader.html#score/48), [49](../reader.html#score/49) | $15/\sqrt{2}$ | 3, 2, 2, 1 |
| [50](../reader.html#score/50), [51](../reader.html#score/51) | $19/\sqrt{3}$ | 3, 2 |
| [52](../reader.html#score/52), [53](../reader.html#score/53), [54](../reader.html#score/54), [55](../reader.html#score/55) | $11$ | 2, 1, 1, 1 |
| [56](../reader.html#score/56) | $8\sqrt{2}$ | 2 |
| [57](../reader.html#score/57) | $20/\sqrt{3}$ | 2 |
| [58](../reader.html#score/58) | $41/\sqrt{12}$ | 1 |
| [59](../reader.html#score/59), [60](../reader.html#score/60), [61](../reader.html#score/61), [62](../reader.html#score/62), [63](../reader.html#score/63), [64](../reader.html#score/64), [65](../reader.html#score/65), [66](../reader.html#score/66) | $12$ | 9, 9, 2, 2, 2, 1, 1, 1 |
| [67](../reader.html#score/67) | $38/3$ | 1 |
| [68](../reader.html#score/68), [69](../reader.html#score/69), [70](../reader.html#score/70) | $22/\sqrt{3}$ | 5, 3, 2 |
| [71](../reader.html#score/71), [72](../reader.html#score/72) | $9\sqrt{2}$ | 1, 2 |
| [73](../reader.html#score/73), [74](../reader.html#score/74), [75](../reader.html#score/75), [76](../reader.html#score/76), [77](../reader.html#score/77), [78](../reader.html#score/78) | $13$ | 2, 2, 2, 1, 1, 1 |
| [79](../reader.html#score/79), [80](../reader.html#score/80), [81](../reader.html#score/81) | $19/\sqrt{2}$ | 2, 2, 1 |
| [82](../reader.html#score/82), [83](../reader.html#score/83), [84](../reader.html#score/84) | $8\sqrt{3}$ | 4, 2, 4 |
| [85](../reader.html#score/85), [86](../reader.html#score/86), [87](../reader.html#score/87), [88](../reader.html#score/88), [89](../reader.html#score/89), [90](../reader.html#score/90), [91](../reader.html#score/91) | $14$ | 4, 2, 2, 2, 1, 1, 1 |
| [92](../reader.html#score/92) | $25/\sqrt{3}$ | 2 |
| [93](../reader.html#score/93) | $17\sqrt{3}/2$ | 1 |
| [94](../reader.html#score/94), [95](../reader.html#score/95), [96](../reader.html#score/96), [97](../reader.html#score/97), [98](../reader.html#score/98), [99](../reader.html#score/99), [100](../reader.html#score/100) | $21/\sqrt{2}$ | 8, 5, 5, 3, 2, 2, 1 |

## $101\le M\le213$

| Targets $M$ on the same plateau | Minimum sum $g(M)$ | Exact optimizer counts $N(M)$ |
|---|---:|---|
| [101](../reader.html#score/101), [102](../reader.html#score/102), [103](../reader.html#score/103), [104](../reader.html#score/104), [105](../reader.html#score/105) | $15$ | 2, 2, 1, 1, 1 |
| [106](../reader.html#score/106), [107](../reader.html#score/107), [108](../reader.html#score/108), [109](../reader.html#score/109), [110](../reader.html#score/110) | $11\sqrt{2}$ | 6, 2, 4, 1, 2 |
| [111](../reader.html#score/111), [112](../reader.html#score/112), [113](../reader.html#score/113), [114](../reader.html#score/114), [115](../reader.html#score/115), [116](../reader.html#score/116), [117](../reader.html#score/117), [118](../reader.html#score/118), [119](../reader.html#score/119), [120](../reader.html#score/120) | $16$ | 11, 9, 4, 4, 2, 2, 2, 1, 1, 1 |
| [121](../reader.html#score/121) | $23/\sqrt{2}$ | 1 |
| [122](../reader.html#score/122), [123](../reader.html#score/123), [124](../reader.html#score/124), [125](../reader.html#score/125), [126](../reader.html#score/126) | $29/\sqrt{3}$ | 8, 6, 5, 3, 2 |
| [127](../reader.html#score/127), [128](../reader.html#score/128), [129](../reader.html#score/129), [130](../reader.html#score/130), [131](../reader.html#score/131), [132](../reader.html#score/132) | $12\sqrt{2}$ | 4, 6, 2, 4, 1, 2 |
| [133](../reader.html#score/133), [134](../reader.html#score/134), [135](../reader.html#score/135), [136](../reader.html#score/136) | $17$ | 2, 1, 1, 1 |
| [137](../reader.html#score/137) | $53/3$ | 1 |
| [138](../reader.html#score/138), [139](../reader.html#score/139), [140](../reader.html#score/140), [141](../reader.html#score/141), [142](../reader.html#score/142), [143](../reader.html#score/143), [144](../reader.html#score/144) | $25/\sqrt{2}$ | 8, 5, 5, 3, 2, 2, 1 |
| [145](../reader.html#score/145) | $31/\sqrt{3}$ | 2 |
| [146](../reader.html#score/146), [147](../reader.html#score/147), [148](../reader.html#score/148), [149](../reader.html#score/149), [150](../reader.html#score/150), [151](../reader.html#score/151), [152](../reader.html#score/152), [153](../reader.html#score/153) | $18$ | 4, 4, 2, 2, 2, 1, 1, 1 |
| [154](../reader.html#score/154), [155](../reader.html#score/155), [156](../reader.html#score/156) | $13\sqrt{2}$ | 4, 1, 2 |
| [157](../reader.html#score/157) | $169/\sqrt{80}$ | 1 |
| [158](../reader.html#score/158), [159](../reader.html#score/159), [160](../reader.html#score/160), [161](../reader.html#score/161), [162](../reader.html#score/162), [163](../reader.html#score/163), [164](../reader.html#score/164), [165](../reader.html#score/165), [166](../reader.html#score/166), [167](../reader.html#score/167), [168](../reader.html#score/168), [169](../reader.html#score/169), [170](../reader.html#score/170), [171](../reader.html#score/171) | $19$ | 29, 22, 18, 10, 8, 4, 4, 4, 2, 2, 2, 1, 1, 1 |
| [172](../reader.html#score/172), [173](../reader.html#score/173), [174](../reader.html#score/174), [175](../reader.html#score/175), [176](../reader.html#score/176) | $34/\sqrt{3}$ | 9, 6, 5, 3, 2 |
| [177](../reader.html#score/177), [178](../reader.html#score/178), [179](../reader.html#score/179), [180](../reader.html#score/180), [181](../reader.html#score/181), [182](../reader.html#score/182) | $14\sqrt{2}$ | 4, 6, 2, 4, 1, 2 |
| [183](../reader.html#score/183), [184](../reader.html#score/184), [185](../reader.html#score/185), [186](../reader.html#score/186), [187](../reader.html#score/187), [188](../reader.html#score/188), [189](../reader.html#score/189), [190](../reader.html#score/190) | $20$ | 4, 4, 2, 2, 2, 1, 1, 1 |
| [191](../reader.html#score/191), [192](../reader.html#score/192), [193](../reader.html#score/193), [194](../reader.html#score/194), [195](../reader.html#score/195), [196](../reader.html#score/196) | $29/\sqrt{2}$ | 5, 5, 3, 2, 2, 1 |
| [197](../reader.html#score/197), [198](../reader.html#score/198) | $12\sqrt{3}$ | 2, 4 |
| [199](../reader.html#score/199), [200](../reader.html#score/200), [201](../reader.html#score/201), [202](../reader.html#score/202), [203](../reader.html#score/203), [204](../reader.html#score/204), [205](../reader.html#score/205), [206](../reader.html#score/206), [207](../reader.html#score/207), [208](../reader.html#score/208), [209](../reader.html#score/209), [210](../reader.html#score/210) | $21$ | 10, 9, 6, 4, 4, 4, 2, 2, 2, 1, 1, 1 |
| [211](../reader.html#score/211) | $25\sqrt{3}/2$ | 1 |
| [212](../reader.html#score/212) | $131/6$ | 2 |
| [213](../reader.html#score/213) | $224/\sqrt{105}$ | 1 |

## $214\le M\le381$

| Targets $M$ on the same plateau | Minimum sum $g(M)$ | Exact optimizer counts $N(M)$ |
|---|---:|---|
| [214](../reader.html#score/214), [215](../reader.html#score/215), [216](../reader.html#score/216) | $49/\sqrt{5}$ | 11, 11, 6 |
| [217](../reader.html#score/217), [218](../reader.html#score/218), [219](../reader.html#score/219), [220](../reader.html#score/220), [221](../reader.html#score/221), [222](../reader.html#score/222), [223](../reader.html#score/223), [224](../reader.html#score/224), [225](../reader.html#score/225) | $31/\sqrt{2}$ | 11, 9, 8, 5, 5, 3, 2, 2, 1 |
| [226](../reader.html#score/226), [227](../reader.html#score/227), [228](../reader.html#score/228), [229](../reader.html#score/229), [230](../reader.html#score/230), [231](../reader.html#score/231) | $22$ | 2, 2, 2, 1, 1, 1 |
| [232](../reader.html#score/232), [233](../reader.html#score/233), [234](../reader.html#score/234) | $13\sqrt{3}$ | 4, 2, 4 |
| [235](../reader.html#score/235), [236](../reader.html#score/236), [237](../reader.html#score/237), [238](../reader.html#score/238), [239](../reader.html#score/239), [240](../reader.html#score/240) | $16\sqrt{2}$ | 4, 6, 2, 4, 1, 2 |
| [241](../reader.html#score/241), [242](../reader.html#score/242), [243](../reader.html#score/243), [244](../reader.html#score/244), [245](../reader.html#score/245), [246](../reader.html#score/246), [247](../reader.html#score/247), [248](../reader.html#score/248), [249](../reader.html#score/249), [250](../reader.html#score/250), [251](../reader.html#score/251), [252](../reader.html#score/252), [253](../reader.html#score/253) | $23$ | 13, 9, 7, 6, 4, 4, 4, 2, 2, 2, 1, 1, 1 |
| [254](../reader.html#score/254), [255](../reader.html#score/255), [256](../reader.html#score/256) | $33/\sqrt{2}$ | 2, 2, 1 |
| [257](../reader.html#score/257), [258](../reader.html#score/258), [259](../reader.html#score/259), [260](../reader.html#score/260) | $41/\sqrt{3}$ | 6, 5, 3, 2 |
| [261](../reader.html#score/261) | $83/\sqrt{12}$ | 1 |
| [262](../reader.html#score/262), [263](../reader.html#score/263), [264](../reader.html#score/264), [265](../reader.html#score/265), [266](../reader.html#score/266), [267](../reader.html#score/267), [268](../reader.html#score/268), [269](../reader.html#score/269), [270](../reader.html#score/270), [271](../reader.html#score/271), [272](../reader.html#score/272), [273](../reader.html#score/273), [274](../reader.html#score/274), [275](../reader.html#score/275), [276](../reader.html#score/276) | $24$ | 19, 16, 15, 7, 7, 6, 4, 4, 4, 2, 2, 2, 1, 1, 1 |
| [277](../reader.html#score/277) | $74/3$ | 1 |
| [278](../reader.html#score/278), [279](../reader.html#score/279), [280](../reader.html#score/280), [281](../reader.html#score/281), [282](../reader.html#score/282), [283](../reader.html#score/283), [284](../reader.html#score/284), [285](../reader.html#score/285), [286](../reader.html#score/286), [287](../reader.html#score/287), [288](../reader.html#score/288), [289](../reader.html#score/289) | $35/\sqrt{2}$ | 20, 18, 15, 11, 9, 8, 5, 5, 3, 2, 2, 1 |
| [290](../reader.html#score/290), [291](../reader.html#score/291), [292](../reader.html#score/292), [293](../reader.html#score/293), [294](../reader.html#score/294), [295](../reader.html#score/295), [296](../reader.html#score/296), [297](../reader.html#score/297), [298](../reader.html#score/298), [299](../reader.html#score/299), [300](../reader.html#score/300) | $25$ | 7, 6, 4, 4, 4, 2, 2, 2, 1, 1, 1 |
| [301](../reader.html#score/301) | $44/\sqrt{3}$ | 2 |
| [302](../reader.html#score/302), [303](../reader.html#score/303), [304](../reader.html#score/304), [305](../reader.html#score/305), [306](../reader.html#score/306) | $18\sqrt{2}$ | 6, 2, 4, 1, 2 |
| [307](../reader.html#score/307), [308](../reader.html#score/308) | $58/\sqrt{5}$ | 6, 5 |
| [309](../reader.html#score/309), [310](../reader.html#score/310), [311](../reader.html#score/311), [312](../reader.html#score/312), [313](../reader.html#score/313), [314](../reader.html#score/314), [315](../reader.html#score/315) | $15\sqrt{3}$ | 20, 12, 8, 11, 4, 2, 4 |
| [316](../reader.html#score/316), [317](../reader.html#score/317), [318](../reader.html#score/318), [319](../reader.html#score/319), [320](../reader.html#score/320), [321](../reader.html#score/321), [322](../reader.html#score/322), [323](../reader.html#score/323), [324](../reader.html#score/324), [325](../reader.html#score/325) | $26$ | 6, 4, 4, 4, 2, 2, 2, 1, 1, 1 |
| [326](../reader.html#score/326), [327](../reader.html#score/327), [328](../reader.html#score/328), [329](../reader.html#score/329), [330](../reader.html#score/330) | $46/\sqrt{3}$ | 9, 6, 5, 3, 2 |
| [331](../reader.html#score/331) | $12\sqrt{5}$ | 1 |
| [332](../reader.html#score/332), [333](../reader.html#score/333), [334](../reader.html#score/334), [335](../reader.html#score/335), [336](../reader.html#score/336), [337](../reader.html#score/337), [338](../reader.html#score/338), [339](../reader.html#score/339), [340](../reader.html#score/340), [341](../reader.html#score/341), [342](../reader.html#score/342) | $19\sqrt{2}$ | 22, 11, 16, 7, 11, 4, 6, 2, 4, 1, 2 |
| [343](../reader.html#score/343), [344](../reader.html#score/344), [345](../reader.html#score/345), [346](../reader.html#score/346), [347](../reader.html#score/347), [348](../reader.html#score/348), [349](../reader.html#score/349), [350](../reader.html#score/350), [351](../reader.html#score/351) | $27$ | 4, 4, 4, 2, 2, 2, 1, 1, 1 |
| [352](../reader.html#score/352), [353](../reader.html#score/353), [354](../reader.html#score/354), [355](../reader.html#score/355), [356](../reader.html#score/356), [357](../reader.html#score/357), [358](../reader.html#score/358), [359](../reader.html#score/359), [360](../reader.html#score/360), [361](../reader.html#score/361) | $39/\sqrt{2}$ | 15, 11, 9, 8, 5, 5, 3, 2, 2, 1 |
| [362](../reader.html#score/362), [363](../reader.html#score/363), [364](../reader.html#score/364), [365](../reader.html#score/365), [366](../reader.html#score/366), [367](../reader.html#score/367), [368](../reader.html#score/368), [369](../reader.html#score/369), [370](../reader.html#score/370), [371](../reader.html#score/371), [372](../reader.html#score/372), [373](../reader.html#score/373), [374](../reader.html#score/374), [375](../reader.html#score/375), [376](../reader.html#score/376), [377](../reader.html#score/377), [378](../reader.html#score/378) | $28$ | 25, 20, 16, 11, 10, 7, 7, 6, 4, 4, 4, 2, 2, 2, 1, 1, 1 |
| [379](../reader.html#score/379), [380](../reader.html#score/380) | $20\sqrt{2}$ | 1, 2 |
| [381](../reader.html#score/381) | $15\sqrt2+17/\sqrt5$ | 1 |

## Exhaustive proof and verification

The [interval proof over the reals](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md) first excludes feasible vectors of smaller sum, then checks each integer demand table that could give equality. For vectors that remain feasible after merging coordinates, we must also reverse the merges since splitting can decrease $\Phi$. The 197 exact optimizers for the first 100 targets also agree entry by entry with the early records obtained by refining the lattice. This last comparison checks only consistency between the two results.

To reconstruct the rows from the current [minimum-sum formula](../lab/math_ai/theory/prices.py) and [counting recurrence](../lab/math_ai/theory/counts.py), run the following in the project root with Python 3.11 or later. Only the standard library is needed. The last line should be `91 1454`.

~~~python
import sys
sys.path.insert(0, "lab")
from math_ai.theory.prices import query, label
from math_ai.theory.counts import count

start, rows, total = 1, 0, 0
while start <= 381:
    info = query(start)
    lo, hi, cost, _ = info
    assert lo == start and hi <= 381
    values = [count(m, info) for m in range(lo, hi + 1)]
    assert min(values) >= 1
    print(lo, hi, label(cost), values)
    rows += 1
    total += sum(values)
    start = hi + 1
print(rows, total)
assert (rows, total) == (91, 1454)
~~~

To check the interval exclusions over real vectors and the reverse splits independently, use the [verification program](../lab/math_ai/theory/verify_unrestricted.py), which also requires PowerShell 7. Run `python -B -X utf8 lab/math_ai/theory/verify_unrestricted.py 17 31 381 --vectors` in the project root to check three plateaus. Remove the trailing targets and `--vectors` to check all 91. Neither approach reads the historical archive.

[Short proofs for the first 30 targets](../03-unrestricted-dimension/01-minimum-sum/targets-1-to-30.md) · [Hand calculations and a short program for 31 through 36](../03-unrestricted-dimension/01-minimum-sum/targets-31-to-36.md) · [Table and corrections through $10^{12}$](corrections-through-one-trillion.md) · [Computational resources](../lab/README.md)
