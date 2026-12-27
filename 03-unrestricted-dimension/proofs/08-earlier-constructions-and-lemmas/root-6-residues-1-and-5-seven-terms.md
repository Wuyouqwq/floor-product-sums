# Seven entries for residues 1 and 5 on the lattice with denominator √6

The [four-entry proof](../07-three-and-four-term-constructions/root-6-residues-1-and-5.md) now covers every nonnegative deficit in both columns, still with at most three distinct exceptional values. The seven-entry construction here shows how to combine records modulo 3 with those modulo 5 or modulo 7.

**Theorem.** For every integer $h\ge0$ and $j=1,5$ there are at most seven positive integer numerators $b_i$ taking at most three distinct values and satisfying
```math
W=\sum_i b_i\equiv j\pmod6,\qquad
H_6(W)-\sum_{i \lt l}\left\lfloor b_i b_l/6\right\rfloor=h,\qquad
H_6(6n+j)=6\binom n2+nj.
```

The proof of the seven-entry bound has two parts. For $h\equiv4\pmod8$ use Section 5 of [Positive numerator constructions on the lattice with denominator √6](root-6-positive-numerators.md). For $h\equiv6\pmod8$ use $a=0$ in Section 3 of that article. Both cases require at most five entries. Treat the remaining six classes by the table below. For denominator-3 reflections and primitivity see Sections 2 and 3 of the [proof for residues 2 and 4](root-6-residues-2-and-4-eight-terms.md). For the two-modulus sieve see Sections 2–4 of the [proof for residue 0 with denominator 5](root-5-residue-0-six-terms.md).

## 1. Assigning three-square starting points

Let $R=1$ correspond to $j=1$ and $R=-1$ to $j=5$. Use the table to choose the auxiliary prime $q$, sum of squares $N$, multiplicities $m$ and test. The three digits specify individual multiplicities, so $421$ means $(4,2,1)$. The last column gives admissible residues modulo 6 of the **absolute values** of the three offsets, shown only for $R=1$. For $R=-1$ negate every target residue. Positions of equal multiplicity are interchangeable.

| $q$ | $h\bmod q$ | $h\bmod8$ | $N$ | $m$ | $c$ | Test | Admissible residues |
|:---:|:---|:---|:---|:---:|---:|:---:|:---|
| 7 | 1, 2, 4 | 0, 2, 3, 5 | $12h+14$ | 111 | 14 | C1 | 055, 235 |
| 7 | 5, 6 | 0, 3, 5 | $3h+2$ | 111 | 8 | C2 | 022 |
| 7 | 3, 6 | 2, 3 | $3h+8$ | 221 | 32 | A1 | 350 |
| 7 | 0, 3 | 0 | $3h/2+5$ | 421 | 40 | A2 | 304 |
| 7 | 0, 5 | 2 | $3h/2-1$ | 421 | $-8$ | A3 | 100 |
| 7 | 0, 3 | 5 | $3h-4$ | 221 | $-16$ | A4 | 020 |
| 7 | 0 | 3 | $3h-4$ | 221 | $-16$ | D | 020, 154 |
| 5 | 0, 1 | 1, 7 | $12h+14$ | 111 | 14 | C1 | 055, 235 |
| 5 | 3, 4 | 1 | $3h+2$ | 111 | 8 | C2 | 022 |
| 5 | 2 | 7 | $3h+8$ | 221 | 32 | A1 | 350 |
| 5 | 2 | 1 | $(3h-23)/2$ | 421 | $-92$ | F | 144, 524 |
| 5 | 3 | 7 | $(3h-11)/2$ | 421 | $-44$ | E | 122, 400 |
| 5 | 4 | 7 | $6h-25$ | 421 | $-50$ | U | 414, 452 |

If two rows apply, use the higher one. In every row $N>0$, $N\bmod3=2$, $`N\bmod8\in\{1,2,3,5,6\}`$ and
```math
q=7\ \Longrightarrow\ N\bmod7\in\{3,5,6\},\qquad
q=5\ \Longrightarrow\ N\bmod5\in\{1,4\}.
```
The least $h$ for F, E and U are 17, 23 and 39, respectively. By Legendre's three-square theorem and the primitivity lemma cited above, take a primitive integral three-square representation of $N$. Take the absolute values of the roots. Write $x,y$ for the two roots that are units modulo 3 and $z$ for the remaining multiple of 3. Unless all roots are odd, mark the root whose parity differs from the other two. If all are odd, mark any root.

We construct offsets $v=(v_1,v_2,v_3)$ and take $m_i$ copies of each numerator $3+|v_i|$. List all numerators individually and write $r_i=b_i\bmod6$. Direct expansion shows that it suffices to verify
```math
\sum_i r_i\equiv j\pmod6,\qquad
\sum_i m_i v_i^2=12h+c,\qquad
c=9\sum_i m_i-j(6-j)-2\sum_{i \lt l}(r_i r_l\bmod6).
```
For the leftmost and rightmost relations simply substitute the last column. We now show that each test suffices. All congruences of roots refer to modulus 3. Write $L=\max(x,y)$. Of $x+y,|x-y|$ exactly one is divisible by 3 and the other is congruent to $-L$.

### Test C

C1 requires $x\equiv y\equiv-R$. Take $v=(x,y,z)$. Two odd roots and one even root give the two possibilities in the table. C2 requires $x\equiv y\equiv R$. Take $v=(2x,2y,2z)$.

### Test A

The marked root must be a unit modulo 3, with $L\equiv R$ in A1, A2 and A4, and $L\equiv-R$ in A3. In A1, A2 and A3 the roots $x,y$ have opposite parity. In A4 all three roots are odd.

- In A1 and A4 take $v=(x+y,|x-y|,2z)$, giving weighted sum of squares $4N$.
- In A2 and A3 denote $x+y,|x-y|$ by $a,b$ in the order for which $3\mid a$. Take $v=(a,2z,2b)$ in A2 and $v=(b,2z,2a)$ in A3. Both give weighted sum of squares $8N$.

### Test D

Here $N\bmod8=1,5$ and only one root is odd. Either condition below suffices.

1. If $z$ is marked and $L\equiv R$, use the formula for A4. The first two roots are even.
2. If the roots can be ordered with $x<z$, $y\equiv-R$ and $x,z$ of opposite parity, take $v=(x+z,z-x,2y)$. This gives 154 or its negative. The weighted sum of squares is again $4N$.

### Test F

Here $N\bmod4=2$. Order the two unit coordinates as $x,y$ so that $x,z$ have opposite parity and one of the following conditions holds. Order $x+z,|x-z|$ as $a,b$ and set $v=(a,2y,2b)$. The weighted sum of squares is $8N$.

1. If $y\equiv-R$ and $z>x$, the two numbers are opposite modulo 3. Choose $a\equiv R$ to obtain 144 or its negative.
2. If $y\equiv R$, $x\equiv-R$ and $x>z$, both numbers are congruent to $-R$. This gives 524 or its negative.

### Test E

Here $N\bmod4=1$. Either of the following conditions suffices and both give weighted sum of squares $8N$.

1. If $x\equiv y\equiv R$ and we can arrange $x>z$ with $x,z$ of opposite parity, take $v=(x+z,2y,2(x-z))$ to obtain 122 or its negative.
2. If $z$ is marked and $L\equiv-R$, order $x+y,|x-y|$ as $a,b$ with $3\mid b$. Both are even. Take $v=(a,2z,2b)$ to obtain 400 or its negative.

### Test U

Here $N\bmod8=1$. Require the marked odd root to be the unit coordinate $x$. The other two roots $y,z$ are even and congruent modulo 4. Thus both $y+z,|y-z|$ are divisible by 4. Order these two numbers as $a,b$ according to the rules below and take $v=(a/2,x,b)$, giving weighted sum of squares $2N$.

1. If $x\equiv R$ and $z>y$, the two numbers are opposite modulo 3. Choosing $a\equiv-R$ gives 414 or its negative.
2. If $x\equiv y\equiv-R$ and $y>z$, both are congruent to $-R$. Either order gives 452 or its negative.

## 2. A finite graph for candidate counterexamples

Suppose every primitive representation fails the selected test. We show that only two finite sets of moduli are needed regardless of the size of $h$. Set $\eta=-R$ in C1 and A3, and $\eta=R$ in the other rows. Type C uses no mark. In A4 when all three roots are odd, any mark will do since the construction after success uses only the fact that they are all odd.

### Signs

For a signed column vector $\xi$ of the three roots, take $-1,0,1$ as coordinate representatives of the label $r=\eta\xi\bmod3$. Multiply each root prime to 3 by its label entry and write the two products as $X,Y$. Write the remaining root as $Z$. Thus $x=|X|$, $y=|Y|$ and $z=|Z|$, with $X>0$ if and only if $x\equiv\eta$. Also $X+Y>0$ if and only if $L\equiv\eta$, since when the two absolute values agree, $X,Y$ have the same sign.

The table lists success regions to remove from the possible directions. If the marked root is prime to 3, place it in position $X$. The notation $\mathcal F(X,Y)$ means
```math
(Y<0,\ |Z|>|X|)\quad\text{or}\quad(Y>0,\ -X>|Z|).
```

| Test | $X$ marked | $Z$ marked |
|---|---|---|
| C | $X,Y>0$ | $X,Y>0$ |
| A | $X+Y>0$ | None |
| D | $Y<0,\ \lvert Z\rvert>\lvert X\rvert$ | $X+Y>0$ or $\lvert Z\rvert>\min(\lvert X\rvert,\lvert Y\rvert)$ |
| F | $\mathcal F(X,Y)$ | $\mathcal F(X,Y)$ or $\mathcal F(Y,X)$ |
| E | $Y>0,\ X>\lvert Z\rvert$ | $X+Y<0$ or $X,Y>0,\ \max(X,Y)>\lvert Z\rvert$ |
| U | $X>0,\ \lvert Z\rvert>\lvert Y\rvert$ or $X<0,\ -Y>\lvert Z\rvert$ | None |

In the right-hand cell for D, if $X+Y<0$ the larger unit coordinate is congruent to $-R$. Thus whenever $z$ exceeds the smaller unit coordinate we can apply the second condition in test D. All other cells follow directly from Section 1. Each cell is a finite union of open cones. No sign comparison can tie since $X,Y,X+Y$ and $X\pm Z,Y\pm Z$ are all nonzero modulo 3.

### Four moves for each representation

For denominator $l=3$ or $q$ use an integer matrix $B$ satisfying $B^{\mathsf T}B=l^2 I$. When $l\mid B\xi$, the vector $\xi'=B\xi/l$ is again a primitive integral representation. Since $l\nmid N$, the prime $l$ cannot be a common factor, and the transformation is invertible at all other primes. Every matrix reduces modulo 2 to a permutation matrix. Use this permutation to transfer the mark.

- For $l=3$ take $v=(1,\pm1,\pm1)^{\mathsf T}$ and $B=3I-2vv^{\mathsf T}$. Exactly two directions give $v\cdot r\equiv0\pmod3$.
- For $l=5$ cyclically order the coordinates as $(a,b,c)$ and take $B\xi=(4a+3sb,3a-4sb,5c)^{\mathsf T}$ with $s=\pm1$.
- For $l=7$ use the same four choices of $v$ as in the first case and take $s=\pm1$. Row $i$ is the transpose of $e_i+2v_i v+4s(v\times e_i)$, where $e_i$ is a standard basis vector.

Of the last two cases use only the one corresponding to $q$. The formulas show that every $B\bmod l$ has rank one. Exactly two transformations with denominator $q$ are available. The program also checks this on every initial projective vector. The actual representation and each representation obtained by a move must avoid the success regions in the table.

### Recording two projective residues simultaneously

For $m=3^\alpha,\ p=q^\beta$ record the projective residues $u,e$ of $\xi$, respectively. Here $m$ is a verification modulus, independent of the multiplicities in Section 1.

First apply a signed permutation to $\xi$ to obtain $r=(1,1,0)$. If a unit coordinate is marked, place it first. Scale $u$ to make its first coordinate 1 by dividing by $\xi_1\bmod m$. This normalizing factor is $\eta$ modulo 3, so $u\bmod3=r$. Normalize the first invertible coordinate of $e$ to 1. We may still negate the third coordinate and, if there is no mark or the third root is marked, interchange the first two roots. Choose the lexicographically least record among all admissible choices. Apply the normalizing signed permutation $G$ to the real vector as well. If several choices give the same record, any one suffices.

Start at $(\alpha,\beta)=(1,1)$. Initially $u=(1,1,0)$ and $e$ ranges over projective vectors whose sum of squares modulo $q$ meets the corresponding condition in Section 1. Increase one modulus by a single digit at a time. Its first invertible coordinate is already fixed at 1. Append a digit to each other coordinate and normalize again. Any genuine counterexample at a lower level has its higher-level record among these lifts.

**Generating neighboring states.** For denominator 3 the following formula exhausts the records for $B\xi/3$ at $m$.
```math
\frac{B(u+mw)}3=\frac{Bu}3+\frac m3 Bw .
```
Since $B\bmod3$ has rank one there are only three choices for the last term. For the other record take the projective class of $Be\bmod p$. With denominator $q$ we similarly get $q$ candidates at $p$ and use $qBu$ at $m$. Indeed $q\equiv q^{-1}\pmod3$, ensuring that $qBu\bmod3$ remains the actual label while higher digits need only the projective class. Renormalizing each candidate gives a neighboring state and the actual integer matrix $GB$. Delete any state for which a move has no surviving candidate and iterate to stability.

### Checking real directions

From each state first walk at most $\alpha-1$ steps in each denominator-3 direction. From every position visited, including the center, walk at most $\beta$ steps in each direction with denominator $q$. When continuing with the same denominator after a step with matrix $B$, choose the available matrix $B'$ satisfying $B'B\bmod l\ne0$. The available digits determine every required divisibility test. Each denominator-3 move costs one digit of $u$ while preserving the precision of $e$. Each denominator-$`q`$ move costs one digit of $e$ and changes the label directly to $qBr\bmod3$.

Remove the corresponding success region at every visited position. The program divides directions among eight octants and cuts each into polygons. Each vertex is stored as a ray with the inward normal of the preceding edge. A new ray at a cut is the cross product of the two normals. To remove an intersection of strict inequalities, keep the opposite side at each step in order and continue subdividing the remainder.

Starting at $\alpha=3$, apply the four moves to the surviving polygons too. Under each move a polygon must connect to a polygon of a neighboring state. Multiply the rays and normals of the first polygon by $GB$. If either polygon has an edge whose inward normal has nonpositive dot product with every vertex of the other, discard the connection. Each move needs at least one connection. Otherwise delete the polygon, iterating to stability before lifting to the next level. This necessary test may retain extra connections.

Even on octant boundaries no actual direction is lost by retaining only polygons with nonempty interior. For any finite number of deletion rounds, fix the finite trees of moves from the actual representation and all their labels. The comparisons deciding success in the table are strict, so we can perturb the initial direction slightly to avoid all cutting edges at every point simultaneously. Thus every genuine state has a polygon surviving those finite rounds.

## 3. Cycles and finite supplementary checks

The table gives the number of surviving states at each level with column headings $(\alpha,\beta)$. The final two columns give the count of distinct primitive axis norms and their maximum.

| Test | (1,1) | (2,1) | (2,2) | (3,2) | (4,2) | (4,3) | Count | Maximum |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A5 | 14 | 59 | 77 | 21 | 21 | 21 | 7 | 554 |
| C5 | 6 | 38 | 553 | 108 | 109 | 109 | 18 | 570251 |
| E5 | 14 | 98 | 1266 | 78 | 78 | 62 | 12 | 6221 |
| F5 | 15 | 103 | 924 | 54 | 54 | 54 | 10 | 6266 |
| U5 | 15 | 111 | 2469 | 8903 | 617 | 593 | 49 | 455621 |
| A7 | 26 | 98 | 824 | 115 | 94 | 94 | 17 | 38405 |
| C7 | 10 | 70 | 2860 | 522 | 418 | 394 | 40 | 39692726 |
| D7 | 26 | 116 | 442 | 58 | 58 | 58 | 12 | 3485 |

At the final level use only state connections. The program verifies individually that each of the four moves has a unique candidate. Now follow only denominator-3 moves. From each initial state begin with $v=(1,-1,1)^{\mathsf T}$. Thereafter choose the direction whose matrix times the previous one is nonzero modulo 3. This direction is unique. Indeed the preceding reflection direction, after the signed permutation, remains one of the two available directions. It is perpendicular to itself modulo 3 but not to the other direction. Thus the pair consisting of state and next direction must enter a cycle.

Let a cycle have length $d$ and let $F$ be the ordered product of all its integer matrices $GB$. The program verifies $\operatorname{tr}F\not\equiv0\pmod3$ for every cycle. Thus the orthogonal matrix $O=F/3^d$ has nonintegral rational trace and $O$ cannot have finite order, since its trace would then be a rational algebraic integer. Its eigenvalues are a real number $\pm1$ and two conjugate complex numbers that are not roots of unity. Repeating the cycle visits only finitely many integer points on the same sphere. Hence the vector entering the cycle must lie on the real eigenaxis. An axis direction is
```math
(F_{23}-F_{32},\ F_{31}-F_{13},\ F_{12}-F_{21}).
```
Divide out the common factor of the three coordinates to obtain the primitive axis vector. Since the actual representation stays primitive, $N$ must equal the squared norm of this vector.

Substitute the candidate norms from each row back into Section 1. Within each residue class of $h$ modulo 280 the selected row is fixed and $N$ is linear with known slope. Solving at most one linear equation for each candidate decides whether the class gives that norm. There are 49 values of $h$ to check separately, with maximum 46675. The program ends with 98 three-numerator witnesses checked individually against the original equation. These deficits therefore also have solutions, proving the theorem.

## 4. Integer reproduction

Run the following JavaScript directly with Node.js without third-party libraries. For each row it prints the state counts at the six levels and the candidate axis norms. The last line should read `OK 49 46675`. This checks only the six deficit classes treated here. Before the cycle computations all integers are exactly representable. Matrix rows have length at most $3^3\cdot7^3=9261$, cutting normals at most $K=9261\sqrt2$ and vertex rays at most $K^2$. Every dot product in the neighbor tests has absolute value at most $7K^3<2^{53}$, and encoded state indices are below $3\cdot81^2\cdot343^3$. Cycle matrices and axis norms use arbitrary-precision integers.

~~~javascript

const T=[[1,0,0],[0,1,0],[0,0,1]],signs=[1,-1];
const D=[[1,1,1],[1,1,-1],[1,-1,1],[1,-1,-1]];
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const cross=(a,b)=>[0,1,2].map(i=>a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]);
const add=(a,s,b,t)=>a.map((x,i)=>x*s+b[i]*t);
const neg=a=>a.map(x=>-x);
const mul=(a,s)=>a.map(x=>x*s);
const mat=(A,B)=>A.map(a=>[0,1,2].map(i=>a[0]*B[0][i]+a[1]*B[1][i]+a[2]*B[2][i]));
const act=(A,x)=>A.map(a=>dot(a,x));
const mod=(x,p)=>(x%p+p)%p;
const lift=x=>mod(x+1,3)-1;
const mir=D.map(v=>T.map((a,i)=>add(a,3,v,-2*v[i])));
const oct=[];
for(let v of D)for(let s of signs){
 let [x,y,z]=T.map((a,i)=>mul(a,s*v[i]));
 if(dot(cross(x,y),z)<0)[x,y]=[y,x];
 oct.push([[x,cross(z,x)],[y,cross(x,y)],[z,cross(y,z)]]);
}
function cut(P,f){
 let ds=P.map(([v])=>dot(v,f));
 if(!ds.some(x=>x>0))return null;
 if(!ds.some(x=>x<0))return P;
 let Q=[],s=ds.at(-1);
 P.forEach(([v,e],i)=>{
   let t=ds[i];
   if(t>0){
     if(s<0)Q.push([cross(f,e),f]);
     Q.push([v,e]);
   }else if(!t)Q.push([v,s<0?f:e]);
   else if(s>0)Q.push([cross(e,f),e]);
   s=t;
 });
 return Q;
}
function remove(Ps,F){
 let L=[];
 outer:for(let P of Ps){
   for(let f of F)if(!P.some(([v])=>dot(v,f)>0)){L.push(P);continue outer}
   for(let f of F){
     let q=cut(P,neg(f));
     if(q)L.push(q);
     P=cut(P,f);
     if(!P)break;
   }
 }
 return L;
}

const rs=[1,1,0],Z=[0,1,2];
function trial(type,q){
 let marked=type!=='C';
 let base=[];
 if(q===7)for(let h of signs)for(let v of D)
   base.push(T.map((a,i)=>add(add(a,1,v,2*v[i]),1,cross(v,a),4*h)));
 if(q===5)for(let i of Z)for(let s of signs){
   let x=T[i],y=T[(i+1)%3],z=T[(i+2)%3];
   base.push([add(x,4,y,3*s),add(x,3,y,-4*s),mul(z,5)]);
 }
 function test(P,A,r,k){
   let z=r.indexOf(0),I=Z.filter(i=>r[i]);
   if(k===I[1])I.reverse();
   let [x,y]=I.map(i=>mul(A[i],r[i])),w=A[z],m=k!==z;
   let lt=(a,b)=>[add(a,1,b,1),add(a,1,b,-1)];
   if(type==='A')return m?remove(P,[add(x,1,y,1)]):P;
   if(type==='C')return remove(P,[x,y]);
   if(type==='U'&&m){
     for(let t of signs)P=remove(P,[x,...lt(mul(w,t),y)]);
     P=remove(P,[neg(x),...lt(neg(y),w)]);
   }
   if(type==='D'){
     if(m){for(let t of signs)P=remove(P,[neg(y),...lt(mul(w,t),x)])}
     else{
       P=remove(P,[add(x,1,y,1)]);
       for(let t of signs)for(let a of [x,y])P=remove(P,lt(mul(w,t),a));
     }
   }

   if(type==='F'){
     const send=(x,y)=>{
       for(let t of signs)P=remove(P,[neg(y),...lt(mul(w,t),x)]);
       P=remove(P,[y,...lt(neg(x),w)]);
     };
     send(x,y);if(!m)send(y,x);
   }
   if(type==='E'){
     P=remove(P,[y,...lt(x,w)]);
     if(!m){
       P=remove(P,[x,...lt(y,w)]);
       P=remove(P,[add(x,-1,y,-1)]);
     }
   }
   return P;
 }
 let old=0;
 function level(m,p){
   let inv=Array(m+p+1),idv=Array(m+p+1);
   for(let i=1;i<m;i++)if(i%3)for(let j=1;j<m;j++)if(i*j%m===1)inv[i]=j;
   for(let i=1;i<p;i++)if(i%q)for(let j=1;j<p;j++)if(i*j%p===1)idv[i]=j;
   let norm=(e)=>{let l=idv[mod(e.find(a=>a%q),p)];return e.map(a=>mod(a*l,p))};
   let key=(u,e,k)=>((((k*m+u[1])*m+u[2])*p+e[0])*p+e[1])*p+e[2];
   function expand(k){
     let b=k%p;k=(k-b)/p;let a=k%p;k=(k-a)/p;let c=k%p;k=(k-c)/p;
     let z=k%m;k=(k-z)/m;let y=k%m;return [[1,y,z],[c,a,b],(k-y)/m];
   }
   function canon(u,e,k,res=false){
     let r=u.map(lift),z=r.indexOf(0),I=Z.filter(i=>r[i]);
     let H=Infinity,G;
     if(k===I[1])I.reverse();
     let kk=!marked||k===z?2:0;
     for(let t=0;t<(kk===2?2:1);t++){
       let [a,b]=I;
       let l=inv[mod(r[a]*u[a],m)];
       for(let s of signs){
         let v=[1,mod(r[b]*u[b]*l,m),mod(u[z]*s*l,m)],w=norm([r[a]*e[a],r[b]*e[b],s*e[z]]);
         let g=key(v,w,kk);
         if(g<H){H=g;if(res)G=[mul(T[a],r[a]),mul(T[b],r[b]),mul(T[z],s)]}
       }
       I.reverse();
     }
     return res?[H,G]:H;
   }
   function* initial(){
     if(!old){
       for(let k of marked?[0,2]:[2])for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++){
          let e=[a,b,c];if(e.find(v=>v)!==1||!(q===5?[1,4]:[3,5,6]).includes(dot(e,e)%q))continue;
          yield canon(rs,e,k);
       }
     }else for(let h of old.live){
       let [u,e,k]=old.expand(h);
       if(m!==old.m){
         for(let i=0;i<3;i++)for(let j=0;j<3;j++)yield canon(add(u,1,[0,i,j],old.m),e,k);
       }else{
         let [x,y]=Z.filter(a=>a!==e.findIndex(v=>v%q));
         for(let i=0;i<q;i++)for(let j=0;j<q;j++)
            yield canon(u,add(add(e,1,T[x],i*old.p),1,T[y],j*old.p),k);
       }
     }
   }
   function moves(h,res=false){
     let [u,e,k]=expand(h),out=[];
     for(let B of [mir[2],mir[3],...base]){
       let a=B===mir[2]||B===mir[3],l=a?3:q;
       let U=act(B,u),E=act(B,e);
       if(!a&&E.some(v=>v%q))continue;
       let f=T.map(t=>act(B,t)).find(v=>v.some(x=>x%l));
       let K=B.findIndex(b=>b[k]%2);
       if(a)U=U.map(v=>v/3);
       else{E=E.map(v=>v/q);U=U.map(v=>v*q)}
       let branch=[];
       for(let t=0;t<l;t++){
         let x=canon(a?add(U,1,f,t*m/3):U,a?E:add(E,1,f,t*p/q),K,res);
         if(res){let [g,G]=x;branch.push([g,mat(G,B)])}
         else branch.push(x);
       }
       out.push(branch);
     }
     if(out.length!==4)throw Error('bad move count');
     return out;
   }

   function geom(h){
     let [u,e,k]=expand(h),P=oct;
     function check(A,t,w,K){
       let r=t.map(lift);
       P=test(P,A,r,K);
       if(!P.length)return;
       let starts=base.filter(B=>B.every(v=>dot(v,w)%q===0));
       for(let first of starts){
         let prev=0,F=A,g=w,s=r,i=K;
         for(let j=p;j>1&&P.length;j/=q){
           let B=prev?base.find(M=>M.every(v=>dot(v,g)%q===0)&&
                    mat(M,prev).some(a=>a.some(b=>b%q))):first;
           if(!B)throw Error('missing direction');
           s=act(B,s).map(a=>lift(a*q));
           F=mat(B,F);i=B.findIndex(a=>a[i]%2);
           P=test(P,F,s,i);g=act(B,g).map(a=>a/q);prev=B;
         }
       }
     }
     check(T,u,e,k);
     for(let B of [2,3]){
       let F=T,t=u,g=e,i=B;
       for(let x=m;x>3&&P.length;x/=3){
         F=mat(mir[i],F);t=act(mir[i],t).map(a=>a/3);
         g=act(mir[i],g).map(a=>mod(a,p));check(F,t,g,k);
         i=D.findIndex((v,j)=>j!==i&&dot(t,v)%3===0);
       }
     }
     return P;
   }

   function prune(nodes,relations){
     const n=nodes.length;
     let incoming=Array.from({length:n},()=>[]),degree=new Uint32Array(4*n);
     for(let i=0;i<n;i++)relations(nodes[i],(j,t)=>{
       degree[4*i+j]++;incoming[t].push(4*i+j);
     });
     let deleted=new Uint8Array(n),stack=[];
     for(let j=0;j<4*n;j++)if(!degree[j])stack.push(j>>2);
     while(stack.length){
       let i=stack.pop();
       if(deleted[i])continue;
       deleted[i]=1;
       for(let j of incoming[i])if(--degree[j]===0)stack.push(j>>2);
     }
     return nodes.filter((_,i)=>!deleted[i]);
   }
   let all=[...new Set(initial())],id=new Map(all.map((h,i)=>[h,i]));
   let kept=prune(all,(h,put)=>moves(h).forEach((L,j)=>{
     for(let g of L)if(id.has(g))put(j,id.get(g));
   }));
   const cells=[],ranges=new Map();
   for(let h of kept){
     let first=cells.length;
     for(let P of geom(h))cells.push([h,P]);
     if(first<cells.length)ranges.set(h,[first,cells.length]);
   }
   function allowed(P,Q){
     for(let [,e]of P)if(!Q.some(([v])=>dot(e,v)>0))return false;
     return true;
   }
   let cached=new Map();
   function edges([h,P],put){
     if(!cached.has(h))cached.set(h,moves(h,true));
     cached.get(h).forEach((L,j)=>{
       for(let [g,B]of L)if(ranges.has(g)){
         let [a,b]=ranges.get(g),U=P.map(([v,e])=>[act(B,v),act(B,e)]);
         for(let i=a;i<b;i++){
           let Q=cells[i][1];
           if(allowed(U,Q)&&allowed(Q,U))put(j,i);
         }
       }
     });
   }
   let live=m<27?new Set(ranges.keys()):new Set(prune(cells,edges).map(t=>t[0]));
   sizes.push(live.size);
   return {live,m,p,expand,moves};
 }
 let sizes=[];
 for(let [a,b]of [[1,1],[2,1],[2,2],[3,2],[4,2],[4,3]])old=level(3**a,q**b);
 if(!old.live.size)throw Error('empty graph');
 for(let h of old.live)for(let L of old.moves(h))
   if(L.filter(t=>old.live.has(t)).length!==1)throw Error('fork');

 let seen=new Set(),norms=new Set();
 for(let h of old.live){
   let g=h,i=0,path=[],ids=new Map();
   while(!seen.has(g*2+i)){
     seen.add(g*2+i);ids.set(g*2+i,path.length);
     let opts=old.moves(g,true)[i].filter(([x])=>old.live.has(x));
     if(opts.length!==1)throw Error('fork');
     let [v,B]=opts[0];path.push(B);g=v;
     i=mat(mir[2],B).some(a=>a.some(x=>x%3))?0:1;
   }
   if(!ids.has(g*2+i))continue;
   let F=T.map(a=>a.map(BigInt));
   for(let B of path.slice(ids.get(g*2+i)))F=mat(B.map(a=>a.map(BigInt)),F);
   if((F[0][0]+F[1][1]+F[2][2])%3n===0n)throw Error("trace");
   let [a,b,c]=F,x=[b[2]-c[1],c[0]-a[2],a[1]-b[0]],gcd=(i,j)=>j?gcd(j,i%j):i,f=x.reduce(gcd);
   norms.add(String(dot(x,x)/(f*f)));
 }
 let v=[...norms].map(Number).sort((a,b)=>a-b);
 if(!v.every(Number.isSafeInteger))throw Error('norm');
 console.log(type+q,sizes.join(),v.join());
 return v;
}

function rule(h){
 let m=h%8,b=h%5,a=h%7;
 if(m===4||m===6)return;
 if(m===1||m===7){
   if(b<2)return ['C5',12*h+14];
   if(m===1)return b===2?['F5',(3*h-23)/2]:['C5',3*h+2];
   return b===2?['A5',3*h+8]:b===3?['E5',(3*h-11)/2]:['U5',6*h-25];
 }
 if([1,2,4].includes(a))return ['C7',12*h+14];
 if([5,6].includes(a)&&m!==2)return ['C7',3*h+2];
 if(m===0)return ['A7',3*h/2+5];
 if(m===5)return ['A7',3*h-4];
 if(m===2&&[0,5].includes(a))return ['A7',3*h/2-1];
 if(m===3&&a===0)return ['D7',3*h-4];
 return ['A7',3*h+8];
}
let axes={},need=new Set();
for(let q of [5,7])for(let t of (q===5?'ACEFU':'ACD'))axes[t+q]=trial(t,q);
for(let h=0;h<280;h++){
 let r=rule(h);if(!r)continue;
 let [k,n]=r,q=Number(k[1]),step=rule(h+280)[1]-n;
 if(n<=0||n%3!==2||![1,2,3,5,6].includes(n%8)||
    !(q===7?[3,5,6]:[1,4]).includes(n%q))throw Error('input');
 for(let N of axes[k])if(N>=n&&(N-n)%step===0)need.add(h+280*((N-n)/step));
}
const witnesses=[
[0,[1,2,4],[1,1,3]],
[1,[1,1,5],[1,3,7]],
[3,[1,3,9],[1,1,9]],
[7,[1,7,11],[3,8,12]],
[9,[1,5,13],[2,10,11]],
[10,[1,4,14],[1,2,14]],
[13,[2,8,15],[1,7,15]],
[17,[1,1,17],[1,5,17]],
[23,[2,3,20],[2,8,19]],
[24,[1,4,20],[1,2,20]],
[26,[2,2,21],[1,8,20]],
[27,[1,3,21],[1,1,21]],
[33,[2,6,23],[1,15,19]],
[39,[1,15,21],[1,11,23]],
[40,[1,14,22],[1,3,25]],
[42,[1,12,24],[2,8,25]],
[59,[3,4,30],[2,3,30]],
[64,[4,20,25],[1,10,30]],
[79,[2,16,31],[3,4,34]],
[80,[1,2,34],[1,6,34]],
[82,[1,8,34],[4,9,34]],
[83,[3,13,33],[1,13,33]],
[103,[2,18,35],[2,7,38]],
[115,[2,7,40],[1,25,33]],
[125,[3,4,42],[2,3,42]],
[149,[2,27,38],[3,20,42]],
[160,[3,21,43],[1,12,46]],
[181,[3,16,48],[1,27,43]],
[193,[1,17,49],[1,7,51]],
[237,[3,15,55],[1,15,55]],
[248,[1,16,56],[1,34,48]],
[263,[1,7,59],[2,27,54]],
[279,[2,18,59],[3,14,60]],
[303,[1,9,63],[3,28,58]],
[307,[3,21,61],[1,21,61]],
[309,[2,14,63],[3,4,64]],
[472,[1,28,74],[1,10,78]],
[505,[2,15,80],[2,20,79]],
[600,[1,15,87],[1,51,73]],
[779,[3,36,94],[3,56,84]],
[1120,[3,33,115],[1,18,118]],
[1755,[1,21,147],[1,33,145]],
[1839,[1,105,111],[3,50,144]],
[2267,[1,67,155],[1,107,131]],
[3120,[1,27,195],[2,17,196]],
[3883,[3,141,169],[1,141,169]],
[12082,[1,184,338],[1,118,366]],
[40392,[1,478,512],[1,44,698]],
[46675,[3,354,664],[1,453,601]]
];
if(need.size!==49)throw Error('count');
for(let [h,x,y]of witnesses){
 if(!need.delete(h))throw Error('extra witness');
 for(let [j,[a,b,c]]of [[1,x],[5,y]]){
   let n=(a+b+c-j)/6;
   if(![a,b,c].every(t=>Number.isInteger(t)&&t>0)||!Number.isInteger(n)||
     3*n*(n-1)+n*j-Math.floor(a*b/6)-Math.floor(a*c/6)-Math.floor(b*c/6)!==h)
       throw Error('witness '+h);
 }
}
if(need.size)throw Error('missing witness');
console.log('OK',witnesses.length,Math.max(...witnesses.map(t=>t[0])));
~~~
