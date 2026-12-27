# Six entries and primitivity for residues 0 and 3 on the lattice with denominator √6

The [four-entry proof](../07-three-and-four-term-constructions/root-6-residues-0-and-3.md) has reduced the six-entry bound for these two columns to four. The primitivity lemma cited there appears under “Primitivity” in Section 3 below. For sufficient conditions for three entries see the [congruence criteria for residues 0 and 3](../07-three-and-four-term-constructions/root-6-three-term-congruences.md).

**Theorem.** For every integer $h\ge0$ and $j=0,3$ there exist at most six positive integer numerators taking at most three distinct values and satisfying
```math
W=\sum_i b_i\equiv j\pmod6,\qquad H_6(W)-\sum_{i \lt l}\lfloor b_ib_l/6\rfloor=h,\qquad H_6(6n+j)=6\binom n2+nj.
```
We select rows independently for both columns, including the case $h\equiv1\pmod3$, without invoking the [earlier constructions on the lattice with denominator √6](root-6-positive-numerators.md). The cycle check uses the same principle as the [proof for residues 2 and 4](root-6-residues-2-and-4-eight-terms.md).

## 1. Construction tables

Choose a positive integer $N$ from the tables and seek a three-square representation. Every row has $N\equiv2\pmod3$ and $N\bmod8$ among $1,2,3,5,6$. Legendre's three-square theorem guarantees a representation. Take absolute values of the roots. Write $x,y$ for the two roots prime to 3 and $z$ for the other. Below “congruent” and “incongruent” compare only the residues of the nonnegative integers $x,y$ modulo 3. Unless all three roots are odd, exactly one differs in parity from the other two. Call it the marked root. If all are odd, mark any one.

Choose three offsets $v_i$ and take $m_i$ copies of each numerator $3+|v_i|$. Three digits specify the multiplicities $m$, so 411 denotes $(4,1,1)$. If $r_i$ denotes the residue modulo 6 of each numerator, the original conditions are equivalent to
```math
\sum r_i\equiv j\pmod6,\qquad \sum_i m_i v_i^2=12h+c,\qquad
c=9\sum_i m_i-j(6-j)-2\sum_{i \lt l}(r_i r_l\bmod6).
```
The last column gives $|v_i|\bmod6$, allowing interchange of entries with equal multiplicity. Direct substitution verifies $j,c$. Passing the corresponding test in each row suffices for the construction.

### $j=0$

| $h\bmod5$ | Extra condition | $N$ | $m$ | $c$ | Test | Admissible residues |
|:---:|:---:|:---|:---:|---:|:---:|:---|
| 1, 2 | Any | $12h+17$ | 111 | 17 | A | 012, 045, 234 |
| 3, 4 | Odd | $12h+23$ | 111 | 23 | A | 135 |
| 0 | Odd | $6h-1$ | 222 | $-2$ | A | 012, 045 |
| 0 | Even | $6h+14$ | 222 | 28 | A | 123, 345 |
| 3 | Even | $12h-10$ | 411 | $-10$ | B | 135, 513 |
| 4 | Even | $12h+26$ | 411 | 26 | B | 213, 435 |

- A requires incongruent $x,y$ and a marked root prime to 3. Take $v=(x,y,z)$ directly. The third row marks the odd root, so $z$ is even. The fourth marks the even root, so $z$ is odd.
- B requires congruent $x,y$ and a marked root prime to 3. There are two odd roots and one even root. Let $x$ be the even root and take $v=(x/2,y,z)$. In the fifth row $N\equiv6\pmod8$, so $x/2$ is odd. In the sixth $N\equiv2\pmod8$, so $x/2$ is even. Modulo 3 we have $x/2\equiv-x$.

### $j=3$

The first four rows cover all cases except $h\bmod5=2$ with $`h\bmod4\in\{1,2\}`$. Apply the last four rows only to the remaining parameters.

| $h\bmod5$ | Extra condition | $N$ | $m$ | $c$ | Test | Admissible residues |
|:---:|:---|:---|:---:|---:|:---:|:---|
| 0, 1 | Any | $12h+14$ | 111 | 14 | A | 015, 123, 345 |
| 3, 4 | $h$ even | $12h-7$ | 411 | $-7$ | C | 201, 234, 405, 423 |
| 3, 4 | $h$ odd | $12h-7$ | 411 | $-7$ | D | 201, 234, 405, 423 |
| 2 | $h\bmod4=0,3$ | $3h-7$ | 221 | $-28$ | E | 112, 554 |
| 2 | $h\bmod7=1,2,4$ | $12h+14$ | 111 | 14 | F | 015, 123, 345 |
| 2 | $h\bmod7=0,6$ | $3h-1$ | 111 | $-4$ | F | 024 |
| 2 | $h\bmod7=3,5$, $h$ odd | $12h-19$ | 411 | $-19$ | G | 012, 045, 105, 123, 501, 534 |
| 2 | $h\bmod7=3,5$, $h$ even | $12h-19$ | 411 | $-19$ | H | 012, 045, 105, 123, 501, 534 |

- A is unchanged. F requires only that $x,y$ be incongruent. Take $v=(x,y,z)$ for $c=14$ and $v=(2x,2y,2z)$ for $c=-4$.
- C and D require congruent $x,y$ with at least one of these two roots divisible by 4. Call that root $x$ and take $v=(x/2,y,z)$. There is one odd root and two even ones, so $y,z$ have opposite parity.
- E requires congruent $x,y$ that can be ordered so that $x>z$ and $y$ is unmarked. Then $x,z$ have opposite parity. Take $v=(x+z,x-z,2y)$. The first two entries are odd and congruent to $x$ modulo 3, and $2(x+z)^2+2(x-z)^2+(2y)^2=4N$.
- G and H accept two cases. For incongruent $x,y$ with $4\mid z$ take $v=(z/2,x,y)$, giving 012 or 045. For congruent $x,y$ with one of the two roots satisfying $x\equiv2\pmod4$ take $v=(x/2,y,z)$, giving the other four patterns. In both cases the last two roots have opposite parity.

## 2. Tracking signs and parity with two moduli

Suppose the required row fails for every integral representation. Write $u$ for the signed triple and use $-1,0,1$ as coordinate representatives of the label $r\equiv u\bmod3$. Multiply the two roots prime to 3 by the corresponding label entries to obtain $X,Y$ and write $Z$ for the remaining root. Congruence means that $X,Y$ have the same sign, and incongruence that they have opposite signs. For E we may write $x>z$ as $|X|>|Z|$. Each success condition is therefore a finite union of systems of strict linear inequalities. Under the assumption of failure all corresponding open regions must be excluded.

Use the base $q$ and its power $p$ from the table below. By the construction tables we have $`N\bmod5\in\{1,4\}`$ for $q=5$ and $`N\bmod7\in\{3,5,6\}`$ for $q=7$. Scale $u\bmod p$ to make the first invertible coordinate 1 and call the result $e$. Multiplication by the square of a unit preserves both sets of conditions modulo $q$.

| Test | $q$ | $p$ | Steps $d$ per side | Steps $s$ per graph edge | Segment counts by mark | Final edges |
|:---:|---:|---:|---:|---:|:---|---:|
| A | 5 | 25 | 4 | 1 | 53, 80 | 144 |
| B | 5 | 25 | 4 | 1 | 55, 148 | 408 |
| C | 5 | 25 | 4 | 2 | 12 | 96 |
| D | 5 | 125 | 3 | 2 | 65, 59, 97 | 404 |
| E | 5 | 125 | 4 | 1 | 977, 864 | 1584 |
| F | 7 | 49 | 10 | 1 | 600 | 1320 |
| G | 7 | 49 | 3 | 2 | 4, 0 | 16 |
| H | 7 | 49 | 3 | 2 | 27, 113, 0 | 276 |

**Transformations with denominator $p$.** Take the matrices $B$ listed in the program, satisfying $B^{\mathsf T}B=p^2 I$. When $Be\equiv0\pmod p$, the vector $Bu/p$ is again an integral representation with label $pBr\bmod3$. The program composes several simple matrices scaling the norm by $q^2$, allowing row permutations and sign changes. The listed matrices suffice. Each $B$ reduces modulo 2 to a permutation matrix. Every row of an orthogonal matrix modulo 2 has an odd number of ones, and an all-ones row could not be orthogonal to the others. Transfer the mark by that permutation. For every admissible $B$ the new representation must also fail the test.

**Reflections with denominator 3.** Choose $`v\in\{1,-1\}^3`$ with first coordinate 1 satisfying $v\cdot r\equiv0\pmod3$. There are exactly two choices. Put
```math
M_v=3I-2vv^{\mathsf T},\qquad u'=M_vu/3,\quad e'\sim M_v e\pmod p,\quad r'\equiv r+\lambda v\pmod3 .
```
Here $\sim$ denotes equality up to a unit multiple and $\lambda$ belongs to $-1,0,1$. The program tries all three values. The vector $u'$ is integral with the same length and each coordinate retains its parity. The reflection is its own inverse. Walking outward in both directions, always choosing a direction different from the preceding one, gives a doubly infinite sequence.

**Records modulo 4.** For C, D, G and H the norm $N$ is odd, with one odd root and two even roots. Since $v\cdot u$ is odd, every denominator-3 reflection swaps the residues 0 and 2 modulo 4 of both even roots. Thus the original record returns every two steps.

- For C and G, $N\bmod8=1$ and the even roots agree modulo 4. Choose a center where both are divisible by 4. For C the denominator is 25 and $B$ reduces modulo 4 to a signed permutation matrix. Hence at even steps whenever $X,Y$ have the same sign, one of the even roots is a usable unit modulo 3. The program imposes no condition on odd steps for C.
- For D and H, $N\bmod8=5$ and one even root is 0 modulo 4 while the other is 2. Record the two central positions in that order. The matrices for D are again signed permutations modulo 4, so the position divisible by 4 alternates according to step parity.
- For G and H the matrices $B$ require an actual computation modulo 4. Assign the two even roots as above and provisionally give the odd root residue 1. In any even entry of $Bu$ the coefficient of the original odd root is even, so changing its residue from 1 to 3 has no effect. Also $49\equiv1\pmod4$, so the residues 0 and 2 computed by the program are exact.

**Segments and directed graph.** Sign changes and permutations put the central label in the form $(1,1,0)$. The program uses this normalization and the symmetry between the first two coordinates. A, B and E record one marked position. C and F require no mark. G records the unordered positions of the two even roots. D and H record them in order. Walk $d$ steps on each side, checking the constraints at every point. The program records surviving central values of $e$ and the $2d$ directions read from left to right.

Also allow segment reversal and every signed permutation moving marks to fixed positions. Still normalize the first coordinate of each direction to 1. Fix a single mark in the third position and two marks in the first two positions. Since reflections are self-inverse we can work backward from the center to find the projective vector $g$ at the start of the segment. Represent each segment by an edge
```math
(g,v_1,\ldots,v_{2d-s})\longrightarrow
(g',v_{s+1},\ldots,v_{2d}),\qquad
g'\sim M_{v_s}\cdots M_{v_1}g\pmod p.
```
Moving the center $s$ steps at a time in a fixed coordinate system leaves the marked positions unchanged. This explains the two-step shifts when records modulo 4 are involved. Each actual doubly infinite sequence gives a doubly infinite path in the graph. Repeated deletion of edges whose initial vertex has no incoming edge or whose terminal vertex has no outgoing edge preserves every actual path. The program below verifies that each final vertex has exactly one incoming and one outgoing edge. Thus the actual reflection directions are periodic.

## 3. Cycles allow only finitely many primitive norms

Let the directions of a cycle be $v_1,\ldots,v_L$ and put $F=M_{v_L}\cdots M_{v_1}$. Consecutive directions differ even across the end of the cycle, so their dot products are $\pm1$. Hence
```math
\operatorname{tr} F\equiv(v_1\cdot v_2)\cdots(v_L\cdot v_1)\ne0\pmod3.
```
The orthogonal matrix $O=F/3^L$ has nonintegral rational trace and therefore infinite order. Otherwise its trace would be a sum of roots of unity and hence a rational algebraic integer. Thus $O$ has a real eigenvalue $(-1)^L$ and its other two eigenvalues are not roots of unity. Iterating the cycle produces only finitely many integer vectors of the same norm, so the starting vector must lie on the line $\ker(F-(-3)^L I)$.

**Primitivity.** The lemma needed here states that if $N$ is a sum of three squares with $4\nmid N$ and $3\nmid N$, we can choose roots with greatest common divisor 1. Section 3 of the [proof for residues 2 and 4](root-6-residues-2-and-4-eight-terms.md) gives the full lattice proof, even allowing $3\mid N$. Every $N$ chosen in Section 1 satisfies $4\nmid N$ and $N\equiv2\pmod3$, so only common prime factors $q\ge5$ need to be removed.

We must also check that following the cycle preserves primitivity. Each reflection and its inverse have only denominator 3, so no other prime can become a new common factor. Nor can 3 divide all three roots since $3\nmid N$. Thus on reaching the starting point of the cycle selected by the program, $N$ must equal the squared norm of a primitive integer vector on the line.

The table lists all primitive axis norms found by the program.

| Test | Candidate values of $N$ |
|:---:|:---|
| A | 11, 26, 29, 59 |
| B | 14, 29, 41, 86, 281, 554 |
| C | 14, 41 |
| D | 14, 29, 41, 389, 1061, 2189 |
| E | 11, 14, 131, 449, 2651, 6761, 28694 |
| F | 5, 17, 38, 59, 125, 227, 353, 542, 11387 |
| G | 5, 17 |
| H | 5, 17, 110, 185 |

Substitute into the conditions and formulas of Section 1. The remaining deficits can all be realized directly with three numerators. The following numbers are actual numerators, obtained by adding 3 to the offsets.

| $j$ | $h$ | Numerators |
|---:|---:|:---|
| 0 | 1 | $(1,3,8)$ |
| 0 | 3 | $(3,5,10)$ |
| 0 | 5 | $(3,3,12)$ |
| 0 | 8 | $(1,4,13)$ |
| 0 | 44 | $(2,2,26)$ |
| 3 | 1 | $(1,1,7)$ |
| 3 | 2 | $(2,4,9)$ |
| 3 | 3 | $(2,3,10)$ |
| 3 | 4 | $(1,5,9)$ |
| 3 | 7 | $(2,7,12)$ |
| 3 | 33 | $(5,5,23)$ |
| 3 | 42 | $(7,7,25)$ |
| 3 | 89 | $(1,9,35)$ |
| 3 | 152 | $(8,10,45)$ |
| 3 | 183 | $(3,4,50)$ |
| 3 | 9567 | $(8,26,341)$ |

This proves both columns.

## 4. Integer verification program

Run the following JavaScript directly with Node.js. No third-party library is required. Each octant is cut into a triangle of directions. Vertices are integer rays, each stored together with the inward normal of the preceding edge. For intersection with a linear half-plane, take the cross product of the two normals to obtain the intersection point. Express each excluded open region as an intersection of strict inequalities and clip by negating them in turn. The quantities $X,Y$ involved are nonzero and neither $|X|,|Y|$ can equal $|Z|$. Thus each actual direction passing the tests has an open neighborhood also passing them. Even octant boundaries cause no feasible direction to be lost.

Clipping and full-cycle matrix products use arbitrary-precision integers. The earlier short matrix products use ordinary numbers, with absolute bound $2\cdot125\cdot3^{10}$ within the exact integer range. Finally the code checks the 16 separately listed three-numerator solutions in the original equation. Since every row has $N\ge3h-19$ and all primitive axis norms are below 30000, checking $h$ up to 30000 suffices for back-substitution. Coordinate numbering starts at 0 in the program. The final output should be `checked 16`, accounting for the 5 triples for residue 0 and the 11 for residue 3 in the table.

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
const norm3=v=>v[0]<0?neg(v):v;
const mir=D.map(v=>T.map((a,i)=>add(a,3,v,-2*v[i])));
const oct=[];
for(let v of D)for(let s of signs){
 let [x,y,z]=T.map((a,i)=>mul(a,s*v[i]).map(BigInt));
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

function matrices(p,q){
 let R=[T.map(a=>mul(a,q))];
 if(q===5){
   for(let i=0;i<3;i++)for(let s of signs){
     let x=T[i],y=T[(i+1)%3],z=T[(i+2)%3];
     R.push([add(x,4,y,3*s),add(x,3,y,-4*s),mul(z,5)]);
   }
 }else{
   for(let B of [[[2,-6,-3],[3,-2,6],[6,3,-2]],[[2,-3,-6],[3,6,-2],[6,-2,3]]])
   for(let s of signs)for(let t of signs)R.push(B.map(([x,y,z])=>[x,s*y,t*z]));
 }
 let S=[T];
 for(let t=p;t>1;t/=q){
   let U=new Map();
   for(let A of S)for(let B of R){
     let M=mat(B,A).map(a=>a.find(x=>x)<0?neg(a):a).sort();
     U.set(M.join(),M);
   }
   S=[...U.values()];
 }
 return S;
}
function solve(caseId,p,d){
 let q=p===49?7:5;
 let step='CDGH'.includes(caseId)?2:1;
 let pts=[],index=new Map(),inv=[],R=matrices(p,q);
 for(let x=1;x<p;x++)for(let y=1;y<p;y++)if(x*y%p===1)inv[x]=y;
 for(let a=0;a<p;a++)if(a===1||a%q===0)
 for(let b=0;b<p;b++)for(let c=0;c<p;c++){
   let e=[a,b,c];
   if(e.find(x=>x%q)!==1||!(q===5?[1,4]:[3,5,6]).includes(dot(e,e)%q))continue;
   index.set(e.join(),pts.length);
   pts.push(e);
 }
 function id(e){
   let t=inv[mod(e.find(x=>x%q),p)];
   let i=index.get(e.map(x=>mod(x*t,p)).join());
   if(i===undefined)throw Error('projective point');
   return i;
 }
 const modes=pts.map(e=>R.filter(M=>M.every(a=>dot(a,e)%p===0)));
 const next=pts.map(e=>mir.map(M=>id(act(M,e))));
 function test(P,r,e,A,idx,odd){
   for(let B of modes[e]){
     let s=act(B,r).map(t=>lift(t*p));
     let z=s.indexOf(0),I=[0,1,2].filter(t=>s[t]);
     let [x,y]=I.map(t=>mul(B[t],s[t])),w=B[z];
     let L=[];
     if(caseId==='G'||caseId==='H'){
       let a=[1,1,1];
       a[idx[0]]=odd?2:0;
       a[idx[1]]=caseId==='G'?a[idx[0]]:2-a[idx[0]];
       let h=act(B,a).map(t=>mod(t,4));
       if(h[z]===0)L.push([x,neg(y)],[neg(x),y]);
       if(I.some(k=>h[k]===2))L.push([x,y],[neg(x),neg(y)]);
     }else if(caseId==='F'){
       L.push([x,neg(y)],[neg(x),y]);
     }else if(caseId==='C'){
       if(!odd)L.push([x,y],[neg(x),neg(y)]);
     }else{
       let mark=idx[caseId==='D'&&odd?1:0];
       let i=B.findIndex(a=>a[mark]%2);
       if(caseId==='E'){
         for(let t of signs){
           if(i!==I[0])L.push([mul(x,t),add(y,t,w,1),add(y,t,w,-1)]);
           if(i!==I[1])L.push([mul(y,t),add(x,t,w,1),add(x,t,w,-1)]);
         }
       }else if(i!==z){
         if(caseId==='A')L.push([x,neg(y)],[neg(x),y]);
         else L.push([x,y],[neg(x),neg(y)]);
       }
     }
     for(let F of L){
       P=remove(P,mat(F,A).map(a=>a.map(BigInt)));
       if(!P.length)return [];
     }
   }
   return P;
 }
 function walk(P,r,e,A,idx,i,H,cb){
   let F=mat(mir[i],A),g=next[e][i],K=H.concat(i);
   for(let t of [0,1,-1]){
     let s=add(r,1,D[i],t).map(lift);
     let Q=test(P,s,g,F,idx,K.length%2);
     if(!Q.length)continue;
     if(K.length===d){cb(Q,K);continue}
     let j=D.findIndex((v,l)=>l!==i&&dot(s,v)%3===0);
     walk(Q,s,g,F,idx,j,K,cb);
   }
 }

 let V=new Map();
 let masks=caseId==='C'||caseId==='F'?[[]]:
            caseId==='G'?[[0,1],[0,2]]:
            step===2?[[0,1],[0,2],[2,0]]:[[0],[2]];
 for(let idx of masks){
   let S=new Map(),r=[1,1,0];
   for(let e=0;e<pts.length;e++){
     let P=test(oct,r,e,T,idx,0);
     if(!P.length)continue;
     walk(P,r,e,T,idx,2,[],(Q,H)=>walk(Q,r,e,T,idx,3,[],(U,K)=>{
       let a=[e,...K.slice().reverse(),...H];
       S.set(a.join(),a);
     }));
   }
   console.log(caseId,idx,S.size);
   let I=[[0,1,2],[1,0,2],[0,2,1],[2,0,1],[1,2,0],[2,1,0]];
   if(idx.length===1)I=I.filter(v=>v[2]===idx[0]);
   if(idx.length===2)I=I.filter(v=>caseId==='G'?!idx.includes(v[2]):
                                 v[0]===idx[0]&&v[1]===idx[1]);
   for(let [e,...H] of S.values())for(let W of [H,H.slice().reverse()]){
     let g=e;
     for(let m=d-1;m>=0;m--)g=next[g][W[m]];
     for(let [a,b,c] of I)for(let s of signs)for(let t of signs){
       let f=x=>[x[a],s*x[b],t*x[c]];
       let y=id(f(pts[g]));
       let J=W.map(q=>norm3(f(D[q]))).map(v=>2*Number(v[1]<0)+Number(v[2]<0));
       let yy=J.slice(0,step).reduce((g,i)=>next[g][i],y);
       let u=[y,...J.slice(0,-step)].join(),v=[yy,...J.slice(step)].join();
       V.set([y,...J].join(),[u,v]);
     }
   }
 }
 let E=[...V.values()];
 for(;;){
   let X=new Set(E.map(t=>t[0])),Y=new Set(E.map(t=>t[1]));
   let Q=E.filter(([a,b])=>Y.has(a)&&X.has(b));
   if(Q.length===E.length){
     if(!E.length||X.size!==E.length||Y.size!==E.length)throw Error('fork');
     break;
   }
   E=Q;
 }
 let edges=new Map(E),N=new Set();
 while(edges.size){
   let H=edges.keys().next().value,F=T.map(a=>a.map(BigInt)),q=1n;
   while(edges.has(H)){
     let G=edges.get(H);
     for(let i of H.split(',').slice(1,step+1).map(Number)){
       F=mat(mir[i].map(a=>a.map(BigInt)),F);
       q*=-3n;
     }
     edges.delete(H);H=G;
   }
   let B=F.map((a,i)=>add(a,1n,T[i].map(BigInt),-q));
   let v=B.map((a,i)=>cross(a,B[(i+1)%3])).find(w=>w.some(x=>x));
   let gcd=(a,b)=>b?gcd(b,a%b):a,g=v.reduce(gcd);
   if(!B.every(a=>dot(a,v)===0n))throw Error('axis');
   N.add(String(dot(v,v)/(g*g)));
 }
 cases[caseId]=N;
 console.log(caseId,E.length,[...N].map(Number).sort((a,b)=>a-b));
}

const cases={};
function check(){
 const examples=[[0,1,[1,3,8]],[0,3,[3,5,10]],[0,5,[3,3,12]],[0,8,[1,4,13]],[0,44,[2,2,26]],[3,1,[1,1,7]],[3,2,[2,4,9]],[3,3,[2,3,10]],[3,4,[1,5,9]],[3,7,[2,7,12]],[3,33,[5,5,23]],[3,42,[7,7,25]],[3,89,[1,9,35]],[3,152,[8,10,45]],[3,183,[3,4,50]],[3,9567,[8,26,341]]];
 let hits=0;
 function row(h,j){
   if(j===0){
     if([1,2].includes(h%5))return ['A',12*h+17];
     if(! (h%5))return ['A',h%2?6*h-1:6*h+14];
     if(h%2)return ['A',12*h+23];
     return ['B',h%5===3?12*h-10:12*h+26];
   }
   if(h%5<=1)return ['A',12*h+14];
   if(h%5>=3)return [h%2?'D':'C',12*h-7];
   if(h%4===0||h%4===3)return ['E',3*h-7];
   if([1,2,4].includes(h%7))return ['F',12*h+14];
   if([0,6].includes(h%7))return ['F',3*h-1];
   return [h%2?'G':'H',12*h-19];
 }
 for(let j of [0,3])for(let h=0;h<=30000;h++){
   let [r,n]=row(h,j);
   if(n<=0||n%3!==2||![1,2,3,5,6].includes(n%8))throw Error('norm');
   if('FGH'.includes(r)?![3,5,6].includes(n%7):![1,4].includes(n%5))throw Error('local');
   if(!cases[r].has(String(n)))continue;
   let [,,[a,b,c]]=examples.find(t=>t[0]===j&&t[1]===h);
   let m=(a+b+c-j)/6;
   if(!Number.isInteger(m)||3*m*(m-1)+m*j-Math.floor(a*b/6)
           -Math.floor(b*c/6)-Math.floor(a*c/6)!==h)throw Error('example');
   hits++;
 }
 console.log('checked',hits);
}
solve('A',25,4);
solve('B',25,4);
solve('C',25,4);
solve('D',125,3);
solve('E',125,4);
solve('F',49,10);
solve('G',49,3);
solve('H',49,3);
check();
~~~
