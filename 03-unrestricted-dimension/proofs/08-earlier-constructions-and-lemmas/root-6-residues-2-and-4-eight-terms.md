# Eight entries and a primitivity lemma for residues 2 and 4 on the lattice with denominator √6

The [four-entry construction](../07-three-and-four-term-constructions/root-6-residues-2-and-4.md) covers all nonnegative deficits in both columns. We present the earlier eight-entry proof here. To check just the reduction to primitive representations cited in the [three-entry proof for residues 2 and 3 with denominator 5](../07-three-and-four-term-constructions/root-5-residues-2-and-3.md) and elsewhere, go directly to the primitivity lemma in Section 3. There is no need to run the program in Section 4.

Suppose the minimum sum is $p/\sqrt6$ and $p$ has residue 2 or 4 modulo 6. Divide each numerator below by $\sqrt6$ and append copies of $\sqrt6$ according to the [remainder theorem](../../02-counts-and-inverse-questions/recurring-counts.md). The resulting exact optimizer has at most four distinct positive values and at most eight exceptions.

**Theorem.** Let $j=2$ or $4$, with $h\ge0$ and $`h\bmod8\in\{0,4,6\}`$. There are at most eight positive integer numerators $b_i$ taking at most three distinct values and satisfying
```math
W=\sum_i b_i\equiv j\pmod6,\qquad
H_6(W)-\sum_{i \lt l}\lfloor b_i b_l/6\rfloor=h,
\qquad H_6(6n+j)=6\binom n2+nj .
```
We need only check the cases where $h$ has residue 0, 4 or 6 modulo 8. Section 1 of [Positive numerator constructions on the lattice with denominator √6](root-6-positive-numerators.md) treats every odd deficit and Section 6 treats $h\equiv2\pmod8$. Together the two articles cover all $h\ge0$.

## 1. Four starting points for three-square representations

Let $R=1$ correspond to $j=2$ and $R=-1$ to $j=4$. Choose $N$ from the table and represent it by three squares. Two roots are units modulo 3 and the other is divisible by 3. In the table $m=211$ or $422$ specifies the three multiplicities. The last column gives admissible residues modulo 6 of the **absolute values** of the three offsets. Negate the whole row for $R=-1$. The last two positions are interchangeable.

| Condition | $N$ | $m$ | $c$ | Test | Admissible residues for $R=1$ |
|:---|:---|:---:|---:|:---:|:---|
| $h\bmod5=0,2$ | $6h+14$ | 211 | 28 | A | 335 |
| $h\bmod5=4,\ 4\mid h$ | $3h+14$ | 422 | 56 | A | 331 |
| $h\bmod5=1,3$ | $6h-7$ | 211 | $-14$ | B | 124, 255, 522 |
| $h\bmod5=4,\ h\bmod8=6$ | $3h-31$ | 422 | $-124$ | B | 144, 524 |

Every row satisfies $N>0$, $N\bmod3=2$ and $`N\bmod5\in\{1,4\}`$. The possibilities for $N\bmod8$ in the four rows are, respectively, one of $2,6$, one of $2,6$, one of $1,5$ and $3$. Thus Legendre's three-square theorem applies. The smallest $h$ in the fourth row is 14.

Order the three nonnegative roots as $(a,b,d)$, take offsets $v=(a,b+d,b-d)$ and use $m_i$ copies of $3+|v_i|$ as numerators. Then $\sum m_i v_i^2=2N$ or $4N$, in either case equal to $12h+c$. We need only check the residues in each row. Indeed, writing $r_i=b_i\bmod6$, the original equation is equivalent to
```math
\sum r_i\equiv j\pmod6,\qquad
c=9\sum m_i-j(6-j)-2\sum_{i \lt l}(r_ir_l\bmod6).
```

Below write $x,y$ for the absolute values of the two roots prime to 3 and $z$ for the remaining absolute value. Put $U=\max(x,y)$. Residues of unit coordinates always refer to modulus 3.

**Test A.** There are two odd roots and one even root. Mark the even root. If $z$ is odd and $U$ is congruent to $R$ in the first row or $-R$ in the second, take $(a,b,d)=(z,x,y)$. Both $x+y,|x-y|$ are odd. One is divisible by 3 and the other is congruent to $-U$, giving the table entries.

**Test B.** In the third row mark the unique odd root. In the fourth row all roots are odd, so mark any of them. Set $\eta=-R$ in the third row and $\eta=R$ in the fourth. Either of the following conditions suffices.

1. Suppose $x\equiv y\equiv\eta$ and $U>z$. Take $b=U$, let $a$ be the other unit coordinate and put $d=z$. Then $b+d,|b-d|$ are both congruent to $\eta$. The third row gives 522 or 255 according to the parity of $a$, and the fourth gives 144.
2. The marked root is the unit coordinate $x$ with $x\equiv-\eta$ and $y<z$, allowing interchange of $x,y$. Take $(a,b,d)=(x,y,z)$. The last two absolute values are even and opposite modulo 3. This gives 124 in the third row and 524 in the fourth.

## 2. Periodicity of successive reflection directions in the absence of a solution

Suppose every representation fails the test in the chosen row. Consider any **signed** integral representation $u$. Set $\eta=-R,R$ in the first and second rows of A, respectively. For B keep $\eta$ from the previous section. Take the label $r\equiv\eta u\bmod3$ with entries represented by $-1,0,1$. Let $X,Y$ be the products of the two nonzero label entries with their respective roots and $Z$ the remaining signed root. Thus $X>0$ means exactly that the absolute value of the corresponding root is congruent to $\eta$. Every representation must avoid the following open regions.

- In A, when $Z$ is unmarked, avoid $X+Y<0$. If the two unit coordinates have the same absolute value, the two products have the same sign.
- In B avoid $X,Y>0$ together with $\max(X,Y)>|Z|$. If $X$ corresponds to the marked root, also avoid $X<0,\ |Z|>|Y|$. Use the analogous condition when $Y$ is marked.

**First family of transformations.** Take $p=25$ for A and $p=125$ for B. Scale $u\bmod p$ to make its first invertible coordinate 1 and denote the resulting projective vector by $e$. Its sum of squares is 1 or 4 modulo 5. For an integer matrix $B$ listed by the program, if
```math
B^{\mathsf T}B=p^2 I,\qquad Be\equiv0\pmod p ,
```
then $Bu/p$ is a new integral representation. The label becomes $pBr\bmod3$. The matrix is a permutation matrix modulo 2, so transfer the mark by this permutation. The arbitrary mark in the fourth row can also be transferred this way. The new representation must avoid the same open regions. The code composes two or three operations, each either multiplying all coordinates by 5 or replacing two chosen coordinates by $(4a+3sb,3a-4sb)$ and multiplying the remaining one by 5, with $s=\pm1$. Matrix rows may be negated and reordered. There is no need to enumerate every possible isometry.

**Second family of transformations.** Take $`v\in\{1,-1\}^3`$ with first coordinate 1 and $v\cdot r\equiv0\pmod3$. There are exactly two choices. Set
```math
M_v=3I-2vv^{\mathsf T},\quad
u'=M_vu/3,\quad e'\sim M_v e\pmod p,\quad r'\equiv r+\lambda v\pmod3.
```
Here $\sim$ denotes agreement up to a unit multiple. The vector $u'$ is again an integral representation, with all coordinate parities unchanged. The parameter $\lambda$ lies in $0,1,-1$. Try all three during verification. The reflection is its own inverse and its direction is still available afterwards. Thus from any representation we can walk in both directions, always choosing a direction different from the previous one, to obtain a doubly infinite sequence.

**Finite check.** Take $d=3$ for A and $d=8$ for B. Permute coordinates and change signs to put $r=(1,1,0)$ at the center. By symmetry of the first two coordinates the mark need only be in the first or third position. Walk $d$ steps on either side, checking the first family of transformations at each step including the center. Retain segments not yet excluded, recording the central $e$ and the $2d$ directions from left to right. Then allow reversal and all signed permutations taking the mark to the third coordinate, still normalizing directions to have first coordinate 1. This includes every segment of any actual doubly infinite sequence in a fixed frame with the third coordinate always marked.

Work backward from the center to obtain the projective vector $g$ at the start of the segment. Each segment gives a directed edge
```math
(g,v_1,\ldots,v_{2d-1})\longrightarrow
(g',v_2,\ldots,v_{2d}),\qquad g'\sim M_{v_1}g\pmod p .
```
Repeatedly delete edges whose initial vertex has no incoming edge or whose terminal vertex has no outgoing edge. Edges of an actual doubly infinite sequence survive. The integer program at the end checks that each vertex of the final graph has exactly one incoming and one outgoing edge. Thus every actual sequence of directions is periodic.

## 3. Cycles allow only finitely many primitive norms

Let the directions of a cycle be $v_1,\ldots,v_L$ and put $F=M_{v_L}\cdots M_{v_1}$. Consecutive directions differ even across the end of the cycle, so their dot products are $\pm1$. Hence
```math
\operatorname{tr} F\equiv(v_1\cdot v_2)\cdots(v_L\cdot v_1)\ne0\pmod3.
```
The orthogonal matrix $O=F/3^L$ has nonintegral rational trace and therefore infinite order. Otherwise its trace would be a sum of roots of unity and hence a rational algebraic integer. Thus $O$ has a real eigenvalue $(-1)^L$ and its other two eigenvalues are not roots of unity. Iterating the cycle produces only finitely many integer vectors of the same norm, so the starting vector must lie on the line $\ker(F-(-3)^L I)$.

**Primitivity lemma.** Suppose $N>0$ is a sum of three integer squares and $4\nmid N$. We can choose another representation whose three roots have greatest common divisor 1. The method for removing a common factor works for every odd prime, including $q=3$.

**Proof.** If the roots share a prime factor $q$ then $4\nmid N$ forces $q$ to be odd. Write $u=q^a w$ with $w$ nonzero modulo $q$. Choose an integer vector $v$ with $v\cdot w\not\equiv0\pmod q$ and $q^2\mid v\cdot v$. Indeed, modulo $q$ the equation $b^2+c^2=-1$ has a solution since the two square-residue sets each contain $(q+1)/2$ elements. Signed permutations of $(b,c,1)$ span the whole space modulo $q$. Choose one that is not perpendicular to $w$, then adjust a nonzero coordinate by a suitable multiple of $q$ to lift the norm congruence to modulus $q^2$.

Let $`K=\{x\in\mathbb Z^3:q\mid x\cdot v\}`$ and $L'=K+\mathbb Z(v/q)$. By $q^2\mid v\cdot v$ and the definition of $K$, every two vectors of $L'$ have integral inner product. The index of $K$ in both $\mathbb Z^3$ and $L'$ is $q$, so $L'$ has Gram determinant 1.

We show that $L'$ is isometric to the standard lattice. A planar lattice of Gram determinant $D$ has shortest squared norm at most $2\sqrt{D/3}$. Complete a shortest vector to a basis and reduce the projection of the second basis vector onto it to at most half its length. Let the shortest squared norm of $L'$ be $m$. Projection perpendicular to a shortest vector gives a planar lattice of Gram determinant $1/m$. Apply the planar bound, lift the vector back and reduce the component along the shortest vector to at most half its length. This gives $m\le2/\sqrt{3m}+m/4$, so the positive integer $m$ must be 1. After splitting off this unit vector, the planar orthogonal complement of determinant 1 also contains a unit vector, proving the claim.

Since $L'\cap\mathbb Z^3=K$, we have $qw\in L'$ but $w\notin L'$. Map $qw$ isometrically back to the standard lattice and multiply by $q^{a-1}$. This reduces the exponent of $q$ in the common divisor by one. The isometry matrix and its inverse have only powers of $q$ in their denominators since $q\mathbb Z^3\subset L'\subset q^{-1}\mathbb Z^3$, so the exponents of all other primes are unchanged. Removing common factors in turn proves the lemma.

**Application to the cycles.** The second family of reflections also preserves primitivity, since the only denominator is 3 and here $3\nmid N$. We can therefore follow the cycle to the starting point selected by the program, and $N$ must equal the squared norm of a primitive integer vector on that line.

**Verification results.** The candidate segment counts for the two mark positions and the final edge count are $55,94,280$ for A and $224,264,1640$ for B. The respective unions of primitive axis norms are
```math
\begin{aligned}
A:\ &11,14,26,29,41,86,554,\\[0pt]
B:\ &11,14,26,29,41,74,86,89,146,149,254,386,389,449,1346,9341,28694 .
\end{aligned}
```
Substituting into the conditions and formulas of the four rows in Section 1 leaves only the following values of $h$ to check. The table already gives numerators, so direct substitution in the original equation suffices. This proves the theorem.

| $h$ | $j=2$ | $j=4$ |
|---:|:---:|:---:|
| 0 | $(1,1,6)$ | $(2,2,6)$ |
| 4 | $(2,2,10)$ | $(2,4,10)$ |
| 6 | $(1,1,12)$ | $(2,2,12)$ |
| 8 | $(3,4,13)$ | $(1,2,13)$ |
| 12 | $(1,4,15)$ | $(2,5,15)$ |
| 14 | $(2,2,16)$ | $(2,4,16)$ |
| 16 | $(4,5,17)$ | $(2,3,17)$ |
| 24 | $(2,4,20)$ | $(1,1,20)$ |
| 76 | $(4,7,33)$ | $(6,7,33)$ |
| 1558 | $(9,16,139)$ | $(4,17,139)$ |

## 4. Integer verification program

Run the JavaScript below directly with Node.js. No dependencies are required. Within each octant the directions of a three-dimensional cone are represented by a polygon. Each vertex stores its ray and the inward normal of the preceding edge. In half-plane clipping take the cross product of the old and new normals to find the intersection ray. Each open region to avoid is an intersection of strict linear inequalities. Partition by negating them successively. Actual sign comparisons never tie, since $X,Y$ are nonzero, $X+Y\not\equiv0\pmod3$ and $X,Y$ differ from $\pm Z$ modulo 3. Thus even if the actual direction lies on an octant boundary, a small neighboring region of generic directions passes all the same tests. It suffices to retain polygons with nonempty interior.

Clipping and cycle matrices use arbitrary-precision integers. Earlier matrix coefficients are all integral. At most eight reflections are composed, then multiplied by a matrix of denominator at most 125, so the linear form coefficients have absolute value at most $2\cdot125\cdot3^8$, exactly representable by ordinary numbers. The two calls to `solve` correspond to A and B in Section 3 and should give 280 and 1,640 edges, respectively, with the indicated norm sets. See Section 3 for back-substitution of the norms and individual checks of the tabulated numerators.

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
function matrices(p){
 let R=[T.map(a=>mul(a,5))];
 for(let i=0;i<3;i++)for(let s of signs){
   let x=T[i],y=T[(i+1)%3],z=T[(i+2)%3];
   R.push([add(x,4,y,3*s),add(x,3,y,-4*s),mul(z,5)]);
 }
 let S=[T];
 for(let t=p;t>1;t/=5){
   let U=new Map();
   for(let A of S)for(let B of R){
     let M=mat(B,A).map(a=>a.find(x=>x)<0?neg(a):a).sort();
     U.set(M.join(),M);
   }
   S=[...U.values()];
 }
 return S;
}
function solve(p,d){
 let pts=[],index=new Map(),inv=[],R=matrices(p);
 for(let x=1;x<p;x++)for(let y=1;y<p;y++)if(x*y%p===1)inv[x]=y;
 for(let a=0;a<p;a++)if(a===1||a%5===0)
 for(let b=0;b<p;b++)for(let c=0;c<p;c++){
   let e=[a,b,c];
   if(e.find(x=>x%5)!==1||![1,4].includes(dot(e,e)%5))continue;
   index.set(e.join(),pts.length);
   pts.push(e);
 }
 function id(e){
   let t=inv[mod(e.find(x=>x%5),p)];
   return index.get(e.map(x=>mod(x*t,p)).join());
 }
 const modes=pts.map(e=>R.filter(M=>M.every(a=>dot(a,e)%p===0)));
 const next=pts.map(e=>mir.map(M=>id(act(M,e))));
 function test(P,r,e,A,idx){
   for(let B of modes[e]){
     let s=act(B,r).map(t=>lift(t*p));
     let i=B.findIndex(a=>a[idx]%2),z=s.indexOf(0);
     let I=[0,1,2].filter(t=>s[t]);
     let [x,y]=I.map(t=>mul(B[t],s[t])),w=B[z];
     if(p===25){
       if(i!==z)P=remove(P,mat([add(x,-1,y,-1)],A).map(a=>a.map(BigInt)));
     }else{
       let L=[[y,add(x,1,w,1),add(x,1,w,-1)],[x,add(y,1,w,1),add(y,1,w,-1)]];
       if(i!==z){
         if(i!==I[0])[x,y]=[y,x];
         for(let t of signs)L.push([neg(x),add(w,t,y,1),add(w,t,y,-1)]);
       }
       for(let F of L){
         P=remove(P,mat(F,A).map(a=>a.map(BigInt)));
         if(!P.length)return [];
       }
     }
     if(!P.length)return [];
   }
   return P;
 }
 function walk(P,r,e,A,idx,i,H,cb){
   let F=mat(mir[i],A),g=next[e][i],K=H.concat(i);
   for(let t of [0,1,-1]){
     let s=add(r,1,D[i],t).map(lift);
     let Q=test(P,s,g,F,idx);
     if(!Q.length)continue;
     if(K.length===d){cb(Q,K);continue}
     let j=D.findIndex((v,l)=>l!==i&&dot(s,v)%3===0);
     walk(Q,s,g,F,idx,j,K,cb);
   }
 }
 let V=new Map();
 for(let idx of [0,2]){
   let S=new Map(),r=[1,1,0];
   for(let e=0;e<pts.length;e++){
     let P=test(oct,r,e,T,idx);
     if(!P.length)continue;
     walk(P,r,e,T,idx,2,[],(Q,H)=>walk(Q,r,e,T,idx,3,[],(U,K)=>{
       let a=[e,...K.slice().reverse(),...H];
       S.set(a.join(),a);
     }));
   }
   console.log(p,idx,S.size);
   let [i,j]=[0,1,2].filter(x=>x!==idx);
   for(let [e,...H] of S.values())for(let W of [H,H.slice().reverse()]){
     let g=e;
     for(let m=d-1;m>=0;m--)g=next[g][W[m]];
     for(let [a,b] of [[i,j],[j,i]])for(let s of signs)for(let t of signs){
       let f=x=>[x[a],s*x[b],t*x[idx]];
       let y=id(f(pts[g]));
       let J=W.map(q=>norm3(f(D[q]))).map(v=>2*Number(v[1]<0)+Number(v[2]<0));
       let u=[y,...J.slice(0,-1)].join(),v=[next[y][J[0]],...J.slice(1)].join();
       V.set(u+','+J.at(-1),[u,v]);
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
     let G=edges.get(H),i=Number(H.split(',')[1]);
     F=mat(mir[i].map(a=>a.map(BigInt)),F);
     q*=-3n;
     edges.delete(H);H=G;
   }
   let B=F.map((a,i)=>add(a,1n,T[i].map(BigInt),-q));
   let v=B.map((a,i)=>cross(a,B[(i+1)%3])).find(w=>w.some(x=>x));
   let gcd=(a,b)=>b?gcd(b,a%b):a,g=v.reduce(gcd);
   if(!B.every(a=>dot(a,v)===0n))throw Error('axis');
   N.add(String(dot(v,v)/(g*g)));
 }
 console.log(E.length,[...N].map(Number).sort((a,b)=>a-b));
}
solve(25,3);
solve(125,8);
~~~
