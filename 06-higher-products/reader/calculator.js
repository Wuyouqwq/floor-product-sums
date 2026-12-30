/* 离线计算。实数判定只用 BigInt 和逐步收紧的区间，作图另用浮点数。 */
"use strict";
function makeCalculator(table) {
  const abs = n => n < 0n ? -n : n;
  function gcd(a,b) {
    a=abs(a); b=abs(b);
    while (b) [a,b]=[b,a%b];
    return a;
  }
  function fraction(p,q=1n) {
    if (q<=0n || p<0n) throw Error("总和须非负，分母须为正。");
    const g=gcd(p,q);
    return [p/g,q/g];
  }
  function readTotal(str) {
    const s=String(str).trim().replaceAll("／","/");
    if (s.length>96 || !/^(?:\d+\.?\d*|\.\d+)(?:\/(?:\d+\.?\d*|\.\d+))?$/.test(s))
      throw Error("总和可以是非负整数、小数或分数，最长 96 个字符。");
    function dec(x) {
      const [a,b=""]=x.split(".");
      return [BigInt(a+b),10n**BigInt(b.length)];
    }
    const [top,bot="1"]=s.split("/");
    const [a,b]=dec(top),[c,d]=dec(bot);
    return fraction(a*d,b*c);
  }
  function root(n,d) {
    if (n<2n || d===1) return n;
    const bits=n.toString(2).length, k=BigInt(d);
    if (bits<=d) return 1n;
    if (bits>30*d) {
      const shift=BigInt(Math.floor((bits-1)/d)-28);
      let a=(root(n>>(k*shift),d)+1n)<<shift;
      for (;;) {
        const b=((k-1n)*a+n/(a**(k-1n)))/k;
        if (b>=a) return a;
        a=b;
      }
    }
    let a=1n<<BigInt(Math.floor((bits-1)/d)), b=2n*a;
    while (a+1n<b) {
      const m=(a+b)>>1n;
      if (m**k<=n) a=m;
      else b=m;
    }
    return a;
  }
  function choose(n,j) {
    j=Number(j);
    if (j<0 || n<BigInt(j)) return 0n;
    if (n<2n*BigInt(j)) j=Number(n-BigInt(j));
    let c=1n;
    for (let i=1n;i<=j;i++) c=c*(n+1n-i)/i;
    return c;
  }
  function first(lo,hi,ok) {
    if (lo>hi || !ok(hi)) return null;
    while (lo<hi) {
      const m=(lo+hi)>>1n;
      if (ok(m)) hi=m;
      else lo=m+1n;
    }
    return lo;
  }

  // p/√d = (pk/d)√s, d=k²s。所有平方类的公分母仅依赖固定的原题表。
  const parts=table.family.flatMap(row=>[row[3],...row[4]]);
  const den=parts.reduce((w,[,d])=>w/gcd(w,BigInt(d))*BigInt(d),1n);
  function radical([p,d]) {
    let k=1;
    for (let i=2;i*i<=d;i++) if (d%(i*i)===0) k=i;
    return [d/(k*k),BigInt(p*k)*den/BigInt(d)];
  }
  function plus(v,s,c) {
    if (!c) return;
    const cur=(v.get(s)||0n)+c;
    if (cur) v.set(s,cur);
    else v.delete(s);
  }
  function sign(v) {
    if (!v.size) return 0;
    if (v.size===1) return [...v.values()][0]>0n?1:-1;
    for (let bits=40n;bits<=1280n;bits*=2n) {
      let lo=0n,hi=0n;
      for (const [s,c] of v) {
        if (s===1) {lo+=c<<bits;hi+=c<<bits;continue;}
        const a=root(BigInt(s)<<(2n*bits),2);
        const p=c*a;
        lo+=p+(c<0n?c:0n); hi+=p+(c>0n?c:0n);
      }
      if (lo>0n) return 1;
      if (hi<0n) return -1;
    }
    throw Error("两道根式门槛过近，读本精度不足。请使用原项目的精确比较器。");
  }
  function compare(x,y) {
    const v=new Map(x);
    for (const [s,c] of y) plus(v,s,-c);
    return sign(v);
  }
  function showCost(v) {
    let out="";
    for (const [s,c] of [...v].sort(([x,a],[y,b])=>Number(a<0n)-Number(b<0n)||x-y)) {
      if (!c) continue;
      const g=gcd(c,den),n=abs(c)/g,d=den/g;
      const item=(n===1n && s!==1 ? "" : String(n))+(s===1?"":"√"+s)+(d===1n?"":"/"+d);
      out+=(c<0n?" − ":out?" + ":"")+item;
    }
    return out.trim() || "0";
  }
  function showPart(p) {return showCost(new Map([radical(p)]));}
  function approx(v) {
    return [...v].reduce((n,[s,c])=>n+Number(c)*Math.sqrt(s)/Number(den),0);
  }
  function assemble(pairs) {
    const counts=new Map();
    for (const [l,n] of pairs) if (n && l && l!=="0") counts.set(l,(counts.get(l)||0n)+n);
    return [...counts].map(([l,n])=>String(n)+" 个 "+l).join("，") || "单独一项";
  }
  const families=table.family.map(([a,b,c,part,tail])=>{
    a=BigInt(a);b=BigInt(b);c=BigInt(c);
    const base=new Map(), [s,v]=radical(part);
    for (const p of tail) plus(base,...radical(p));
    const cost=n=>{const t=new Map(base);plus(t,s,n*v);return t;};
    const score=n=>a*n*(n-1n)/2n+b*n+c;
    const detail=n=>assemble([[showPart(part),n],...tail.map(t=>[showPart(t),1n])]);
    return {a,b,c,cost,score,detail};
  });
  function needed(f,m) {
    if (f.c>=m) return 0n;
    if (f.a===0n) return null;
    const d=f.a-2n*f.b;
    const n=(d+root(d*d+8n*f.a*(m-f.c),2))/(2n*f.a);
    return f.score(n)<m ? n+1n:n;
  }
  function price(m) {
    m=BigInt(m);
    if (m<1n) throw Error("目标必须是正整数。");
    let best=null,end=0n,detail="";
    for (const f of families) {
      const n=needed(f,m);
      if (n===null) continue;
      const p=f.cost(n), cmp=best?compare(p,best):-1;
      if (cmp<0 || (cmp===0 && f.score(n)>end)) {
        best=p; end=f.score(n); detail=f.detail(n);
      }
    }
    const gap=new Map(best);
    plus(gap,1,-2n*den);
    return {cost:showCost(best),wait:showCost(gap),value:approx(best),end,detail};
  }
  function pair(t) {
    const [p,b]=t, whole=p/b;
    // solve 已处理不足 2 的输入。
    let winner=null;
    for (const f of families) {
      function fits(n) {
        const v=new Map();
        for (const [s,c] of f.cost(n)) plus(v,s,c*b);
        plus(v,1,-p*den);
        return sign(v)<=0;
      }
      if (!fits(0n)) continue;
      let lo=0n,hi=f.a?whole+1n:1n;
      while (lo+1n<hi) {
        const m=(lo+hi)>>1n;
        if (fits(m)) lo=m;
        else hi=m;
      }
      const val=f.score(lo);
      if (!winner || val>winner.score) winner={score:val,tag:"原题",detail:f.detail(lo),q:0};
    }
    const best=price(winner.score);
    return {...winner,detail:best.detail,cost:best.cost};
  }

  // 高阶预算的 r 次幂只需计算一次。降阶根区间方向始终向外。
  function budget(r,q,p,b) {
    const Q=BigInt(q), R=BigInt(r), up=p**R*Q**(R-1n), down=b**R;
    const j=root(up/down,r), memo=new Map();
    function scaled(bits) {
      if (!memo.has(bits)) memo.set(bits,root((up<<(R*bits))/down,r));
      return memo.get(bits);
    }
    function fits(v,roots) {
      if (v>j) return false;
      if (!roots.length) return true;
      for (let bits=32n;bits<=512n;bits*=2n) {
        const hi=scaled(bits);
        let lo=v<<bits,width=0n;
        for (const [c,x,y,d] of roots) {
          const a=x<<(BigInt(d)*bits), val=root(a/y,d);
          lo+=c*val;
          if (val**BigInt(d)*y!==a) width+=c;
        }
        if (lo>hi) return false;
        if (lo+width<=hi) return true;
      }
      // 只剩可能的根式等号。若所有实际坐标均为有理数，比较它们的精确和。
      if (v===0n || q===1) {
        let a=v,dn=1n;
        for (const [c,x,y,d] of roots) {
          const deg=BigInt(d), k=q===1?deg:deg*R/gcd(deg,R);
          const num=x**(k/deg), bot=y**(k/deg)*Q**((R-1n)*k/R), g=gcd(num,bot);
          const x0=root(num/g,Number(k)), y0=root(bot/g,Number(k));
          if (x0**k!==num/g || y0**k!==bot/g) throw Error("预算太接近无理门槛。请用 Python 精确比较。");
          a=a*y0+c*x0*dn;
          dn*=y0;
        }
        return a*b<=p*dn;
      }
      throw Error("预算太接近门槛，读本精度不足。请用 Python 精确比较。");
    }
    function below(cap) {
      const [x,y]=cap.map(BigInt);
      return up*y**R<down*(j*y+x)**R;
    }
    return {j, fits, below};
  }

  function branch(r,t,q) {
    const B=budget(r,q,...t),Q=BigInt(q),R=BigInt(r);
    const j=B.j,n=j/Q,s=Number(j%Q);
    if (!B.below(table.caps[r===3?0:1][q])) return null;
    let best=null;
    function put(val,main,tail,count=0n,label="",tag="固定表") {
      if (best && best.score>=val) return;
      const pairs=[[String(q),main],...tail.map(l=>[l,1n]),[label,count]];
      const detail=assemble(pairs)+(q===1?"":"。各项再乘 "+q+"^(1/"+r+"−1)");
      best={q,j,score:val,detail,tag,extra:count};
    }
    if (q===4 && j%2n===0n) {
      const a=R-2n,b=R-3n,c=j/2n-2n*a;
      let m=c<=0n?0n:(b+root(b*b+4n*a*c,2))/(2n*a);
      if (a*m*m-b*m<c) m++;
      m+=(j/2n-m)&1n;
      if (j<2n*m) return null;
      const main=(j-2n*m)/4n;
      put(4n*choose(main,r)+2n*m*choose(main,r-1)+choose(m,2)*choose(main,r-2),
          main,[],m,"2","平分");
      return best;
    }
    const pool=table.rows[Math.min(5,r)+"."+q+"."+s];
    for (const [v,labels,powers,poly,dyn] of pool) {
      const m0=n-BigInt(v)/Q, roots=powers.map(([a,b])=>[1n,BigInt(a),BigInt(b),12]);
      if (m0<0n || !B.fits(Q*m0,roots)) continue;
      const base=poly.reduce((z,k,i)=>z+BigInt(k)*choose(m0,r-i),0n);
      put(base,m0,labels);
      if (!dyn) continue;
      const [low,top,x,y,deg,kind]=dyn===1?[3n,R,2n,1n,1,"2"]:
        dyn===2?[2n,R,3n,2n,1,"3/2"]:[1n,R-3n,128n,125n,2,"θ"];
      const m=first(low,top<m0?top:m0,
        k=>B.fits(Q*(m0-k),[...roots,[Q*k,x,y,deg*Number(k)]]));
      if (m===null) continue;
      let gain=choose(m0-m,R-m-(dyn>=3?3n:0n));
      if (dyn===4) gain=20n*gain+6n*choose(m0-m,R-m-5n);
      put(base+gain,m0-m,labels,m,(q===1?"":"2×")+"("+kind+")^(1/"+m+")",
          dyn===2 && m<360n ? "额外进位":"递减门槛");
    }
    return best;
  }

  function early(r,[p,b]) {
    const R=BigInt(r),n=p/b,up=p**R,bot=(b*R)**R;
    let best={score:1n,detail:r+" 个 1",tag:"初段",q:0};
    function offer(score,detail) {
      if (score>best.score) best={score,detail,tag:"初段",q:0};
    }
    for (const f of [1n,2n]) {
      if (f===2n && n<R+1n) break;
      let lo=1n,hi=R+2n;
      while (lo+1n<hi) {
        const m=(lo+hi)/2n;
        if (f*m**(m-1n)*bot<=up*(m-1n)**(m-1n)) lo=m;
        else hi=m;
      }
      if (lo>=2n) {
        const label="a = ("+f+"×("+lo+"/"+(lo-1n)+")^"+(lo-1n)+")^(1/"+r+")";
        offer((f-1n)*(R+1n)+lo,assemble([["a",R+1n-lo],["("+(lo-1n)+"/"+lo+")a",lo]])+"，"+label);
      }
    }
    if ((2n*p)**R>=2n*((2n*R+1n)*b)**R) offer(R+2n,r+" 个 a 和一个 a/2，a = 2^(1/"+r+")");
    if (r<=5 && up*27n>=125n*bot) offer(10n,assemble([["a",R-3n],["3a/5",5n]])+"，a = (5/3)^(3/"+r+")");
    return best;
  }
  function dense(r,[p,b]) {
    const R=BigInt(r),n=p/b;
    if (n<=R || n>=2n*R) return null;
    const B=budget(r,2,p,2n*b);
    const h=first(1n,n-R,j=>B.fits(n-j,[[j,1n,2n,Number(j)]]));
    if (!h) return null;
    return {score:choose(n,r)+choose(n-h,r),q:0,tag:"同步升阶",
            detail:(n-h)+" 个 a，"+h+" 个 a×2^(−1/"+h+")，a = 2^(1/"+r+")"};
  }
  function solve(r,input) {
    if (!Number.isInteger(r) || r<2 || r>1200) throw Error("读本支持从 2 到 1200 的整数阶。");
    const t=readTotal(input), [p,b]=t, n=p/b, R=BigInt(r);
    let rows=[], reason="";
    if (n<R) return {exact:true,reason:"总和小于阶数",rows:[{q:0,tag:"起点",score:0n,detail:"单独一项 t 即可"}]};
    if (r===2) return {exact:true,reason:"原题的 52 族和第 213 分的单独构造",rows:[pair(t)]};
    if (b===1n) {
      return {exact:true,reason:"整数点",rows:[{q:1,tag:"整数基线",score:choose(n,r),detail:n+" 个 1"}]};
    }
    const baseline=choose(n,r);
    rows.push({q:1,tag:"整数基线",score:baseline,detail:n+" 个 1"});
    if (n<R+3n) {
      rows.push(early(r,t));
      if (p**R<=2n*((R+1n)*b)**R) reason="初始两段的精确公式";
    }
    const extra=dense(r,t);
    if (extra) rows.push(extra);
    for (let q=1;q<=(r<=5?6:5);q++) {
      const x=branch(r,t,q);
      if (x) rows.push(x);
    }
    if (rows.some(x=>x.j!==undefined && x.q===1 && x.score>=baseline)) rows.shift();
    rows.sort((x,y)=>x.score===y.score?0:(x.score>y.score?-1:1));
    let upper=rows[0].score;
    if (!reason) {
      let num=1n,dn=1n;
      for (let i=0n;i<R;i++) { num*=p-i*b;dn*=b*(i+1n); }
      upper=num/dn;
      if (upper<rows[0].score) throw Error("比较出现冲突，未返回结果。");
      if (upper===rows[0].score) reason="达到连续上界的整数部分";
    }
    return {exact:!!reason,reason:reason||"暂未证实这一输入的最大值",rows,upper};
  }
  return {solve,price,root,readTotal,branch,choose,approx};
}
if (typeof module!=="undefined" && module.exports) module.exports=makeCalculator;
