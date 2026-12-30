/* 离线实验的图形与数据。它们只用浮点数画曲线，计算器另行作精确判定。 */
"use strict";
const ResearchFigures=(()=>{
  const {exp,expm1,log1p,sqrt,floor,round,abs}=Math;
  const atoms=[
    [2,1,.4105841260],[3,1,.1072063587],[5,2,.0007608559],[3,2,.0144193347]
  ].map(([d,j,mass])=>({d,j,mass,at:(sqrt(d)-1)/2+j/sqrt(d)}));
  const phases=[2,3,5,6,7].map(d=>({d,s:sqrt(d),a:1/sqrt(d),b:(sqrt(d)-1)/2}));
  function cloud(count){
    const points=new Float64Array(2*count),classes=new Uint8Array(count),freq=[0,0,0,0,0];
    for(let i=0;i<count;i++){
      let x=Infinity,y=Infinity,left,right;
      for(const row of phases){
        const {s,a,b}=row,v=(i+2)*s,u=a*(v-floor(v));
        const l=b+u,r=b+(-u-b-a*floor((-u-b)/a));
        if(l<x){x=l;left=row;}
        if(r<y){y=r;right=row;}
      }
      let j=4;
      if(left===right){
        const z=round((x+y-left.b)/left.a);
        j=atoms.findIndex(o=>o.d===left.d && o.j===z);
        if(j<0 || abs(atoms[j].at-x-y)>2e-12) throw Error("相位点与四条理论直线不符。");
      }
      points[2*i]=x;points[2*i+1]=y;classes[i]=j;freq[j]++;
    }
    return {points,classes,freq,count};
  }
  function tail(k,C){
    const m=2/(2+C+sqrt(C*C+4*C*(1-1/k)));
    const minus=k===Infinity?exp(-C):exp(-k*log1p(C/k));
    const plus=k===Infinity?-expm1(-m):-expm1(k*log1p(-m/k));
    return {k,C,m,minus,plus,p:Math.max(minus,plus),upper:1/(1+C)};
  }
  function crossing(k){
    let lo=1.1,hi=2;
    for(let i=0;i<56;i++){
      const c=(lo+hi)/2,t=tail(k,c);
      if(t.minus>t.plus) lo=c; else hi=c;
    }
    return (lo+hi)/2;
  }
  function svgFrame(xmax,ymax,ticksX,ticksY,title){
    const x=v=>52+526*v/xmax,y=v=>270-249*v/ymax;
    let source='<svg role="img" aria-label="'+title+'" viewBox="0 0 600 306"><title>'+title+'</title>';
    for(const v of ticksY){
      source+='<path class="grid" d="M52 '+y(v)+'H578"/><text x="41" y="'+(y(v)+5)+'" text-anchor="end">'+v+'</text>';
    }
    for(const v of ticksX){
      source+='<path class="grid" d="M'+x(v)+' 270v5"/><text x="'+x(v)+'" y="296" text-anchor="middle">'+v+'</text>';
    }
    return {x,y,source};
  }
  function phaseSVG(k,C){
    const f=svgFrame(3.4,1,[0,.5,1,1.5,2,2.5,3],[0,.2,.4,.6,.8,1],"三条概率曲线，横轴为门槛参数 C，纵轴为概率");
    const {x,y}=f;let svg=f.source;
    const a=tail(k,C),meet=crossing(k);
    for(const [key,style] of [["upper","dash"],["minus","negative"],["plus","positive"]]){
      let d="";
      for(let i=0;i<=340;i++){
        d+=(i?" L":"M")+x(i/100).toFixed(2)+" "+y(tail(k,i/100)[key]).toFixed(2);
      }
      svg+='<path class="curve '+style+'" d="'+d+'"'+(key==="upper"?' style="color:var(--ash)"':"")+'/>';
    }
    const xp=x(meet),yp=y(tail(k,meet).p);
    svg+='<path class="dash" stroke="var(--dim)" fill="none" d="M'+xp+' 270V'+yp+'"/>';
    svg+='<circle cx="'+xp+'" cy="'+yp+'" r="5" stroke="var(--ink)" stroke-width="1.8" fill="var(--panel)"/>';
    svg+='<text x="'+(xp+8)+'" y="'+(yp-24)+'">交点 '+meet.toFixed(4)+'</text>';
    svg+='<path stroke="var(--ink)" opacity=".6" d="M'+x(C)+' 21V270"/>';
    for(const [p,color] of [[a.minus,"teal"],[a.plus,"copper"]]){
      svg+='<circle cx="'+x(C)+'" cy="'+y(p)+'" r="5.6" stroke="var(--panel)" stroke-width="1.8" fill="var(--'+color+')"/>';
    }
    return svg+"</svg>";
  }
  function steps(prices,h){
    const high=2*Math.ceil(prices[prices.length-1]/2);
    const f=svgFrame(60,high,[0,10,20,30,40,50,60],[0,high/4,high/2,.75*high,high],"横轴为再多要的分数 h，纵轴为最长等待");
    const {x,y}=f;
    let path="M"+x(0)+" "+y(0),dots="";
    prices.forEach((v,i)=>{
      if(!i)return;
      path+="V"+y(v).toFixed(2)+"H"+x(i).toFixed(2);
      dots+='<circle cx="'+x(i)+'" cy="'+y(v)+'" r="2.2" fill="var(--teal)"/>';
    });
    let svg=f.source+'<path class="curve negative" d="'+path+'" style="stroke-width:1.6"/>'+dots;
    if(h>=1n && h<=60n){
      const i=Number(h);
      svg+='<path d="M'+x(i)+' 270 V'+y(prices[i])+'" class="dash" stroke="var(--copper)"/>';
      svg+='<circle cx="'+x(i)+'" cy="'+y(prices[i])+'" r="6" fill="var(--copper)" stroke="var(--panel)" stroke-width="1.5"/>';
    }
    return svg+'</svg>';
  }
  // 三个短弧的质量决定三种回归。这里用连续交点，不把极限符号当成有限 n 的逐分判决。
  function starModel(k){
    if(!Number.isInteger(k)||k<2||k>1000)throw Error("漏项数 k 请取 2 至 1000 的整数。");
    const C=crossing(k),z=1/k,M=tail(k,C).m,T=1/M-1,y=C/(k+C),lambda=M/k;
    const D=1+z*(T-1),X=exp((k-1)*log1p(z*(T-1))),R=1+T/(1-z),J=floor(R);
    const G=R*R-1,b=(D/(1-z))**2,e=T*T/(3*(1-z)),Y=(1-z)*M/2;
    const H0=Y*T*T/D+X*((b+e)/G+Y),A=1-X*b/G;
    const model={k,y,lambda,D,X,R,J,G,b,e,H0,A};
    const pts=[G],freq=[0,0,0,0];
    for(let i=0;i<=J;i++)for(let j=0;j<=2;j++)pts.push(i+j*b);
    pts.sort((a,b)=>a-b);
    // 直接按比较函数积分，独立于第 6 节按 k 分段的显式公式。
    const H=t=>starH(model,t-G*floor(t/G));
    for(let j=1;j<pts.length;j++){
      const u=(pts[j]+pts[j-1])/2,w=(pts[j]-pts[j-1])/(A*G);
      const d=Math.max(H(u-b)-A-H(u),0),f=Math.max(H(u-2*b)-2*A-H(u),0);
      freq[0]+=w*d;freq[2]+=w*Math.min(d,f);freq[3]+=w*Math.max(f-d,0);
    }
    freq[1]=freq[0]-freq[2]-freq[3];
    model.freq=freq.map(x=>x<1e-14?0:x);
    return model;
  }
  function starH(c,u){
    return c.H0+c.X*(u/c.G-Math.min(1,(floor(u)+1)/c.R));
  }
  function starValue(c,u,v,i){
    const x=i-u,w=c.b*(x-1)-c.e-c.G*v;
    return c.A*x+starH(c,w-c.G*floor(w/c.G));
  }
  function starState(c,n,full=false){
    const a=n*c.y,b=n*c.lambda,u=a-floor(a),v=b-floor(b);
    let i=-2;
    while(i<1 && starValue(c,u,v,i)<=0)i++;
    const next=starValue(c,u,v,i+1)>0,third=starValue(c,u,v,i+2)>0;
    const kind=next?(third?0:2):(third?1:3);
    if(!full)return kind;
    const bars=Array.from({length:8},(_,j)=>starValue(c,u,v,j-3));
    let margin=Infinity;
    for(let j=-3;j<=4;j++){
      const w=c.b*(j-u-1)-c.e-c.G*v;
      const t=w-c.G*floor(w/c.G);
      margin=Math.min(margin,abs(bars[j+3]),c.G-t,abs(t-Math.min(c.J,round(t))));
    }
    return {n,h:floor(a)+i,kind,bars,margin};
  }
  function starScan(c,start,count){
    const hits=[0,0,0,0];
    for(let n=start;n<start+count;n++)hits[starState(c,n)]++;
    hits[0]=count-hits[0];return hits;
  }
  function starSVG(row){
    const limit=Math.max(1,...row.bars.map(abs)),mid=137;
    let s='<svg role="img" aria-label="八个相邻整数层的渐近分差，正值表示新构造领先" viewBox="0 0 600 300"><title>渐近分差与星形回归</title>';
    for(let j=0;j<8;j++){
      const v=row.bars[j],p=mid-v/limit*94,x=47+72*j,c=v>0?"copper":"teal";
      const fill='var(--'+c+')';
      s+='<rect x="'+(x-23)+'" y="'+Math.min(mid,p)+'" width="46" height="'+Math.max(.7,abs(p-mid))+'" rx="3" fill="'+fill+'" opacity=".88"/>';
      s+='<g text-anchor="middle"><text x="'+x+'" y="'+(p+(v>0?-10:22))+'">'+(v>0?"+":"")+v.toFixed(2)+'</text>'+
         '<text x="'+x+'" y="271" style="fill:'+fill+';font-weight:bold">'+(v>0?"新":"星")+'</text>'+
         '<text x="'+x+'" y="295">'+(j>3?"+":"")+(j-3)+'</text></g>';
    }
    return s+'<path d="M12 137H588" stroke="var(--dim)"/></svg>';
  }
  return {atoms,cloud,tail,crossing,phaseSVG,steps,starModel,starValue,starState,starScan,starSVG};
})();
function mountBook(){
  const $=id=>document.getElementById(id);
  const lib=JSON.parse($("library").textContent),calc=makeCalculator(lib.tables);
  const {atoms,tail,crossing,phaseSVG,steps,starModel,starState,starScan,starSVG}=ResearchFigures;
  const pages=lib.pages,byKey=new Map(pages.map((p,i)=>[p.key,{...p,index:i}]));
  const lab={key:"lab",title:"实验室",index:-1,group:"计算与作图",desc:"算分、等待、两支换形、整数相位、完整星回归",search:"实验室 计算器 整数 上界 取整 分数 跳点 四个原子 概率 交点 稳定性 完整星 回归 漏项 反超"};
  byKey.set("lab",lab);
  const navPages=[byKey.get("en"),lab,...pages.slice(1)];
  const alphabet=navPages.map(p=>[p,(p.title+" "+p.key+" "+p.desc+" "+p.group).toLowerCase(),p.search.toLowerCase()]);
  const esc=x=>String(x).replace(/[&<>"']/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"})[c]);
  const percent=(x,n=3)=>(100*x).toFixed(n)+"%";
  const short=n=>{const s=String(n);return s.length>31?s.slice(0,15)+"…"+s.slice(-6)+"（"+s.length+" 位）":s;};
  const digits=n=>String(n).length>31?'<details><summary>展开完整整数</summary><code class="digits">'+n+'</code></details>':"";
  const fail=(target,e)=>{$(target).innerHTML='<p class="error" role="alert">'+esc(e.message)+'</p>';};
  const labCache={prices:null,sample:null,atCross:false};
  let current="",heads=[],tocLinks=[],scrollPending=false,searchTimer=0,graph=null;
  const media=window.matchMedia("(max-width:850px)");
  const dark=window.matchMedia("(prefers-color-scheme:dark)");
  function theme(mode){
    document.documentElement.dataset.theme=mode;
    $("theme").textContent=$("page").lang==="en"?(mode==="dark"?"Light":"Dark"):mode==="dark"?"日间":"夜间";
    if(graph)graph();
  }
  function toggleMenu(open){
    document.body.classList.toggle("open",open);
    $("menu").setAttribute("aria-expanded",String(open));
  }
  function follow(key){
    if(location.hash==="#"+key)render();else location.hash="#"+key;
  }
  function showNav(){
    const q=$("query").value.trim().toLowerCase(),words=q.split(/\s+/).filter(Boolean);
    const now=byKey.get(current)||pages[0];let hits=0;
    const keep=new Set(Array.from($("nav").querySelectorAll("details[open]"),x=>x.dataset.group));
    const groups=new Map();
    for(const [p,title,body] of alphabet){
      if(words.some(s=>!title.includes(s) && !body.includes(s)))continue;
      hits++;
      const group=p.key==="lab"?pages[0].group:p.group;
      if(!groups.has(group))groups.set(group,[]);
      let hint="",snippet="";
      if(q){
        const term=words.find(s=>!title.includes(s))||words[0];
        const at=body.indexOf(term);
        if(at>=0)snippet=(at>22?"…":"")+esc(p.search.slice(Math.max(0,at-22),at))+"<mark>"+esc(p.search.slice(at,at+term.length))+"</mark>"+esc(p.search.slice(at+term.length,at+term.length+28))+"…";
        hint="<small>"+(snippet||esc(p.desc))+"</small>";
      }
      const active=p.key===current?' aria-current="page"':"";
      groups.get(group).push('<a href="#'+p.key+'"'+active+' title="'+esc(p.desc)+'">'+esc(p.title)+hint+'</a>');
    }
    $("status").textContent=now.group==="English"?(q?hits+" matches · Enter to open":pages.length+" articles · 5 experiments"):q?"找到 "+hits+" 个结果 · 回车打开首项":pages.length+" 篇文稿 · 5 个实验";
    let html="";
    for(const [name,list] of groups){
      const open=q || (!showNav.wasSearch && keep.has(name)) || name===now.group || (current==="lab" && name===pages[0].group) || (!current && name===pages[0].group);
      html+='<details data-group="'+esc(name)+'"'+(open?" open":"")+'><summary>'+esc(name)+'</summary>'+list.join("")+'</details>';
    }
    $("nav").innerHTML=html||'<p class="minor">没有匹配项。试试“交点”“等待”或“完整星”。</p>';
    showNav.wasSearch=!!q;
    if(q){$("side").scrollTop=0;return;}
    const active=$("nav").querySelector('[aria-current="page"]');
    if(active){
      const panel=$("side"),dy=active.getBoundingClientRect().top-panel.getBoundingClientRect().top;
      if(dy<112 || dy>panel.clientHeight-60)panel.scrollTop+=dy-145;
    }
  }
  function onScroll(){
    if(scrollPending)return;
    scrollPending=true;
    requestAnimationFrame(()=>{
      scrollPending=false;
      const range=document.documentElement.scrollHeight-window.innerHeight;
      $("progress").style.width=(range>0?Math.min(100,Math.max(0,100*window.scrollY/range)):100)+"%";
      let i=-1;heads.forEach((h,j)=>{if(h.getBoundingClientRect().top<116)i=j;});
      tocLinks.forEach((a,j)=>a.classList.toggle("active",j===i));
    });
  }
  function hero(){
    return '<div class="hero">'+
      '<a href="#lab/2"><b>4√5 − 2</b>再多要 30 分<span>算一次最坏等待 ↗</span></a>'+
      '<a href="#lab/4"><b>53.30%</b>涨分和等待之和<span>找出四条斜线 ↗</span></a>'+
      '<a href="#lab/3"><b>1.225969…</b>两种最优分布<span>移动概率交点 ↗</span></a></div>';
  }
  function render(){
    const fields=location.hash.slice(1).split("/");
    const p=byKey.get(fields[0])||byKey.get("en"),changed=p.key!==current;
    current=p.key;toggleMenu(false);
    if(changed){
      graph=null;
      const en=p.group==="English";
      document.title=p.title+(en?" · Floored products":" · 取整以后");
      $("page").lang=en?"en":"zh-CN";
      $("theme").textContent=en?(document.documentElement.dataset.theme==="dark"?"Light":"Dark"):(document.documentElement.dataset.theme==="dark"?"日间":"夜间");
      $("menu").textContent=en?"Index":"目录";
      $("font").textContent=en?"Aa":"字号";
      $("print").textContent=en?"Print":"打印";
      $("top").textContent=en?"Top ↑":"回到顶部 ↑";
      document.querySelectorAll(".bar nav a").forEach(a=>{
        if(a.getAttribute("href")==="#"+p.key)a.setAttribute("aria-current","page");
        else a.removeAttribute("aria-current");
      });
      $("part").textContent=p.index<0?p.group:String(p.index+1).padStart(2,"0")+"   /   "+p.group;
      const article=$("page");
      article.innerHTML=p.index<0?$("experiments").innerHTML:p.html.replace(/ZQFORM(\d+)QZ/g,(_,n)=>lib.formula[+n]);
      if(p.key==="README")article.querySelector("h1").insertAdjacentHTML("afterend",hero());
      if(p.index<0)experiments();
      else article.querySelectorAll("table").forEach(table=>{
        const wrapper=document.createElement("div");wrapper.className="scroll";
        table.parentNode.insertBefore(wrapper,table);wrapper.appendChild(table);
      });
      heads=Array.from(article.querySelectorAll("h2"));
      $("outline").innerHTML=heads.length?heads.map((h,j)=>{
        const node=h.cloneNode(true);node.querySelectorAll("annotation").forEach(a=>a.remove());
        return '<a href="#'+p.key+'/'+(j+1)+'">'+esc(node.textContent.trim())+'</a>';
      }).join(""):'<a href="#'+p.key+'">本篇开头</a>';
      tocLinks=Array.from($("outline").querySelectorAll("a"));
      $("chapterData").textContent=en?p.count+" formulas"+(p.tables?", "+p.tables+" tables":""):p.index<0?"计算器只在能够认证门槛时给出判定。":"本篇有 "+p.count+" 个公式"+(p.tables?"，"+p.tables+" 张表":"")+"。";
      const prev=p.index===-1?pages[0]:pages[p.index-1],next=p.index===-1?pages[1]:pages[p.index+1];
      const pager=(dest,label)=>dest?'<a href="#'+dest.key+'"><small>'+label+'</small>'+esc(dest.title)+'</a>':"<span></span>";
      $("pager").innerHTML=pager(prev,en?"← Previous":"← 上一篇")+pager(next,en?"Next →":"下一篇 →");
      showNav();
    }
    const h=heads[Number(fields[1])-1];
    if(h && /^\d+$/.test(fields[1]))h.scrollIntoView({block:"start"});
    else window.scrollTo(0,0);
    if(changed)$("location").focus({preventScroll:true});
    onScroll();
  }

  function experiments(){
    const calcScore=()=>{
      try{
        const r=Number($("order").value),t=$("total").value.trim(),out=calc.solve(r,t);
        const best=out.rows[0],label=out.exact?"精确最大值":"可行下界",prefix=out.exact?"":"至少 ";
        let html='<span class="flag'+(out.exact?"":" lower")+'">'+label+'</span> <span class="note">'+esc(out.reason)+'</span>';
        html+='<div class="answer">'+prefix+short(best.score)+' 分</div>'+digits(best.score);
        if(!out.exact)html+='<div class="minor">连续上界向下取整为 '+short(out.upper)+' 分。</div>'+digits(out.upper);
        html+='<p><strong>一种构造</strong>　'+esc(best.detail)+'</p>';
        if(best.cost)html+='<p class="minor">达到这个分数的最低总和为 '+esc(best.cost)+'。</p>';
        if(best.tag!=="原题")html+='<p class="minor">来自'+(best.q && best.j!==undefined?"第 "+best.q+" 支，行号 "+best.j+" 的":"")+esc(best.tag)+"。"+(best.detail.includes("θ")?"这里 θ = √(128/125)。":"")+"</p>";
        if(out.rows.length>1){
          html+='<details><summary>其余可行构造与得分</summary><ul>'+out.rows.slice(1).map(o=>
            '<li><span class="minor">'+(o.q && o.j!==undefined?"第 "+o.q+" 支 · ":"")+esc(o.tag)+'</span>　'+short(o.score)+' 分'+digits(o.score)+'<br>'+esc(o.detail)+(o.detail.includes("θ")?"，θ = √(128/125)":"")+'</li>').join("")+"</ul></details>";
        }
        $("score").innerHTML=html;
      }catch(e){fail("score",e);}
      onScroll();
    };
    const calcWait=()=>{
      try{
        const input=$("extra").value.trim();
        if(!/^\d{1,64}$/.test(input) || BigInt(input)<1n)throw Error("请输入 1 至 64 位的正整数。");
        const h=BigInt(input),p=calc.price(h+1n);
        if(!labCache.prices)labCache.prices=Array.from({length:61},(_,i)=>calc.price(i+1).value-2);
        $("wait-result").innerHTML='<span class="flag">最长等待</span><div class="answer">'+esc(p.wait)+'</div>'+
          '<p class="minor">约为 '+(p.value-2).toLocaleString("zh-CN",{maximumFractionDigits:8,notation:h>10000000000000000000n?"scientific":"standard"})+'。从总和 2 出发，最早在 '+esc(p.cost)+' 达到至少 '+(h+1n)+' 分。</p>'+
          '<p>'+esc(p.detail)+'，此时实际得到 '+p.end+' 分。</p>'+
          (h>60n?'<div class="note">当前目标超出了图示的前 60 个增量。</div>':"");
        $("wait-plot").innerHTML=steps(labCache.prices,h);
      }catch(e){$("wait-plot").innerHTML="";fail("wait-result",e);}
      onScroll();
    };
    const phase=()=>{
      const k=$("samples").value==="inf"?Infinity:Number($("samples").value);
      const cross=crossing(k),C=labCache.atCross?cross:Number($("phase").value);
      if(labCache.atCross)$("phase").value=String(cross);
      const t=tail(k,C),tie=Math.abs(t.minus-t.plus)<1e-12,winA=tie||t.minus>t.plus;
      const i=k===Infinity,ratio=i?0:cross/(k+cross);
      const left=i?"负跳次数服从均值为 "+C.toFixed(5)+" 的泊松分布。":"单次负跳概率 "+percent(C/(k+C),4)+"。";
      const right=i?"正跳次数服从均值为 "+t.m.toFixed(5)+" 的泊松分布。":"单次正跳概率 "+percent(t.m/k,4)+"。";
      $("phase-label").value="C = "+C.toFixed(labCache.atCross?7:3);
      $("phase-plot").innerHTML=phaseSVG(k,C);
      $("phase-result").innerHTML='<div class="metric-grid"><div class="'+(winA?"win":"")+'">零次负跳<b class="negative">'+percent(t.minus,5)+'</b><small>'+left+'</small></div>'+
        '<div class="'+(!winA||tie?"win":"")+'">至少一次正跳<b class="positive">'+percent(t.plus,5)+'</b><small>'+right+'</small></div></div>'+
        '<p><strong>'+(tie?"两种都最优":winA?"零次负跳胜出":"至少一次正跳胜出")+'</strong>，最高概率为 '+percent(t.p,5)+'。一般单侧方差界为 '+percent(t.upper,5)+'。</p>'+
        '<p class="minor">交点为 '+cross.toFixed(10)+'。'+(i?"漏项数 k 增长且 k/n 趋于 0 时，完整星首次失效的层数乘 k/n 趋于这个值。":"从 n 项中漏掉 "+k+" 项时，完整星首次失效的层数约为 n 的 "+percent(ratio,5)+"，层数误差有界。")+'</p>';
      onScroll();
    };
    function plotCloud(){
      const n=Number($("amount").value),layer=Number($("layer").value);
      if(!labCache.sample || labCache.sample.count!==n)labCache.sample=ResearchFigures.cloud(n);
      const {points,classes,freq}=labCache.sample;
      const color=i=>["teal","copper","blue","purple","ash"][i];
      const canvas=$("cloud"),ctx=canvas.getContext("2d");
      const style=getComputedStyle(document.documentElement);
      const ink=x=>style.getPropertyValue("--"+x).trim();
      if(ctx){
        const x=v=>98+962*(v-.18)/.77,y=v=>999-960*(v-.18)/.77;
        ctx.clearRect(0,0,canvas.width,canvas.height);
        ctx.font='26px "Segoe UI",sans-serif';ctx.lineWidth=1.25;ctx.strokeStyle=ink("grid");ctx.fillStyle=ink("dim");
        for(let i=2;i<=9;i++){
          const v=i/10;
          ctx.beginPath();ctx.moveTo(x(v),39);ctx.lineTo(x(v),999);ctx.moveTo(98,y(v));ctx.lineTo(1060,y(v));ctx.stroke();
          ctx.textAlign="center";ctx.fillText(String(v),x(v),1038);
          ctx.textAlign="right";ctx.fillText(String(v),80,y(v)+9);
        }
        ctx.textAlign="center";ctx.fillText("L",577,1084);ctx.fillText("R",42,39);
        for(const j of [4,0,1,3,2]){
          if(layer!==-1 && j!==layer)continue;
          ctx.fillStyle=ink(color(j));ctx.globalAlpha=j===4?.22:.72;
          const w=j===4?3:layer===-1?5:7;
          for(let i=0;i<n;i++)if(classes[i]===j)ctx.fillRect(x(points[2*i])-w/2,y(points[2*i+1])-w/2,w,w);
        }
        ctx.globalAlpha=1;
      }
      $("atom-detail").innerHTML='<table><thead><tr><th>分支</th><th>L + R</th><th>样本占比</th><th>极限概率</th></tr></thead><tbody>'+
        atoms.map((a,i)=>'<tr'+(layer===i?' style="background:var(--mint)"':"")+'><td><i class="chart-dot" style="color:var(--'+color(i)+')"></i>√'+a.d+' · '+a.j+'</td><td>'+a.at.toFixed(6)+'</td><td>'+percent(freq[i]/n,4)+'</td><td>'+percent(a.mass,4)+'</td></tr>').join("")+'</tbody></table>';
      $("atom-summary").textContent="四条线合计 "+(n-freq[4]).toLocaleString("zh-CN")+" 个点，占 "+percent(1-freq[4]/n,4)+"。理论极限约为 53.2971%。";
      onScroll();
    }
    function starView(find=0){
      try{
        const k=Number($("omitted").value);
        let n=Number($("population").value);
        if(!Number.isInteger(n)||n<10000||n>1e9)throw Error("请输入 1 万到 10 亿之间的整数 n。");
        const c=starModel(k);
        for(const btn of $("returns").querySelectorAll("button"))btn.disabled=!c.freq[Number(btn.dataset.look)];
        if(find){
          let found=false;
          for(let j=0;j<150000;j++){
            n=n<1e9?n+1:10000;
            if(starState(c,n)!==find)continue;
            if(starState(c,n,true).margin>1e-6){found=true;break;}
          }
          if(!found)throw Error("向后 15 万个相位中未找到这个模式，可换一个起点。");
          $("population").value=String(n);
        }
        const r=starState(c,n,true),fmt=x=>x.toLocaleString("zh-CN");
        const types=["无回归","新星新","新新星新","新星星新"];
        const count=60000;
        if(labCache.rollK!==k){
          labCache.roll=starScan(c,1000000,count);labCache.rollK=k;
        }
        const hits=labCache.roll;
        $("return-chart").innerHTML=starSVG(r);
        $("return-result").innerHTML='<span class="flag'+(r.kind?' lower':'')+'">'+types[r.kind]+'</span>　首次「新」约在第 <strong>'+fmt(r.h)+'</strong> 层。'+
          '<p class="minor">连续交点 n yₖ 为 '+(n*c.y).toFixed(5)+'。图下方的数字为相对 '+fmt(Math.floor(n*c.y))+' 的偏移。'+
          (r.margin<.001?"当前相位靠近跳点或平分线，请格外留意近似误差。":"")+'</p>';
        $("return-table").innerHTML='<table><thead><tr><th>模式</th><th>相位样本</th><th>理论频率</th></tr></thead><tbody>'+
          [1,2,3,0].map(j=>'<tr'+(r.kind && j===r.kind?' style="background:var(--warm)"':'')+'><td>'+(j?types[j]:"回归合计")+'</td><td>'+percent(hits[j]/count,4)+'</td><td>'+percent(c.freq[j],4)+'</td></tr>').join("")+"</tbody></table>";
        $("return-summary").textContent="漏 "+k+" 项时，回归频率为 "+percent(c.freq[0],5)+"。"+
          (k<6?"一旦回归，只占一层。":k<8?"有时会连回两层。":k<10?"三种模式都能出现。":"后两种模式的理论频率完全相同。");
      }catch(e){
        $("return-chart").innerHTML=$("return-table").innerHTML=$("return-summary").textContent="";
        fail("return-result",e);
      }
      onScroll();
    }
    $("return-form").onsubmit=e=>{e.preventDefault();starView();};
    $("omitted").onchange=()=>starView();
    $("returns").addEventListener("click",e=>{
      const btn=e.target.closest("[data-look]");if(btn && !btn.disabled)starView(Number(btn.dataset.look));
    });
    $("examples").addEventListener("click",e=>{
      const item=e.target.closest("[data-r]");if(!item)return;
      $("order").value=item.dataset.r;$("total").value=item.dataset.t;calcScore();
    });
    $("targets").addEventListener("click",e=>{
      const item=e.target.closest("[data-h]");if(!item)return;
      $("extra").value=item.dataset.h;calcWait();
    });
    $("evaluate").onsubmit=e=>{e.preventDefault();calcScore();};
    $("waiting").onsubmit=e=>{e.preventDefault();calcWait();};
    $("phase").oninput=()=>{labCache.atCross=false;phase();};
    $("meet").onclick=()=>{labCache.atCross=true;phase();};
    $("samples").onchange=phase;
    $("amount").onchange=$("layer").onchange=plotCloud;
    graph=plotCloud;calcScore();calcWait();phase();plotCloud();starView();
  }
  $("menu").onclick=()=>toggleMenu(!document.body.classList.contains("open"));
  $("shade").onclick=()=>toggleMenu(false);
  $("theme").onclick=()=>theme(document.documentElement.dataset.theme==="dark"?"light":"dark");
  let fontIndex=0;
  $("font").onclick=()=>{
    fontIndex=(fontIndex+1)%4;
    const size=[18,20,22,16][fontIndex];document.documentElement.style.setProperty("--size",size+"px");
    $("font").title="当前字号 "+size+" 像素，点击继续切换";onScroll();
  };
  $("print").onclick=()=>window.print();
  $("top").onclick=()=>follow(current);
  $("skip").onclick=e=>{e.preventDefault();$("location").focus();};
  $("query").oninput=()=>{clearTimeout(searchTimer);searchTimer=setTimeout(showNav,80);};
  $("query").onkeydown=e=>{
    if(e.key==="Enter" && !e.isComposing){
      clearTimeout(searchTimer);showNav();
      const a=$("nav").querySelector("a");if(a){e.preventDefault();a.click();}
    }
  };
  document.addEventListener("keydown",e=>{
    if(e.isComposing||e.altKey||e.metaKey||e.ctrlKey)return;
    if(e.key==="Escape"){
      if($("query").value){$("query").value="";showNav();}
      else {toggleMenu(false);$("query").blur();}
    }else if(e.key==="/"&&!/^(INPUT|TEXTAREA|SELECT)$/.test(e.target.tagName)){
      e.preventDefault();if(media.matches)toggleMenu(true);$("query").focus();$("query").select();
    }
  });
  document.addEventListener("click",e=>{
    const a=e.target.closest("a[href^='#']");
    if(a&&!e.defaultPrevented && !e.metaKey && !e.ctrlKey && !e.shiftKey && !e.altKey){
      if(a.getAttribute("href")===location.hash){e.preventDefault();render();}
      toggleMenu(false);
    }
  });
  window.addEventListener("hashchange",render);
  window.addEventListener("scroll",onScroll,{passive:true});
  window.addEventListener("resize",()=>{if(!media.matches)toggleMenu(false);onScroll();});
  theme(dark.matches?"dark":"light");render();
}
if(typeof module!=="undefined" && module.exports)module.exports=ResearchFigures;
if(typeof document!=="undefined")mountBook();
