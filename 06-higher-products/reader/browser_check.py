"""可选的本地 Chrome 无界面检查。临时副本仅附加控件测试，不改动 reader.html。"""
from pathlib import Path
import tempfile,subprocess,re,json,os
from urllib.parse import unquote
import build
import orders

orders.output_encoding()
exe=Path(os.environ.get("CHROME",r"C:\Program Files\Google\Chrome\Application\chrome.exe"))
html=build.OUTPUT.read_text('utf8')
if not exe.is_file():
    raise SystemExit("请用 CHROME 指向本机的 Chrome。")
if html.count("</script>\n</body>")!=1:
    raise SystemExit("没有找到读本脚本的结尾。")
probe=r"""
(()=>{const $=id=>document.getElementById(id),ret=[];
function ok(v,key){if(!v)throw Error(key);ret.push(key)}
function page(key){history.replaceState(null,"","#"+key);window.dispatchEvent(new Event("hashchange"))}
try{
ok($("page").querySelectorAll("math").length>10,"math");
ok(!$("page").innerHTML.includes("ZQFORM"),"tokens");
ok($("nav").querySelectorAll("details").length>=7,"contents");
ok($("page").querySelectorAll("h1").length===1,"home");
page("lab/5");
ok($("return-chart").querySelectorAll("svg rect").length===8,"eight-layers");
ok($("return-result").innerText.includes("新星星新"),"double-recovery");
$("returns").querySelector('[data-look="2"]').click();
ok($("return-result").innerText.includes("新新星新"),"late-recovery");
$("omitted").value="2";$("omitted").dispatchEvent(new Event("change"));
ok($("returns").querySelector('[data-look="2"]').disabled && $("return-table").innerText.includes("29.1246"),"k2-frequency");
$("population").value="1";$("return-form").dispatchEvent(new Event("submit",{cancelable:true}));
ok(!!$("return-result").querySelector(".error"),"range");
$("population").value="1000006";$("return-form").requestSubmit();
ok($("return-result").innerText.includes("新星新"),"single-recovery");
page("lab/3");
ok($("score").innerText.includes("30 分"),"pair");
ok($("wait-result").innerText.includes("4√5 − 2"),"waiting");
ok($("atom-detail").querySelectorAll("tbody tr").length===4,"atoms");
ok($("phase-plot").querySelectorAll("svg path.curve").length===3,"curves");
$("meet").click();ok($("phase-result").innerText.includes("两种都最优"),"tie");
$("samples").value="inf";$("samples").dispatchEvent(new Event("change"));
ok($("phase-result").innerText.includes("1.2259690024"),"Poisson");
let select=(r,t)=>$("examples").querySelector('[data-r="'+r+'"][data-t="'+t+'"]').click();
select(3,"4.99999");ok($("score").innerText.includes("7 分"),"jump7");
select(1000,"23099.92");ok($("score").innerText.includes("可行下界") && $("score").innerText.includes("额外进位"),"ten");
$("targets").querySelector('[data-h="212"]').click();ok($("wait-result").innerText.includes("105"),"special");
$("total").value="1/0";$("evaluate").requestSubmit();ok(!!$("score").querySelector(".error"),"invalid");
$("layer").value="2";$("layer").dispatchEvent(new Event("change"));
$("theme").click();$("font").click();
ok(document.documentElement.scrollWidth<=innerWidth+1,"mobile lab width "+document.documentElement.scrollWidth+"/"+innerWidth);
page("star_fixed/4");
ok($("page").querySelectorAll("h2").length>=7,"deep-link");
ok($("page").querySelectorAll("math").length>=140,"formula");
ok(!$("page").innerText.includes("ZQFORM"),"no placeholder");
ok(document.documentElement.scrollWidth<=innerWidth+1,"mobile proof width "+document.documentElement.scrollWidth+"/"+innerWidth);
$("query").value="统一稳定性";$("query").dispatchEvent(new KeyboardEvent("keydown",{key:"Enter"}));
ok($("nav").querySelectorAll("a").length>0 && $("nav").querySelectorAll("mark").length>0,"search");
ret.push("done");
}catch(e){ret.push("FAIL "+e.name+" "+e.message+" "+String(e.stack).slice(0,240));}
document.documentElement.setAttribute("data-probe",encodeURIComponent(JSON.stringify(ret)));
})();
"""
with tempfile.TemporaryDirectory(prefix="reader-check-",ignore_cleanup_errors=True) as td:
 d=Path(td)
 p=d/'offline.html'
 p.write_text(html.replace('</script>\n</body>',probe+'</script>\n</body>'),'utf8')
 for w in [1440,390]:
  args=[str(exe),'--headless','--disable-background-networking','--no-first-run','--no-default-browser-check','--disable-extensions','--disable-sync','--disable-gpu','--user-data-dir='+str(d/'profile'),f'--window-size={w},900','--dump-dom',p.as_uri()]
  s=subprocess.run(args,capture_output=True,timeout=80)
  match=re.search(rb'data-probe="([^"]+)"',s.stdout)
  if not match:
   raise RuntimeError(f"浏览器无输出，状态 {s.returncode}，{s.stderr[-550:]!r}")
  results=json.loads(unquote(match.group(1).decode()))
  print(w,results)
  if results[-1]!="done":
   raise AssertionError(results[-1])
