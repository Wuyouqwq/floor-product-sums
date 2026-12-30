"""用 Pandoc 把证明索引中的 Markdown 和交互实验装入一个离线 HTML 文件。"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from html import unescape
from html.parser import HTMLParser
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from urllib.parse import unquote
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
LAB = ROOT.parent / "lab"
OUTPUT = ROOT / "reader.html"
sys.path[:0] = [str(ROOT), str(LAB)]

import orders
from math_ai.theory.prices import FAMILIES

PANDOC = LAB / "build/counts-reader/pandoc.exe"
MATH = re.compile(r'(?ms)^ {0,3}(?:\x60{3}|~~~)[^\n]*\n.*?^ {0,3}(?:\x60{3}|~~~)[ \t]*$|(\$\$[^$]+?\$\$|\$[^$\n]+?\$)')
TOKEN = re.compile(r'ZQFORM(\d+)QZ')
ROW = re.compile(r'^- \[([^\]]+)\]\(([^)]+\.md)\)　(.*)$')


def manifest():
    rows = []
    group = ""
    index = (ROOT/"zh/guide.md").read_text("utf8")
    for line in index.splitlines():
        if line.startswith("## "):
            group = line[3:].strip()
        if m := ROW.fullmatch(line):
            title, name, desc = m.groups()
            key = Path(name).stem
            if not group or not re.fullmatch(r'[a-zA-Z0-9_]+', key):
                raise ValueError("无法读取索引行 "+line)
            rows.append(dict(key=key,name="zh/"+name,title=title,group=group,desc=desc))
    if not rows or rows[0]["key"]!="README":
        raise ValueError("须先列首页")
    rows.insert(1,dict(key="guide",name="zh/guide.md",group=rows[0]["group"],
                       title="阅读路线",desc="按主题选一篇证明。"))
    english = [
        ("README", "Products of any order", "Three jumps, from six points to ten."),
        ("higher-orders", "The all-order formula", "First scores, integer totals, finite algorithm and the shared table."),
        ("linear", "Where the table takes over", "A linear onset, a lower bound and counterexamples."),
        ("gaps", "Waiting for a gain", "Equality, covering numbers and the distribution of jumps."),
        ("stars", "When a star wins again", "The last layers below an integer and their recoveries."),
        ("probability", "Tail probabilities", "Extremal laws for independent, identically distributed samples."),
        ("limits", "Poisson limits", "Infinitely divisible laws and equality at a threshold."),
        ("moments", "Power moments", "The scope of the two-value theorem and the remaining question."),
        ("deductions", "Subtract before rounding", "Critical and fixed deductions in the pair problem."),
        ("arithmetic", "Arithmetic of the deduction", "Irrational parameters and sampling real totals."),
        ("proof-guide", "Technical proof guide", "An English index to the complete Chinese texts."),
        ("reproduce", "Reproduction guide", "Examples, verification and limitations."),
    ]
    rows[:0] = [dict(key="en" if stem=="README" else "en_"+stem.replace("-","_"),
                     name=stem+".md", title=title, group="English", desc=desc)
                for stem,title,desc in english]
    keys = [p["key"] for p in rows]
    if len(set(keys))!=len(keys) or "lab" in keys:
        raise ValueError("重复键名 "+str(Counter(keys)))
    files = {p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*.md")}
    diff = files.symmetric_difference(row["name"] for row in rows)
    if diff:
        raise ValueError("证明索引与文稿清单有出入 "+str(sorted(diff)))
    return rows


def pandoc_markdown(text):
    """Translate GitHub's protected math delimiters for Pandoc's Markdown reader."""
    def convert(match):
        # GitHub only recognizes inline math inside a list item.
        if match["display"] is not None:
            return match["pad"] + "$$" + match["display"] + "$$"
        if match["inline"] is not None:
            return "$" + match["inline"] + "$"
        if match["language"].strip() != "math":
            return match[0]
        indent = match["indent"]
        return indent + "$$\n" + match["body"] + indent + "$$"

    # Match other fences in full so their code examples remain untouched.
    return re.sub(
        r"(?ms)^(?P<indent> {0,3})(?P<fence>`{3,}|~{3,})(?P<language>[^\n]*)\n"
        r"(?P<body>.*?)^(?P=indent)(?P=fence)[ \t]*$"
        r"|^(?P<pad> {2,5})\$`\\displaystyle (?P<display>[^`\n]+)`\$$"
        r"|\$`(?P<inline>[^`\n]+)`\$",
        convert, text,
    )



def pandoc(text, *, formula=False):
    md = ("markdown+tex_math_dollars-raw_tex-raw_html-latex_macros-smart" if formula
          else "gfm-raw_html-tex_math_dollars+east_asian_line_breaks")
    exe = os.environ.get("PANDOC") or (str(PANDOC) if PANDOC.is_file() else shutil.which("pandoc"))
    if not exe:
        raise FileNotFoundError("请用 PANDOC 指向本机的 Pandoc 可执行文件。")
    args=[exe, "-f",md, "-t","html5","--wrap=none","--syntax-highlighting=none"]
    if formula:
        args.append("--mathml")
    p=subprocess.run(args,input=text.encode(),capture_output=True,timeout=240)
    if p.returncode or p.stderr:
        raise RuntimeError(p.stderr.decode("utf8","replace")[:2800])
    return p.stdout.decode("utf8").replace("\r\n","\n")


def tex_fix(t):
    t=re.sub(r"\{\\rm\s+([^{}]+)\}",r"{\\mathrm{\1}}",t)
    t=re.sub(r"\{\\bf\s*1\}",r"\\mathbf{1}",t)
    t=t.replace(r"\cal D",r"\mathcal{D}").replace(r"\bf1",r"\mathbf{1}")
    t=t.replace(r"\tbinom",r"\binom").replace(r"\Bigm|",r"\mid ")
    t=re.sub(r"\\hspace\{\d+mm\}",r"\\qquad",t)
    t=re.sub(r"\\tag\s*\{([^{}]+)\}",r"\\qquad\\text{(\1)}",t)
    t=re.sub(r"(?<=\\\\)\n\[","\n{}[",t)
    return t


def render_math(tags):
    src="\n\n".join(tex_fix(x) for x in tags)
    raw=pandoc(src,formula=True)
    out=re.findall(r"<math\b[^>]*>.*?</math>",raw,re.S)
    if len(out)!=len(tags):
        raise ValueError(f"公式渲染数不一致 {len(out)} / {len(tags)}")
    for idx,(m,t) in enumerate(zip(out,tags)):
        if ('display="block"' in m)!=t.startswith("$$") or "<merror" in m:
            raise ValueError("公式 "+str(idx)+" "+t[:160])
        ET.fromstring(m)
    return out


class BodyCheck(HTMLParser):
    def __init__(self):
        super().__init__()
        self.in_code=False
        self.text=[]
        self.counts=Counter()

    def handle_starttag(self, tag, attrs):
        self.counts[tag]+=1
        if tag in ("code","pre"):
            self.in_code=True
        if tag in ("script","style","iframe","img","link","object","video","embed","input"):
            raise ValueError("正文意外元素 "+tag)
        if any(k.startswith("on") or k=="src" for k,v in attrs):
            raise ValueError("正文意外属性 "+str(attrs))

    def handle_endtag(self, tag):
        if tag in ("code","pre"):
            self.in_code=False
        if tag in ("p","h1","h2","li","td","th"):
            self.text.append(" ")

    def handle_data(self,s):
        if not self.in_code:
            self.text.append(s)


def render_body(job):
    page, body, links, originals = job
    file=ROOT/page["name"]
    body=body.replace("(**)","(∗∗)").replace("(*)","(∗)")
    html=pandoc(body)
    html=re.sub(r'(<h[1-6]) id="[^"]*"',r'\1',html)
    if Counter(TOKEN.findall(html))!=Counter(TOKEN.findall(body)):
        raise ValueError(f"{file.name} 公式位置有遗漏")
    seen=0
    def ref(m):
        nonlocal seen
        seen+=1
        href=unescape(m[1])
        if href.startswith("https://"):
            return m[0]+' rel="noreferrer noopener" target="_blank"'
        if ":" in href or "#" in href:
            raise ValueError(f"{file.name} 意外链接 {href}")
        dest=(file.parent/unquote(href)).resolve()
        if dest==OUTPUT:
            return 'href="#lab"'
        if not dest.is_file() or not dest.is_relative_to(LAB.parent):
            raise ValueError(f"{file.name} 链接目标无效 {href}")
        if dest in links:
            return 'href="#'+links[dest]+'"'
        local=os.path.relpath(dest,ROOT).replace(os.sep,"/")
        if not re.fullmatch(r'[A-Za-z0-9_./-]+',local):
            raise ValueError("不支持的路径 "+local)
        return 'href="'+local+'" target="_blank" rel="noopener"'
    html=re.sub(r'href="([^"]+)"',ref,html)
    expected=len(re.findall(r'\[[^]\n]+\]\([^()\n]+\)',body))
    if seen!=expected:
        raise ValueError(f"{file.name} 链接数有出入 {seen}/{expected}")
    # CommonMark 在中西文标点相邻时有时留下行内的成对强调记号。
    html=re.sub(r'\*\*([^*\n<>]+)\*\*',r'<strong>\1</strong>',html)
    check=BodyCheck()
    check.feed(html)
    check.close()
    if check.counts["h1"]!=1:
        raise ValueError(file.name+" 一级标题错误")
    scan="".join(check.text)
    if "**" in scan or "](" in scan or "$" in scan:
        spot=re.search(r'.{0,30}(?:\*\*|\]\(|\$).{0,32}',scan)
        raise ValueError(str(file.name)+" 遗留 Markdown "+str(spot))
    original=lambda m:originals[int(m[1])].strip("$").strip()
    scan=" ".join(TOKEN.sub(original,scan).split())
    return dict(**page,html=html,search=scan,links=seen,tables=check.counts["table"],
                count=len(TOKEN.findall(html)))


def ratio(x):
    return [str(x.numerator),str(x.denominator)]


def recipes():
    rows={}
    for tier in (3,4,5):
        for q,s in sorted(orders.FIXED):
            row=[]
            for labels in orders.terms(q,s,tier):
                v,powers,poly=orders.fixed_data(q,labels)
                moving=0
                if q==1 and not labels:
                    moving=1
                elif q==2:
                    moving={("1",):2,("4/√10",)+("√10",)*3:3,("√10",)*6:4}.get(labels,0)
                row.append([v,labels,list(map(ratio,powers)),poly,moving])
            rows[f"{tier}.{q}.{s}"]=row
    family=[]
    for f in FAMILIES:
        family.append([f.a,f.b,f.c,f.main,f.tail])
    return dict(rows=rows,caps=[list(map(ratio,orders.LIMIT)),list(map(ratio,orders.LIMIT_HIGH))],
                family=family)


def data():
    source=manifest()
    links={(ROOT/p["name"]).resolve():p["key"] for p in source}
    originals=[]
    positions={}
    jobs=[]
    def repl(m):
        if not m[1]:
            return m[0]
        token=m[1]
        if token not in positions:
            positions[token]=len(originals)
            originals.append(token)
        return "ZQFORM"+str(positions[token])+"QZ"
    for page in source:
        t=pandoc_markdown((ROOT/page["name"]).read_text("utf8"))
        if "$" in MATH.sub("",t) or TOKEN.search(t):
            raise ValueError(page["name"]+" 未配对的公式符号")
        jobs.append((page,MATH.sub(repl,t),links,originals))
    with ThreadPoolExecutor(max_workers=4) as pool:
        mathjob=pool.submit(render_math,originals)
        pages=list(pool.map(render_body,jobs))
        math=mathjob.result()
    return dict(pages=pages,formula=math,tables=recipes())


def source_digest():
    """Identify the articles, programs and templates used by this edition."""
    files = [ROOT / row["name"] for row in manifest()]
    files += [ROOT / f for f in ("orders.py", "triple.py", "verify.py")]
    files += [HERE / f for f in ("build.py", "book.html", "calculator.js", "app.js")]
    files.append(LAB / "math_ai/theory/prices.py")
    digest = hashlib.sha256()
    for f in sorted(files, key=lambda f: f.relative_to(ROOT.parent).as_posix()):
        digest.update(f.relative_to(ROOT.parent).as_posix().encode() + b"\0")
        digest.update(f.read_bytes().replace(b"\r\n", b"\n") + b"\0")
    return digest.hexdigest()


def check_sources():
    stamp = '<meta name="source-digest" content="' + source_digest() + '">'
    if not OUTPUT.is_file() or stamp not in OUTPUT.read_text("utf8")[:1024]:
        raise SystemExit("The higher-products reader needs rebuilding. Run reader/build.py.")
    print(f"Higher products: {len(manifest())} articles. Source digest verified.")


def compile_book():
    content=data()
    js=(HERE/"calculator.js").read_text("utf8")+"\n"+(HERE/"app.js").read_text("utf8")
    if re.search(r"</script\b",js,re.I):
        raise ValueError("脚本中不应出现结束标签")
    source=(HERE/"book.html").read_text("utf8")
    raw=json.dumps(content,ensure_ascii=False,separators=(",",":")).replace("</",r"<\/")
    if source.count("@@DATA@@")!=1 or source.count("@@SCRIPT@@")!=1:
        raise ValueError("页面模板缺少占位符")
    source=source.replace("@@DIGEST@@",source_digest())
    html=source.replace("@@SCRIPT@@",js).replace("@@DATA@@",raw)
    info=content["pages"]
    print(f"{len(info)} 篇，{sum(p['count'] for p in info)} 个公式，"
          f"{len(content['formula'])} 种公式，{sum(p['links'] for p in info)} 个链接，"
          f"{sum(p['tables'] for p in info)} 张表，{len(html.encode()):,} 字节。")
    return html.encode()


def main():
    orders.output_encoding()
    cli=argparse.ArgumentParser(description=__doc__)
    modes=cli.add_mutually_exclusive_group()
    modes.add_argument("--sources",action="store_true",help="Check the source digest without Pandoc.")
    modes.add_argument("--check",action="store_true",help="只比较已生成的读本")
    args=cli.parse_args()
    if args.sources:
        check_sources()
        return
    encoded=compile_book()
    if args.check:
        if not OUTPUT.is_file() or OUTPUT.read_bytes()!=encoded:
            raise SystemExit("读本与当前正文不一致，须重建。")
        print("读本与当前正文一致。")
    else:
        OUTPUT.write_bytes(encoded)
        print("写入",OUTPUT)


if __name__=="__main__":
    main()
