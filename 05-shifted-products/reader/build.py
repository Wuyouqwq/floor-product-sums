"""Assemble the shifted-product manuscripts into one local, searchable book."""
from __future__ import annotations

import argparse
import base64
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
from html import unescape
import json
from pathlib import Path
import re
import shutil
import subprocess
from urllib.parse import quote, unquote

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REPO = ROOT.parent
BOOK = ROOT / "reader.html"
TEMPLATE = HERE / "book.html"
FRONT = {
    "README.md": "Overview · 首页",
    "results.md": "Main results · 总论",
    "proofs.md": "Proof guide · 证明目录",
    "reproduce.md": "Reproduce · 复算",
}
MARKDOWN = ("markdown+tex_math_dollars+tex_math_single_backslash+pipe_tables"
            "+gfm_auto_identifiers-implicit_header_references-smart-raw_html"
            "-raw_tex-implicit_figures-latex_macros")
FENCE = re.compile(r"(?ms)^([ \t]*)(`{3,}|~{3,})[^\n]*\n.*?^\1\2[ \t]*$")
LINK = re.compile(r'href="([^"]*)"')
IDS = re.compile(r' id="([^"]+)"')
PAYLOAD = re.compile(r'<script id="library" type="application/octet-stream">([^<]+)</script>')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def key(path):
    return path.relative_to(ROOT).as_posix()


def inputs():
    papers = sorted(p for directory in ("forward", "inverse")
                    for p in (ROOT / directory).rglob("*")
                    if p.is_file() and p.suffix in {".md", ".py", ".cs"})
    return [ROOT / p for p in FRONT] + papers


def digest():
    h = hashlib.sha256()
    for path in [*inputs(), Path(__file__).resolve(), TEMPLATE]:
        h.update(key(path).encode() + b"\0" + hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).digest())
    return h.hexdigest()


def index(files):
    """The proof guide is the only chapter manifest."""
    chapters = []
    entries = []
    labels = {}
    guide = (ROOT / "proofs.md").read_text(encoding="utf8")
    for line in guide.splitlines():
        section = re.fullmatch(r"## (\d+)\. (.+)", line)
        if section:
            require(int(section[1]) == len(chapters)+1, line)
            chapters.append([section[2], []])
        if not chapters or not line.startswith("- **"):
            continue
        group = re.search(r"^- \*\*(.*?)\*\*", line)[1]
        links = re.findall(r"\[([^\]]+)\]\(((?:inverse|forward)/[^)]+\.md)\)", line)
        require(links, "Unlinked entry in proof guide: " + line)
        chapters[-1][1].append([group, [path for _, path in links]])
        for label, path in links:
            entries.append(path)
            labels[path] = label
    expected = {p for p in files if p.endswith(".md") and p not in FRONT}
    duplicates = [k for k, n in Counter(entries).items() if n != 1]
    require(not duplicates and set(entries) == expected,
            ("Update proofs.md", "missing", sorted(expected-set(entries)),
             "obsolete", sorted(set(entries)-expected), "duplicate", duplicates))
    return chapters, labels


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
        r"|^(?P<pad> {2,3})\$`\\displaystyle (?P<display>[^`\n]+)`\$$"
        r"|\$`(?P<inline>[^`\n]+)`\$",
        convert, text,
    )


def tex_compatibility(raw):
    """Preserve equation numbers and translate TeX shorthand for texmath."""
    def prose(t):
        t = re.sub(r"\{\\rm\s+([^{}]+)\}", r"{\\mathrm{\1}}", t)
        t = t.replace(r"\rm high}", r"\mathrm{high}}")
        t = t.replace(r"\cal D", r"\mathcal{D}").replace(r"\bf1", r"\mathbf{1}")
        t = t.replace(r"\tbinom", r"\binom").replace(r"\hspace{12mm}", r"\qquad")
        t = re.sub(r"\\tag\s*\{([\d.a-zA-Z*+-]+)\}", r"\\qquad\\text{(\1)}", t)
        # A closed-open interval at the start of a row is not a row spacing option.
        t = re.sub(r"(?<=\\\\)\n\[", "\n{}[", t)
        return t

    last = 0
    out = []
    for match in FENCE.finditer(raw):
        out.extend((prose(raw[last:match.start()]), match[0]))
        last = match.end()
    return "".join(out) + prose(raw[last:])


def render(pandoc, path, raw):
    result = subprocess.run(
        [pandoc, "--from="+MARKDOWN, "--to=html5", "--mathml",
         "--wrap=none", "--syntax-highlighting=none"],
        input=tex_compatibility(pandoc_markdown(raw)).encode("utf8"), capture_output=True)
    warnings = result.stderr.decode("utf8", errors="replace")
    require(not result.returncode and not warnings.strip(), f"{path}\n{warnings[:1600]}")
    body = result.stdout.decode("utf8").replace("\r\n", "\n")
    require(body.startswith("<h1 ") and "<script" not in body.lower(), path)
    require('class="math inline"' not in body and 'class="math display"' not in body, path)
    plain = re.sub(r"<(code|pre|math)\b[^>]*>.*?</\1>", "", body, flags=re.S)
    plain = re.sub(r"<[^>]+>", "", plain)
    stray = re.search(r".{0,50}(?:\$|\\[A-Za-z]{2,}|\\[\[\]]).{0,40}", plain)
    require(not stray, (path, "unrendered TeX", stray and stray[0]))
    return body


def fix_links(file, body, pages):
    def fix(match):
        dest = unescape(match[1])
        if dest.startswith(("https://", "http://")):
            return 'target="_blank" rel="noopener noreferrer" ' + match[0]
        part, _, section = unquote(dest).partition("#")
        origin = ROOT / file
        path = (origin.parent / part).resolve() if part else origin
        require(path.is_relative_to(REPO), (file, dest))
        if path == BOOK:
            return 'href="#/README.md"'
        require(path.exists(), (file, "missing file", dest))
        if path.is_dir() and (path / "README.md").is_file():
            path = path / "README.md"
        tail = "@" + quote(section) if section else ""
        if path.is_relative_to(ROOT) and key(path) in pages:
            return 'href="#/' + quote(key(path)) + tail + '"'
        if path.is_relative_to(ROOT):
            require(path == Path(__file__).resolve() or path.is_dir(),
                    (file, "source not in book", path))
        url = quote(path.relative_to(REPO).as_posix())
        if section:
            url += "#" + quote(section)
        return 'target="_blank" rel="noopener" href="../' + url + '"'

    body = LINK.sub(fix, body)
    return body.replace("<table", '<div class="table-scroll"><table').replace("</table>", "</table></div>")


def verify(data):
    require(data["sha"] == digest(), "Sources changed. Rebuild reader.html.")
    pages = data["pages"]
    chapters, labels = index(pages)
    require(data["chapters"] == chapters and set(pages) == {key(p) for p in inputs()}, "Contents changed")
    ids = {k: set(IDS.findall(page.get("html", ""))) for k, page in pages.items()}
    errors = []
    for path, page in pages.items():
        require(page["source"] == (ROOT / path).read_text("utf8"), path)
        if path.endswith(".md"):
            require(page["html"] and page["label"] == (FRONT.get(path) or labels[path]), path)
        for link in LINK.findall(page.get("html", "")):
            if link.startswith("#/"):
                dest, _, section = unquote(link[2:]).partition("@")
                if dest not in pages or (section and section not in ids[dest]):
                    errors.append((path, dest, section))
            elif not link.startswith(("http://", "https://")):
                file = (ROOT / unquote(link.partition("#")[0])).resolve()
                require(file.is_relative_to(REPO) and file.exists(), (path, file))
    require(not errors, ("broken destinations", errors))
    articles = sum(1 for p in pages if p.endswith(".md"))
    formulas = sum(p.get("html", "").count("<math ") for p in pages.values())
    links = sum(len(LINK.findall(p.get("html", ""))) for p in pages.values())
    return f"{articles} articles, {len(pages)-articles} source files, {formulas:,} formulas, {links:,} links"


def assemble(pandoc):
    checksum = digest()
    files = inputs()
    chapters, labels = index([key(p) for p in files])
    labels.update(FRONT)

    def page(path):
        raw = path.read_text("utf8")
        k = key(path)
        if path.suffix != ".md":
            return k, dict(label=path.name, source=raw)
        return k, dict(label=labels[k], source=raw, html=render(pandoc, k, raw))

    with ThreadPoolExecutor(max_workers=4) as pool:
        pages = dict(pool.map(page, files))
    for k, item in pages.items():
        if "html" in item:
            item["html"] = fix_links(k, item["html"], pages)
    data = dict(sha=checksum, front=list(FRONT), chapters=chapters, pages=pages)
    verify(data)
    return data


def check_document(doc):
    match = PAYLOAD.search(doc)
    require(match and doc.count('id="library"') == 1, "Missing book data")
    require(doc == TEMPLATE.read_text("utf8").replace("@@LIBRARY@@", match[1]), "Template changed")
    data = json.loads(gzip.decompress(base64.b64decode(match[1], validate=True)))
    if node := shutil.which("node"):
        code = doc.rsplit("<script>", 1)[1].split("</script>", 1)[0]
        subprocess.run([node, "--check", "-"], input=code.encode("utf8"), check=True)
    return verify(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="validate the existing offline book")
    parser.add_argument("--pandoc", help="Pandoc executable (3.9 recommended)")
    args = parser.parse_args()
    if args.check:
        print(check_document(BOOK.read_text("utf8")))
        return
    pandoc = args.pandoc or shutil.which("pandoc")
    if not pandoc:
        local = REPO / "lab" / "build" / "counts-reader" / "pandoc.exe"
        if not local.is_file():
            parser.error("Pandoc is needed for rebuilding. Supply --pandoc PATH.")
        pandoc = str(local)
    payload = json.dumps(assemble(pandoc), ensure_ascii=False, separators=(",", ":"))
    compressed = base64.b64encode(gzip.compress(payload.encode("utf8"), compresslevel=7, mtime=0))
    doc = TEMPLATE.read_text("utf8").replace("@@LIBRARY@@", compressed.decode("ascii"))
    report = check_document(doc)
    pending = BOOK.with_suffix(".html.new")
    with pending.open("x", encoding="utf8", newline="\n") as stream:
        stream.write(doc)
    pending.replace(BOOK)
    print(f"{report}. {BOOK.name} is {BOOK.stat().st_size:,} bytes.")


if __name__ == "__main__":
    main()
