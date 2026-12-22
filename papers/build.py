"""Rebuild the papers from their TeX sources with pdfLaTeX."""
from argparse import ArgumentParser
from pathlib import Path
import re
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "build"


def compile_paper(source, engine):
    command = [*engine, "-no-shell-escape", "-interaction=nonstopmode",
               "-file-line-error", "-halt-on-error", "-output-directory=build",
               source.name]
    for _ in range(2):
        work = subprocess.run(command, cwd=ROOT, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT)
        if work.returncode:
            sys.stderr.buffer.write(work.stdout)
            raise SystemExit(work.returncode)
    log = (BUILD / source.with_suffix(".log").name).read_text(
        encoding="utf-8", errors="replace")
    bad = [line for line in log.splitlines()
           if re.search(r"Overfull \\[hv]box|(?:LaTeX|Package \S+|Class \S+) Warning:", line)
           and not line.startswith("Package epstopdf Warning: Shell escape")]
    if bad:
        raise SystemExit(f"{source.name}\n" + "\n".join(bad))
    pdf = BUILD / source.with_suffix(".pdf").name
    if not pdf.is_file() or not pdf.read_bytes().startswith(b"%PDF-"):
        raise SystemExit(f"No valid output from {source.name}")
    return pdf


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("numbers", metavar="ID", type=int, nargs="*",
                     help="Paper numbers to build (default: all)")
    cli.add_argument("--check", action="store_true",
                     help="Build in papers/build without replacing published files")
    args = cli.parse_args()
    sources = {int(p.name[:2]): p for p in sorted(ROOT.glob("[0-9][0-9]-*.tex"))}
    wanted = args.numbers or sorted(sources)
    if not wanted or any(i not in sources for i in wanted):
        cli.error(f"Choose paper numbers from {sorted(sources)}")
    exe = shutil.which("pdflatex")
    if not exe:
        cli.error("Please install pdfLaTeX and the packages in collatzpaper.sty.")
    engine = [exe]
    if b"miktex" in subprocess.check_output([exe, "--version"]).lower():
        engine.append("-disable-installer")
    BUILD.mkdir(exist_ok=True)
    outputs = []
    for i in wanted:
        print("Building", sources[i].name, flush=True)
        outputs.append(compile_paper(sources[i], engine))
    if not args.check:
        for pdf in outputs:
            shutil.copyfile(pdf, ROOT / pdf.name)
    print("Built", len(outputs), "documents.")


if __name__ == "__main__":
    main()
