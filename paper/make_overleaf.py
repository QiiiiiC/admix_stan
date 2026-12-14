#!/usr/bin/env python3
"""Flatten the paper into one file for Overleaf: overleaf/{main.tex, references.bib, figures/} and overleaf.zip.

    python3 make_overleaf.py

main.tex gets the preamble and every section inlined (no \\input left); comments that point at
repository paths are dropped; only the figures the paper uses are copied.  The sectioned source
in this folder stays the master: rerun this after editing it.
"""
from pathlib import Path
import re
import shutil

HERE = Path(__file__).resolve().parent


def body(path):
    keep = [l for l in (HERE / path).read_text().splitlines()
            if not l.startswith("% !TEX root") and not re.match(r"\s*% (figures/\S+ <- |numbers: )", l)]
    return "\n".join(keep).strip("\n")


def main():
    out = HERE / "overleaf"
    shutil.rmtree(out, ignore_errors=True)
    (out / "figures").mkdir(parents=True)
    text = (HERE / "main.tex").read_text().replace(
        "%  Compiler: pdfLaTeX, bibliography: Biber (latexmk; output in build/)",
        "%  Compiler: pdfLaTeX, bibliography: Biber (Overleaf defaults)\n"
        "%  Everything is in this file; figures are in figures/, references in references.bib")
    text = re.sub(r"\\input\{([^}]+)\}", lambda m: "\n" + body(m.group(1) + ".tex") + "\n", text)
    assert "\\input{" not in text
    (out / "main.tex").write_text(text)
    used = sorted(set(re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", text)))
    for f in used:
        shutil.copy(HERE / "figures" / f"{f}.png", out / "figures" / f"{f}.png")
    shutil.copy(HERE / "references.bib", out / "references.bib")
    (HERE / "overleaf.zip").unlink(missing_ok=True)
    shutil.make_archive(str(HERE / "overleaf"), "zip", out)
    print(f"{len(text.splitlines())} lines, {len(used)} figures -> {out} and overleaf.zip")


if __name__ == "__main__":
    main()
