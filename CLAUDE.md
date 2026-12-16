# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

A collection of XeLaTeX building blocks used to compile several books, papers and technical reports. Each top-level directory is a document project (e.g. `abcstat/`, `trigsys/`, `abcdsp/`, `2015ssp/`); nearly all content lives in the shared `common/` tree and is pulled in by each project's `main.tex`. Most active work is in `abcstat/` ("A Book Concerning Statistical Signal Processing") and `trigsys/` ("Trigonometric Systems"). `trigsys/CLAUDE.md` has project-specific notes.

## Build

`make` is Borland make (`bcc102\bin\make.exe`), so makefiles use cmd.exe syntax (`copy /y`, `del`, `cd ..\x`) and tab/space-indented recipes. Run from inside a project directory:

| Command      | Effect |
|--------------|--------|
| `make`       | Incremental build to `<project>.pdf` |
| `make new`   | `make clean` then `make` |
| `make xdv`   | Rebuild `mainx.xdv` only |
| `make pdf`   | Rebuild PDF via a fresh `.xdv` |
| `make clean` | Delete `mainx.*`, `*.aux`, `*.idx`, `*.ind` |

Pipeline: `main.tex` is copied to `mainx.tex` (never edit `mainx.*`), the three index files are seeded with a dummy entry, then `xelatex -no-pdf` → `bibtex` → `makeindex` ×3 → `xelatex` ×2 → `xdvipdfmx -p a4` → copy `mainx.pdf` to `<project>.pdf`. Check `mainx.log` (and `*.ilg` for makeindex errors) for warnings. The makefile's `FILE_SRC`/`FILE_STY`/`FILE_BIB` lists are only dependency triggers; when a build doesn't pick up a change in a `common/` file not listed there, use `make new`.

There are no tests or linters; "verification" means a clean `make new` and an inspection of `mainx.log`.

For a faster partial build, uncomment an `\includeonly{...}` line at the top of `main.tex`.

## Architecture

- **`<project>/main.tex`** — document root: class, `\usepackage{../common/sty/...}` list, `\dochas{...}` switches, then `\include{front}` and `\include{../common/<chapter>}` per part. `front.tex` holds title/TOC/symbol-list front matter.
- **`common/*.tex`** — chapter files shared across books; editing one affects every project that includes it. Subtrees (`common/math/`, `common/wavelets/`, `common/dsp/`, …) hold further chapters and graphics.
- **`common/sty/`** — shared packages. Load order matters: `packages` → `switches` (before `fonts`, for the `zhs` switch) → `fonts` → `dan` → `colors_*` → `math` → `wavelets` → *layout* → `defaults`. The layout file differs per project: `abcstat` uses `xsd.sty`, `trigsys` uses `report.sty` — geometry/header/footer fixes go in the one the project loads. `math.sty` holds most math macros.
- **`common/bib/*.bib`** — BibTeX databases (natbib). Citation macros such as `\citer`, `\citerc`, `\citerppc` are defined in `common/sty/dan.sty` and also write `\index[xref]` entries.
- **Conditional content (`switches.sty`)** — every chapter flag is a boolean declared with `\newboolean{...}` in `switches.sty`; `main.tex` turns it on with `\dochas{name}`. Chapters use `\ifdochas{name}{...}`, `\ifdochasni{name}{...}` (prints "not included in this text"), and `\ifDocHasCommonInclude{name}` (conditional `\include{../common/name}`). A new flag must be declared in `switches.sty` before `\dochas` can set it.
- **Three indices** via `imakeidx`: general (`mainx.idx`), references (`xref.idx`), symbols (`xsym.idx`). Macros used inside `\index{...}` that contain `\!` or other fragile content must be defined with `\DeclareRobustCommand` (not `\newcommand`), or makeindex sees a bare `!` level separator and the build fails with `Missing $ inserted`.
- **Local `.fd` overrides** (e.g. `abcstat/Ustmry.fd`) sit in the project directory because XeLaTeX searches the build directory first.
- **Session write-ups** on shared `common/` files ( e.g. chapter audits ) go in `Docs/AI/YYYY-MM-DD_<topic>.md` at the repo root; write-ups about a single book go in `<project>/Docs/AI/`.

## Version control gotchas

`.gitignore` is broad: it ignores `main.*`, `**/front.*`, `**frontcover*`, the root `makefile`, all PDFs/images, and many whole project directories (including `trigsys/`, `abcdsp/`, `msd*/`). So edits to `main.tex`, `front.tex` and most project directories are **not tracked by git**; `git status` will not show them. Check with `git check-ignore -v <path>` before assuming a change is versioned.

## Editing notes

- Files use CRLF line endings. `sed -i` in Git Bash does not edit CRLF files reliably; use Python with `'rb'`/`'wb'` file modes.
- Use `[ht]` rather than bare `[h]` float specifiers.
- Many `\ref` targets are defined in chapters a given book does not include (e.g. `topology.tex`, `measure.tex`, `seq.tex`); those undefined-reference warnings are expected.
