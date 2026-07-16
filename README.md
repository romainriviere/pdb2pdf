# pdb2pdf

Historical R&D tool (≈2006–2007) that draws 2D PDF diagrams of RNA structural
graphs from PDB models: backbone, pairings, stackings, optional secondary-structure
filtering, NAVIEW layout, and motif coloring.

This is thesis / lab research code, not a modern product. It is published
mainly as a reproducible artifact of that work.

## What it does

```
PDB (via mccore) → annotate GraphModel → layout → PDF (via PDFlib)
```

Useful options (see `./pdb2pdf -H` after build):

| Flag | Role |
|------|------|
| `-i` / `-o` | input PDB / output PDF |
| `-c` | external 2D coordinates |
| `-n` | NAVIEW layout |
| `-d` | secondary-structure oriented drawing |
| `-p` | color / motif file |
| `-s` | simple pairing/stacking glyphs |
| `-b` | draw nucleotide letters |
| `-l` | group models by canonical graph labels |

## Build requirements

- C/C++ toolchain (originally macOS + `g++`, `-std=gnu++14`)
- **mccore** (headers are vendored under `deps/include`; you still need a matching library)
- **PDFlib** (not redistributed here — proprietary)
- **nauty** (headers + `libnauty` under `nauty22/`)
- **Cliquer** (source under `cliquer/`, built by the Makefile)

Typical local layout expected by the Makefile:

```
deps/include/   # mccore (+ your PDFlib headers)
deps/lib/       # libpdf…
deps/lib64/     # libmccore…
nauty22/        # libnauty.a + headers
```

Then:

```bash
make
./pdb2pdf -H
```

Example (after placing libraries):

```bash
./pdb2pdf -i examples/1JJ2.pdb -o /tmp/1JJ2.pdf -c examples/1JJ2_good.coord -a -b
```

Note: `examples/1JJ2.coord` uses comma decimals; prefer `examples/1JJ2_good.coord`
(point decimals) with the stock parser.

## Repository contents

- `pdb2pdf.cc`, `Gor.*`, `color.*`, `naview.c` — application sources
- `cliquer/` — clique search (GPL)
- `nauty22/` — nauty headers / static library as used historically
- `deps/include/` — mccore headers only
- `examples/` — PDB, coordinate, color files and sample PDFs
- `NOTICE` — third-party copyright notes

## License / redistribution

Application copyright remains with the original authors / laboratory.
Third-party terms are summarized in `NOTICE`. **Do not** add PDFlib binaries
to a public repository unless you have redistributable rights.

## Status

Snapshot prepared for archival / public GitHub upload. Expect a macOS-oriented
Makefile and research-era code style. Contributions that only polish packaging
are welcome; scientific edge cases (modified bases, dense tertiary contacts,
mismatched coordinate files) are inherent to the original design.
