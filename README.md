# pdb2pdf

Historical R&D tool (≈2006–2007) that draws 2D PDF diagrams of RNA structural
graphs from PDB models: backbone, pairings, stackings, optional secondary-structure
filtering, NAVIEW layout, and motif coloring.

Thesis / lab research code, published as a reproducible artifact — not a modern product.

## Build (macOS and Linux)

Requirements: `git`, `curl`, `cmake`, a C/C++ toolchain (`gcc`/`g++` or Apple Clang), `make`, `python3`, `perl`.

```bash
git clone https://github.com/romainriviere/pdb2pdf.git
cd pdb2pdf
make deps    # PDFlib Lite + mccore + nauty 2.2 → ./deps and ./nauty22
make
./pdb2pdf -H
```

`make deps` downloads and compiles:

| Dependency | Source | Notes |
|---|---|---|
| **PDFlib Lite** 7.0.5p3 | [Distrotech/PDFlib-Lite](https://github.com/Distrotech/PDFlib-Lite) | Freeware under PDFlib Lite terms (not the commercial PDFlib) |
| **mccore** 2.0.0 | [major-lab/mccore](https://github.com/major-lab/mccore) | Latest public release (2017); small compiler patches applied |
| **nauty** 2.2 | historical tarball (Internet Archive) | API expected by `Gor.cc`; rebuilt for the host arch |

Rebuild a single dep by removing its install artifact, e.g. `rm deps/lib/libpdf* && make deps`.

## Usage

```bash
./pdb2pdf -i examples/1JJ2.pdb -o /tmp/1JJ2.pdf -c examples/1JJ2_good.coord -a -b
```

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

Note: `examples/1JJ2.coord` uses comma decimals; prefer `examples/1JJ2_good.coord`.

## Repository layout

- Application: `pdb2pdf.cc`, `Gor.*`, `color.*`, `naview.c`
- `cliquer/` — clique search (GPL)
- `scripts/build-deps.sh` — dependency bootstrap
- `patches/` — patches applied by `make deps`
- `deps/include/` — mccore headers (libraries built locally, not committed)
- `examples/` — PDB, coordinates, colors, sample PDFs

## License

Application code: see `LICENSE`. Third-party terms: `NOTICE`.
Do not commit PDFlib / mccore binaries into a public fork unless their licenses allow it.
