#!/usr/bin/env bash
# Build third-party dependencies for pdb2pdf on macOS and Linux.
# Usage: from repo root:  ./scripts/build-deps.sh
#        or:              make deps
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DEPS="$ROOT/deps"
BUILD="$ROOT/.deps-build"
PATCHES="$ROOT/patches"
JOBS="$(command -v nproc >/dev/null && nproc || sysctl -n hw.ncpu 2>/dev/null || echo 2)"
OS="$(uname -s)"
ARCH="$(uname -m)"

MCCORE_REPO="${MCCORE_REPO:-https://github.com/major-lab/mccore.git}"
MCCORE_REF="${MCCORE_REF:-675ec9e}"
PDFLIB_REPO="${PDFLIB_REPO:-https://github.com/Distrotech/PDFlib-Lite.git}"
PDFLIB_REF="${PDFLIB_REF:-master}"
# Internet Archive sometimes serves an uncompressed .tar despite the .gz name.
NAUTY22_URL="${NAUTY22_URL:-https://web.archive.org/web/20080214120000if_/http://cs.anu.edu.au/~bdm/nauty/nauty22.tar.gz}"

log() { printf '==> %s\n' "$*"; }
need() { command -v "$1" >/dev/null || { echo "missing required tool: $1" >&2; exit 1; }; }

need git
need curl
need make
need cmake
need cc
need c++

# Volume mounts (Docker, etc.) often trigger Git "dubious ownership".
git_safe() { command git -c safe.directory='*' "$@"; }

mkdir -p "$DEPS/include" "$DEPS/lib" "$DEPS/lib64" "$DEPS/bin" "$BUILD"

# ---------------------------------------------------------------------------
# PDFlib Lite 7.0.5p3
# ---------------------------------------------------------------------------
build_pdflib() {
  if [[ -f "$DEPS/include/pdflib.h" && -e "$DEPS/lib/libpdf.a" ]]; then
    log "PDFlib already installed in deps/ — skip (rm deps/lib/libpdf* to rebuild)"
    return
  fi

  log "Fetching PDFlib Lite ($PDFLIB_REPO)"
  rm -rf "$BUILD/PDFlib-Lite"
  git_safe clone --depth 1 --branch "$PDFLIB_REF" "$PDFLIB_REPO" "$BUILD/PDFlib-Lite"
  cd "$BUILD/PDFlib-Lite"

  # Apple Silicon: treat arm64 like other Apple CPUs in platform detection.
  python3 - <<'PY'
from pathlib import Path
p = Path("libs/pdcore/pc_config.h")
t = p.read_text()
old = "defined(__APPLE__) && (defined(__ppc__) || \\"
new = "defined(__APPLE__) && (defined(__ppc__) || defined(__arm64__) || defined(__aarch64__) || \\"
if old in t and "defined(__arm64__)" not in t:
    p.write_text(t.replace(old, new, 1))
    print("patched pc_config.h for arm64")
else:
    print("pc_config.h: no change needed")
PY

  # Modern macOS no longer ships Carbon <fp.h>.
  python3 - <<'PY'
from pathlib import Path
p = Path("libs/png/pngconf.h")
t = p.read_text()
old = "#      include <fp.h>"
new = "/* patched: fp.h removed on modern macOS */\n#      include <math.h>"
if old in t:
    p.write_text(t.replace(old, new, 1))
    print("patched pngconf.h")
else:
    print("pngconf.h: no change needed")
PY

  log "Configuring PDFlib Lite → $DEPS"
  ./configure --prefix="$DEPS"
  make -j"$JOBS"
  make install
  log "PDFlib Lite installed"
}

# ---------------------------------------------------------------------------
# mccore 2.0.0 (latest public release from major-lab)
# ---------------------------------------------------------------------------
build_mccore() {
  if ls "$DEPS"/lib*/libmccore* >/dev/null 2>&1; then
    log "mccore already installed in deps/ — skip (rm deps/lib*/libmccore* to rebuild)"
    return
  fi

  log "Fetching mccore ($MCCORE_REPO @ $MCCORE_REF)"
  rm -rf "$BUILD/mccore"
  git_safe clone "$MCCORE_REPO" "$BUILD/mccore"
  cd "$BUILD/mccore"
  git_safe checkout -q "$MCCORE_REF"

  if [[ -f "$PATCHES/mccore-modern-compilers.patch" ]]; then
    log "Applying mccore modern-compiler patches"
    git_safe apply "$PATCHES/mccore-modern-compilers.patch"
  fi

  rm -rf build
  mkdir build && cd build
  cmake \
    -DCMAKE_INSTALL_PREFIX="$DEPS" \
    -DHANDLE_GCC_VAR=OFF \
    -DCMAKE_CXX_FLAGS="-Wno-deprecated -Wno-write-strings -Wno-error -fpermissive -std=gnu++14" \
    ..
  make -j"$JOBS"
  make install

  # Normalize include layout expected by historical code.
  if [[ -d "$DEPS/include/mccore-2.0.0" ]]; then
    if [[ -L "$DEPS/include/mccore" || ! -e "$DEPS/include/mccore" ]]; then
      ln -sfn mccore-2.0.0 "$DEPS/include/mccore"
    fi
  fi

  # Some CMake installs put the library in lib/, others in lib64/.
  # Expose it on both search paths used by the Makefile.
  shopt -s nullglob
  for f in "$DEPS"/lib/libmccore* "$DEPS"/lib64/libmccore*; do
    base="$(basename "$f")"
    dir="$(dirname "$f")"
    if [[ "$dir" == "$DEPS/lib" ]]; then
      [[ -e "$DEPS/lib64/$base" ]] || ln -sfn "../lib/$base" "$DEPS/lib64/$base"
    else
      [[ -e "$DEPS/lib/$base" ]] || ln -sfn "../lib64/$base" "$DEPS/lib/$base"
    fi
  done
  shopt -u nullglob

  log "mccore installed"
}

# ---------------------------------------------------------------------------
# nauty 2.2 (API expected by Gor.cc)
# ---------------------------------------------------------------------------
build_nauty() {
  local need_rebuild=0
  if [[ ! -f "$ROOT/nauty22/libnauty.a" ]]; then
    need_rebuild=1
  else
    # Rebuild if the archive does not match the host architecture.
    case "$OS-$ARCH" in
      Darwin-arm64|Darwin-aarch64)
        file "$ROOT/nauty22/libnauty.a" | grep -q arm64 || need_rebuild=1
        ;;
      Darwin-x86_64)
        file "$ROOT/nauty22/libnauty.a" | grep -Eq 'x86_64|i386' || need_rebuild=1
        ;;
      Linux-*)
        file "$ROOT/nauty22/libnauty.a" | grep -qi elf || need_rebuild=1
        ;;
    esac
  fi

  if [[ "$need_rebuild" -eq 0 ]]; then
    log "nauty22/libnauty.a looks usable — skip (rm it to rebuild)"
    return
  fi

  log "Fetching nauty 2.2"
  rm -rf "$BUILD/nauty22src"
  mkdir -p "$BUILD/nauty22src"
  curl -fsSL "$NAUTY22_URL" -o "$BUILD/nauty22.tar.gz"
  # Archive.org may serve uncompressed tar despite the .gz suffix.
  # --no-same-owner: required when extracting as root onto a mounted volume.
  if tar -tzf "$BUILD/nauty22.tar.gz" >/dev/null 2>&1; then
    tar --no-same-owner -xzf "$BUILD/nauty22.tar.gz" -C "$BUILD/nauty22src"
  elif tar -tf "$BUILD/nauty22.tar.gz" >/dev/null 2>&1; then
    tar --no-same-owner -xf "$BUILD/nauty22.tar.gz" -C "$BUILD/nauty22src"
  else
    echo "failed to unpack nauty archive from $NAUTY22_URL" >&2
    exit 1
  fi
  cd "$BUILD/nauty22src/nauty22"

  # configure often fails on modern compilers; set sizes manually then compile.
  python3 - <<'PY'
from pathlib import Path
p = Path("nauty.h")
t = p.read_text()
repls = {
    "#define SIZEOF_INT 0": "#define SIZEOF_INT 4",
    "#define SIZEOF_LONG 0": "#define SIZEOF_LONG 8",
    "#define SIZEOF_LONG_LONG 0": "#define SIZEOF_LONG_LONG 8",
    "#define SIZEOF_POINTER 0": "#define SIZEOF_POINTER 8",
}
for a, b in repls.items():
    if a in t:
        t = t.replace(a, b)
p.write_text(t)
print("patched nauty.h SIZEOF_*")
PY

  # Avoid clash with POSIX getline on modern libc.
  perl -pi -e 's/\bgetline\b/nauty_getline/g' gtools.c gtools.h

  CFLAGS="${CFLAGS:--O2 -Wno-implicit-int -Wno-implicit-function-declaration -Wno-deprecated-non-prototype}"
  for src in nauty.c nautil.c naugraph.c naututil.c nautinv.c rng.c gtools.c; do
    log "cc $src"
    cc $CFLAGS -c "$src"
  done
  rm -f libnauty.a
  ar rcs libnauty.a nauty.o nautil.o naugraph.o naututil.o nautinv.o rng.o gtools.o

  mkdir -p "$ROOT/nauty22"
  # Keep historical linux32 binaries aside if present.
  if [[ -f "$ROOT/nauty22/libnauty.a" ]]; then
    mkdir -p "$ROOT/nauty22/prev-backup"
    mv "$ROOT/nauty22/libnauty.a" "$ROOT/nauty22/prev-backup/" 2>/dev/null || true
  fi
  cp libnauty.a nauty.h naututil.h gtools.h "$ROOT/nauty22/"
  log "nauty22 installed ($OS $ARCH)"
}

log "Building deps for $OS/$ARCH into $DEPS"
build_pdflib
build_mccore
build_nauty

log "Done. Next: make"
echo
echo "Quick check:"
ls -la "$DEPS/include/pdflib.h" "$DEPS/lib"/libpdf* "$ROOT/nauty22/libnauty.a" 2>/dev/null || true
ls -la "$DEPS"/lib*/libmccore* 2>/dev/null || true
