# pdb2pdf — macOS and Linux
#
# First time (or after clone):
#   make deps
#   make
#
# deps builds PDFlib Lite, mccore, and nauty22 into ./deps and ./nauty22.

GCC ?= g++
CC  ?= gcc
DEPS = ./deps
OPT = -O3 -g -std=gnu++14 -Wno-deprecated-declarations -fpermissive
COPT = -O3 -g
INCLUDES = -I$(DEPS)/include -I.
DEFINES = -DENABLE_LONG_OPTIONS
PROG = pdb2pdf

UNAME_S := $(shell uname -s)

LDFLAGS = -L./nauty22 -L$(DEPS)/lib -L$(DEPS)/lib64
LIBS = -lnauty -lmccore -lpdf -lz -lm

ifeq ($(UNAME_S),Darwin)
  LDFLAGS += -Wl,-rpath,@loader_path/deps/lib -Wl,-rpath,@loader_path/deps/lib64
  LIBS += -framework ApplicationServices
else
  # $$ORIGIN so the binary finds deps next to itself at runtime.
  LDFLAGS += -Wl,-rpath,'$$ORIGIN/deps/lib' -Wl,-rpath,'$$ORIGIN/deps/lib64'
endif

.PHONY: all deps clean distclean naview color Gor

all: $(PROG)

deps:
	./scripts/build-deps.sh

naview: naview.c
	$(GCC) $(OPT) -c naview.c

color: color.cc
	$(GCC) $(OPT) $(DEFINES) $(INCLUDES) -c color.cc

Gor: Gor.cc
	$(GCC) $(OPT) $(DEFINES) $(INCLUDES) -c Gor.cc

$(PROG): $(PROG).cc naview color Gor
	cd cliquer/ && $(MAKE)
	$(GCC) cliquer/reorder.o cliquer/cliquer.o cliquer/graph.o Gor.o naview.o color.o $(PROG).cc \
		-o $(PROG) $(OPT) $(DEFINES) $(INCLUDES) $(LDFLAGS) $(LIBS)
ifeq ($(UNAME_S),Darwin)
	install_name_tool -change libmccore.2.0.0.dylib @rpath/libmccore.2.0.0.dylib $(PROG) 2>/dev/null || true
	install_name_tool -change libpdf.6.dylib @rpath/libpdf.6.dylib $(PROG) 2>/dev/null || true
endif

clean:
	rm -f $(PROG) naview.o Gor.o color.o
	cd cliquer/ && $(MAKE) clean

distclean: clean
	rm -rf .deps-build
	rm -f $(DEPS)/lib/libpdf* $(DEPS)/lib/libmccore* $(DEPS)/lib64/libmccore*
	rm -f $(DEPS)/include/pdflib.h
	rm -f nauty22/libnauty.a
