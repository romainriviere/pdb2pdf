GCC = g++
DEPS = ./deps
OPT = -O3 -g -std=gnu++14 -Wno-deprecated-declarations -Wno-writable-strings -fpermissive
INCLUDES = -I$(DEPS)/include -I.
LDFLAGS = -L./nauty22 -L$(DEPS)/lib -L$(DEPS)/lib64 \
	-Wl,-rpath,@loader_path/deps/lib -Wl,-rpath,@loader_path/deps/lib64
LIBS = -lnauty -lmccore -lpdf -lz -lm -framework ApplicationServices
PROG = pdb2pdf
DEFINES = -DENABLE_LONG_OPTIONS

all :	${PROG}

naview : naview.c
	${GCC} $(OPT) -c naview.c

color : color.cc
	${GCC} $(OPT) $(DEFINES) $(INCLUDES) -c color.cc

Gor : Gor.cc
	${GCC} $(OPT) $(DEFINES) $(INCLUDES) -c Gor.cc

pdb2pdf : ${PROG}.cc naview color Gor
	cd cliquer/; $(MAKE) clean; $(MAKE)
	${GCC} cliquer/reorder.o cliquer/cliquer.o cliquer/graph.o Gor.o naview.o color.o ${PROG}.cc \
		-o ${PROG} ${OPT} ${DEFINES} ${INCLUDES} ${LDFLAGS} ${LIBS}
	install_name_tool -change libmccore.2.0.0.dylib @rpath/libmccore.2.0.0.dylib ${PROG} 2>/dev/null || true

clean :
	rm -f ${PROG} naview.o Gor.o color.o
	cd cliquer/; $(MAKE) clean
