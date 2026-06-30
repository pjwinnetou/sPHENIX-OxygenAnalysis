.PHONY: all clean

ROOTFLAGS  := $(shell root-config --libs --cflags)
PYTHIALIB  := releases/lib/libpythia8.a
INCDIR     := -Ireleases/include
RPATH      := -Wl,-rpath,releases/lib
CFLAGS     := -O2 -ansi -pedantic -W -Wall -Wshadow -fPIC -Wdelete-non-virtual-dtor
LDFLAGS    := -ldl
FJCFLAGS   := $(shell fastjet-config --cxxflags)
FJLIBS     := $(shell fastjet-config --libs --plugins) -lConstituentSubtractor

all: run_macro run_macro_MB run_macro_highpt run_macro_UEstudy

run_macro: run_macro.cc headers.h
	g++ run_macro.cc $(PYTHIALIB) -o run_macro $(INCDIR) $(CFLAGS) $(RPATH) $(ROOTFLAGS) $(LDFLAGS)

run_macro_MB: run_macro_MB.cc headers.h
	g++ run_macro_MB.cc $(PYTHIALIB) -o run_macro_MB $(INCDIR) $(CFLAGS) $(RPATH) $(ROOTFLAGS) $(LDFLAGS)

run_macro_highpt: run_macro_highpt.cc headers.h
	g++ run_macro_highpt.cc $(PYTHIALIB) -o run_macro_highpt $(INCDIR) $(CFLAGS) $(RPATH) $(ROOTFLAGS) $(LDFLAGS)

run_macro_UEstudy: run_macro_UEstudy.cc headers.h
	g++ run_macro_UEstudy.cc $(PYTHIALIB) -o run_macro_UEstudy $(INCDIR) $(FJCFLAGS) $(CFLAGS) $(RPATH) $(ROOTFLAGS) $(FJLIBS) $(LDFLAGS)

clean:
	rm -f run_macro run_macro_MB run_macro_highpt run_macro_UEstudy
