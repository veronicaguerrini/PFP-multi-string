# compilation flags
CXX_FLAGS=-std=c++11 -O3 -Wall -Wextra -DNDEBUG -g
CFLAGS=-O3 -Wall -std=c11 -g
CC=gcc

#SDSL
SDSL_INC = $(HOME)/include
SDSL_LIB = $(HOME)/lib

#SDSL
CXX_FLAGS += -I$(SDSL_INC) 
LDLIBS = -L$(SDSL_LIB) -lsdsl -ldivsufsort -ldivsufsort64 -ldl

# executables
EXECS=newscan.x bwtparse pfpmultistringbwt.x pfpmultistringbwt64.x

all: $(EXECS) external/min-run-BWT

gsa/gsacak.o: gsa/gsacak.c gsa/gsacak.h
	$(CC) $(CFLAGS) -c -o $@ $<

gsa/gsacak64.o: gsa/gsacak.c gsa/gsacak.h
	$(CC) $(CFLAGS) -c -o $@ $< -DM64

sacak-lcp/sacak-lcp.o: sacak-lcp/sacak-lcp.c sacak-lcp/sacak-lcp.h
	$(CC) $(CFLAGS) -c -o $@ $<

newscan.x: newscan.cpp malloc_count.o utils.o
	$(CXX) $(CXX_FLAGS) -o $@ $^ -ldl -lz

bwtparse: bwtparse.c sacak-lcp/sacak-lcp.o utils.o malloc_count.o
	$(CC) $(CFLAGS) -o $@ $^ -ldl

bwtparse64: bwtparse.c sacak-lcp/sacak-lcp64.o utils.o malloc_count.o
	$(CC) $(CFLAGS) -o $@ $^ -ldl -DM64

# prefix free multi-string BWT construction
pfpmultistringbwt.x: pfpmultistringbwt.cpp gsa/gsacak.o utils.o malloc_count.o
	$(CXX) $(CXX_FLAGS) -o $@ $^ $(LDLIBS)

# as above for large files
pfpmultistringbwt64.x: pfpmultistringbwt.cpp gsa/gsacak64.o utils.o malloc_count.o
	$(CXX) $(CXX_FLAGS) -o $@ $^ $(LDLIBS) -DM64

#run-minimizer module
external/min-run-BWT: external/min-run-BWT.cpp malloc_count.o 
	$(CXX) $(CXX_FLAGS) -o $@ $^ -ldl 

%.o: %.c %.h
	$(CC) $(CFLAGS) -c -o $@ $<

clean:
	rm -f $(EXECS) *.o gsa/*.o sacak-lcp/*.o external/min-run-BWT

