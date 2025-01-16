CC = g++
CFLAGS = -O3 -march=native
LDFLAGS = -lrdmacm -libverbs -fopenmp

.PHONY: clean

all: easyWave_naaServer

naaice_swnaa.o: ../../naaice/naaice_swnaa.c ../../naaice/naaice.h
	$(CC) $(CFLAGS) -c ../../naaice/naaice_swnaa.c -DDEBUG -O1

naaice.o: ../../naaice/naaice.c ../../naaice/naaice.h
	$(CC) $(CFLAGS) -c ../../naaice/naaice.c -DDEBUG -O1

easyWave_naaServer: ewKStepServer.cpp *.cpp naaice.o naaice_swnaa.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDFLAGS)
	rm -rf *.o

clean:
	rm -rf *.o
	rm -rf easyWave_naaServer
