CC = g++
CFLAGS = -O3 -march=native
LDFLAGS = -lrdmacm -libverbs

.PHONY: clean

all: easyWave_naaServer

easyWave_naaServer: ewKStepServer.cpp *.cpp ../../naaice/naaice.o ../../naaice/naaice_swnaa.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDFLAGS)

clean:
	rm -rf *.o
	rm -rf easyWave_naaServer
