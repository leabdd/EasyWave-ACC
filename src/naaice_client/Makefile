CC = g++
CFLAGS = -O3 -march=native
LDFLAGS = -lrdmacm -libverbs

.PHONY: clean

all: easyWave_naa

easyWave_naa: EasyWave.cpp *.cpp ../../naaice/naaice.o ../../naaice/naaice_ap2.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDFLAGS)

clean:
	rm -rf *.o 
	rm -rf easyWave_naa
