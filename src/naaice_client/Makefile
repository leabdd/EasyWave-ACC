CC = g++
CFLAGS = -O3 -march=native
LDFLAGS = -lrdmacm -libverbs

.PHONY: clean

all: easyWave_naa

naaice_ap2.o: ../../naaice/naaice_ap2.c ../../naaice/naaice_ap2.h ../../naaice/naaice.h
	$(CC) $(CFLAGS) -c ../../naaice/naaice_ap2.c -DNDEBUG -O3

naaice.o: ../../naaice/naaice.c ../../naaice/naaice.h
	$(CC) $(CFLAGS) -c ../../naaice/naaice.c -DNDEBUG -O3

easyWave_naa: EasyWave.cpp *.cpp naaice.o naaice_ap2.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDFLAGS)
	rm -rf *.o

clean:
	rm -rf *.o 
	rm -rf easyWave_naa
