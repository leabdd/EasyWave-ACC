CC = g++
NVC = nvc++
CFLAGS = -O3 -march=native
ACCFLAGS = -acc -Minfo=accel -fast
LDFLAGS = -lrdmacm -libverbs
ACC_P4 = -gpu=cc61
ACC_A2 = -gpu=cc86

.PHONY: clean

all: easyWave easyWave_omp easyWave_p4 easyWave_a2

acc: easyWave_p4 easyWave_a2

easyWave: EasyWave.cpp *.cpp
	$(CC) $(CFLAGS) $^ -o $@

easyWave_omp: EasyWave.cpp *.cpp
	$(CC) $(CFLAGS) -fopenmp $^ -o $@

easyWave_p4: EasyWave.cpp *.cpp
	$(NVC) $(CFLAGS) $(ACCFLAGS) $(ACC_P4) $^ -o $@ 

easyWave_a2: EasyWave.cpp *.cpp
	$(NVC) $(CFLAGS) $(ACCFLAGS) $(ACC_A2) $^ -o $@ 

easywave_naaserver: ewKStepServer.cpp *.cpp ../../naaice/naaice.o ../../naaice/naaice_swnaa.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDFLAGS)

clean:
	rm -rf *.o
	rm -rf easyWave
	rm -rf easyWave_omp
	rm -rf easyWave_a2
	rm -rf easyWave_p4
