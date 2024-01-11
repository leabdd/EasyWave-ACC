CC = g++
NVC = nvc++
CFLAGS = -fopenmp
ACCFLAGS = -acc -target=gpu -Minfo=accel -fast
ACC_P4 = -gpu=cc61
ACC_A2 = -gpu=cc86

.PHONY: clean

all: minimal minimal_p4 minimal_a2

acc: minimal_p4 minimal_a2

minimal: minimal.cpp
	$(CC) $(CFLAGS) $^ -o $@

minimal_p4: minimal.cpp
	$(NVC) $(CFLAGS) $(ACCFLAGS) $(ACC_P4) $^ -o $@ 

minimal_a2: minimal.cpp
	$(NVC) $(CFLAGS) $(ACCFLAGS) $(ACC_A2) $^ -o $@ 


clean:
	rm -rf *.o
	rm -rf minimal
	rm -rf minimal_a2
	rm -rf minimal_p4
