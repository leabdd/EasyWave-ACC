CC = g++
CFLAGS = -Wall -g
LDFLAGS = -lrdmacm -libverbs

# Target and dependencies

all: naaice_client naaice_server

naaice_server: naaice.o naaice_swnaa.o naaice_server.c
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

naaice_client: naaice.o naaice_ap2.o naaice_client.c
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

naaice_swnaa: naaice_swnaa.c naaice.h
	$(CC) $(CFLAGS) -c naaice_swnaa.c

naaice_ap2.o: naaice_ap2.c naaice_ap2.h naaice.h
	$(CC) $(CFLAGS) -c naaice_ap2.c

naaice.o: naaice.c naaice.h
	$(CC) $(CFLAGS) -c naaice.c

# Clean up
.PHONY: clean
clean:
	rm -f *.o naaice_client naaice_server
