# Makefile with optional AVX-512 support

CC = gcc
SRC = nbody_simd.c
TARGET = nbody_simd

CFLAGS = -O3 -march=native -ffast-math -fopenmp -DUSE_SIMD
LDFLAGS = -lm

ifeq ($(AVX512),1)
CFLAGS += -mavx512f -DUSE_AVX512
endif

all: $(TARGET)

$(TARGET): $(SRC)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

clean:
	rm -f $(TARGET)
