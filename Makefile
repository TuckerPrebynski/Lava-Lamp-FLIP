CC ?= cc
CFLAGS ?= -O3 -flto -std=c11 -Wall -Wextra -Wpedantic
SDL_CFLAGS = $(shell pkg-config --cflags sdl2)
SDL_LIBS = $(shell pkg-config --libs sdl2)

.PHONY: all test clean
all: lava-preview

lava-preview: src/main.c src/fluid.c src/fluid.h src/grid_math.h
	$(CC) $(CFLAGS) $(SDL_CFLAGS) src/main.c src/fluid.c src/temperature.c -o $@ $(SDL_LIBS) -lm

test: tests/test_fluid.c src/fluid.c src/fluid.h src/grid_math.h
	$(CC) $(CFLAGS) -Isrc tests/test_fluid.c src/fluid.c src/temperature.c -o test-fluid -lm
	./test-fluid

clean:
	rm -f lava-preview test-fluid
