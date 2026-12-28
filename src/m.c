#include "fluid.h"
#include <SDL.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>

/* The desktop display adapter is the only file that knows about SDL. */
enum { LED_MAX_COLS = 60, LED_MAX_ROWS = 160 };

typedef struct { int cols, rows; } Resolution;
static const Resolution presets[] = {{24,64}, {36,96}, {48,128}, {60,160}};

typedef struct {
    int cols, rows;
    uint8_t pixels[LED_MAX_COLS * LED_MAX_ROWS];
} LedFrame;

typedef struct { float pitch, x0, y0; } Viewport;

/* Large buffers are static, not on the MCU stack. */
static FluidSim sim;
static LedFrame frame = { .cols = 48, .rows = 128 };

static float minf(float a, float b) { return a < b ? a : b; }
static float maxf(float a, float b) { return a > b ? a : b; }
static float absf(float a) { return a < 0.0f ? -a : a; }

static float glass_half_width(float y) {
    if (y < .04f) return .16f;
    if (y < .19f) return .16f + (y - .04f) * 1.36f;
    if (y < .81f) return .364f + (y - .19f) * .16f;
    if (y < .92f) return .463f - (y - .81f) * .50f;
    return .405f;
}

static bool in_lamp(float x, float y) {
    return absf(x - .5f) <= glass_half_width(y);
}

static bool ellipse(float x, float y, float cx, float cy, float rx, float ry) {
    float dx = (x - cx) / rx, dy = (y - cy) / ry;
    return dx*dx + dy*dy < 1.0f;
}

/* A resolution-calibration shape only, NOT a simulated fluid field. */
static bool calibration_shape(float x, float y) {
    return ellipse(x,y,.50f,.82f,.29f,.075f) ||
           ellipse(x,y,.51f,.69f,.18f,.095f) ||
           ellipse(x,y,.53f,.40f,.21f,.070f) ||
           ellipse(x,y,.45f,.49f,.07f,.038f) ||
           ellipse(x,y,.65f,.32f,.035f,.016f) ||
           (y > .56f && y < .64f && absf(x - .48f) < .035f);
}

static int build_frame(LedFrame *f, const FluidSim *s, bool calibration) {
    int populated = 0;
    for (int y = 0; y < f->rows; ++y) {
        for (int x = 0; x < f->cols; ++x) {
            float u = (x + .5f) / f->cols;
            float v = (y + .5f) / f->rows;
            bool valid = in_lamp(u, v);
            if (valid) ++populated;
            bool on = calibration ? calibration_shape(u, v) : fluid_sample_wax(s, u, v) >= .5f;
            f->pixels[y*f->cols+x] = (uint8_t)(valid && on);
        }
    }
    return populated;
}

static Viewport viewport(int width, int height, const LedFrame *f) {
    float pw = maxf(1.f, width - 32.f) / f->cols;
    float ph = maxf(1.f, height - 32.f) / f->rows;
    float pitch = minf(pw, ph);
    Viewport v = { pitch, (width - pitch*f->cols)/2, (height - pitch*f->rows)/2 };
    return v;
}

static void draw_dot(SDL_Renderer *renderer, int x, int y, int size, bool round) {
    if (!round || size <= 3) {
        SDL_Rect r = {x,y,size,size};
        SDL_RenderFillRect(renderer, &r);
    } else {
        int inset = size/4;
        if (inset < 1) inset = 1;
        SDL_Rect middle = {x,y+inset,size,size-2*inset};
        SDL_Rect top = {x+inset,y,size-2*inset,inset};
        SDL_Rect bottom = {x+inset,y+size-inset,size-2*inset,inset};
        SDL_RenderFillRect(renderer, &middle);
        SDL_RenderFillRect(renderer, &top);
        SDL_RenderFillRect(renderer, &bottom);
    }
}

static void render(SDL_Renderer *renderer, const LedFrame *f, const FluidSim *s,
                   int width, int height, bool round, bool show_particles) {
    SDL_SetRenderDrawColor(renderer, 20, 23, 22, 255);
    SDL_RenderClear(renderer);
    Viewport vp = viewport(width, height, f);
    int size = (int)(vp.pitch * .65f);
    if (size < 1) size = 1;
    for (int y = 0; y < f->rows; ++y) {
        for (int x = 0; x < f->cols; ++x) {
            float u = (x+.5f)/f->cols, v = (y+.5f)/f->rows;
            if (!in_lamp(u,v)) continue;
            bool on = f->pixels[y*f->cols+x] != 0;
            if (on) SDL_SetRenderDrawColor(renderer, 178,238,166,255);
            else SDL_SetRenderDrawColor(renderer, 43,54,45,255);
            int px = (int)(vp.x0+(x+.5f)*vp.pitch-size*.5f);
            int py = (int)(vp.y0+(y+.5f)*vp.pitch-size*.5f);
            draw_dot(renderer, px, py, size, round);
        }
    }
    if (show_particles) {
        /* Overlay particle centers to inspect distribution, independent of LEDs. */
        SDL_SetRenderDrawColor(renderer, 245, 126, 138, 255);
        for (uint16_t i = 0; i < s->particles.count; ++i) {
            if (s->particles.phase[i] != PHASE_WAX) continue;
            float u = s->particles.x[i] / SIM_W;
            float v = s->particles.y[i] / SIM_H;
            int px = (int)(vp.x0 + u*f->cols*vp.pitch);
            int py = (int)(vp.y0 + v*f->rows*vp.pitch);
            SDL_RenderDrawPoint(renderer, px, py);
        }
    }
    SDL_RenderPresent(renderer);
}

int main(void) {
    if (SDL_Init(SDL_INIT_VIDEO | SDL_INIT_TIMER) != 0) {
        fprintf(stderr, "SDL_Init: %s\n", SDL_GetError());
        return 1;
    }
    SDL_Window *window = SDL_CreateWindow("C LED lava lamp preview",
        SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED, 480, 920,
        SDL_WINDOW_RESIZABLE);
    if (!window) {
        fprintf(stderr, "SDL_CreateWindow: %s\n", SDL_GetError());
        SDL_Quit();
        return 1;
    }
    SDL_Renderer *renderer = SDL_CreateRenderer(window, -1,
        SDL_RENDERER_ACCELERATED | SDL_RENDERER_PRESENTVSYNC);
    bool vsync = renderer != NULL;
    if (!renderer) renderer = SDL_CreateRenderer(window, -1, 0);
    if (!renderer) {
        fprintf(stderr, "SDL_CreateRenderer: %s\n", SDL_GetError());
        SDL_DestroyWindow(window);
        SDL_Quit();
        return 1;
    }

    fluid_reset(&sim);

// Give every particle an upward velocity.
for (int i = 0; i < sim.particles.count; i++) {

    if (sim.particles.phase[i] != PHASE_WAX)
        continue;

    if (sim.particles.y[i] > SIM_H * 0.5f) {
        // Lower wax starts warm.
        sim.particles.temperature[i] = 0.8f;
    }
    else {
        // Upper wax starts cold.
        sim.particles.temperature[i] = 0.2f;
    }
}
    bool running=true, round=true, calibration=false, show_particles=false;
    bool redraw=true;
    const double physics_dt = 1.0/60.0;
    double accumulator=0.0;
    uint64_t last=SDL_GetPerformanceCounter();
    const double frequency=(double)SDL_GetPerformanceFrequency();

    while (running) {
        uint64_t now = SDL_GetPerformanceCounter();
        accumulator += minf((float)((now-last)/frequency), .1f);
        last = now;
        SDL_Event event;
        while (SDL_PollEvent(&event)) {
            if (event.type == SDL_QUIT) running=false;
            if (event.type == SDL_KEYDOWN && !event.key.repeat) {
                SDL_Keycode key=event.key.keysym.sym;
                if (key == SDLK_ESCAPE) running=false;
                if (key >= SDLK_1 && key <= SDLK_4) {
                    int selected=(int)(key-SDLK_1);
                    frame.cols=presets[selected].cols;
                    frame.rows=presets[selected].rows;
                }
                if (key==SDLK_t) calibration=!calibration;
                if (key==SDLK_d) round=!round;
                if (key==SDLK_p) show_particles=!show_particles;
                if (key==SDLK_c) fluid_clear(&sim);
                if (key==SDLK_r) fluid_reset(&sim);
                redraw=true;
            }
            if (event.type==SDL_MOUSEMOTION || event.type==SDL_MOUSEBUTTONDOWN) {
                int mousex, mousey;
                uint32_t buttons=SDL_GetMouseState(&mousex,&mousey);
                if (buttons & (SDL_BUTTON(SDL_BUTTON_LEFT) | SDL_BUTTON(SDL_BUTTON_RIGHT))) {
                    int width,height;
                    SDL_GetWindowSize(window,&width,&height);
                    Viewport vp=viewport(width,height,&frame);
                    float u=(mousex-vp.x0)/(vp.pitch*frame.cols);
                    float v=(mousey-vp.y0)/(vp.pitch*frame.rows);
                    if (u>=0 && u<=1 && v>=0 && v<=1) {
                        fluid_paint(&sim,u,v,(buttons & SDL_BUTTON(SDL_BUTTON_LEFT))!=0);
                        calibration=false;
                        redraw=true;
                    }
                }
            }
            if (event.type==SDL_WINDOWEVENT && event.window.event==SDL_WINDOWEVENT_SIZE_CHANGED)
                redraw=true;
        }
        while (accumulator >= physics_dt) {
            fluid_step(&sim,(float)physics_dt,0.0f,9.81f);
            accumulator -= physics_dt;
            redraw=true;
        }
        if (redraw) {
            int placed=build_frame(&frame,&sim,calibration);
            char title[256];
            snprintf(title,sizeof(title),
                "C LED preview %dx%d (%d placed) | %u particles | %s | 1-4 T D P mouse C/R Esc",
                frame.cols,frame.rows,placed,(unsigned)sim.particles.count,
                calibration ? "CALIBRATION" : "PHYSICS NOT IMPLEMENTED");
            SDL_SetWindowTitle(window,title);
            int width,height;
            SDL_GetWindowSize(window,&width,&height);
            render(renderer,&frame,&sim,width,height,round,show_particles);
            redraw=false;
        }
        if (!vsync) SDL_Delay(16);
    }
    SDL_DestroyRenderer(renderer);
    SDL_DestroyWindow(window);
    SDL_Quit();
    return 0;
}
