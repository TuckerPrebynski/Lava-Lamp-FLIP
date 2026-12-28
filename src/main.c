#include "fluid.h"
#include <SDL.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Desktop-only settings. Physics resolution remains SIM_W x SIM_H. */
enum { LED_MAX_COLS = 192, LED_MAX_ROWS = 512 };
#define PHYSICS_DT (1.0 / 60.0)
#define RENDER_DT  (1.0 / 30.0)
#define WORK_BUDGET 0.024 /* real seconds of physics before servicing UI */
#define DEFAULT_SPEED 8.0
#define GRAVITY_Y 9.81f    /* cells / simulated second^2, unchanged */

typedef struct { int cols, rows; } Resolution;
static const Resolution presets[] = {
    {24,64}, {36,96}, {48,128}, {60,160}, {12,32}, {96,256}
};

typedef struct {
    int cols, rows;
    uint8_t pixels[LED_MAX_COLS * LED_MAX_ROWS];
} LedFrame;

typedef struct { float pitch, x0, y0; } Viewport;
static FluidSim sim;
static LedFrame frame = { .cols = 48, .rows = 128 };
/* Scratch arrays for batched SDL rendering; never used by the MCU solver. */
static SDL_Rect rects[3 * LED_MAX_COLS * LED_MAX_ROWS];
static SDL_Point points[MAX_PARTICLES];

static double clock_seconds(void)
{
    return (double)SDL_GetPerformanceCounter() / SDL_GetPerformanceFrequency();
}

static float clampf(float x, float lo, float hi)
{
    return fminf(hi, fmaxf(lo, x));
}

static void print_controls(void)
{
    puts("Rectangular LED lava lamp preview\n"
         "Usage: ./lava-preview [cols rows [speed]]\n"
         "1-6       resolution presets: 24x64, 36x96, 48x128, 60x160, 12x32, 96x256\n"
         "Left/Right decrease/increase resolution by 3x8\n"
         "+/-       double/halve simulation speed (0.25x to 64x)\n"
         "0         normal 1x speed\n"
         "F         turbo (as fast as CPU allows)\n"
         "Space     pause/resume; period = one physics step when paused\n"
         "R         reset with original warm/cold wax initialization\n"
         "N         reset with neutral temperature (0.5) everywhere\n"
         "C         reset to background liquid only (no wax)\n"
         "T         temperature-colored wax particles (blue=cold, red=hot)\n"
         "P         toggle particle overlay; D = round/square LEDs\n"
         "I         toggle console diagnostics; H = this help\n"
         "Mouse     left/right converts existing particles to wax/background\n"
         "Esc       quit\n");
}

static bool set_resolution(int cols, int rows)
{
    if (cols < 1 || rows < 1 || cols > LED_MAX_COLS || rows > LED_MAX_ROWS)
        return false;
    frame.cols = cols;
    frame.rows = rows;
    return true;
}

/* Startup and reset deliberately share the same initialization path. */
static void reset_scene(bool warm_cold, bool empty_wax)
{
    fluid_reset(&sim);
    for (uint16_t i = 0; i < sim.particles.count; ++i) {
        if (empty_wax) sim.particles.phase[i] = PHASE_BACKGROUND;
        if (sim.particles.phase[i] == PHASE_WAX && warm_cold) {
                sim.particles.temperature[i] =
                    sim.particles.phase[i] == PHASE_WAX
                    ? 0.25f
                    : 0.5f;
        } else {
            sim.particles.temperature[i] = 0.5f;
        }
    }
    fluid_rebuild_wax(&sim);
}

/* The existing fluid_paint() adds/removes particles, which is inappropriate
   for the full two-phase box. This desktop brush changes phase instead. */
static void paint_phase(float u, float v, bool add)
{
    ParticleSet *p = &sim.particles;
    float x = u * SIM_W, y = v * SIM_H;
    uint8_t phase = add ? PHASE_WAX : PHASE_BACKGROUND;
    const float radius = 2.5f;
    for (uint16_t i = 0; i < p->count; ++i) {
        float dx = p->x[i] - x, dy = p->y[i] - y;
        if (dx * dx + dy * dy < radius * radius && p->phase[i] != phase) {
            p->phase[i] = phase;
            p->temperature[i] = 0.5f;
        }
    }
    fluid_rebuild_wax(&sim);
}

static void build_frame(void)
{
    for (int y = 0; y < frame.rows; ++y) {
        for (int x = 0; x < frame.cols; ++x) {
            float u = (x + 0.5f) / frame.cols;
            float v = (y + 0.5f) / frame.rows;
            frame.pixels[y * frame.cols + x] =
                fluid_sample_wax(&sim, u, v) >= 0.5f;
        }
    }
}

static Viewport viewport(int width, int height)
{
    float pitch = fminf(fmaxf(1.f, width - 24.f) / frame.cols,
                        fmaxf(1.f, height - 24.f) / frame.rows);
    return (Viewport){ pitch, (width - pitch * frame.cols) * 0.5f,
                              (height - pitch * frame.rows) * 0.5f };
}

static int add_dot(int n, int x, int y, int size, bool round)
{
    if (!round || size <= 3) {
        rects[n++] = (SDL_Rect){ x, y, size, size };
    } else {
        int inset = size / 4;
        rects[n++] = (SDL_Rect){ x, y + inset, size, size - 2 * inset };
        rects[n++] = (SDL_Rect){ x + inset, y, size - 2 * inset, inset };
        rects[n++] = (SDL_Rect){ x + inset, y + size - inset, size - 2 * inset, inset };
    }
    return n;
}

static void draw_leds(SDL_Renderer *renderer, Viewport vp, bool round, bool thermal)
{
    int size = (int)fmaxf(1.f, vp.pitch * 0.65f);
    /* Two color batches instead of setting color and drawing each LED. */
    for (int on = 0; on <= 1; ++on) {
        int n = 0;
        for (int y = 0; y < frame.rows; ++y) {
            for (int x = 0; x < frame.cols; ++x) {
                if (frame.pixels[y * frame.cols + x] != on) continue;
                int px = (int)(vp.x0 + (x + 0.5f) * vp.pitch - size * 0.5f);
                int py = (int)(vp.y0 + (y + 0.5f) * vp.pitch - size * 0.5f);
                n = add_dot(n, px, py, size, round);
            }
        }
        if (!on) SDL_SetRenderDrawColor(renderer, 40, 46, 42, 255);
        else if (thermal) SDL_SetRenderDrawColor(renderer, 70, 87, 73, 255);
        else SDL_SetRenderDrawColor(renderer, 178, 238, 166, 255);
        if (n) SDL_RenderFillRects(renderer, rects, n);
    }
}

static void draw_particles(SDL_Renderer *renderer, Viewport vp, bool thermal)
{
    /* Temperature is displayed in eight bins, with one batch per bin. */
    const int bins = thermal ? 8 : 1;
    for (int b = 0; b < bins; ++b) {
        int n = 0;
        for (uint16_t i = 0; i < sim.particles.count; ++i) {
            //if (sim.particles.phase[i] != PHASE_WAX) continue;
            float t = clampf(sim.particles.temperature[i], 0.f, 1.f);
            int bin = (int)(t * 7.999f);
            if (thermal && bin != b) continue;
            points[n++] = (SDL_Point){
                (int)(vp.x0 + sim.particles.x[i] / SIM_W * frame.cols * vp.pitch),
                (int)(vp.y0 + sim.particles.y[i] / SIM_H * frame.rows * vp.pitch)
            };
        }
        if (thermal) {
            float t = b / 7.f;
            SDL_SetRenderDrawColor(renderer, (uint8_t)(55 + 200*t),
                (uint8_t)(105 + 90*(1.f-fabsf(2.f*t-1.f))),
                (uint8_t)(255 - 215*t), 255);
        } else SDL_SetRenderDrawColor(renderer, 245, 126, 138, 255);
        if (n) SDL_RenderDrawPoints(renderer, points, n);
    }
}

static void render(SDL_Renderer *renderer, SDL_Window *window,
                   bool round, bool show_particles, bool thermal)
{
    int w, h;
    SDL_GetWindowSize(window, &w, &h);
    Viewport vp = viewport(w, h);
    SDL_SetRenderDrawColor(renderer, 18, 20, 19, 255);
    SDL_RenderClear(renderer);
    build_frame();
    draw_leds(renderer, vp, round, thermal);
    if (show_particles || thermal) draw_particles(renderer, vp, thermal);
    SDL_RenderPresent(renderer);
}

static void diagnostics(double sim_time, double actual_speed)
{
    float min_t = 1.f, max_t = 0.f, sum_t = 0.f;
    float min_d = INFINITY, max_d = 0.f, max_div = 0.f;
    int wax = 0;
    for (uint16_t i = 0; i < sim.particles.count; ++i) {
        if (sim.particles.phase[i] != PHASE_WAX) continue;
        float t = sim.particles.temperature[i];
        min_t = fminf(min_t, t); max_t = fmaxf(max_t, t);
        sum_t += t; ++wax;
    }
    grid_divergence(&sim);
    for (int i = 0; i < SIM_CELLS; ++i) {
        min_d = fminf(min_d, sim.grid.particle_density[i]);
        max_d = fmaxf(max_d, sim.grid.particle_density[i]);
        max_div = fmaxf(max_div, fabsf(sim.grid.divergence[i]));
    }
    printf("t=%7.2fs | %.2fx actual | particles=%u wax=%d | ",
           sim_time, actual_speed, (unsigned)sim.particles.count, wax);
    if (wax) printf("T=%.3f/%.3f/%.3f | ", min_t, sum_t/wax, max_t);
    else printf("T=n/a | ");
    printf("density=%.2f..%.2f | max div=%.5f\n", min_d, max_d, max_div);
    fflush(stdout);
}

int main(int argc, char **argv)
{
    double speed = DEFAULT_SPEED;
    if (argc == 2 && (!strcmp(argv[1], "--help") || !strcmp(argv[1], "-h"))) {
        print_controls(); return 0;
    }
    if (argc != 1 && argc != 3 && argc != 4) { print_controls(); return 1; }
    if (argc >= 3) {
        char *end1, *end2;
        long cols = strtol(argv[1], &end1, 10), rows = strtol(argv[2], &end2, 10);
        if (end1 == argv[1] || end2 == argv[2] || *end1 || *end2 ||
            cols < 1 || rows < 1 || cols > LED_MAX_COLS || rows > LED_MAX_ROWS ||
            !set_resolution((int)cols, (int)rows)) {
            fprintf(stderr, "Resolution must be 1..%d by 1..%d.\n", LED_MAX_COLS, LED_MAX_ROWS);
            return 1;
        }
    }
    if (argc == 4) {
        char *end;
        speed = strtod(argv[3], &end);
        if (end == argv[3] || *end || !isfinite(speed) || speed < 0.25 || speed > 64.0) {
            fprintf(stderr, "Speed must be 0.25..64.\n"); return 1;
        }
    }

    if (SDL_Init(SDL_INIT_VIDEO | SDL_INIT_TIMER) != 0) {
        fprintf(stderr, "SDL_Init: %s\n", SDL_GetError()); return 1;
    }
    SDL_Window *window = SDL_CreateWindow("Rectangular LED lava lamp",
        SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED, 480, 920, SDL_WINDOW_RESIZABLE);
    if (!window) { fprintf(stderr, "SDL_CreateWindow: %s\n", SDL_GetError()); SDL_Quit(); return 1; }
    /* No vsync requirement: physics and the 30 Hz viewer are paced separately. */
    SDL_Renderer *renderer = SDL_CreateRenderer(window, -1, SDL_RENDERER_ACCELERATED);
    if (!renderer) renderer = SDL_CreateRenderer(window, -1, SDL_RENDERER_SOFTWARE);
    if (!renderer) {
        fprintf(stderr, "SDL_CreateRenderer: %s\n", SDL_GetError());
        SDL_DestroyWindow(window); SDL_Quit(); return 1;
    }
    SDL_SetWindowMinimumSize(window, 160, 240);
    print_controls();
    reset_scene(true, false);

    bool running = true, paused = false, turbo = false;
    bool round = true, show_particles = false, thermal = false, show_stats = false;
    bool dirty = true;
    double accumulator = 0.0, sim_time = 0.0, actual_speed = 0.0;
    double last = clock_seconds(), last_render = last - RENDER_DT, last_stats = last;
    unsigned steps_since_stats = 0;

    while (running) {
        double now = clock_seconds();
        double elapsed = fmin(0.10, fmax(0.0, now - last));
        last = now;
        bool single_step = false, restart_clock = false, reset_stats = false;
        SDL_Event event;
        while (SDL_PollEvent(&event)) {
            if (event.type == SDL_QUIT) running = false;
            if (event.type == SDL_KEYDOWN && !event.key.repeat) {
                SDL_Keycode key = event.key.keysym.sym;
                switch (key) {
                case SDLK_ESCAPE: running = false; break;
                case SDLK_SPACE: paused = !paused; restart_clock = true; break;
                case SDLK_PERIOD: single_step = paused; break;
                case SDLK_f: turbo = !turbo; restart_clock = true; break;
                case SDLK_EQUALS: case SDLK_PLUS: case SDLK_KP_PLUS:
                    speed = fmin(64.0, speed*2.0); turbo = false; restart_clock = true; break;
                case SDLK_MINUS: case SDLK_KP_MINUS:
                    speed = fmax(0.25, speed*0.5); turbo = false; restart_clock = true; break;
                case SDLK_0: speed = 1.0; turbo = false; restart_clock = true; break;
                case SDLK_r: case SDLK_n: case SDLK_c:
                    reset_scene(key == SDLK_r, key == SDLK_c);
                    sim_time = 0.0; restart_clock = true; reset_stats = true; single_step = false; break;
                case SDLK_LEFT: set_resolution(frame.cols-3, frame.rows-8); break;
                case SDLK_RIGHT: set_resolution(frame.cols+3, frame.rows+8); break;
                case SDLK_t: thermal = !thermal; break;
                case SDLK_p: show_particles = !show_particles; break;
                case SDLK_d: round = !round; break;
                case SDLK_i: show_stats = !show_stats; break;
                case SDLK_h: print_controls(); break;
                default:
                    if (key >= SDLK_1 && key <= SDLK_6) {
                        Resolution r = presets[key - SDLK_1]; set_resolution(r.cols, r.rows);
                    }
                    break;
                }
                dirty = true;
            }
            if (event.type == SDL_MOUSEMOTION || event.type == SDL_MOUSEBUTTONDOWN) {
                int mx, my, w, h;
                uint32_t buttons = SDL_GetMouseState(&mx, &my);
                if (buttons & (SDL_BUTTON(SDL_BUTTON_LEFT) | SDL_BUTTON(SDL_BUTTON_RIGHT))) {
                    SDL_GetWindowSize(window, &w, &h);
                    Viewport vp = viewport(w, h);
                    float u = (mx - vp.x0) / (vp.pitch * frame.cols);
                    float v = (my - vp.y0) / (vp.pitch * frame.rows);
                    if (u >= 0 && u < 1 && v >= 0 && v < 1) {
                        paint_phase(u, v, (buttons & SDL_BUTTON(SDL_BUTTON_LEFT)) != 0);
                        dirty = true;
                    }
                }
            }
            if (event.type == SDL_WINDOWEVENT &&
                (event.window.event == SDL_WINDOWEVENT_SIZE_CHANGED ||
                 event.window.event == SDL_WINDOWEVENT_EXPOSED)) dirty = true;
        }
        if (!running) break;
        if (restart_clock) {
            accumulator = 0.0; elapsed = 0.0; last = clock_seconds();
        }
        if (reset_stats) {
            steps_since_stats = 0; actual_speed = 0.0; last_stats = last;
        }
        if (!paused && !turbo) accumulator += elapsed * speed;
        if (single_step || (!paused && (turbo || accumulator >= PHYSICS_DT))) {
            double start = clock_seconds();
            unsigned n = 0;
            do {
                fluid_step(&sim, (float)PHYSICS_DT, 0.0f, GRAVITY_Y);
                sim_time += PHYSICS_DT;
                ++n; ++steps_since_stats;
                if (!paused && !turbo) accumulator -= PHYSICS_DT;
            } while (!single_step && !paused && (turbo || accumulator >= PHYSICS_DT) &&
                     n < 128 && clock_seconds() - start < WORK_BUDGET);
            /* If CPU cannot keep up, don't accumulate an endless catch-up debt. */
            if (!turbo && accumulator >= PHYSICS_DT) accumulator = fmod(accumulator, PHYSICS_DT);
            dirty = true;
        }
        now = clock_seconds();
        if (now - last_stats >= 0.5) {
            actual_speed = steps_since_stats * PHYSICS_DT / (now - last_stats);
            steps_since_stats = 0; last_stats = now;
            if (show_stats) diagnostics(sim_time, actual_speed);
            dirty = true;
        }
        if (dirty && now - last_render >= RENDER_DT) {
            char title[256], mode[48];
            if (paused) snprintf(mode, sizeof(mode), "PAUSED");
            else if (turbo) snprintf(mode, sizeof(mode), "TURBO %.1fx actual", actual_speed);
            else snprintf(mode, sizeof(mode), "%.2gx target / %.1fx actual", speed, actual_speed);
            snprintf(title, sizeof(title), "%dx%d LEDs | %s | t=%.1fs | %s | H=help",
                     frame.cols, frame.rows, mode, sim_time, thermal ? "TEMP blue->red" : "LED preview");
            SDL_SetWindowTitle(window, title);
            render(renderer, window, round, show_particles, thermal);
            last_render = now;
            dirty = false;
        }
        /* Only sleep when there isn't useful work to do. */
        if (paused || (!turbo && accumulator < PHYSICS_DT)) SDL_Delay(1);
    }
    SDL_DestroyRenderer(renderer);
    SDL_DestroyWindow(window);
    SDL_Quit();
    return 0;
}
