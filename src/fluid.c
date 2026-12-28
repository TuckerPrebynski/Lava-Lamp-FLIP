#include "fluid.h"
#include "temperature.h"

#include <math.h>
#include <string.h>

#define U_IDX(x, y)    ((y) * (SIM_W + 1) + (x))
#define V_IDX(x, y)    ((y) * SIM_W + (x))
#define CELL_IDX(x, y) ((y) * SIM_W + (x))

static float clampf(float x, float lo, float hi)
{
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}

static Stencil make_stencil(
    float x, float y,
    int width, int height)
{
    x = clampf(x, 0.0f, (float)(width - 1));
    y = clampf(y, 0.0f, (float)(height - 1));

    int x0 = (int)x;
    int y0 = (int)y;

    int x1 = x0 + 1 < width ? x0 + 1 : x0;
    int y1 = y0 + 1 < height ? y0 + 1 : y0;

    float dx = x - x0;
    float dy = y - y0;

    Stencil s = {
        .index = {
            x0 + y0 * width,  // bottom left
            x1 + y0 * width,  // bottom right
            x1 + y1 * width,  // top right
            x0 + y1 * width   // top left
        },
        .weight = {
            (1.0f - dx) * (1.0f - dy),
            dx * (1.0f - dy),
            dx * dy,
            (1.0f - dx) * dy
        }
    };

    return s;
}
static void deposit(
    float *grid,
    float *weights,
    const Stencil *s,
    float value)
{
    for (int k = 0; k < 4; k++) {
        int j = s->index[k];
        float w = s->weight[k];

        grid[j] += value * w;
        weights[j] += w;
    }
}

static float sample(
    const float *grid,
    const Stencil *s)
{
    float value = 0.0f;

    for (int k = 0; k < 4; k++) {
        value += grid[s->index[k]] * s->weight[k];
    }

    return value;
}


static int ellipse(float u, float v, float cx, float cy, float rx, float ry) {
    const float dx = (u - cx) / rx;
    const float dy = (v - cy) / ry;
    return dx * dx + dy * dy <= 1.0f;
}

static int initial_wax(float u, float v) {
    /* These are initial conditions for testing pixels, NOT simulated motion. */
    return (v > .7);
   }

int particle_add(ParticleSet *p, float x, float y,
                 float vx, float vy, float temperature, uint8_t phase) {
    if (!p || p->count >= MAX_PARTICLES ||
        !(x >= 0.0f && x < SIM_W && y >= 0.0f && y < SIM_H)) {
        return 0;
    }
    const uint16_t i = p->count++;
    p->x[i] = x;
    p->y[i] = y;
    p->vx[i] = vx;
    p->vy[i] = vy;
    p->temperature[i] = temperature;
    p->phase[i] = phase;
    return 1;
}

void particle_remove_swap(ParticleSet *p, uint16_t i) {
    if (!p || i >= p->count) return;
    const uint16_t last = --p->count;
    p->x[i] = p->x[last];
    p->y[i] = p->y[last];
    p->vx[i] = p->vx[last];
    p->vy[i] = p->vy[last];
    p->temperature[i] = p->temperature[last];
    p->phase[i] = p->phase[last];
}

void fluid_rebuild_wax(FluidSim *sim)
{
    ParticleSet *p = &sim->particles;
    FluidGrid *g = &sim->grid;

    // Clear the previous density fields.
    memset(g->particle_density, 0,
           sizeof(g->particle_density));

    memset(g->wax_fraction, 0,
           sizeof(g->wax_fraction));

    for (int i = 0; i < p->count; i++) {

        // Cell-centered interpolation stencil.
        Stencil s = make_stencil(
            p->x[i] - 0.5f,
            p->y[i] - 0.5f,
            SIM_W, SIM_H
        );

        for (int k = 0; k < 4; k++) {

            int j = s.index[k];
            float w = s.weight[k];

            // Every particle contributes to total density.
            g->particle_density[j] += w;

            // Only wax particles contribute to wax density.
            if (p->phase[i] == PHASE_WAX) {
                g->wax_fraction[j] += w;
            }
        }
    }

    // Convert wax density into wax fraction.
    for (int j = 0; j < SIM_CELLS; j++) {

        if (g->particle_density[j] > 1e-6f) {
            g->wax_fraction[j] /=
                g->particle_density[j];
        }
    }
}

void fluid_clear(FluidSim *sim) {
    sim->particles.count = 0;
    memset(&sim->grid, 0, sizeof(sim->grid));
}
static void save_grid_velocity(FluidSim *sim)
{
    FluidGrid *g = &sim->grid;

    memcpy(g->u_old, g->u, sizeof(g->u));
    memcpy(g->v_old, g->v, sizeof(g->v));
}
void fluid_reset(FluidSim *sim)
{
    memset(sim, 0, sizeof(*sim));

    const float offsets[2] = {0.25f, 0.75f};

    for (int y = 0; y < SIM_H; y++) {
        for (int x = 0; x < SIM_W; x++) {

            float u = (x + 0.5f) / SIM_W;
            float v = (y + 0.5f) / SIM_H;

            // Determine which fluid occupies this cell.
            uint8_t phase = initial_wax(u, v)
                ? PHASE_WAX
                : PHASE_BACKGROUND;

            for (int j = 0; j < 2; j++) {
                for (int k = 0; k < 2; k++) {

                    particle_add(
                        &sim->particles,
                        x + offsets[k],
                        y + offsets[j],
                        0.0f, 0.0f,
                        phase == PHASE_WAX ? 0.25f : 0.5f,
                        phase
                    );
                }
            }
        }
    }

    fluid_rebuild_wax(sim);
}
static float cell_at(const float *a, int x, int y)
{
    if (x < 0)
        x = 0;

    if (x >= SIM_W)
        x = SIM_W - 1;

    if (y < 0)
        y = 0;

    if (y >= SIM_H)
        y = SIM_H - 1;

    return a[CELL_IDX(x, y)];
}
static void smooth_interface(FluidGrid *g)
{
    const int weights[3] = {1, 2, 1};

    for (int y = 0; y < SIM_H; y++) {
        for (int x = 0; x < SIM_W; x++) {

            float sum = 0.0f;

            for (int j = -1; j <= 1; j++) {
                for (int i = -1; i <= 1; i++) {

                    float f = cell_at(
                        g->wax_fraction,
                        x + i,
                        y + j
                    );

                    sum += f *
                        weights[i + 1] *
                        weights[j + 1];
                }
            }

            g->smooth_wax[CELL_IDX(x, y)] =
                sum / 16.0f;
        }
    }
}
static float face_curvature(
    const FluidGrid *g,
    int a,
    int b)
{
    if (!isnan(g->curvature[a]) &&
        !isnan(g->curvature[b])) {

        return 0.5f * (
            g->curvature[a] +
            g->curvature[b]
        );
    }

    if (!isnan(g->curvature[a]))
        return g->curvature[a];

    if (!isnan(g->curvature[b]))        
            return g->curvature[b];

    return 0.0f;
}
static void compute_curvature(FluidGrid *g)
{
    const float *f = g->smooth_wax;

    for (int y = 0; y < SIM_H; y++) {
        for (int x = 0; x < SIM_W; x++) {

            int c = CELL_IDX(x, y);

            float C = f[c];

            float L = cell_at(f, x - 1, y);
            float R = cell_at(f, x + 1, y);

            float T = cell_at(f, x, y - 1);
            float B = cell_at(f, x, y + 1);

            // First derivatives
            float fx = (R - L) * 0.5f;
            float fy = (B - T) * 0.5f;

            float mag2 = fx * fx + fy * fy;

            g->curvature[c] = NAN;

            // No meaningful interface here.
            if (mag2 < 0.0004f)
                continue;

            // Second derivatives
            float fxx = R - 2.0f * C + L;
            float fyy = B - 2.0f * C + T;

            float fxy = 0.25f * (
                  cell_at(f, x+1, y+1)
                - cell_at(f, x+1, y-1)
                - cell_at(f, x-1, y+1)
                + cell_at(f, x-1, y-1)
            );

            // Curvature numerator
            float numerator =
                  fxx * fy * fy
                - 2.0f * fx * fy * fxy
                + fyy * fx * fx;

            // (fx^2 + fy^2)^(3/2)
            float denominator =
                mag2 * sqrtf(mag2);

            float k = -numerator / denominator;

            // Limit unresolved, extremely sharp curves.
            g->curvature[c] = clampf(
                k, -1.0f, 1.0f
            );

        }
    }
}
static void apply_surface_tension(
    FluidSim *sim,
    float dt)
{
    FluidGrid *g = &sim->grid;

    const float sigma = 5.0f;

    // Calculate interface geometry.
    smooth_interface(g);
    compute_curvature(g);

    // Horizontal velocity faces.
    for (int y = 0; y < SIM_H; y++) {
        for (int x = 1; x < SIM_W; x++) {

            int L = CELL_IDX(x - 1, y);
            int R = CELL_IDX(x, y);

            float fx =
                g->smooth_wax[R] -
                g->smooth_wax[L];

            float k = face_curvature(g, L, R);

            float acceleration = sigma * k * fx;

            g->u[U_IDX(x, y)] +=
                acceleration * dt;
        }
    }

    // Vertical velocity faces.
    for (int y = 1; y < SIM_H; y++) {
        for (int x = 0; x < SIM_W; x++) {

            int T = CELL_IDX(x, y - 1);
            int B = CELL_IDX(x, y);

            float fy =
                g->smooth_wax[B] -
                g->smooth_wax[T];

            float k = face_curvature(g, T, B);

            float acceleration = sigma * k * fy;

            g->v[V_IDX(x, y)] +=
                acceleration * dt;
        }
    }
}

float fluid_sample_wax(const FluidSim *sim, float u, float v) {
    const float fx = clampf(u * SIM_W - .5f, 0.0f, SIM_W - 1.0f);
    const float fy = clampf(v * SIM_H - .5f, 0.0f, SIM_H - 1.0f);
    const int x0 = (int)fx;
    const int y0 = (int)fy;
    const int x1 = x0 < SIM_W - 1 ? x0 + 1 : x0;
    const int y1 = y0 < SIM_H - 1 ? y0 + 1 : y0;
    const float tx = fx - x0, ty = fy - y0;
    const float *w = sim->grid.wax_fraction;
    const float a = w[y0 * SIM_W + x0] * (1 - tx) + w[y0 * SIM_W + x1] * tx;
    const float b = w[y1 * SIM_W + x0] * (1 - tx) + w[y1 * SIM_W + x1] * tx;
    return a * (1 - ty) + b * ty;
}

static int particle_count_in_cell(const ParticleSet *p, int cx, int cy) {
    int count = 0;
    for (uint16_t i = 0; i < p->count; ++i) {
        if (p->phase[i] == PHASE_WAX &&
            (int)p->x[i] == cx && (int)p->y[i] == cy) ++count;
    }
    return count;
}

void fluid_paint(FluidSim *sim, float u, float v, int add) {
    const float px = u * SIM_W;
    const float py = v * SIM_H;
    const float r = 2.5f; /* Radius in grid cells, NOT normalized pixels. */
    if (!add) {
        /* Dense removal. Recheck index because it now holds the last entry. */
        for (uint16_t i = 0; i < sim->particles.count;) {
            const float dx = sim->particles.x[i] - px;
            const float dy = sim->particles.y[i] - py;
            if (sim->particles.phase[i] == PHASE_WAX && dx * dx + dy * dy < r*r)
                particle_remove_swap(&sim->particles, i);
            else ++i;
        }
    } else {
        for (int y = 0; y < SIM_H; ++y) {
            for (int x = 0; x < SIM_W; ++x) {
                const float dx = x + .5f - px;
                const float dy = y + .5f - py;
                if (dx * dx + dy * dy >= r*r) continue;
                /* Paint only EMPTY cells; doesn't keep creating particles. */
                if (particle_count_in_cell(&sim->particles, x, y) != 0) continue;
                particle_add(&sim->particles, x + .25f, y + .25f,
                             0, 0, .5f, PHASE_WAX);
                particle_add(&sim->particles, x + .75f, y + .25f,
                             0, 0, .5f, PHASE_WAX);
                particle_add(&sim->particles, x + .25f, y + .75f,
                             0, 0, .5f, PHASE_WAX);
                particle_add(&sim->particles, x + .75f, y + .75f,
                             0, 0, .5f, PHASE_WAX);
            }
        }
    }
    fluid_rebuild_wax(sim);
}
static inline void buoyancy_lambda(ParticleSet *p,int i, float dt, float gx, float gy){
        float T = p->temperature[i];
        float relative_density;

        if (p->phase[i] == PHASE_WAX) {
            relative_density =
                WAX_BETA * (WAX_NEUTRAL - T);
        } else {
            relative_density =
                BACKGROUND_BETA * (BACKGROUND_REF - T);
        }

        p->vx[i] += relative_density * gx * dt;
        p->vy[i] += relative_density * gy * dt;
}
static void combined_particle_grid_buoyancy(FluidSim *sim, float dt, float gx,float gy){
    ParticleSet *p = &sim->particles;
    FluidGrid *g = &sim->grid;

    // Reset accumulated velocity and weights.
    memset(g->u, 0, sizeof(g->u));
    memset(g->v, 0, sizeof(g->v));

    memset(g->u_weight, 0, sizeof(g->u_weight));
    memset(g->v_weight, 0, sizeof(g->v_weight));

    // Deposit each particle's velocity into the grid.
    for (int i = 0; i < p->count; i++) {
        //apply buoyancy first
        buoyancy_lambda(p, i, dt, gx, gy);
        //then push particles to grid
        float x = p->x[i];
        float y = p->y[i];

        Stencil su = make_stencil(
            x, y - 0.5f,
            SIM_W + 1, SIM_H
        );

        Stencil sv = make_stencil(
            x - 0.5f, y,
            SIM_W, SIM_H + 1
        );

        deposit(
            g->u, g->u_weight,
            &su, p->vx[i]
        );

        deposit(
            g->v, g->v_weight,
            &sv, p->vy[i]
        );
    }

    // Normalize horizontal velocities.
    for (int i = 0; i < (SIM_W + 1) * SIM_H; i++) {
        if (g->u_weight[i] > 0.0f) {
            g->u[i] /= g->u_weight[i];
        }
    }

    // Normalize vertical velocities.
    for (int i = 0; i < SIM_W * (SIM_H + 1); i++) {
        if (g->v_weight[i] > 0.0f) {
            g->v[i] /= g->v_weight[i];
        }
    }
}


void particle_grid(FluidSim *sim)
{
    ParticleSet *p = &sim->particles;
    FluidGrid *g = &sim->grid;

    // Reset accumulated velocity and weights.
    memset(g->u, 0, sizeof(g->u));
    memset(g->v, 0, sizeof(g->v));

    memset(g->u_weight, 0, sizeof(g->u_weight));
    memset(g->v_weight, 0, sizeof(g->v_weight));

    // Deposit each particle's velocity into the grid.
    for (int i = 0; i < p->count; i++) {

        float x = p->x[i];
        float y = p->y[i];

        Stencil su = make_stencil(
            x, y - 0.5f,
            SIM_W + 1, SIM_H
        );

        Stencil sv = make_stencil(
            x - 0.5f, y,
            SIM_W, SIM_H + 1
        );

        deposit(
            g->u, g->u_weight,
            &su, p->vx[i]
        );

        deposit(
            g->v, g->v_weight,
            &sv, p->vy[i]
        );
    }

    // Normalize horizontal velocities.
    for (int i = 0; i < (SIM_W + 1) * SIM_H; i++) {
        if (g->u_weight[i] > 0.0f) {
            g->u[i] /= g->u_weight[i];
        }
    }

    // Normalize vertical velocities.
    for (int i = 0; i < SIM_W * (SIM_H + 1); i++) {
        if (g->v_weight[i] > 0.0f) {
            g->v[i] /= g->v_weight[i];
        }
    }
}
static void inline advect_lambda(ParticleSet *p, int i, float dt){
        float x = p->x[i] + p->vx[i] * dt;
        float y = p->y[i] + p->vy[i] * dt;

        // Left and right walls
        if (x < XMIN) {
            x = XMIN;
            if (p->vx[i] < 0.0f)
                p->vx[i] = 0.0f;
        }
        else if (x > XMAX) {
            x = XMAX;
            if (p->vx[i] > 0.0f)
                p->vx[i] = 0.0f;
        }

        // Top and bottom walls
        if (y < YMIN) {
            y = YMIN;
            if (p->vy[i] < 0.0f)
                p->vy[i] = 0.0f;
        }
        else if (y > YMAX) {
            y = YMAX;
            if (p->vy[i] > 0.0f)
                p->vy[i] = 0.0f;
        }

        p->x[i] = x;
        p->y[i] = y;


}

static void grid_particle_advect(FluidSim *sim, float dt){
    ParticleSet *p = &sim->particles;
    FluidGrid *g = &sim->grid;

    const float flip_ratio = 0.5f;

    for (int i = 0; i < p->count; i++) {

        float x = p->x[i];
        float y = p->y[i];

        Stencil su = make_stencil(
            x, y - 0.5f,
            SIM_W + 1, SIM_H
        );

        Stencil sv = make_stencil(
            x - 0.5f, y,
            SIM_W, SIM_H + 1
        );

        // PIC: sample the new grid velocity.
        float pic_x = sample(g->u, &su);
        float pic_y = sample(g->v, &sv);

        // Sample the previous grid velocity.
        float old_x = sample(g->u_old, &su);
        float old_y = sample(g->v_old, &sv);

        // FLIP: preserve particle momentum and
        // incorporate the change in grid velocity.
        float flip_x = p->vx[i] + pic_x - old_x;
        float flip_y = p->vy[i] + pic_y - old_y;

        // Blend both results.
        p->vx[i] =
            (1.0f - flip_ratio) * pic_x +
            flip_ratio * flip_x;

        p->vy[i] =
            (1.0f - flip_ratio) * pic_y +
            flip_ratio * flip_y;
        //apply particle velocity
        advect_lambda(p,i,dt);
    }

}
void grid_particle(FluidSim *sim)
{
    ParticleSet *p = &sim->particles;
    FluidGrid *g = &sim->grid;

    const float flip_ratio = 0.5f;

    for (int i = 0; i < p->count; i++) {

        float x = p->x[i];
        float y = p->y[i];

        Stencil su = make_stencil(
            x, y - 0.5f,
            SIM_W + 1, SIM_H
        );

        Stencil sv = make_stencil(
            x - 0.5f, y,
            SIM_W, SIM_H + 1
        );

        // PIC: sample the new grid velocity.
        float pic_x = sample(g->u, &su);
        float pic_y = sample(g->v, &sv);

        // Sample the previous grid velocity.
        float old_x = sample(g->u_old, &su);
        float old_y = sample(g->v_old, &sv);

        // FLIP: preserve particle momentum and
        // incorporate the change in grid velocity.
        float flip_x = p->vx[i] + pic_x - old_x;
        float flip_y = p->vy[i] + pic_y - old_y;

        // Blend both results.
        p->vx[i] =
            (1.0f - flip_ratio) * pic_x +
            flip_ratio * flip_x;

        p->vy[i] =
            (1.0f - flip_ratio) * pic_y +
            flip_ratio * flip_y;
    }
}
void grid_divergence(FluidSim *sim)
{
    FluidGrid *g = &sim->grid;

    for (int y = 0; y < SIM_H; y++) {
        for (int x = 0; x < SIM_W; x++) {

            float u_left  = g->u[U_IDX(x, y)];
            float u_right = g->u[U_IDX(x + 1, y)];

            float v_top    = g->v[V_IDX(x, y)];
            float v_bottom = g->v[V_IDX(x, y + 1)];

            float divergence =
                (u_right - u_left) +
                (v_bottom - v_top);

            g->divergence[CELL_IDX(x, y)] = divergence;
        }
    }
}
static void grid_boundaries(FluidGrid *g)
{
    // Left and right walls
    for (int y = 0; y < SIM_H; y++) {
        g->u[U_IDX(0, y)] = 0.0f;
        g->u[U_IDX(SIM_W, y)] = 0.0f;
    }

    // Top and bottom walls
    for (int x = 0; x < SIM_W; x++) {
        g->v[V_IDX(x, 0)] = 0.0f;
        g->v[V_IDX(x, SIM_H)] = 0.0f;
    }
}
void grid_project(FluidSim *sim, int iterations, float dt)
{
    if (dt <= 0.0f) return;

    FluidGrid *g = &sim->grid;

    grid_boundaries(g);

    // Start a fresh pressure solve
    memset(g->pressure, 0, sizeof(g->pressure));

    for (int iter = 0; iter < iterations; iter++) {

        for (int y = 0; y < SIM_H; y++) {
            for (int x = 0; x < SIM_W; x++) {

                // Compute divergence at this cell
                float div =
                    g->u[U_IDX(x + 1, y)] -
                    g->u[U_IDX(x, y)] +
                    g->v[V_IDX(x, y + 1)] -
                    g->v[V_IDX(x, y)];

                // Count faces not blocked by walls
                int n = 0;

                if (x > 0)         n++;
                if (x < SIM_W - 1) n++;
                if (y > 0)         n++;
                if (y < SIM_H - 1) n++;

                if (n == 0) continue;

                // Distribute the divergence correction
                //float correction = div / (float)n;
                const float density_rate = 0.5f;

                float rest_density =
                    (float)sim->particles.count / SIM_CELLS;

                if (rest_density > 0.0f) {

                    float density =
                        g->particle_density[CELL_IDX(x, y)];

                    float error =
                        density / rest_density - 1.0f;

                    div -= density_rate * error;
                }

                float correction = div / (float)n;
                if (x > 0)
                    g->u[U_IDX(x, y)] += correction;

                if (x < SIM_W - 1)
                    g->u[U_IDX(x + 1, y)] -= correction;

                if (y > 0)
                    g->v[V_IDX(x, y)] += correction;

                if (y < SIM_H - 1)
                    g->v[V_IDX(x, y + 1)] -= correction;

                // Accumulate pressure, assuming
                // density = 1 and cell size = 1
                g->pressure[CELL_IDX(x, y)] -=
                    correction / dt;
            }
        }
    }

    grid_boundaries(g);
}
static void advect_particles(FluidSim *sim, float dt)
{
    if (dt <= 0.0f) return;

    ParticleSet *p = &sim->particles;

    const float margin = 0.05f;

    const float xmin = margin;
    const float xmax = (float)SIM_W - margin;

    const float ymin = margin;
    const float ymax = (float)SIM_H - margin;

    for (uint16_t i = 0; i < p->count; i++) {

        float x = p->x[i] + p->vx[i] * dt;
        float y = p->y[i] + p->vy[i] * dt;

        // Left and right walls
        if (x < xmin) {
            x = xmin;
            if (p->vx[i] < 0.0f)
                p->vx[i] = 0.0f;
        }
        else if (x > xmax) {
            x = xmax;
            if (p->vx[i] > 0.0f)
                p->vx[i] = 0.0f;
        }

        // Top and bottom walls
        if (y < ymin) {
            y = ymin;
            if (p->vy[i] < 0.0f)
                p->vy[i] = 0.0f;
        }
        else if (y > ymax) {
            y = ymax;
            if (p->vy[i] > 0.0f)
                p->vy[i] = 0.0f;
        }

        p->x[i] = x;
        p->y[i] = y;
    }
}
static void apply_buoyancy(
    FluidSim *sim,
    float dt,
    float gx,
    float gy)
{
    ParticleSet *p = &sim->particles;

    const float wax_beta = 0.5f;
    const float background_beta = 0.18f;

    const float wax_neutral = 0.55f;
    const float background_ref = 0.5f;

    for (int i = 0; i < p->count; i++) {

        float T = p->temperature[i];
        float relative_density;

        if (p->phase[i] == PHASE_WAX) {

            relative_density =
                wax_beta * (wax_neutral - T);

        } else {

            relative_density =
                background_beta * (background_ref - T);
        }

        p->vx[i] += relative_density * gx * dt;
        p->vy[i] += relative_density * gy * dt;
    }
}
void fluid_step(FluidSim *sim, float dt, float gx, float gy)
{
    if (dt <= 0.0f) return;

    // 1. Apply external forces to particles.
    conduct_temp(sim,dt);
    diffuse_temperature(sim,dt);
    // 2. Transfer particle velocities onto the grid.
    combined_particle_grid_buoyancy(sim,dt,gx,gy);
    save_grid_velocity(sim);
    apply_surface_tension(sim, dt);

    // 3. Make the grid velocity field incompressible.
    grid_project(sim, 80, dt);
    // 4. Transfer corrected velocities back to particles.
    grid_particle_advect(sim,dt);

    // 5. Move particles.
    //advect_particles(sim, dt);

    // 6. Recalculate density and wax fraction.
    fluid_rebuild_wax(sim);
}
