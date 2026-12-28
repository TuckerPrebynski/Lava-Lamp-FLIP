#include "temperature.h"
#include "fluid.h"
#include <string.h>
#include <math.h>

static float clampf(float x, float lo, float hi)
{
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}
static float wall_cooling_strength(float x)
{
    float distance = fminf(x, SIM_W - x);

    float zone = 0.06f * SIM_W;

    return clampf(
        1.0f - distance / zone,
        0.0f, 1.0f
    );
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

float heater_strength(float x, float y)
{
    
    float dx = x - BULBX;
    float dy = y - BULBY;

    float dist2 = dx * dx + dy * dy;

    float w = 1.0f -
        dist2 / (BULBSIZE * BULBSIZE);

    w = clampf(w, 0.0f, 1.0f);

    return w * w;
}
float cooler_strength(float y)
{

    return clampf(
        1.0f - y / COOLZONE,
        0.0f, 1.0f
    );
}
void conduct_and_deposit_temp(
    FluidSim *sim, float dt)
{
    ParticleSet *p = &sim->particles;
    FluidGrid *g = &sim->grid;

    memset(g->temperature, 0,
           sizeof(g->temperature));

    for (int i = 0; i < p->count; i++) {

        float x = p->x[i];
        float y = p->y[i];
        float T = p->temperature[i];

        // External thermal exchange.
        float heating =
            HEATINGRATE *
            heater_strength(x, y) *
            (HOT - T);

        float cooling =
            (COOLINGRATE * cooler_strength(y) +
             SIDE_COOLING * wall_cooling_strength(x) +
             BULK_COOLING) * (COLD - T);

        T = clampf(T + dt * (heating + cooling),
                   0.0f, 1.0f);

        p->temperature[i] = T;

        // Immediately deposit updated temperature.
        Stencil s = make_stencil(
            x - 0.5f,
            y - 0.5f,
            SIM_W, SIM_H
        );

        for (int k = 0; k < 4; k++) {
            g->temperature[s.index[k]] +=
                T * s.weight[k];
        }
    }

    // Normalize temperature.
    for (int j = 0; j < SIM_CELLS; j++) {

        float d = g->particle_density[j];

        g->temperature[j] =
            d > 1e-6f
            ? g->temperature[j] / d
            : 0.5f;
    }
}

void diffuse_lambda(FluidGrid *g, ParticleSet *p,int i, float alpha){
    Stencil s = make_stencil(
        p->x[i] - 0.5f,
        p->y[i] - 0.5f,
        SIM_W, SIM_H
    );

    float local_temp =
        sample(g->temperature, &s);

    p->temperature[i] +=
        alpha *
        (local_temp - p->temperature[i]);
}


void diffuse_temperature(FluidSim *sim, float dt)
{
    FluidGrid *g = &sim->grid;
    ParticleSet *p = &sim->particles;


    //particle_temperature_grid(sim);

    float alpha = clampf(
        EXCHANGERATE * dt,
        0.0f, 1.0f
    );

    for (int i = 0; i < p->count; i++) {

        Stencil s = make_stencil(
            p->x[i] - 0.5f,
            p->y[i] - 0.5f,
            SIM_W, SIM_H
        );

        float local_temp =
            sample(g->temperature, &s);

        p->temperature[i] +=
            alpha *
            (local_temp - p->temperature[i]);
    }
}
