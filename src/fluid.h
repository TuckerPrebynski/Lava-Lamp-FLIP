#ifndef FLUID_H
#define FLUID_H

#include <stdint.h>

/* Grid cells are square in simulation coordinates: x in [0,24), y in [0,64). */
enum { SIM_W = 24, SIM_H = 64, SIM_CELLS = SIM_W * SIM_H };
enum { PARTICLES_PER_CELL = 4, MAX_PARTICLES = SIM_CELLS * PARTICLES_PER_CELL };
enum { PHASE_BACKGROUND = 0, PHASE_WAX = 1 };

//buoyancy defines
#define WAX_BETA 0.5f
#define BACKGROUND_BETA 0.18f 
#define WAX_NEUTRAL 0.55f 
#define BACKGROUND_REF 0.5f

//advect defines
#define MARGIN 0.05f 
#define XMIN MARGIN
#define XMAX ((float)SIM_W - MARGIN)
#define YMIN MARGIN
#define YMAX ((float)SIM_H - MARGIN)


/* Structure-of-arrays: dense entries [0, count); no per-particle allocation.
   Coordinates are in GRID CELLS, velocities in grid cells / second.
   Temperature is an arbitrary scalar until thermal physics is implemented. */
typedef struct {
    float x[MAX_PARTICLES];
    float y[MAX_PARTICLES];
    float vx[MAX_PARTICLES];
    float vy[MAX_PARTICLES];
    float temperature[MAX_PARTICLES];
    uint8_t phase[MAX_PARTICLES];
    uint16_t count;  /* max count is 6144, so uint16_t is sufficient */
} ParticleSet;

/* MAC-style grid: u at vertical cell faces, v at horizontal cell faces.
   The pressure field is cell-centered. These are scaffolding, not a solver.

   u[y * (SIM_W + 1) + x]     x = 0..SIM_W,   y = 0..SIM_H-1
   v[y * SIM_W + x]           x = 0..SIM_W-1, y = 0..SIM_H
   pressure[y * SIM_W + x]    x = 0..SIM_W-1, y = 0..SIM_H-1
*/
typedef struct {
    // Staggered velocity grid
    float u[(SIM_W + 1) * SIM_H];
    float v[SIM_W * (SIM_H + 1)];

    // Accumulated weights for particle -> grid transfer
    float u_weight[(SIM_W + 1) * SIM_H];
    float v_weight[SIM_W * (SIM_H + 1)];
    float u_old[(SIM_W + 1) * SIM_H];
    float v_old[SIM_W * (SIM_H + 1)];
    // Incompressibility calculations
    float divergence[SIM_CELLS];
    float pressure[SIM_CELLS];

    // Wax occupancy, used for rendering
    float wax_fraction[SIM_CELLS];
    float particle_density[SIM_CELLS];
    // Surface tension calculations
    float smooth_wax[SIM_CELLS];
    float curvature[SIM_CELLS];
    float temperature[SIM_CELLS];
} FluidGrid;

typedef struct {
    ParticleSet particles;
    FluidGrid grid;
} FluidSim;

typedef struct {
    int index[4];
    float weight[4];
} Stencil;

/* Call once on a static/global FluidSim, NOT a large MCU stack object. */
void fluid_reset(FluidSim *sim);
void fluid_clear(FluidSim *sim);

/* Returns 1 if added and 0 if at capacity or outside the domain. */
int particle_add(ParticleSet *p, float x, float y,
                 float vx, float vy, float temperature, uint8_t phase);
/* Swap last into removed index; this invalidates particle indices. */
void particle_remove_swap(ParticleSet *p, uint16_t index);

/* Recompute occupancy from particles; call after moving/adding/removing. */
void fluid_rebuild_wax(FluidSim *sim);

/* Render/interaction helpers; u and v are normalized 0..1 coordinates. */
float fluid_sample_wax(const FluidSim *sim, float u, float v);
void fluid_paint(FluidSim *sim, float u, float v, int add);

/* Intentionally empty until we implement PIC/FLIP and boundary conditions. */
void fluid_step(FluidSim *sim, float dt, float gx, float gy);

//project particles onto grid
//void particle_grid(FluidSim *sim);
//push grid back onto particles
//void grid_particle(FluidSim *sim);
//force incompressibility
void grid_divergence(FluidSim *sim);
void grid_project(FluidSim *sim, int iterations, float dt);

#endif
