#include "fluid.h"
#include <assert.h>
#include <stdio.h>
#include <string.h>

static FluidSim sim;

int main(void) {
    fluid_reset(&sim);
    assert(sim.particles.count > 0);
    assert(sim.particles.count < MAX_PARTICLES);
    assert(fluid_sample_wax(&sim, .50f, .81f) > .75f);
    assert(fluid_sample_wax(&sim, .05f, .05f) < .1f);
    uint16_t initial = sim.particles.count;
    fluid_paint(&sim, .15f, .25f, 1);
    assert(sim.particles.count > initial);
    fluid_paint(&sim, .15f, .25f, 0);
    assert(sim.particles.count >= initial);
    fluid_clear(&sim);
    assert(sim.particles.count == 0);
    assert(fluid_sample_wax(&sim, .5f, .8f) == 0.0f);
    particle_add(&sim.particles,1.5f,2.5f,1,2,.6f,PHASE_WAX);
    particle_add(&sim.particles,2.5f,2.5f,3,4,.6f,PHASE_WAX);
    particle_remove_swap(&sim.particles,0);
    assert(sim.particles.count == 1);
    assert(sim.particles.x[0] == 2.5f && sim.particles.vy[0] == 4.0f);
    fluid_rebuild_wax(&sim);
    assert(sim.grid.wax_fraction[2*SIM_W+2] == .25f);
    printf("Fluid state tests passed (%zu bytes total state).\n", sizeof sim);
    return 0;
}
