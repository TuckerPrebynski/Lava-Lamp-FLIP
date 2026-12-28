#include <stdio.h>
#include <math.h>
#include "fluid.h"

static FluidSim sim;

int main(void)
{
    // Set one interior horizontal velocity.
    // This face lies between cells (0,0) and (1,0).
    sim.grid.u[1] = 2.0f;

    grid_divergence(&sim);

    printf("Before:\n");
    printf("Cell 0: %f\n", sim.grid.divergence[0]);
    printf("Cell 1: %f\n", sim.grid.divergence[1]);

    // Solve incompressibility
    grid_project(&sim, 50, 1.0f / 60.0f);

    grid_divergence(&sim);

    float max_div = 0.0f;

    for (int i = 0; i < SIM_CELLS; i++) {
        float d = fabsf(sim.grid.divergence[i]);

        if (d > max_div)
            max_div = d;
    }

    printf("Maximum divergence after: %f\n", max_div);

    return 0;
}
