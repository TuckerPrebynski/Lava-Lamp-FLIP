#ifndef __TEMP
#define __TEMP
#include "fluid.h"
#define COOLZONE (0.15f * SIM_H)
#define BULBX (0.46f * SIM_W)
#define BULBY SIM_H
#define BULBSIZE (0.18f * SIM_W)
#define HEAT_COEFF 0.05f

#define HEATINGRATE 0.1f 
//was 0.1f
#define COOLINGRATE 0.05f
//was 0.05

#define EXCHANGERATE 0.06f

#define SIDE_COOLING 0.04f

#define BULK_COOLING 0.001f

#define HOT 1.0f
#define COLD 0.15f

float heater_strength(float x, float y);

float cooler_strength(float y);

void conduct_and_deposit_temp(FluidSim *sim, float dt);

void diffuse_lambda(FluidGrid *g, ParticleSet *p,int i, float alpha);
void diffuse_temperature(FluidSim *sim, float dt);
#endif // !__TEMP__TEMP
