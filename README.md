Silly lava lamp sim code, designed to maybe be put onto hardware display
needs SDL
compile wi/ make in main dir, then run ./lava-preview

Usage: ./lava-preview [cols rows [speed]]
1-6       resolution presets: 24x64, 36x96, 48x128, 60x160, 12x32, 96x256
Left/Right decrease/increase resolution by 3x8
+/-       double/halve simulation speed (0.25x to 64x)
0         normal 1x speed
F         turbo (as fast as CPU allows)
Space     pause/resume; period = one physics step when paused
R         reset with original warm/cold wax initialization
N         reset with neutral temperature (0.5) everywhere
C         reset to background liquid only (no wax)
T         temperature-colored wax particles (blue=cold, red=hot)
P         toggle particle overlay; D = round/square LEDs
I         toggle console diagnostics; H = this help
Mouse     left/right converts existing particles to wax/background
Esc       quit
