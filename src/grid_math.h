#ifndef __GRID_MATH
#define __GRID_MATH
static inline float sample(
    const float *grid,
    const Stencil *s)
{
    float value = 0.0f;

    for (int k = 0; k < 4; k++) {
        value += grid[s->index[k]] * s->weight[k];
    }

    return value;
}
static inline float clampf(float x, float lo, float hi)
{
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}
static inline Stencil make_stencil(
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

#endif // !__GRID_MATH

