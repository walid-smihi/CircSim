/* Simulation minimale de graphx sur PC, pour générer des captures d'écran */
#ifndef HOST_GRAPHX_H
#define HOST_GRAPHX_H
#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>

#define gfx_RGBTo1555(r, g, b) ((uint16_t)((((r) >> 3) << 10) | (((g) >> 3) << 5) | ((b) >> 3)))

extern uint8_t host_fb[240][320];
extern uint16_t host_pal[256];

void gfx_Begin(void);
void gfx_End(void);
void gfx_SetDrawBuffer(void);
void gfx_SwapDraw(void);
void gfx_SetPalette(const void *pal, size_t size, uint8_t offset);
uint8_t gfx_SetColor(uint8_t c);
void gfx_SetTextFGColor(uint8_t c);
void gfx_SetTextBGColor(uint8_t c);
void gfx_SetTextTransparentColor(uint8_t c);
void gfx_PrintStringXY(const char *s, int x, int y);
unsigned gfx_GetStringWidth(const char *s);
unsigned gfx_GetCharWidth(char c);
void gfx_FillScreen(uint8_t c);
void gfx_SetPixel(int x, int y);
void gfx_Line(int x0, int y0, int x1, int y1);
void gfx_HorizLine(int x, int y, int len);
void gfx_VertLine(int x, int y, int len);
void gfx_Rectangle(int x, int y, int w, int h);
void gfx_FillRectangle(int x, int y, int w, int h);
void gfx_Circle(int x, int y, int r);
void gfx_FillCircle(int x, int y, int r);
#endif
