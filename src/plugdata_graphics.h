/* Drawing and input for externals in plugdata.

An object draws itself in plugdata if its class has a "__paint__" method, and receives input if it has an "__event__"
method. Other versions of Pd never call these, so the same external also loads there:

    class_addmethod(c, (t_method)my_paint, gensym("__paint__"), A_CANT, 0);
    class_addmethod(c, (t_method)my_event, gensym("__event__"), A_CANT, 0);

    static const t_plugdata_graphics *graphics; // stays NULL outside of plugdata

    static int my_paint(t_my *x, const t_plugdata_graphics *g, int layer)
    {
        if (layer > 1) return 0;
        graphics = g;
        g->set_color(255, 255, 255, 1);
        g->fill_all();
        return 1;
    }

    static void my_float(t_my *x, t_floatarg f)
    {
        x->x_value = f;
        if (graphics) graphics->repaint(x, 0);
    }

The object's size comes from the w_getrectfn of its t_widgetbehavior. Like the rest of Pd's API, all of this may only be
used from Pd's own thread. */

#ifndef __plugdata_graphics_h_
#define __plugdata_graphics_h_

#include "m_pd.h"

#if defined(__cplusplus)
extern "C" {
#endif

/* Positions and sizes are in pixels, relative to the object. New functions are only ever added at the end */
typedef struct _plugdata_graphics
{
    int version; /* 1, goes up when functions are added */

    /* Only draw from inside of the paint method, anything else is ignored */
    void (*set_color)(t_float r, t_float g, t_float b, t_float a); /* r, g and b go up to 255, a goes up to 1 */
    void (*fill_all)(void); /* the background, with the same outline as other objects */
    void (*fill_ellipse)(t_float x, t_float y, t_float w, t_float h);
    void (*stroke_ellipse)(t_float x, t_float y, t_float w, t_float h, t_float line_width);
    void (*fill_rect)(t_float x, t_float y, t_float w, t_float h);
    void (*stroke_rect)(t_float x, t_float y, t_float w, t_float h, t_float line_width);
    void (*fill_rounded_rect)(t_float x, t_float y, t_float w, t_float h, t_float radius);
    void (*stroke_rounded_rect)(t_float x, t_float y, t_float w, t_float h, t_float radius, t_float line_width);
    void (*draw_line)(t_float x1, t_float y1, t_float x2, t_float y2, t_float line_width);

    /* alignment: 0, 1 and 2 are top left, top center and top right, 3 to 5 the middle, 6 to 8 the bottom */
    void (*draw_text)(const char *text, t_float x, t_float y, t_float w, t_float font_height, int alignment);
    void (*draw_svg)(const char *svg, t_float x, t_float y);
    void (*draw_image)(const char *path, t_float x, t_float y);

    /* points holds an x and y for each point. segments has a letter for each part of the path, like in an SVG:
    M (move) and L (line) use one point, Q (quadratic curve) two, C (cubic curve) three, and Z (close) none.
    If segments is NULL, lines connect all points */
    void (*fill_path)(const char *segments, const t_float *points, int num_points);
    void (*stroke_path)(const char *segments, const t_float *points, int num_points, t_float line_width);

    void (*translate)(t_float x, t_float y);
    void (*scale)(t_float x, t_float y);
    void (*reset_transform)(void);

    /* These also work outside of the paint method */
    void (*text_size)(const char *text, t_float font_height, t_float *w, t_float *h);
    void (*repaint)(void *x, int layer); /* layer 0 repaints all layers. May run the paint method before it returns */
    void (*resized)(void *x); /* call this after the object changes its own size */
} t_plugdata_graphics;

typedef enum
{
    PLUGDATA_MOUSE_DOWN,
    PLUGDATA_MOUSE_UP,
    PLUGDATA_MOUSE_MOVE,
    PLUGDATA_MOUSE_DRAG,
    PLUGDATA_MOUSE_ENTER,
    PLUGDATA_MOUSE_EXIT,
    PLUGDATA_MOUSE_WHEEL, /* x and y are the distance */
    PLUGDATA_KEY, /* only in a locked patch, after a click on the object */
    PLUGDATA_SELECT,
    PLUGDATA_DESELECT,
    PLUGDATA_RESIZE /* the user wants to resize the object, x and y are the new width and height */
} t_plugdata_event_type;

/* Flags for the modifiers of an event */
#define PLUGDATA_SHIFT 1
#define PLUGDATA_CTRL 2
#define PLUGDATA_ALT 4
#define PLUGDATA_CMD 8
#define PLUGDATA_LEFT_BUTTON 16
#define PLUGDATA_RIGHT_BUTTON 32
#define PLUGDATA_MIDDLE_BUTTON 64

/* New fields are only ever added at the end. Ignore events with a type you don't know */
typedef struct _plugdata_event
{
    t_plugdata_event_type type;
    int modifiers;
    t_float x, y;
    int clicks; /* 2 for a double click */
    int key; /* what [key] and [keyname] output for it */
    t_symbol *keyname;
} t_plugdata_event;

/* Draws one layer, starting from 1. Return 0 if there is no such layer, and 1 if it's complete */
typedef int (*t_plugdata_paintfn)(void *x, const t_plugdata_graphics *g, int layer);

/* Return 1 if you used a wheel or key event, so that it doesn't scroll the patch or trigger a shortcut, and 0 otherwise */
typedef int (*t_plugdata_eventfn)(void *x, const t_plugdata_event *event);

#if defined(__cplusplus)
}
#endif

#endif /* __plugdata_graphics_h_ */
