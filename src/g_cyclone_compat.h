/* Copyright (c) 2026 Timothy Schoen
* For information on usage and redistribution, and for a DISCLAIMER OF ALL
* WARRANTIES, see the file, "LICENSE.txt," in this distribution.  */

/* Until Pd 0.57 added its own, the signal comparison objects came from cyclone.
There the right inlet took a signal even with an argument, and the signal then
overrode it. Pd's take floats only, so a patch that connects a signal to that
inlet was made for cyclone: recreate the object without its argument. */

static int cyclone_compat_hasdeadargument(t_object *src, int outno,
    t_object *sink, int inno)
{
    static const char *names[] = { "<~", "<=~", ">~", ">=~", "==~", "!=~" };
    int i;
    if (inno != 1 || src == sink || !obj_issignaloutlet(src, outno) ||
        obj_issignalinlet(sink, 1))
            return (0);
    for (i = 0; i < 6; i++)
        if (!strcmp(class_getname(pd_class(&sink->ob_pd)), names[i]))
            return (1);
    return (0);
}

    /* the replacement keeps the index and connections of the old object */
static t_object *cyclone_compat_dropargument(t_canvas *x, t_object *old)
{
    int index = glist_getindex(x, &old->ob_g);
    t_linetraverser t;
    t_outconnect *oc;
    t_object *ob;
    t_gobj *g;
    t_atom at[3];
    SETFLOAT(at, old->te_xpix);
    SETFLOAT(at + 1, old->te_ypix);
    at[2] = *binbuf_getvec(old->te_binbuf);
    pd_typedmess(&x->gl_pd, gensym("obj"), 3, at);
    for (g = x->gl_list; g->g_next; g = g->g_next)
        ;
    ob = (t_object *)g;
    ob->te_width = old->te_width;
    linetraverser_start(&t, x);
    while ((oc = linetraverser_next_nosize(&t)))
        if (t.tr_ob == old || t.tr_ob2 == old)
            outconnect_set_path_data(obj_connect(t.tr_ob == old ? ob : t.tr_ob,
                t.tr_outno, t.tr_ob2 == old ? ob : t.tr_ob2, t.tr_inno),
                    t.outconnect_path_info);
    glist_delete(x, &old->ob_g);
    canvas_apply_restore_original_position(x, index);
    return (ob);
}
