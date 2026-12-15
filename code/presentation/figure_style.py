"""Typography used by the manuscript figure recipes."""

def style_figure(fig, profile, base_size):
    from matplotlib.text import Text
    from matplotlib.axes import Axes
    family = profile['font_family']
    ratio = base_size / profile['roles']['body']['size_pt']
    for ax in fig.findobj(Axes):
        for axis in (ax.xaxis, ax.yaxis):
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                tick.label1._research_role = 'tick'
                tick.label2._research_role = 'tick'
        for label in (ax.xaxis.label, ax.yaxis.label):
            label._research_role = 'axis'
        for title in (ax.title, ax._left_title, ax._right_title):
            title._research_role = 'title'
        if ax.get_legend():
            for label in ax.get_legend().get_texts():
                label._research_role = 'legend'
    for t in fig.findobj(Text):
        role = getattr(t, '_research_role', 'body')
        token = profile['roles'].get(role, profile['roles']['body'])
        t.set_fontfamily(token.get('font_family', family))
        t.set_fontsize(token['size_pt'] * ratio)
        if token.get('font_file'):
            t.get_fontproperties().set_file(token['font_file'])
        t.set_fontweight(token['weight'])
        t.set_fontstyle(token['style'])
        t.set_color(getattr(t, '_research_color', token.get('color', profile['text_color'])))
