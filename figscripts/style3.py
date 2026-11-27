"""House figure style: conventional RGB colours, medium lines, bold black text, boxed panels."""
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# conventional colours, ordered for maximum distinction
K, B, R, G, M, O, C, BR = '#000000', '#0000E0', '#E00000', '#008000', '#C000C0', '#FF8000', '#008B8B', '#8B4513'
CYCLE = [K, B, R, G, M, O]
STYLES = ['-', '--', '-.', ':', (0, (5, 1.5, 1, 1.5, 1, 1.5)), (0, (8, 2))]
MARKERS = ['o', 's', '^', 'D', 'v', 'P']
LW = 1.4
TW = 6.5
HEAT = LinearSegmentedColormap.from_list('heat', ['#FFFFFF', '#FFE0C0', '#FFA040', '#E05000', '#A00000', '#500000'])
COOL = LinearSegmentedColormap.from_list('cool', ['#FFFFFF', '#D0E0FF', '#80A8FF', '#2060E0', '#0030A0', '#001050'])

def setup():
    mpl.rcParams.update({
        'font.family': 'serif', 'font.serif': ['Liberation Serif', 'Times New Roman', 'DejaVu Serif'],
        'font.weight': 'bold', 'axes.labelweight': 'bold', 'axes.titleweight': 'bold', 'figure.titleweight': 'bold',
        'mathtext.fontset': 'custom', 'mathtext.rm': 'STIXGeneral:bold', 'mathtext.it': 'STIXGeneral:italic:bold',
        'mathtext.bf': 'STIXGeneral:bold', 'mathtext.sf': 'STIXGeneral:bold', 'mathtext.cal': 'STIXGeneral:italic:bold',
        'font.size': 9.5, 'axes.titlesize': 10, 'axes.labelsize': 10, 'xtick.labelsize': 9, 'ytick.labelsize': 9,
        'legend.fontsize': 8.3, 'legend.frameon': True, 'legend.framealpha': 1.0, 'legend.edgecolor': K,
        'legend.fancybox': False, 'legend.borderpad': 0.35, 'legend.handlelength': 2.2, 'legend.labelspacing': 0.3,
        'axes.edgecolor': K, 'axes.linewidth': 1.0, 'xtick.color': K, 'ytick.color': K, 'axes.labelcolor': K, 'text.color': K,
        'axes.spines.top': True, 'axes.spines.right': True, 'xtick.direction': 'in', 'ytick.direction': 'in',
        'xtick.top': True, 'ytick.right': True, 'xtick.major.width': 0.9, 'ytick.major.width': 0.9,
        'xtick.minor.width': 0.6, 'ytick.minor.width': 0.6, 'xtick.major.size': 3.5, 'ytick.major.size': 3.5,
        'axes.grid': False, 'lines.linewidth': LW, 'lines.markersize': 4.5, 'savefig.dpi': 400,
        'savefig.bbox': 'tight', 'savefig.pad_inches': 0.04, 'axes.prop_cycle': mpl.cycler(color=CYCLE)})
    try:
        mpl.rcParams['legend.title_fontsize'] = 8.6
    except KeyError:
        pass

def label(ax, s, x=-0.17, y=1.03):
    ax.text(x, y, '(' + s + ')', transform=ax.transAxes, fontsize=11, fontweight='bold', va='bottom', ha='left')

def frame_legend(leg):
    leg.get_frame().set_linewidth(0.8)
    for t in leg.get_texts(): t.set_fontweight('bold'); t.set_color(K)
    if leg.get_title() is not None: leg.get_title().set_fontweight('bold')
    return leg
