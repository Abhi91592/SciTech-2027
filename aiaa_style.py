# aiaa_style.py -- one plot style for every figure in the notebooks (AIAA journal figures)
# Load it once at the top of a notebook, before any plot:
#     exec(open('aiaa_style.py').read())
# AIAA "Guidelines for Journal Figures and Tables":
#   - single column 3.25 in wide, double column 7 in; lettering >= 8 pt at that size
#   - line weight >= 0.28 pt; lines told apart by colour AND line style (also in grayscale)
#   - no title inside the figure: the caption goes below it (printed here with caption())
#   - axis labels in words with SI units, e.g. "Height, m"; line art at >= 600 dpi
# Same settings as Part B of lunar_report.py, so the notebook and the report look the same.
import matplotlib.pyplot as plt

FIG_W1, FIG_W2 = 3.25, 7.0             # in, AIAA single- and double-column width

plt.rcdefaults()
plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'Times', 'Liberation Serif', 'Nimbus Roman', 'DejaVu Serif'],
    'mathtext.fontset': 'stix',
    'font.size': 8, 'axes.labelsize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
    'legend.fontsize': 8, 'axes.titlesize': 8,
    'axes.linewidth': 0.6, 'lines.linewidth': 1.0, 'patch.linewidth': 0.5,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.major.size': 3.5, 'ytick.major.size': 3.5, 'xtick.minor.size': 2, 'ytick.minor.size': 2,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.minor.width': 0.5, 'ytick.minor.width': 0.5,
    'xtick.minor.visible': True, 'ytick.minor.visible': True,
    'axes.grid': False, 'legend.frameon': False, 'legend.handlelength': 2.4,
    'figure.dpi': 150, 'savefig.dpi': 600, 'figure.max_open_warning': 0, 'pdf.fonttype': 42, 'ps.fonttype': 42,
})

def panel_label(ax, letter):
    """'(a)', '(b)', ... in the top-left corner of a panel (AIAA: panels are labelled, not titled)."""
    ax.text(0.02, 0.98, f'({letter})', transform=ax.transAxes, ha='left', va='top', fontsize=8,
            bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.8))

def caption(text):
    """Print the figure caption below the figure (AIAA: caption under the figure, not inside it)."""
    print(f"Fig.  {text}")
