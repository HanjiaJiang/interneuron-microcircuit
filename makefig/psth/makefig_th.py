import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import os

# cm per inch
cm_per_inch = 2.54

# plot dimensions

h_panel = 4*cm_per_inch
h_space = 1.0*cm_per_inch

w_psth = 1.5*cm_per_inch
w_a = w_psth
w_b1 = 1.25*cm_per_inch
w_b2 = w_psth
w_c1 = 1.25*cm_per_inch
w_c2 = w_psth
w_c3 = w_psth
w_space = 0.0*cm_per_inch

border_width = 0.01                # inch

# calculate figure size in cm and inch
figure_size_cm = (w_a+w_b1+w_b2+w_c1+w_c2+w_c3+w_space, h_panel+h_space)
figure_size_inch = (figure_size_cm[0]/cm_per_inch + border_width, figure_size_cm[1]/cm_per_inch + border_width)

# calculate figure left and bottom boundaries in cm
figure_left = -(figure_size_cm[0])/2
figure_bottom = -(figure_size_cm[1])/2

a_peak = r"$a_\mathrm{peak}$"
t_peak = r"$t_\mathrm{peak}$"

#####################################
def panel_label(s,pos, size=15, bold=True, ha='left'):
    '''
    Creates a panel label (A,B,C,...) for the current axis object of a matplotlib figure.

    Arguments:
    ----------
    s:   str
         panel label

    pos: tuple
         x-/y- position of panel label (in units relative to the size of the current axis)

    Returns:
    --------
    0

    '''

    ax = plt.gca()
    if bold:
        plt.text(pos[0],pos[1],r'\bfseries{}%s' % s,transform=ax.transAxes,horizontalalignment=ha,verticalalignment='center',size=size)
    else:
        plt.text(pos[0],pos[1],r'%s' % s,transform=ax.transAxes,horizontalalignment=ha,verticalalignment='center',size=size)

    return 0

#####################################
def some_matplotlib_figure(
        fig_size=(8, 4),             ## figure size (width, height) in inches
        font_size=20,                ## font size
        dpi=400,                     ## print resolution
        panel_label_pos=(0.05,0.97),  ## x-/y- positions of panel labels (in units of axis size)
        panel_title_pos=(0.6,0.86)
    ):
    '''
    Creates some matplotlib figure and saves the result as pdf.

    Returns:
    --------
    fname:    str
              Name of matplotlib figure.
    fig_size: tuple
              Figure dimensions (width, height) (in inch).
    '''

    plt.rcParams['text.usetex'] = True
    plt.rcParams['font.size']= font_size
    plt.figure(1,figsize=fig_size,dpi=dpi)
    plt.clf()

    gs = gridspec.GridSpec(1, 6, width_ratios = [w_a, w_b2, w_b2, w_c1, w_c2, w_c3], height_ratios = [1], left=0.0, right=1.0, bottom=0.0, top=1.0, wspace=0.0, hspace=0.0)

    ## panel A: Static synapses
    plt.subplot(gs[0,0])
    plt.axis('off')
    panel_label('A', panel_label_pos)
    panel_label('Original model\n(Base)', (0.2, 0.96), size=12, bold=False)
    panel_label('Evoked responses', panel_title_pos, size=10, bold=False, ha='center')

    plt.subplot(gs[0,1])
    plt.axis('off')
    panel_label('B', panel_label_pos)
    panel_label('With adjusted recurrent\nsynaptic weights', (0.2, 0.96), size=12, bold=False)
    panel_label(f'RMSE of {a_peak}\n(L2/3 populations)', panel_title_pos, size=10, bold=False, ha='center')

    plt.subplot(gs[0,2])
    plt.axis('off')
    panel_label('Evoked responses of\nthe best-fit model', panel_title_pos, size=10, bold=False, ha='center')

    plt.subplot(gs[0,3])
    plt.axis('off')
    panel_label('C', panel_label_pos)
    panel_label('With adjusted recurrent synaptic weights and\nthalamic input parameters', (0.25, 0.96), size=12, bold=False)
    panel_label(f'RMSE of {t_peak}', panel_title_pos, size=10, bold=False, ha='center')

    plt.subplot(gs[0,4])
    plt.axis('off')
    panel_label('Evoked responses of\nthe best-fit model\n(TC-adjusted)', panel_title_pos, size=10, bold=False, ha='center')

    plt.subplot(gs[0,5])
    plt.axis('off')
    panel_label('Evoked responses of\nthe best-fit model\nwith STP\n(TC-adjusted-STP)', panel_title_pos, size=9, bold=False, ha='center')

    fname = 'master_figure'
    plt.savefig("%s.pdf" % fname)
    plt.savefig("%s.eps" % fname)

    return fname, fig_size

#####################################
def create_composite_figure(composite_figure_name_root,master_file_name,ext_file_names,pos_ext_figure,draw_grid=False,fig_size_in=(10,10)):
    '''
    Creates a composite figure composed of a master figure and an external figure, both availabe as pdf files. The resulting file is saved in pdf format.

    Arguments:
    ----------
    composite_figure_name_root: str
                                File name root of resulting composite figure

    master_file_name:           str
                                File name of master figure

    ext_file_name:              str
                                File name of external figure

    pos_ext_figure:             tuple
                                Position of external figure within the composite figure (the master figure is always centered at position (0,0)).

    draw_grid:                  bool
                                if True: draws some grid lines to assist positioning of external figure

    Returns:
    --------
    0

    '''

    file = open('%s.tex' % composite_figure_name_root , 'w')
    file.write(r"\documentclass{article}")
    file.write("\n")
    file.write(r"\usepackage{geometry}")
    file.write("\n")
    file.write(r"\geometry{paperwidth=%.3fin, paperheight=%.3fin, top=0pt, bottom=0pt, right=0pt, left=0pt}" % (fig_size_in[0],fig_size_in[1]))
    file.write("\n")
    file.write(r"\usepackage{tikz}")
    file.write("\n")
    file.write(r"\usepackage{graphicx}")
    file.write("\n")
    file.write(r"\pagestyle{empty}")
    file.write("\n")
    file.write(r"\begin{document}")
    file.write("\n")
    file.write(r"\noindent")
    file.write("\n")
    file.write(r"  \begin{tikzpicture}%")
    file.write("\n")
    file.write(r"    \node[inner sep=-1pt] (matplotlib_figure) at (0,0)")
    file.write("\n")
    file.write(r"    {\includegraphics{%s}};" % (master_file_name))
    file.write("\n")
    for ext_file_name in ext_file_names:
        file.write(r"    \node[inner sep=-1pt,rectangle] (inkscape_sketch) at (%.4f,%.4f)" % (pos_ext_figure[ext_file_name][0],pos_ext_figure[ext_file_name][1]))
        file.write("\n")
        file.write(r"    {\includegraphics{%s}};" % (ext_file_name))
        file.write("\n")
    if draw_grid:
        file.write(r"    \draw[style=help lines] (%.4f,%.4f) grid (%.4f,%.4f);" % (-0.5*figure_size_cm[0], -0.5*figure_size_cm[1], 0.5*figure_size_cm[0], 0.5*figure_size_cm[1]))
        file.write("\n")
    file.write(r"  \end{tikzpicture}%")
    file.write("\n")
    file.write(r"\end{document}")
    file.write("\n")

    file.close()

    ## generate pdf of composite figure using pdflatex
    os.system('pdflatex %s.tex' % composite_figure_name_root)

    ## generate eps of composite figure
    os.system('latex %s.tex; dvips -o %s.eps %s.dvi' % (composite_figure_name_root,composite_figure_name_root,composite_figure_name_root))

    return 0

########################################

## create a matplotlib master figure and save as pdf (and eps)
# (this figure defines the layout of the final composite figure)
master_file_name, fig_size_out =  some_matplotlib_figure(fig_size=figure_size_inch)

## name (root) of resulting composite figure
composite_figure_name_root = 'thalamic_psth'

## name of external file
ext_file_names = [
    'psth_static_original',
    'plot_th_heatmap_fr_0-1-2-3',
    'psth_static_shallow',
    'plot_th_heatmap_t_0-1-2-4-5-6-7-8-9-10-11-12',
    'psth_static_tc',
    'psth_stp_tc',
]

## panel position in the composite figure
pos_ext_figure = {
    'psth_static_original':                         (figure_left+0.5*w_a, figure_bottom+0.5*h_panel), 
    'plot_th_heatmap_fr_0-1-2-3':                     (figure_left+w_a+0.5*w_b1, figure_bottom+0.5*h_panel),
    'psth_static_shallow':                          (figure_left+w_a+w_b1+0.5*w_b2, figure_bottom+0.5*h_panel),
    'plot_th_heatmap_t_0-1-2-4-5-6-7-8-9-10-11-12': (figure_left+w_a+w_b1+w_b2+0.5*w_c1, figure_bottom+0.5*h_panel),
    'psth_static_tc':                               (figure_left+w_a+w_b1+w_b2+w_c1+0.5*w_c2, figure_bottom+0.5*h_panel),
    'psth_stp_tc':                                  (figure_left+w_a+w_b1+w_b2+w_c1+w_c2+0.5*w_c3, figure_bottom+0.5*h_panel),
    }

## create the composite figure
create_composite_figure(
    composite_figure_name_root,
    master_file_name,
    ext_file_names,
    pos_ext_figure,
    draw_grid=False,
    fig_size_in=fig_size_out
)

## clean files
os.system("rm *~ *.log *.aux  *.dvi")
