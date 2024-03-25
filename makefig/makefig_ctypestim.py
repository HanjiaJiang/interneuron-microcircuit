import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import os

# cm per inch
cm_per_inch = 2.54

# plot dimensions
h_plots = 3*cm_per_inch        # height of plots
h_label = 0.25*cm_per_inch       # height of label
w_ctypestim = 1.5*cm_per_inch      # width of raster and firing rate plots
w_resting_state = 2*cm_per_inch  # width of corr and CV ISI plots
border_width = 0.2               # define border width in inch (to avoid error)

# calculate figure size in cm and inch
figure_size_cm = (7*w_ctypestim + w_resting_state, 2*h_plots + 2*h_label)
figure_size_inch = (figure_size_cm[0]/cm_per_inch + border_width, figure_size_cm[1]/cm_per_inch + border_width)

# calculate figure left and bottom boundaries in cm
figure_left = -(figure_size_cm[0])/2
figure_bottom = -(figure_size_cm[1])/2

#####################################
def panel_label(s,pos, size=15, bold=True):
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
        plt.text(pos[0],pos[1],r'\bfseries{}%s' % s,transform=ax.transAxes,horizontalalignment='left',verticalalignment='center',size=size)
    else:
        plt.text(pos[0],pos[1],r'%s' % s,transform=ax.transAxes,horizontalalignment='left',verticalalignment='center',size=size)

    return 0

#####################################
def some_matplotlib_figure(
        fig_size=(8, 4),             ## figure size (width, height) in inches
        font_size=20,                ## font size
        dpi=400,                     ## print resolution
        panel_label_pos=(0.05,0.95),  ## x-/y- positions of panel labels (in units of axis size)
        panel_title_pos=(0.2,0.95)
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

    gs = gridspec.GridSpec(2, 8, width_ratios = [1,1,1,1,1,1,1,1], height_ratios = [1,1], left=0.0, right=1.0, bottom=0.0, top=1.0, wspace=0.0, hspace=0.0)

    ## panel A: Static synapses
    plt.subplot(gs[0,0])
    plt.axis('off')
    panel_label('A', panel_label_pos)
    panel_label('Static synapses', panel_title_pos, size=10, bold=False)

    plt.subplot(gs[0,1])
    plt.axis('off')

    plt.subplot(gs[0,2])
    plt.axis('off')

    plt.subplot(gs[0,3])
    plt.axis('off')

    plt.subplot(gs[0,4])
    plt.axis('off')

    plt.subplot(gs[0,5])
    plt.axis('off')

    plt.subplot(gs[0,6])
    plt.axis('off')

    plt.subplot(gs[0,7])
    plt.axis('off')

    ## panel B: STP
    plt.subplot(gs[1,0])
    plt.axis('off')
    panel_label('B', panel_label_pos)
    panel_label('STP', panel_title_pos, size=10, bold=False)

    plt.subplot(gs[1,1])
    plt.axis('off')

    plt.subplot(gs[1,2])
    plt.axis('off')

    plt.subplot(gs[1,3])
    plt.axis('off')

    plt.subplot(gs[1,4])
    plt.axis('off')

    plt.subplot(gs[1,5])
    plt.axis('off')

    plt.subplot(gs[1,6])
    plt.axis('off')

    plt.subplot(gs[1,7])
    plt.axis('off')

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
    file.write(r"\resizebox{\paperwidth}{!}{%")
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
        file.write(r"    \draw[style=help lines] (%.4f,%.4f) grid (%.4f,%.4f);" % (-(w_ctypestim+w_resting_state), -(h_plots+h_label), (w_ctypestim+w_resting_state), (h_plots+h_label)))
        file.write("\n")
    file.write(r"  \end{tikzpicture}%")
    file.write("\n")
    file.write(r"}")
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
composite_figure_name_root = 'ctypestim'

## name of external file
ext_file_names = [
    'ctype_stim_0_static',
    'ctype_stim_1_static',
    'ctype_stim_2_static',
    'ctype_stim_3_static',
    'ctype_stim_4_static',
    'ctype_stim_5_static',
    'ctype_stim_6_static',
    'plotraster_10000,10200_static',
    'fr_median_static',
    'ctype_stim_0_stp',
    'ctype_stim_1_stp',
    'ctype_stim_2_stp',
    'ctype_stim_3_stp',
    'ctype_stim_4_stp',
    'ctype_stim_5_stp',
    'ctype_stim_6_stp',
    'plotraster_10000,10200_stp',
    'fr_median_stp',
]

## panel position in the composite figure
pos_ext_figure = {
    'ctype_stim_0_static': (figure_left+0.5*w_ctypestim, 0.5*h_plots),
    'ctype_stim_1_static': (figure_left+1.5*w_ctypestim, 0.5*h_plots),
    'ctype_stim_2_static': (figure_left+2.5*w_ctypestim, 0.5*h_plots),
    'ctype_stim_3_static': (figure_left+3.5*w_ctypestim, 0.5*h_plots),
    'ctype_stim_4_static': (figure_left+4.5*w_ctypestim, 0.5*h_plots),
    'ctype_stim_5_static': (figure_left+5.5*w_ctypestim, 0.5*h_plots),
    'ctype_stim_6_static': (figure_left+6.5*w_ctypestim, 0.5*h_plots),
    'plotraster_10000,10200_static': (figure_left+7*w_ctypestim+0.5*w_resting_state, 0.75*h_plots),
    'fr_median_static': (figure_left+7*w_ctypestim+0.5*w_resting_state, 0.25*h_plots),
    'ctype_stim_0_stp': (figure_left+0.5*w_ctypestim, figure_bottom+0.5*h_plots),
    'ctype_stim_1_stp': (figure_left+1.5*w_ctypestim, figure_bottom+0.5*h_plots),
    'ctype_stim_2_stp': (figure_left+2.5*w_ctypestim, figure_bottom+0.5*h_plots),
    'ctype_stim_3_stp': (figure_left+3.5*w_ctypestim, figure_bottom+0.5*h_plots),
    'ctype_stim_4_stp': (figure_left+4.5*w_ctypestim, figure_bottom+0.5*h_plots),
    'ctype_stim_5_stp': (figure_left+5.5*w_ctypestim, figure_bottom+0.5*h_plots),
    'ctype_stim_6_stp': (figure_left+6.5*w_ctypestim, figure_bottom+0.5*h_plots),
    'plotraster_10000,10200_stp': (figure_left+7*w_ctypestim+0.5*w_resting_state, figure_bottom+0.75*h_plots),
    'fr_median_stp': (figure_left+7*w_ctypestim+0.5*w_resting_state, figure_bottom+0.25*h_plots),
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
