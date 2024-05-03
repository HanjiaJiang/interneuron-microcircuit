import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import os

# cm per inch
cm_per_inch = 2.54

# plot dimensions
h_panel = 1.5*cm_per_inch        # height of panel (plot)
h_space = 0.25*cm_per_inch       # height of space (label)
w_raster_fr = 2*cm_per_inch      # width of raster and firing rate plots
w_corr_cvisi = 1.25*cm_per_inch  # width of corr and CV ISI plots
border_width = 0.1               # define border width in inch (to avoid error)

# calculate figure size in cm and inch
figure_size_cm = (2*w_raster_fr + 2*w_corr_cvisi, 2*h_panel + 2*h_space)
figure_size_inch = (figure_size_cm[0]/cm_per_inch + border_width, figure_size_cm[1]/cm_per_inch + border_width)

# calculate figure left and bottom boundaries in cm
figure_left_side = -(w_raster_fr + w_corr_cvisi)
figure_bottom_side = -(h_panel + h_space)

#####################################
def panel_label(s,pos, size=12, bold=True):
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
        panel_label_pos=(0.05,0.9),  ## x-/y- positions of panel labels (in units of axis size)
        panel_title_pos=(0.2,0.9)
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

    gs = gridspec.GridSpec(2, 4, width_ratios = [1,1,1,1], height_ratios = [1,1], left=0.0, right=1.0, bottom=0.0, top=1.0, wspace=0.0, hspace=0.0)

    ## panel A: Static synapses
    plt.subplot(gs[0,0])
    plt.axis('off')
    panel_label('A', panel_label_pos)
    panel_label('Static synapses', panel_title_pos, size=8, bold=False)

    plt.subplot(gs[0,1])
    plt.axis('off')

    plt.subplot(gs[0,2])
    plt.axis('off')

    plt.subplot(gs[0,3])
    plt.axis('off')

    ## panel B: STP
    plt.subplot(gs[1,0])
    plt.axis('off')
    panel_label('B', panel_label_pos)
    panel_label('STP', panel_title_pos, size=8, bold=False)

    plt.subplot(gs[1,1])
    plt.axis('off')

    plt.subplot(gs[1,2])
    plt.axis('off')

    plt.subplot(gs[1,3])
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
        file.write(r"    \draw[style=help lines] (%.4f,%.4f) grid (%.4f,%.4f);" % (-(w_raster_fr+w_corr_cvisi), -(h_panel+h_space), (w_raster_fr+w_corr_cvisi), (h_panel+h_space)))
        file.write("\n")
    file.write(r"  \end{tikzpicture}%")
    file.write("\n")
    file.write(r"}")
    file.write("\n")
    file.write(r"\end{document}")
    file.write("\n")

    file.close()

    ## generate pdf of composite figure using pdflatex
    #os.system('pdflatex %s.tex' % composite_figure_name_root)

    ## generate eps of composite figure
    os.system('latex %s.tex; dvips -o %s.eps %s.dvi' % (composite_figure_name_root,composite_figure_name_root,composite_figure_name_root))

    return 0

########################################

## create a matplotlib master figure and save as pdf (and eps)
# (this figure defines the layout of the final composite figure)
master_file_name, fig_size_out =  some_matplotlib_figure(fig_size=figure_size_inch)

## name (root) of resulting composite figure
composite_figure_name_root = 'resting-state-ax2'

## name of external file
ext_file_names = [
    'Ax2/plotraster_10000,10200_static',
    'Ax2/fr_median_static',
    'Ax2/corr_static',
    'Ax2/cvisi_static',
    'Ax2/plotraster_10000,10200_stp',
    'Ax2/fr_median_stp',
    'Ax2/corr_stp',
    'Ax2/cvisi_stp',
]

## panel position in the composite figure
pos_ext_figure = {
    'Ax2/plotraster_10000,10200_static': (figure_left_side+0.5*w_raster_fr, 0.5*h_panel),
    'Ax2/fr_median_static': (figure_left_side+1.5*w_raster_fr, 0.5*h_panel),
    'Ax2/corr_static': (figure_left_side+2.0*w_raster_fr+0.5*w_corr_cvisi, 0.5*h_panel),
    'Ax2/cvisi_static': (figure_left_side+2.0*w_raster_fr+1.5*w_corr_cvisi, 0.5*h_panel),
    'Ax2/plotraster_10000,10200_stp': (figure_left_side+0.5*w_raster_fr, figure_bottom_side+0.5*h_panel),
    'Ax2/fr_median_stp': (figure_left_side+1.5*w_raster_fr, figure_bottom_side+0.5*h_panel),
    'Ax2/corr_stp': (figure_left_side+2.0*w_raster_fr+0.5*w_corr_cvisi, figure_bottom_side+0.5*h_panel),
    'Ax2/cvisi_stp': (figure_left_side+2.0*w_raster_fr+1.5*w_corr_cvisi, figure_bottom_side+0.5*h_panel),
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
