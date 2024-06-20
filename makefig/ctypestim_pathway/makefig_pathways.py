import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import os

########## GIVE THE NAME OF THE COMPOSITE FIGURE TO BE GENERATED ##########
composite_figure_name_root = 'pathways'

########## GIVE PANEL FILE NAMES ##########
file_a = "Exc-SOM-Exc"
file_a1 = "ctypestim_0_static_Exc"
file_a2 = "ctypestim_0_stp_Exc"
file_b = "PV-SOM-VIP"
file_b1 = "ctypestim_1_static_VIP"
file_b2 = "ctypestim_1_stp_VIP"
file_c = "Exc-PV-SOM"
file_c1 = "ctypestim_4_static_SOM"
file_c2 = "ctypestim_4_stp_SOM"

########## GIVE PANEL DIMENSIONS in inch (width, height) ##########
# The code is more reliable if we use the original panel file dimensions here.
# It could still work, if we try to up-scale the panels.
# But sometimes this results in a "two page" problem.
# Scaling the width and height together is better.
panel_size_inch = (6.0, 4.5)
panel_width_inch = panel_size_inch[0]
panel_height_inch = panel_size_inch[1]
label_space_height_inch = 0.5

scale = 4.5/1.4
ctypestim_size_inch = (0.8*scale, 1.4*scale)
#ctypestim_size_inch = (2.7, 4.5)
ctypestim_width_inch = ctypestim_size_inch[0]
ctypestim_height_inch = ctypestim_size_inch[1]
plot_occupy_fraction = 0.9

########## SET PANEL LABEL NAMES ##########
label_names = [
    ["A", "", ""],
    ["B", "", ""],
    ["C", "", ""],
]
right_arrow = r"$\rightarrow$"
label_text = [
    [f"Exc{right_arrow}SOM{right_arrow}Exc (L2/3)", "Base", "Base-STP"],
    [f"PV{right_arrow}SOM{right_arrow}VIP (L2/3)", "Base", "Base-STP"],
    [f"Exc{right_arrow}PV{right_arrow}SOM (L4)", "Base", "Base-STP"],
]
subtitle_names = [
    ["", "", ""],
    ["", "", ""],
    ["", "", ""],
]

# get figure dimensions in inch
figure_size_inch = (panel_size_inch[0]+2*ctypestim_width_inch, (panel_size_inch[1]+label_space_height_inch)*3)

# get figure dimensions in cm
cm_per_inch = 2.54
figure_size_cm = (figure_size_inch[0]*cm_per_inch, figure_size_inch[1]*cm_per_inch)
panel_width_cm = panel_size_inch[0]*cm_per_inch
panel_height_cm = panel_size_inch[1]*cm_per_inch
label_space_height_cm = label_space_height_inch*cm_per_inch

ctypestim_width_cm = ctypestim_width_inch*cm_per_inch
ctypestim_height_cm = ctypestim_height_inch*cm_per_inch

# get boundary positions
figure_left_cm = -figure_size_cm[0]/2
figure_right_cm = figure_size_cm[0]/2
figure_top_cm = figure_size_cm[1]/2
figure_bottom_cm = -figure_size_cm[1]/2

# define panel positions in the composite figure
panels_position_dict = {
    file_a: (figure_left_cm+0.5*panel_width_cm, figure_bottom_cm+2.5*panel_height_cm+2*label_space_height_cm),
    file_a1: (figure_left_cm + panel_width_cm + 0.5*ctypestim_width_cm, figure_bottom_cm+2.5*panel_height_cm+2*label_space_height_cm),
    file_a2: (figure_left_cm + panel_width_cm + 1.5*ctypestim_width_cm, figure_bottom_cm+2.5*panel_height_cm+2*label_space_height_cm),
    file_b: (figure_left_cm+0.5*panel_width_cm, figure_bottom_cm+1.5*panel_height_cm+label_space_height_cm),
    file_b1: (figure_left_cm + panel_width_cm + 0.5*ctypestim_width_cm, figure_bottom_cm+1.5*panel_height_cm+label_space_height_cm),
    file_b2: (figure_left_cm + panel_width_cm + 1.5*ctypestim_width_cm, figure_bottom_cm+1.5*panel_height_cm+label_space_height_cm),
    file_c: (figure_left_cm+0.5*panel_width_cm, figure_bottom_cm+0.5*panel_height_cm),
    file_c1: (figure_left_cm + panel_width_cm + 0.5*ctypestim_width_cm, figure_bottom_cm+0.5*panel_height_cm),
    file_c2: (figure_left_cm + panel_width_cm + 1.5*ctypestim_width_cm, figure_bottom_cm+0.5*panel_height_cm),
}
panels_width_dict = {
    file_a: panel_width_cm,
    file_a1: ctypestim_width_cm,
    file_a2: ctypestim_width_cm,
    file_b: panel_width_cm,
    file_b1: ctypestim_width_cm,
    file_b2: ctypestim_width_cm,
    file_c: panel_width_cm,
    file_c1: ctypestim_width_cm,
    file_c2: ctypestim_width_cm,
}

# set label positions
label_space_width_inch = 0.2
alpha = 0.5
label_positions = [
    [(0.5*label_space_width_inch, 3*(panel_height_inch+label_space_height_inch)-alpha*label_space_height_inch), (0,0), (0,0)],
    [(0.5*label_space_width_inch, 2*(panel_height_inch+label_space_height_inch)-alpha*label_space_height_inch), (0,0), (0,0)],
    [(0.5*label_space_width_inch, (panel_height_inch+label_space_height_inch)-alpha*label_space_height_inch), (0,0), (0,0)],
]
gamma = 1.5
h1 = 3*(panel_height_inch+label_space_height_inch)-alpha*label_space_height_inch
h2 = 2*(panel_height_inch+label_space_height_inch)-alpha*label_space_height_inch
h3 = (panel_height_inch+label_space_height_inch)-alpha*label_space_height_inch
h4 = 0.25
w0 = 0.2
w1 = -0.3
label_text_positions = [
    [
     ((1.5+gamma)*label_space_width_inch + w0, h1),
     (panel_width_inch + 0.5*ctypestim_width_inch + w1, h1-h4),
     (panel_width_inch + 1.5*ctypestim_width_inch + w1, h1-h4)
    ],
    [
     ((1.5+gamma)*label_space_width_inch + w0, h2),
     (panel_width_inch + 0.5*ctypestim_width_inch + w1, h2-h4),
     (panel_width_inch + 1.5*ctypestim_width_inch + w1, h2-h4)
    ],
    [
     ((1.5+gamma)*label_space_width_inch + w0, h3),
     (panel_width_inch + 0.5*ctypestim_width_inch + w1, h3-h4),
     (panel_width_inch + 1.5*ctypestim_width_inch + w1, h3-h4)
    ],
]
subtitle_positions = [
    [],
    [],
    [],
]

def panel_label(s, pos, size=15, bold=True, transform="figure", ha="left"):
    ax = plt.gca()
    fig = plt.gcf()
    transform_object = fig.dpi_scale_trans if transform == "figure" else ax.transAxes
    if bold:
        plt.text(pos[0],pos[1],r'\bfseries{}%s' % s,transform=transform_object,ha=ha,va='center',size=size)
    else:
        plt.text(pos[0],pos[1],r'%s' % s,transform=transform_object,ha=ha,va='center',size=size)

    return 0

def some_matplotlib_figure(
        fig_size=(8, 4),             ## figure size (width, height) in inches
        font_size=20,                ## font size
        dpi=400,                     ## print resolution
        label_names=None,
        label_positions=None,
        label_text=None,
        label_text_positions=None,
        subtitle_names=None,
        subtitle_positions=None,
    ):

    plt.rcParams['text.usetex'] = True
    plt.rcParams['font.size']= font_size
    plt.figure(1,figsize=fig_size,dpi=dpi)
    plt.clf()

    # this is experimental: try it without subplots
    plt.axis("off")
    n_row = len(label_names) if isinstance(label_names, list) else 2
    n_column = len(label_names[0]) if isinstance(label_names, list) and isinstance(label_names[0], list) else 2
    #gs = gridspec.GridSpec(n_row, n_column, width_ratios = [1]*n_column, height_ratios = [1]*n_row, left=0.0, right=1.0, bottom=0.0, top=1.0, wspace=0.0, hspace=0.0)

    for i in range(n_row):
        for j in range(n_column):
            #plt.subplot(gs[i, j])
            #plt.axis('off')
            if isinstance(label_names, list) and isinstance(label_positions, list):
                try:
                    panel_label(label_names[i][j], label_positions[i][j], size=35)
                except:
                    pass
            if isinstance(label_text, list) and isinstance(label_text_positions, list):
                try:
                    panel_label(label_text[i][j], label_text_positions[i][j], size=25, bold=False)
                except:
                    pass
            if isinstance(subtitle_names, list) and isinstance(subtitle_positions, list):
                try:
                    panel_label(subtitle_names[i][j], subtitle_positions[i][j], size=8, bold=False, ha="center")
                except:
                    pass

    fname = 'master_figure'
    plt.savefig("%s.pdf" % fname)
    plt.savefig("%s.eps" % fname)

    return fname, fig_size

def create_composite_figure(composite_figure_name_root,master_file_name,panels_position_dict,panels_width_dict,draw_grid=False,fig_size=(10,10)):

    file = open('%s.tex' % composite_figure_name_root , 'w')
    file.write(r"\documentclass{article}")
    file.write("\n")
    file.write(r"\usepackage{geometry}")
    file.write("\n")
    file.write(r"\geometry{paperwidth=%.3fin, paperheight=%.3fin, top=0pt, bottom=0pt, right=0pt, left=0pt}" % (fig_size[0],fig_size[1]))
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
#    file.write(r"\resizebox{\paperwidth}{!}{%")
#    file.write("\n")
    file.write(r"  \begin{tikzpicture}%")
    file.write("\n")
    file.write(r"    \node[inner sep=-1pt] (matplotlib_figure) at (0,0)")
    file.write("\n")
    file.write(r"    {\includegraphics{%s}};" % (master_file_name))
    file.write("\n")
    for key, value in panels_position_dict.items():
        file.write(r"    \node[inner sep=-1pt,rectangle] (inkscape_sketch) at (%.4f,%.4f)" % (value[0],value[1]))
        file.write("\n")
        file.write(r"    {\includegraphics[width=%.2fcm]{%s}};" % (panels_width_dict[key]*plot_occupy_fraction, key))
        file.write("\n")
    if draw_grid:
        file.write(r"    \draw[style=help lines] (%.4f,%.4f) grid (%.4f,%.4f);" % (figure_left_cm, figure_top_cm, figure_right_cm, figure_bottom_cm))
        file.write("\n")
    file.write(r"  \end{tikzpicture}%")
    file.write("\n")
#    file.write(r"}")
#    file.write("\n")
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
master_file_name, fig_size_out = some_matplotlib_figure(
    fig_size=figure_size_inch,
    label_names=label_names,
    label_positions=label_positions,
    label_text=label_text,
    label_text_positions=label_text_positions,
    subtitle_names=subtitle_names,
    subtitle_positions=subtitle_positions,
)

## create the composite figure
create_composite_figure(
    composite_figure_name_root,
    master_file_name,
    panels_position_dict,
    panels_width_dict,
    draw_grid=False,
    fig_size=fig_size_out
)

## clean files
os.system("rm *.log *.aux  *.dvi")
