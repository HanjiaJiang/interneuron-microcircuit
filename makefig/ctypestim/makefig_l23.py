import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import os

########## GIVE THE NAME OF THE COMPOSITE FIGURE TO BE GENERATED ##########
composite_figure_name_root = 'ctypestim_l23'

########## GIVE PANEL FILE NAMES ##########
#file_a1 = {"name": "L23_EXCstim", "width": 1.5, "height": 1.5*(3/4)}
#file_a2 = {"name": "L23_PVstim", "width": 1.5, "height": 1.5*(3/4)}
#file_a3 = {"name": "L23_SOMstim", "width": 1.5, "height": 1.5*(3/4)}
#file_a4 = {"name": "L23_VIPstim", "width": 1.5, "height": 1.5*(3/4)}
file_b1 = {"name": "ctype_stim_0_static", "width": 1.5, "height": 2.5}
file_b2 = {"name": "ctype_stim_1_static", "width": 1.5, "height": 2.5}
file_b3 = {"name": "ctype_stim_2_static", "width": 1.5, "height": 2.5}
file_b4 = {"name": "ctype_stim_3_static", "width": 1.5, "height": 2.5}
file_c1 = {"name": "ctype_stim_0_stp", "width": 1.5, "height": 2.5}
file_c2 = {"name": "ctype_stim_1_stp", "width": 1.5, "height": 2.5}
file_c3 = {"name": "ctype_stim_2_stp", "width": 1.5, "height": 2.5}
file_c4 = {"name": "ctype_stim_3_stp", "width": 1.5, "height": 2.5}

########## GIVE PANEL DIMENSIONS in inch (width, height) ##########
# Scale the width and height together according to the original dimentions
panel_width = 1.5
panel_a_height = panel_width*(3/4)
panel_b_height = 2.5
panel_c_height = 2.5
label_space_height_inch = 0.3
final_panel_shrink = 0.95

########## SET PANEL LABEL NAMES ##########
label_names = [
    ["A", "", "", ""],
    ["B", "", "", ""],
#    ["C", "", "", ""],
]
label_text = [
#    ["", "", "", ""],
    ["Static synapses", "", "", ""],
    ["STP", "", "", ""],
]
subtitle_names = [
#    ["", "", "", ""],
    ["", "", "", ""],
    ["", "", "", ""],
]

# get figure dimensions in inch
figure_size_inch = (panel_width*4, panel_b_height+panel_c_height+label_space_height_inch*2)
#figure_size_inch = (panel_width*4, panel_a_height+panel_b_height+panel_c_height+label_space_height_inch*3)

# get figure dimensions in cm
cm_per_inch = 2.54
figure_size_cm = (figure_size_inch[0]*cm_per_inch, figure_size_inch[1]*cm_per_inch)
label_space_height_cm = label_space_height_inch*cm_per_inch

# get boundary positions
figure_left_cm = -figure_size_cm[0]/2
figure_bottom_cm = -figure_size_cm[1]/2

# define panel positions in the composite figure
panel_width_cm = panel_width*cm_per_inch
panel_a_height_cm = panel_a_height*cm_per_inch
panel_b_height_cm = panel_b_height*cm_per_inch
panel_c_height_cm = panel_c_height*cm_per_inch
lshc = label_space_height_cm
panels_position_dict = {
#    file_a1["name"]: (figure_left_cm+0.5*panel_width_cm, figure_bottom_cm+panel_c_height_cm+panel_b_height_cm+0.5*panel_a_height_cm+2*lshc),
#    file_a2["name"]: (figure_left_cm+1.5*panel_width_cm, figure_bottom_cm+panel_c_height_cm+panel_b_height_cm+0.5*panel_a_height_cm+2*lshc),
#    file_a3["name"]: (figure_left_cm+2.5*panel_width_cm, figure_bottom_cm+panel_c_height_cm+panel_b_height_cm+0.5*panel_a_height_cm+2*lshc),
#    file_a4["name"]: (figure_left_cm+3.5*panel_width_cm, figure_bottom_cm+panel_c_height_cm+panel_b_height_cm+0.5*panel_a_height_cm+2*lshc),
    file_b1["name"]: (figure_left_cm+0.5*panel_width_cm, figure_bottom_cm+panel_c_height_cm+0.5*panel_b_height_cm+lshc),
    file_b2["name"]: (figure_left_cm+1.5*panel_width_cm, figure_bottom_cm+panel_c_height_cm+0.5*panel_b_height_cm+lshc),
    file_b3["name"]: (figure_left_cm+2.5*panel_width_cm, figure_bottom_cm+panel_c_height_cm+0.5*panel_b_height_cm+lshc),
    file_b4["name"]: (figure_left_cm+3.5*panel_width_cm, figure_bottom_cm+panel_c_height_cm+0.5*panel_b_height_cm+lshc),
    file_c1["name"]: (figure_left_cm+0.5*panel_width_cm, figure_bottom_cm+0.5*panel_c_height_cm),
    file_c2["name"]: (figure_left_cm+1.5*panel_width_cm, figure_bottom_cm+0.5*panel_c_height_cm),
    file_c3["name"]: (figure_left_cm+2.5*panel_width_cm, figure_bottom_cm+0.5*panel_c_height_cm),
    file_c4["name"]: (figure_left_cm+3.5*panel_width_cm, figure_bottom_cm+0.5*panel_c_height_cm),

}
panels_width_dict = {
#    file_a1["name"]: panel_width_cm,
#    file_a2["name"]: panel_width_cm,
#    file_a3["name"]: panel_width_cm,
#    file_a4["name"]: panel_width_cm,
    file_b1["name"]: panel_width_cm,
    file_b2["name"]: panel_width_cm,
    file_b3["name"]: panel_width_cm,
    file_b4["name"]: panel_width_cm,
    file_c1["name"]: panel_width_cm,
    file_c2["name"]: panel_width_cm,
    file_c3["name"]: panel_width_cm,
    file_c4["name"]: panel_width_cm,
}

# set label positions (inch)
w0, w1 = 0.1, 0.25
h0, h1, h2 = 0.0, 0.05, 0.1
base_a = panel_c_height + panel_b_height + panel_a_height + 2*label_space_height_inch
base_b = panel_c_height + panel_b_height + label_space_height_inch
base_c = panel_c_height
label_positions = [
#    [(w0, base_a+h0+h1+h2), (0, 0), (0, 0), (0, 0)],
    [(w0, base_b+h0+h1+h2), (0, 0), (0, 0), (0, 0)],
    [(w0, base_c+h0+h1+h2), (0, 0), (0, 0), (0, 0)],
]
label_text_positions = [
#    [(w0+w1, base_a+h0+h1+h2), (0, 0), (0, 0), (0, 0)],
    [(w0+w1, base_b+h0+h1+h2), (0, 0), (0, 0), (0, 0)],
    [(w0+w1, base_c+h0+h1+h2), (0, 0), (0, 0), (0, 0)],
]
subtitle_positions = [
#    [(w0+w1, base_a+h0+h1), (0, 0), (0, 0), (0, 0)],
    [(w0+w1, base_b+h0+h1), (0, 0), (0, 0), (0, 0)],
    [(w0+w1, base_c+h0+h1), (0, 0), (0, 0), (0, 0)],
]

def panel_label(s, pos, size=15, bold=True, transform="figure", ha="left", va="center"):
    ax = plt.gca()
    fig = plt.gcf()
    transform_object = fig.dpi_scale_trans if transform == "figure" else ax.transAxes
    if bold:
        plt.text(pos[0],pos[1],r'\bfseries{}%s' % s,transform=transform_object,ha=ha,va=va,size=size)
    else:
        plt.text(pos[0],pos[1],r'%s' % s,transform=transform_object,ha=ha,va=va,size=size)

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
                    panel_label(label_names[i][j], label_positions[i][j], size=15)
                except:
                    pass
            if isinstance(label_text, list) and isinstance(label_text_positions, list):
                try:
                    panel_label(label_text[i][j], label_text_positions[i][j], size=10, bold=False)
                except:
                    pass
            if isinstance(subtitle_names, list) and isinstance(subtitle_positions, list):
                try:
                    panel_label(subtitle_names[i][j], subtitle_positions[i][j], size=10, bold=False, ha="center")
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
        file.write(r"    {\includegraphics[width=%.2fcm]{%s}};" % (panels_width_dict[key]*final_panel_shrink, key))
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
