import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import os

########## GIVE THE NAME OF THE COMPOSITE FIGURE TO BE GENERATED ##########
composite_figure_name_root = 'ctypestim_l23'

########## GIVE PANEL FILE NAMES ##########
plot_width_inch, plot_height_inch = 0.8, 1.6
legend_width_inch, legend_height_inch = 0.0, 0.0 #1.6, 0.2

#file_exc0_middle = {"name": "ctypestim_legend_0", "width": legend_width_inch, "height": legend_height_inch}
#file_pv0_middle = {"name": "ctypestim_legend_1", "width": legend_width_inch, "height": legend_height_inch}
#file_som0_middle = {"name": "ctypestim_legend_2", "width": legend_width_inch, "height": legend_height_inch}
#file_vip0_middle = {"name": "ctypestim_legend_3", "width": legend_width_inch, "height": legend_height_inch}

file_exc1_left = {"name": "ctypestim_0_static", "width": plot_width_inch, "height": plot_height_inch}
file_exc1_right = {"name": "ctypestim_0_stp", "width": plot_width_inch, "height": plot_height_inch}
file_exc2_left = {"name": "ctypestim_legend_0", "width": plot_width_inch, "height": plot_height_inch}
file_exc2_right = {"name": "ctypestim_0_stp_Exc", "width": plot_width_inch, "height": plot_height_inch}

file_pv1_left = {"name": "ctypestim_1_static", "width": plot_width_inch, "height": plot_height_inch}
file_pv1_right = {"name": "ctypestim_1_stp", "width": plot_width_inch, "height": plot_height_inch}
file_pv2_left = {"name": "ctypestim_1_static_VIP", "width": plot_width_inch, "height": plot_height_inch}
file_pv2_right = {"name": "ctypestim_1_stp_VIP", "width": plot_width_inch, "height": plot_height_inch}

file_som1_left = {"name": "ctypestim_2_static", "width": plot_width_inch, "height": plot_height_inch}
file_som1_right = {"name": "ctypestim_2_stp", "width": plot_width_inch, "height": plot_height_inch}

file_vip1_left = {"name": "ctypestim_3_static", "width": plot_width_inch, "height": plot_height_inch}
file_vip1_right = {"name": "ctypestim_3_stp", "width": plot_width_inch, "height": plot_height_inch}
file_vip2_left = {"name": "ctypestim_3_static_Exc", "width": plot_width_inch, "height": plot_height_inch}
file_vip2_right = {"name": "ctypestim_3_stp_Exc", "width": plot_width_inch, "height": plot_height_inch}


########## GIVE PANEL DIMENSIONS in inch (width, height) ##########
# Scale the width and height together according to the original dimentions
label_height_inch = 0.2
text_height_inch = 0.2
inter_space_inch = 0.3
final_panel_shrink = 0.95

########## SET PANEL LABEL NAMES ##########
label_names = [
    ["A", "", "B", "", "C", "", "D", ""],
    ["", "", "", "", "", "", "", ""],
]
label_text = [
    ["L2/3 Exc stimulated", "L2/3 PV stimulated", "L2/3 SOM stimulated", "L2/3 VIP stimulated"],
]
subtitle_names = [
    ["Base", "Base-STP", "Base", "Base-STP", "Base", "Base-STP", "Base", "Base-STP"],
    ["", "Base-STP\nvs. adjusted", "Base\nvs. adjusted", "Base-STP\nvs. adjusted", "", "", "Base\nvs. adjusted", "Base-STP\nvs. adjusted"],
]

# get figure dimensions in inch
figure_size_inch = (8*plot_width_inch+3*inter_space_inch, 2*plot_height_inch+2*text_height_inch+label_height_inch+legend_height_inch)

# get figure dimensions in cm
cm_per_inch = 2.54
figure_size_cm = (figure_size_inch[0]*cm_per_inch, figure_size_inch[1]*cm_per_inch)
label_height_cm = label_height_inch*cm_per_inch
text_height_cm = text_height_inch*cm_per_inch

# get boundary positions
figure_left_cm = -figure_size_cm[0]/2
figure_bottom_cm = -figure_size_cm[1]/2

# define panel positions (cm)
plot_width_cm = plot_width_inch*cm_per_inch
plot_height_cm = plot_height_inch*cm_per_inch
legend_width_cm = legend_width_inch*cm_per_inch
legend_height_cm = legend_height_inch*cm_per_inch
inter_space_cm = inter_space_inch*cm_per_inch
h_legend = 2*plot_height_cm+2*text_height_cm+0.5*legend_height_inch
panels_position_dict = {
#    file_exc0_middle["name"]: (0.5*legend_width_cm, h_legend),
#    file_pv0_middle["name"]: (1.5*legend_width_cm+inter_space_cm, h_legend),
#    file_som0_middle["name"]: (2.5*legend_width_cm+2*inter_space_cm, h_legend),
#    file_vip0_middle["name"]: (3.5*legend_width_cm+3*inter_space_cm, h_legend),

    file_exc1_left["name"]: (0.5*plot_width_cm, 1.5*plot_height_cm+text_height_cm),
    file_exc1_right["name"]: (1.5*plot_width_cm, 1.5*plot_height_cm+text_height_cm),
    file_exc2_left["name"]: (0.5*plot_width_cm, 0.5*plot_height_cm),    
    file_exc2_right["name"]: (1.5*plot_width_cm, 0.5*plot_height_cm),

    file_pv1_left["name"]: (2.5*plot_width_cm+inter_space_cm, 1.5*plot_height_cm+text_height_cm),
    file_pv1_right["name"]: (3.5*plot_width_cm+inter_space_cm, 1.5*plot_height_cm+text_height_cm),
    file_pv2_left["name"]: (2.5*plot_width_cm+inter_space_cm, 0.5*plot_height_cm),
    file_pv2_right["name"]: (3.5*plot_width_cm+inter_space_cm, 0.5*plot_height_cm),

    file_som1_left["name"]: (4.5*plot_width_cm+2*inter_space_cm, 1.5*plot_height_cm+text_height_cm),
    file_som1_right["name"]: (5.5*plot_width_cm+2*inter_space_cm, 1.5*plot_height_cm+text_height_cm),

    file_vip1_left["name"]: (6.5*plot_width_cm+3*inter_space_cm, 1.5*plot_height_cm+text_height_cm),
    file_vip1_right["name"]: (7.5*plot_width_cm+3*inter_space_cm, 1.5*plot_height_cm+text_height_cm),
    file_vip2_left["name"]: (6.5*plot_width_cm+3*inter_space_cm, 0.5*plot_height_cm),
    file_vip2_right["name"]: (7.5*plot_width_cm+3*inter_space_cm, 0.5*plot_height_cm),
}
panels_width_dict = {
#    file_exc0_middle["name"]: legend_width_cm,
#    file_pv0_middle["name"]: legend_width_cm,
#    file_som0_middle["name"]: legend_width_cm,
#    file_vip0_middle["name"]: legend_width_cm,

    file_exc1_left["name"]: plot_width_cm,
    file_exc1_right["name"]: plot_width_cm,
    file_exc2_left["name"]: plot_width_cm,
    file_exc2_right["name"]: plot_width_cm,

    file_pv1_left["name"]: plot_width_cm,
    file_pv1_right["name"]: plot_width_cm,
    file_pv2_left["name"]: plot_width_cm,
    file_pv2_right["name"]: plot_width_cm,

    file_som1_left["name"]: plot_width_cm,
    file_som1_right["name"]: plot_width_cm,

    file_vip1_left["name"]: plot_width_cm,
    file_vip1_right["name"]: plot_width_cm,
    file_vip2_left["name"]: plot_width_cm,
    file_vip2_right["name"]: plot_width_cm,
}

# set label positions (inch)
h1 = 2*plot_height_inch+2*text_height_inch+legend_height_inch+0.5*label_height_inch
label_positions = [
    [
     (0, h1), (0, 0),
     (2*plot_width_inch+inter_space_inch, h1), (0, 0),
     (4*plot_width_inch+2*inter_space_inch, h1), (0, 0),
     (6*plot_width_inch+3*inter_space_inch, h1), (0, 0)
    ],
    [
     (0, 0), (0, 0),
     (0, 0), (0, 0),
     (0, 0), (0, 0),
     (0, 0), (0, 0)
    ],
]
w1 = 0.3
label_text_positions = [
    [(0+w1, h1),
     (2*plot_width_inch+inter_space_inch+w1, h1),
     (4*plot_width_inch+2*inter_space_inch+w1, h1),
     (6*plot_width_inch+3*inter_space_inch+w1, h1)],
]
h2 = 2*plot_height_inch+1.0*text_height_inch
h3 = 1*plot_height_inch+0.3*text_height_inch
subtitle_positions = [
    [
     (0.5*plot_width_inch, h2),
     (1.5*plot_width_inch, h2),
     (2.5*plot_width_inch+inter_space_inch, h2),
     (3.5*plot_width_inch+inter_space_inch, h2),
     (4.5*plot_width_inch+2*inter_space_inch, h2),
     (5.5*plot_width_inch+2*inter_space_inch, h2),
     (6.5*plot_width_inch+3*inter_space_inch, h2),
     (7.5*plot_width_inch+3*inter_space_inch, h2),
    ],
    [
     (0.5*plot_width_inch, h3),
     (1.5*plot_width_inch, h3),
     (2.5*plot_width_inch+inter_space_inch, h3),
     (3.5*plot_width_inch+inter_space_inch, h3),
     (4.5*plot_width_inch+2*inter_space_inch, h3),
     (5.5*plot_width_inch+2*inter_space_inch, h3),
     (6.5*plot_width_inch+3*inter_space_inch, h3),
     (7.5*plot_width_inch+3*inter_space_inch, h3),
    ],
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
                    panel_label(label_names[i][j], label_positions[i][j], size=12)
                except:
                    pass
            if isinstance(label_text, list) and isinstance(label_text_positions, list):
                try:
                    panel_label(label_text[i][j], label_text_positions[i][j], size=10, bold=False)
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
    file.write(r"  \begin{tikzpicture}%")
    file.write("\n")
    file.write(r"    \node[inner sep=-1pt] (matplotlib_figure) at (0,0)")
    file.write("\n")
    file.write(r"    {\includegraphics{%s}};" % (master_file_name))
    file.write("\n")
    for key, value in panels_position_dict.items():
        file.write(r"    \node[inner sep=-1pt,rectangle] (inkscape_sketch) at (%.4f,%.4f)" % (figure_left_cm+value[0],figure_bottom_cm+value[1]))
        file.write("\n")
        file.write(r"    {\includegraphics[width=%.2fcm]{%s}};" % (panels_width_dict[key]*final_panel_shrink, key))
        file.write("\n")
    if draw_grid:
        file.write(r"    \draw[style=help lines] (%.4f,%.4f) grid (%.4f,%.4f);" % (figure_left_cm, figure_top_cm, figure_right_cm, figure_bottom_cm))
        file.write("\n")
    file.write(r"  \end{tikzpicture}%")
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
