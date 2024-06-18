import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import os

########## GIVE DATA FOLDER AND OUTPUT FILE NAME ##########
# name_root = 'ctypestim_l4_ax2'
name_root = 'ctypestim_l4_thbest'

########## DEFINE PANELS AND THE FIGURE ##########
plot_width_inch, plot_height_inch = 0.8, 1.4
label_height_inch = 0.2
subtitle_height_inch = 0.2
interval_inch = 0.2
legend_height_inch = 0.2
legend_width_inch = 3.2
panels_dict = {
    "ctypestim_4_static": {"width": plot_width_inch, "height": plot_height_inch, "position": (0.5*plot_width_inch, 0.5*plot_height_inch+legend_height_inch)},
    "ctypestim_4_stp":    {"width": plot_width_inch, "height": plot_height_inch, "position": (1.5*plot_width_inch, 0.5*plot_height_inch+legend_height_inch)},

    "ctypestim_5_static": {"width": plot_width_inch, "height": plot_height_inch, "position": (2.5*plot_width_inch+interval_inch, 0.5*plot_height_inch+legend_height_inch)},
    "ctypestim_5_stp":    {"width": plot_width_inch, "height": plot_height_inch, "position": (3.5*plot_width_inch+interval_inch, 0.5*plot_height_inch+legend_height_inch)},

    "ctypestim_6_static": {"width": plot_width_inch, "height": plot_height_inch, "position": (4.5*plot_width_inch+2*interval_inch, 0.5*plot_height_inch+legend_height_inch)},
    "ctypestim_6_stp":    {"width": plot_width_inch, "height": plot_height_inch, "position": (5.5*plot_width_inch+2*interval_inch, 0.5*plot_height_inch+legend_height_inch)},
    "ctypestim_legend_4_ncol=4":    {"width": legend_width_inch, "height": legend_height_inch, "position": (3*plot_width_inch+interval_inch, 0.5*legend_height_inch)},
}
final_panel_shrink = 1.0
figure_size_inch = (6*plot_width_inch+2*interval_inch, plot_height_inch+subtitle_height_inch+label_height_inch+legend_height_inch)

########## SET PANEL LABELS ##########
label_height = 1.9
shift = 0.1
label_names = [
    [
        {"A": (0+shift, label_height)},
        {"B": (1.8+shift, label_height)},
        {"C": (3.6+shift, label_height)},
    ],
]
label_text = [
    [
        {"L4 Exc stimulated": (0.2+shift, label_height)},
        {"L4 PV stimulated":  (2.0+shift, label_height)},
        {"L4 SOM stimulated": (3.8+shift, label_height)},
    ],
]
subtitle_height = 1.7
shift = 0.05 if name_root == "ctypestim_l4_thbest" else 0.1
text_static = "Static synapses\n(TC-adjusted)" if name_root == "ctypestim_l4_thbest" else "Static synapses"
text_stp = "STP\n(TC-adjusted-STP)" if name_root == "ctypestim_l4_thbest" else "STP"
subtitles = [
    [
        {text_static:     (0.4+shift,     subtitle_height)},
        {text_stp:        (1.2+shift,     subtitle_height)},
        {text_static:     (1.8+0.4+shift, subtitle_height)},
        {text_stp:        (1.8+1.2+shift, subtitle_height)},
        {text_static:     (3.6+0.4+shift, subtitle_height)},
        {text_stp:        (3.6+1.2+shift, subtitle_height)},
    ]
]

# get figure dimensions in cm
cm_per_inch = 2.54
figure_size_cm = (figure_size_inch[0]*cm_per_inch, figure_size_inch[1]*cm_per_inch)
figure_left_cm = -figure_size_cm[0]/2
figure_bottom_cm = -figure_size_cm[1]/2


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
        dpi=400,                     ## print resolution
    ):

    plt.rcParams['text.usetex'] = True
    #plt.rcParams['font.size']= font_size
    plt.figure(1,figsize=fig_size,dpi=dpi)
    plt.clf()

    # Do it without subplots
    plt.axis("off")

    def function_a(list_in, size, bold, ha, va):
        for x in list_in:
            for y in x:
                try:
                    panel_label(list(y.keys())[0], list(y.values())[0], size=size, bold=bold, ha=ha, va=va)
                except:
                    pass

    function_a(label_names, size=12, bold=True, ha="left", va="center")
    function_a(label_text, size=8, bold=False, ha="left", va="center")
    function_a(subtitles, size=6, bold=False, ha="center", va="center")

    fname = os.path.join(name_root, 'master_figure')
    plt.savefig("%s.pdf" % fname)
    plt.savefig("%s.eps" % fname)

    return fname, fig_size

def create_composite_figure(name_root,master_file_name,panels_dict,draw_grid=False,fig_size=(10,10)):

    file = open('%s.tex' % name_root , 'w')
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
    for key, value in panels_dict.items():
        file_path = os.path.join(name_root, key)
        position_cm = (figure_left_cm+value["position"][0]*cm_per_inch,figure_bottom_cm+value["position"][1]*cm_per_inch)
        file.write(r"    \node[inner sep=-1pt,rectangle] (inkscape_sketch) at (%.4f,%.4f)" % position_cm)
        file.write("\n")
        file.write(r"    {\includegraphics[width=%.2fcm]{%s}};" % (value["width"]*cm_per_inch*final_panel_shrink, file_path))
        file.write("\n")
    file.write(r"  \end{tikzpicture}%")
    file.write("\n")
    file.write(r"\end{document}")
    file.write("\n")

    file.close()

    ## generate eps of composite figure
    os.system('latex %s.tex; dvips -o %s.eps %s.dvi' % (name_root,name_root,name_root))

    return 0

########################################

## create a matplotlib master figure and save as pdf (and eps)
# (this figure defines the layout of the final composite figure)
master_file_name, fig_size_out = some_matplotlib_figure(
    fig_size=figure_size_inch,
)

## create the composite figure
create_composite_figure(
    name_root,
    master_file_name,
    panels_dict,
    fig_size=fig_size_out
)

## clean files
os.system("rm *.log *.aux  *.dvi")
