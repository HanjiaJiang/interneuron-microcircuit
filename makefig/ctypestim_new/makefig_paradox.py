import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import os

########## GIVE DATA FOLDER AND OUTPUT FILE NAME ##########
name_root = 'paradox'

########## GIVE PANEL FILE NAMES ##########
plot_width_inch, plot_height_inch = 0.8, 1.4
label_height_inch = 0.15
subtitle_height_inch = 0.0
interval_inch = 0.2
file_a = "ctypestim_ctypestim-target=1,stim_level=100.0,e2e_factor=1.0,ko=0.0_static_PV"   # Original
file_b = "ctypestim_ctypestim-target=1,stim_level=100.0,e2e_factor=0.0,ko=0.0_static_PV"   # Exc=>Exc *= 0
file_c = "ctypestim_ctypestim-target=1,stim_level=100.0,e2e_factor=128.0,ko=0.0_static_PV" # Exc=>Exc *= 1/128
file_d = "ctypestim_ctypestim-target=1,stim_level=100.0,e2e_factor=1.0,ko=1.0_static_PV"   # K.O. VIP=>Exc, VIP=>PV, VIP=>VIP in L2/3
file_e = "ctypestim_ctypestim-target=1,stim_level=100.0,e2e_factor=1.0,ko=2.0_static_PV"   # K.O. L4 to L6
file_f = "ctypestim_ctypestim-target=1,stim_level=100.0,e2e_factor=1.0,ko=3.0_static_PV"   # K.O. both
file_g = "ctypestim_ctypestim-target=1,stim_level=8.0,e2e_factor=1.0,ko=0.0_static_PV"     # 0 to 8 spikes/s
file_h = "ctypestim_201_static_PV"                                                         # Ax2

panels_dict = {
    file_a: {"width": plot_width_inch, "height": plot_height_inch, "position": (0.5*plot_width_inch, 1.5*plot_height_inch+label_height_inch+subtitle_height_inch)},
    file_b: {"width": plot_width_inch, "height": plot_height_inch, "position": (1.5*plot_width_inch, 1.5*plot_height_inch+label_height_inch+subtitle_height_inch)},

    file_c: {"width": plot_width_inch, "height": plot_height_inch, "position": (2.5*plot_width_inch, 1.5*plot_height_inch+label_height_inch+subtitle_height_inch)},
    file_d: {"width": plot_width_inch, "height": plot_height_inch, "position": (3.5*plot_width_inch, 1.5*plot_height_inch+label_height_inch+subtitle_height_inch)},

    file_e: {"width": plot_width_inch, "height": plot_height_inch, "position": (0.5*plot_width_inch, 0.5*plot_height_inch)},
    file_f: {"width": plot_width_inch, "height": plot_height_inch, "position": (1.5*plot_width_inch, 0.5*plot_height_inch)},

    file_g: {"width": plot_width_inch, "height": plot_height_inch, "position": (2.5*plot_width_inch, 0.5*plot_height_inch)},
    file_h: {"width": plot_width_inch, "height": plot_height_inch, "position": (3.5*plot_width_inch, 0.5*plot_height_inch)},
}
final_panel_shrink = 1.0
figure_size_inch = (4*plot_width_inch, 2*plot_height_inch+2*subtitle_height_inch+2*label_height_inch)

########## SET PANEL LABELS ##########
label_height_top = figure_size_inch[1] - 0.1
label_height_bottom = figure_size_inch[1]/2 - 0.1
shift = 0.05
label_names = [
    [
        {"A": (0+shift, label_height_top)},
        {"B": (0.8+shift, label_height_top)},
        {"C": (1.6+shift, label_height_top)},
        {"D": (2.4+shift, label_height_top)},
    ],
    [
        {"E": (0+shift, label_height_bottom)},
        {"F": (0.8+shift, label_height_bottom)},
        {"G": (1.6+shift, label_height_bottom)},
        {"H": (2.4+shift, label_height_bottom)},
    ],
]
label_text = [
    [
        #{"L2/3 Exc stimulated": (0.2, label_height)},
        #{"L2/3 PV stimulated":  (2.0, label_height)},
        #{"L2/3 SOM stimulated": (3.8, label_height)},
        #{"L2/3 VIP stimulated": (5.6, label_height)},
    ],
]
subtitle_height = 1.5
shift = 0.1
subtitles = [
    [
        #{"Base":     (0.4+shift,     subtitle_height)},
        #{"Base-STP": (1.2+shift,     subtitle_height)},
        #{"Base":     (1.8+0.4+shift, subtitle_height)},
        #{"Base-STP": (1.8+1.2+shift, subtitle_height)},
        #{"Base":     (3.6+0.4+shift, subtitle_height)},
        #{"Base-STP": (3.6+1.2+shift, subtitle_height)},
        #{"Base":     (5.4+0.4+shift, subtitle_height)},
        #{"Base-STP": (5.4+1.2+shift, subtitle_height)}
    ],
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

    function_a(label_names, size=10, bold=True, ha="left", va="center")
    function_a(label_text, size=10, bold=False, ha="left", va="center")
    function_a(subtitles, size=8, bold=False, ha="center", va="center")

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
