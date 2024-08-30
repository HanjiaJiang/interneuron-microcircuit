import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import os
import sys

########## GIVE DATA FOLDER AND OUTPUT FILE NAME ##########
if len(sys.argv) > 1 and sys.argv[1] == "supp":
    name_roots = [
        'ctypestim_l23_ax2',
        'ctypestim_l23_tc',
        'ctypestim_l23_best2',
        'ctypestim_l23_best3',
    ]
else:
    name_roots = ['ctypestim_l23']

########## DEFINE PANELS AND THE FIGURE ##########
pwi, phi = 0.8, 1.4   # plot width inch, plot height inch
lhi = 0.2             # label (A, B, ...) height inch
shi_top = 0.2         # subtitle height inch (top)
shi_bottom = 0.05      # subtitle height inch (bottom)
ii = 0.2              # interval inch
panels_dict = {
    "ctypestim_0_static": {"width": pwi, "height": phi, "position": (0, phi+shi_bottom)},
    "ctypestim_0_stp":    {"width": pwi, "height": phi, "position": (pwi, phi+shi_bottom)},
    "ctypestim_0_static_Exc": {"width": pwi, "height": phi, "position": (0, 0)},
    "ctypestim_0_stp_Exc": {"width": pwi, "height": phi, "position": (pwi, 0)},

    "ctypestim_1_static": {"width": pwi, "height": phi, "position": (2*pwi+ii, phi+shi_bottom)},
    "ctypestim_1_stp":    {"width": pwi, "height": phi, "position": (3*pwi+ii, phi+shi_bottom)},
    "ctypestim_1_static_VIP": {"width": pwi, "height": phi, "position": (2*pwi+ii, 0)},
    "ctypestim_1_stp_VIP":    {"width": pwi, "height": phi, "position": (3*pwi+ii, 0)},

    "ctypestim_2_static": {"width": pwi, "height": phi, "position": (4*pwi+2*ii, phi+shi_bottom)},
    "ctypestim_2_stp":    {"width": pwi, "height": phi, "position": (5*pwi+2*ii, phi+shi_bottom)},
    "ctypestim_legend_0_ncol=1": {"width": pwi, "height": phi, "position": (4.5*pwi+2*ii, 0)},

    "ctypestim_3_static": {"width": pwi, "height": phi, "position": (6*pwi+3*ii, phi+shi_bottom)},
    "ctypestim_3_stp":    {"width": pwi, "height": phi, "position": (7*pwi+3*ii, phi+shi_bottom)},
    "ctypestim_3_static_Exc": {"width": pwi, "height": phi, "position": (6*pwi+3*ii, 0)},
    "ctypestim_3_stp_Exc":    {"width": pwi, "height": phi, "position": (7*pwi+3*ii, 0)},
}
final_panel_shrink = 1.0
figure_size_inch = (8*pwi+3*ii, 2*phi+shi_top+shi_bottom+lhi)

########## SET PANEL LABELS ##########
label_height = figure_size_inch[1] - 0.12
shift = 0.05
label_names = [
    [
        {"A": (0+shift, label_height)},
        {"B": (1.8+shift, label_height)},
        {"C": (3.6+shift, label_height)},
        {"D": (5.4+shift, label_height)},
    ],
]
label_text = [
    [
        {"L2/3 Exc stimulated": (0.2+shift, label_height)},
        {"L2/3 PV stimulated":  (2.0+shift, label_height)},
        {"L2/3 SOM stimulated": (3.8+shift, label_height)},
        {"L2/3 VIP stimulated": (5.6+shift, label_height)},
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
        subtitles=None,
        subtitle_size=8,
        name_root="",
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
    function_a(subtitles, size=subtitle_size, bold=False, ha="center", va="center")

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
        if not os.path.isfile(file_path + ".eps"):
            print(f"{file_path + '.eps'} does not exist!")
            continue
        position_cm = (figure_left_cm+value["position"][0]*cm_per_inch,figure_bottom_cm+value["position"][1]*cm_per_inch)
        file.write(r"    \node[inner sep=-1pt,rectangle,anchor=south west] (inkscape_sketch) at (%.4f,%.4f)" % position_cm)
        file.write("\n")
        file.write(r"    {\includegraphics[width=%.2fcm]{%s}};" % (value["width"]*cm_per_inch*final_panel_shrink, file_path))
        file.write("\n")
    file.write(r"  \end{tikzpicture}%")
    file.write("\n")
    file.write(r"\end{document}")
    file.write("\n")

    file.close()

    ## generate pdf of composite figure using pdflatex
    os.system('pdflatex %s.tex' % name_root)

    ## generate eps of composite figure
    os.system('latex %s.tex; dvips -o %s.eps %s.dvi' % (name_root,name_root,name_root))

    return 0

########################################

def run_all():
    for name_root in name_roots:
        if not os.path.isdir(name_root):
            continue
        subtitle_height_top = figure_size_inch[1] - 0.3
        shift = 0.05 if name_root == "ctypestim_l23_tc" else 0.1
        if name_root == "ctypestim_l23":
            text_static = "Base"
            text_stp = "Base-STP"
            subtitle_size = 8
        elif name_root == "ctypestim_l23_tc":
            text_static = "Static synapses\n(TC-adjusted)"
            text_stp = "STP\n(TC-adjusted-STP)"
            subtitle_size = 6
        else:
            text_static = "Static synapses"
            text_stp = "STP"
            subtitle_size = 8
        subtitles = [
            [
                {text_static:     (0.4+shift,     subtitle_height_top)},
                {text_stp:        (1.2+shift,     subtitle_height_top)},
                {text_static:     (1.8+0.4+shift, subtitle_height_top)},
                {text_stp:        (1.8+1.2+shift, subtitle_height_top)},
                {text_static:     (3.6+0.4+shift, subtitle_height_top)},
                {text_stp:        (3.6+1.2+shift, subtitle_height_top)},
                {text_static:     (5.4+0.4+shift, subtitle_height_top)},
                {text_stp:        (5.4+1.2+shift, subtitle_height_top)}],
        ]

        ## create a matplotlib master figure and save as pdf (and eps)
        # (this figure defines the layout of the final composite figure)
        master_file_name, fig_size_out = some_matplotlib_figure(
            fig_size=figure_size_inch,
            subtitles=subtitles,
            subtitle_size=subtitle_size,
            name_root=name_root,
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

run_all()
