#!/bin/bash

gs -o fig1.pdf -sDEVICE=pdfwrite -dDEVICEWIDTHPOINTS=489.6 -dDEVICEHEIGHTPOINTS=326.63314285714284 -dFIXEDMEDIA -dPDFFitPage -dCompatibilityLevel=1.4 model-overview.pdf
gs -o fig2.pdf -sDEVICE=pdfwrite -dDEVICEWIDTHPOINTS=77.04 -dDEVICEHEIGHTPOINTS=174.96 -dFIXEDMEDIA -dPDFFitPage -dCompatibilityLevel=1.4 dimensions.pdf

pdf2ps fig1.pdf fig1.eps
pdf2ps fig2.pdf fig2.eps
