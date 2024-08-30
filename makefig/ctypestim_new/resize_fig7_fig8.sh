#!/bin/bash

gs -o fig7.pdf -sDEVICE=pdfwrite -dDEVICEWIDTHPOINTS=488.88 -dDEVICEHEIGHTPOINTS=226.98 -dFIXEDMEDIA -dPDFFitPage -dCompatibilityLevel=1.4 ctypestim_l23.pdf
gs -o fig8.pdf -sDEVICE=pdfwrite -dDEVICEWIDTHPOINTS=363.8664 -dDEVICEHEIGHTPOINTS=226.98 -dFIXEDMEDIA -dPDFFitPage -dCompatibilityLevel=1.4 ctypestim_l4.pdf

pdf2ps fig7.pdf fig7.eps
pdf2ps fig8.pdf fig8.eps

