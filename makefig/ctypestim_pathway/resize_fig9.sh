#!/bin/bash

gs -o fig9.pdf -sDEVICE=pdfwrite -dDEVICEWIDTHPOINTS=237.6 -dDEVICEHEIGHTPOINTS=319.64125560538116 -dFIXEDMEDIA -dPDFFitPage -dCompatibilityLevel=1.4 pathways.pdf

pdf2ps fig9.pdf fig9.eps
