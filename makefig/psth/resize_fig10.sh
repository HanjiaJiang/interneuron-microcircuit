#!/bin/bash

gs -o fig10.pdf -sDEVICE=pdfwrite -dDEVICEWIDTHPOINTS=489.59999999999997 -dDEVICEHEIGHTPOINTS=288.23689776733255 -dFIXEDMEDIA -dPDFFitPage -dCompatibilityLevel=1.4 thalamic_psth.pdf

pdf2ps fig10.pdf fig10.eps
