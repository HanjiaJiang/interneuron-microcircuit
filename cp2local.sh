#!/bin/bash

# define folder paths
pwd=$PWD
source="/home/jiang/git/interneuron-microcircuit-hj"

# sync to folder
echo "rsync files from $source ..."
cd $source
rsync -auv --exclude="*.png" --exclude="*.tif" --exclude="__pycache__" --exclude=".git" \
  --exclude="*.eps" --exclude="*.tex" --exclude="*.pdf" \
  *.sh *.py *.csv *.yml .gitignore README.md LICENSE analysis biology conn model STP snakemake makefig $pwd
pathway="makefig/ctypestim_pathway"
rsync -auv $pathway/Exc-PV-SOM.eps $pathway/Exc-SOM-Exc.eps $pathway/PV-SOM-VIP.eps $pwd/$pathway
cd $pwd
echo "done!"
