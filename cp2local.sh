#!/bin/bash

# define folder paths

echo "Local folder to rsync to?"
read work_path

# sync to folder
echo "rsync files to $work_path ..."
rsync -auv --exclude="*.png" --exclude="*.tif" --exclude="__pycache__" --exclude=".git" \
  *.sh *.py *.csv *.yml .gitignore README.md LICENSE model analysis biology conn STP figures snakemake makefig $work_path
echo "done!"
