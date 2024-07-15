#!/bin/bash

# Unzip
if [ -f "snakes_main.zip" ]; then
  unzip -o "snakes_main.zip"
fi
if [ -f "snakes_supp.zip" ]; then
  unzip -o "snakes_supp.zip"
fi

# Get current working directory
pwd=$PWD

# Generate figures that do not require snakemake workflow
cd biology/vpm
python vpm_ab.py
cd $pwd
cd STP
bash run_stp.sh
cd $pwd

# Search string to single out the snake folders
search_string="snake_"

# Iterate through all items (snakemake workflows) in the current directory
for dir in */ ; do
    # Check if it is a directory and contains the search string
    if [ -d "$dir" ] && [[ "$dir" == *"$search_string"* ]]; then
        echo "$dir"
        cd $dir
        # Run snakemake workflow
        bash snakemake.sh
        cd $pwd
    fi
done
