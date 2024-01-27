#!/bin/bash

# Get folder names
currentdir=$(basename $PWD)
cd ..
rootdir=$(basename $PWD)
cd $currentdir

# Create corresponding folders and copy
simdir="sims"
mkdir -p ~/$simdir ~/$simdir/$rootdir ~/$simdir/$rootdir/$currentdir
rsync -au * ~/$simdir/$rootdir/$currentdir --delete --exclude "scans" --exclude "log"
