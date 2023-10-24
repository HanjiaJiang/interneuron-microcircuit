#!/bin/bash

# Get folder names
rootdir=$(basename $PWD)

# Create corresponding folders and copy
simdir="sims"
mkdir -p ~/$simdir ~/$simdir/$rootdir
rsync -au * ~/$simdir/$rootdir --delete --exclude "scans" --exclude "log"
