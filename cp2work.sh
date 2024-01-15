#!/bin/bash

echo "folder name?"
read name

if [ -z "${name}" ]; then name="copy"; fi

proxy="hanjia@login.inm.kfa-juelich.de"
host="hanjia@hambach.inm.kfa-juelich.de"
dest="~/../../work/users/jiang/${name}"

echo "rsync files to ${host}:${dest} ..."

ssh -J $proxy $host "mkdir -p ${dest}"

rsync -auv -e "ssh -A -J ${proxy}" --exclude="*.png" --exclude="*.tif" *.sh *.py *.csv *.yml model analysis biology conn STP figures snakemake $host:$dest

echo "done!"
