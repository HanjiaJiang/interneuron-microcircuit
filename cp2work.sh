#!/bin/bash

echo "folder name?"
read name

if [ -z "${name}" ]; then name="copy"; fi

proxy="hanjia@login.inm.kfa-juelich.de"
host="hanjia@hambach.inm.kfa-juelich.de"
dest="~/../../work/users/jiang/${name}"

echo "rsync files to ${host}:${dest} ..."

ssh -J $proxy $host "mkdir -p ${dest}"

rsync -auv -e "ssh -A -J ${proxy}" --exclude="*.png" *.sh *.py *.csv model analysis biology STP snakemake $host:$dest

rsync -auv -e "ssh -A -J ${proxy}" biology/*.png $host:$dest/biology

rsync -auv -e "ssh -A -J ${proxy}" STP/*.png $host:$dest/STP

echo "done!"
