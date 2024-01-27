#!/bin/bash

echo "folder name? (default=copy)"
read folder
if [ -z "${folder}" ]; then folder="copy"; fi

echo "root folder name? (default=sims)"
read rfolder
if [[ -z $rfolder ]]
  then
    # default root folder
    name=sims/"${folder}"
  else
    # path = root folder name + folder name
    name="${rfolder}"/"${folder}"
    # create root folder
    dest_root="~/../../work/users/jiang/${rfolder}"
    ssh -J $proxy $host "mkdir -p ${dest_root}"
fi

proxy="hanjia@login.inm.kfa-juelich.de"
host="hanjia@hambach.inm.kfa-juelich.de"
dest="~/../../work/users/jiang/${name}"

echo "rsync files to ${host}:${dest} ..."

ssh -J $proxy $host "mkdir -p ${dest}"

rsync -auv -e "ssh -A -J ${proxy}" --exclude="*.png" --exclude="*.tif" * .gitignore model analysis biology conn STP figures snakemake .git $host:$dest

echo "done!"
