#!/bin/bash

# define host and proxy
host="hanjia@hambach.inm.kfa-juelich.de"
proxy="hanjia@login.inm.kfa-juelich.de"

# include simulate.py or not
echo "exclude simulate.py? (y/N)"
read exclude_simulate
if [[ $exclude_simulate = "y" ]]
  then
    exclude1="simulate.py"
  else
    exclude1="none"
fi

# read folder paths
echo "root folder name? (default=sims)"
read root_folder

echo "work folder name? (default=copy)"
read work_folder

# define folder paths
if [[ -z $work_folder ]]
  then work_folder="copy"
fi
if [[ -z $root_folder ]]
  then
    # default
    work_path="sims/${work_folder}"
    root_path="~/../../work/users/jiang/sims"
  else
    # given
    work_path="${root_folder}/${work_folder}"
    root_path="~/../../work/users/jiang/${root_folder}"
fi
work_path="~/../../work/users/jiang/${work_path}"

# make folders
ssh -J $proxy $host "mkdir -p ${root_path}"
ssh -J $proxy $host "mkdir -p ${work_path}"

# sync to folder
echo "rsync files to ${host}:${work_path} ..."
rsync -auv -e "ssh -A -J ${proxy}" --exclude="*.png" --exclude="*.tif" --exclude="__pycache__" --exclude=".git" --exclude="${exclude1}" \
  *.sh *.py *.csv *.yml .gitignore README.md LICENSE model analysis biology conn STP figures snakemake makefig bash $host:$work_path
echo "done!"
