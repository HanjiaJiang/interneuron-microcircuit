#!/bin/bash

# update script
root_folder="/home/jiang/git/interneuron-microcircuit-hj"
rsync -au $root_folder/cpfig_main.sh .

# define source directories
source_ctype_a="snake_ctype*/result/ctypestim_legend*.eps"
source_ctype_b="snake_ctype*/result/broken_axis/*.eps"
source_ctype_c="snake_ctype*/result/secondary/*.eps"
source_rs_static="snake_gs-static/result/*.eps"
source_rs_stp="snake_gs-stp/result/*.eps"

# define root target directory
target_root="makefig"
mkdir -p $target_root

# resting state
target_rs="$target_root/resting_state"
target_rs_best1="$target_rs/resting_state"
mkdir -p $target_rs
mkdir -p $target_rs_best1
rsync -au $source_rs_static $source_rs_stp $target_rs_best1

# ctypestim
target_ctype="$target_root/ctypestim_new"
target_ctype_l23="$target_ctype/ctypestim_l23"
target_ctype_l4="$target_ctype/ctypestim_l4"
mkdir -p $target_ctype
mkdir -p $target_ctype_l23
mkdir -p $target_ctype_l4
rsync -au $source_ctype_a $source_ctype_b $source_ctype_c $target_ctype_l23
rsync -au $source_ctype_a $source_ctype_b $source_ctype_c $target_ctype_l4
