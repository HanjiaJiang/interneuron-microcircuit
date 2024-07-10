#!/bin/bash

# get current working directory
pwd=$PWD

# define root target directory
target_root="makefig"
mkdir -p $target_root

# resting state
source_rs_static="snake_gs-static/result/*.eps"
source_rs_stp="snake_gs-stp/result/*.eps"
source_rs_stp_wr="snake_gs-stp/result/w_mod_stp.eps"
target_rs="$target_root/resting_state"
target_rs_best1="$target_rs/resting_state"
target_stp="$target_root/STP"
mkdir -p $target_rs $target_rs_best1 $target_stp
rsync -au $source_rs_static $source_rs_stp $target_rs_best1
rsync -au $source_rs_stp_wr $target_stp
cd $target_rs
python makefig_resting.py
cd $pwd

# ctypestim
# source_ctype_a="snake_ctype*/result/ctypestim_legend*.eps"
# source_ctype_b="snake_ctype*/result/broken_axis/*.eps"
# source_ctype_c="snake_ctype*/result/secondary/*.eps"
# target_ctype="$target_root/ctypestim_new"
# target_ctype_l23="$target_ctype/ctypestim_l23"
# target_ctype_l4="$target_ctype/ctypestim_l4"
# mkdir -p $target_ctype $target_ctype_l23 $target_ctype_l4
# rsync -au $source_ctype_a $source_ctype_b $source_ctype_c $target_ctype_l23
# rsync -au $source_ctype_a $source_ctype_b $source_ctype_c $target_ctype_l4

# thalamic stimulation
source_tc_a="snake_tc-static_psth-a/result/psth_static.eps"
source_tc_b="snake_tc-static_psth-b/result/psth_static.eps"
source_tc_c="snake_tc-static_psth-c/result/psth_static.eps"
source_tc_d="snake_tc-stp_psth-c/result/psth_stp.eps"
target_tc_psth="$target_root/psth"
mkdir -p $target_tc_psth
rsync -au $source_tc_a "$target_tc_psth/psth_static_original.eps"
rsync -au $source_tc_b "$target_tc_psth/psth_static_shallow.eps"
rsync -au $source_tc_c "$target_tc_psth/psth_static_tc.eps"
rsync -au $source_tc_d "$target_tc_psth/psth_stp_tc.eps"
cd $target_tc_psth
python makefig_th.py
cd $pwd
