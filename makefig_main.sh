#!/bin/bash

# get current working directory
pwd=$PWD

# define root target directory
target_root="$pwd/makefig"
mkdir -p $target_root

# resting state
source_rs_static="snake_gs-static/result/*.eps"
source_rs_stp="snake_gs-stp/result/*.eps"
source_raster_static="snake_gs-static/instance/*/plotraster*.eps"
source_raster_stp="snake_gs-stp/instance/*/plotraster*.eps"
target_rs="$target_root/resting_state"
target_rs_best1="$target_rs/resting_state"
mkdir -p $target_rs $target_rs_best1 $target_stp
rsync -au $source_rs_static $source_rs_stp $source_raster_static $source_raster_stp $target_rs_best1
cd $target_rs
python makefig_resting.py
cd $pwd

# ctypestim
target_ctype="$target_root/ctypestim_new"
target_ctype_l23="$target_ctype/ctypestim_l23"
target_ctype_l4="$target_ctype/ctypestim_l4"
target_ctype_pathway="$target_root/ctypestim_pathway"
mkdir -p $target_ctype $target_ctype_l23 $target_ctype_l4 $target_ctype_pathway
declare -a arr=("0" "1" "2" "3" "4" "5" "6")
for tmp in "${arr[@]}"; do
  source_ctype_a="snake_ctype*_$tmp/result/ctypestim_legend*.eps"
  source_ctype_b="snake_ctype*_$tmp/result/broken_axis/*.eps"
  source_ctype_c="snake_ctype*_$tmp/result/secondary/*.eps"
  rsync -au $source_ctype_a $source_ctype_b $source_ctype_c $target_ctype_l23
  rsync -au $source_ctype_a $source_ctype_b $source_ctype_c $target_ctype_l4
  rsync -au $source_ctype_c $target_ctype_pathway
done
cd $target_ctype
python makefig_l23.py
python makefig_l4.py
cd $pwd
cd $target_ctype_pathway
python makefig_pathways.py
cd $pwd

# thalamic stimulation
source_tc_a="snake_tc-static_psth-a/result/psth_static.eps"
source_tc_b="snake_tc-static_psth-b/result/psth_static.eps"
source_tc_c="snake_tc-static_psth-c/result/psth_static.eps"
source_tc_d="snake_tc-stp_psth-c/result/psth_stp.eps"
source_tc_e="snake_shallow/result/plot_th_heatmap_fr_0-1-2-3.eps"
source_tc_f="snake_tc/result/plot_th_heatmap_t_0-1-2-4-5-6-7-8-9-10-11-12.eps"
target_tc_psth="$target_root/psth"
mkdir -p $target_tc_psth
rsync -au $source_tc_a "$target_tc_psth/psth_static_original.eps"
rsync -au $source_tc_b "$target_tc_psth/psth_static_shallow.eps"
rsync -au $source_tc_c "$target_tc_psth/psth_static_tc.eps"
rsync -au $source_tc_d "$target_tc_psth/psth_stp_tc.eps"
rsync -au $source_tc_e $source_tc_f $target_tc_psth
cd $target_tc_psth
python makefig_th.py
cd $pwd

# STP
source_stp="STP/*.eps"
source_rs_stp_wr="snake_gs-stp/result/w_mod_stp.eps"
target_stp="$target_root/STP"
rsync -au $source_stp $source_rs_stp_wr $target_stp
cd $target_stp
python makefig_stp.py
cd $pwd

# VPM fit
source_vpm="biology/vpm/*.eps"
target_vpm="$target_root/vpm_fit"
rsync -au $source_vpm $target_vpm
cd $target_vpm
python makefig_vpm.py
cd $pwd

# Connection probability
source_conn_prob="snake_gs-static/instance/*/conn_probs.eps"
rsync -au $source_conn_prob $target_root

# Copy
rsync -au "$target_rs/resting_state.eps" "$target_tc_psth/thalamic_psth.eps" "$target_stp/stp_abc.eps" "$target_vpm/vpm_fit.eps" $target_root
rsync -au $target_ctype/ctypestim*.eps "$target_ctype_pathway/pathways.eps" $target_root
