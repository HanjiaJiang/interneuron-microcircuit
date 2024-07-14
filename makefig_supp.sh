#!/bin/bash

# get current working directory
pwd=$PWD

# define root target directory
target_root="$pwd/makefig"
mkdir -p $target_root

declare -a arr=("ax2" "best2" "best3" "tc")

# PSC
target_psc="$target_root/supp_psc"
target_psc_psc="$target_psc/supp_psc"
mkdir -p $target_psc $target_psc_psc
source_psc_static="snake_tc-static_psth-a/instance/*/psc_static.eps"
source_psc_stp="snake_gs-stp_wr/result/psc_stp.eps"
rsync $source_psc_static $source_psc_stp $target_psc_psc
cd $target_psc
python makefig_psc.py
cd $pwd

# r_bg fit
target_rbg="$target_root/rbg_fit"
target_rbg_rbg="$target_rbg/rbg_fit"
mkdir -p $target_rbg $target_rbg_rbg
source_rbg="snake_rbg_*/result/heatmaps/*.eps"
rsync $source_rbg $target_rbg_rbg
cd $target_rbg
python makefig_rbg.py
cd $pwd

# resting state
target_rs="$target_root/resting_state"
mkdir -p $target_rs
for tmp in "${arr[@]}"; do
  source_rs="snake_gs-s*_$tmp/result/*.eps"
  source_raster="snake_gs-s*_$tmp/instance/*/plotraster*.eps"
  target_rs_tmp="$target_rs/resting_state_$tmp"
  mkdir -p $target_rs_tmp
  rsync -au $source_rs $source_raster $target_rs_tmp
done
cd $target_rs
python makefig_resting.py supp
cd $pwd

# ctypestim
target_ctype="$target_root/ctypestim_new"
mkdir -p $target_ctype
for tmp in "${arr[@]}"; do
  target_ctype_l23="$target_ctype/ctypestim_l23_$tmp"
  target_ctype_l4="$target_ctype/ctypestim_l4_$tmp"
  mkdir -p $target_ctype_l23 $target_ctype_l4
  source_ctype_a="snake_ctype*_${tmp}/result/ctypestim_legend*.eps"
  source_ctype_b="snake_ctype*_${tmp}/result/broken_axis/*.eps"
  source_ctype_c="snake_ctype*_${tmp}/result/secondary/*.eps"
  rsync -au $source_ctype_a $source_ctype_b $source_ctype_c $target_ctype_l23
  rsync -au $source_ctype_a $source_ctype_b $source_ctype_c $target_ctype_l4
done
cd $target_ctype
echo $PWD
python makefig_l23.py supp
python makefig_l4.py supp
cd $pwd

# paradoxical effect
target_paradox="$target_ctype/paradox"
mkdir -p $target_paradox
source_paradox="snake_paradox/result/secondary/*.eps"
source_paradox_ax2="snake_paradox_ax2/result/secondary/ctypestim_ctypestim-target=1,stim_level=100.0,e2e_factor=1.0,ko=0.0_static_PV.eps"
rsync $source_paradox $target_paradox
rsync $source_paradox_ax2 $target_paradox/ctypestim_201_static_PV.eps
cd $target_ctype
python makefig_paradox.py
cd $pwd

# connections (importance of recurrent and background inputs)
target_connections="$target_root/contributions"
mkdir -p $target_connections
source_connections="snake_connections/result/wrap_fr_by_group/*.eps"
rsync $source_connections $target_connections
cd $target_connections
python makefig_contributions.py
cd $pwd

# Copy
rsync -au $target_rs/resting_state_*.eps $target_psc/*.eps $target_rbg/*.eps $target_connections/supp*.eps \
    $target_ctype/ctypestim*.eps $target_ctype/paradox.eps $target_root
