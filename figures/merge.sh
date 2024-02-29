#!/bin/bash

result_dir="merged"
mkdir -p $result_dir

echo "Running merge.sh ..."

# Resting state
convert plotraster_10000*_static.png fr_static.png corr_static.png cvisi_static.png +append $result_dir/resting-state-static.png
convert plotraster_10000*_stp.png fr_stp.png corr_stp.png cvisi_stp.png +append $result_dir/resting-state-stp.png
convert $result_dir/resting-state-static.png $result_dir/resting-state-stp.png -append $result_dir/resting-state.png
rm $result_dir/resting-state-*.png

# STP
convert *L4E-L23E.png *L5E-L6E.png +append $result_dir/stp-tmp1.png
convert *E-PV.png *E-SOM.png +append $result_dir/stp-tmp2.png
convert $result_dir/stp-tmp1.png $result_dir/stp-tmp2.png +append $result_dir/stp-tmp3.png
convert stp.png w_mod_stp.png +append $result_dir/stp-tmp4.png
convert $result_dir/stp-tmp3.png $result_dir/stp-tmp4.png -append $result_dir/stp-abc.png
rm $result_dir/stp-tmp*.png

# Thalamic input
convert plotraster_10400*_static.png psth_grand_static.png -append $result_dir/th-tmp1.png
convert $result_dir/th-tmp1.png psth_static.png +append $result_dir/th-psth_static.png
convert plotraster_10400*_stp.png psth_grand_stp.png -append $result_dir/th-tmp2.png
convert $result_dir/th-tmp2.png psth_stp.png +append $result_dir/th-psth_stp.png
convert $result_dir/th-psth_static.png $result_dir/th-psth_stp.png +append $result_dir/th-psth.png
convert th-latency_static.png th-latency_stp.png th-latency_exp.png +append $result_dir/th-latency.png
rm $result_dir/th-tmp*.png

# Cell-type-specific stimulation
# L2/3
convert ctype_stim_0_static.png ctype_stim_1_static.png ctype_stim_2_static.png ctype_stim_3_static.png +append $result_dir/ctype_stim_L23_static.png
convert ctype_stim_0_stp.png ctype_stim_1_stp.png ctype_stim_2_stp.png ctype_stim_3_stp.png +append $result_dir/ctype_stim_L23_stp.png
# L4
convert ctype_stim_4_static.png ctype_stim_5_static.png ctype_stim_6_static.png +append $result_dir/ctype_stim_L4_static.png
convert ctype_stim_4_stp.png ctype_stim_5_stp.png ctype_stim_6_stp.png +append $result_dir/ctype_stim_L4_stp.png
# combined
convert $result_dir/ctype_stim_L23_static.png $result_dir/ctype_stim_L4_static.png -append $result_dir/ctype_stim_static.png
convert $result_dir/ctype_stim_L23_stp.png $result_dir/ctype_stim_L4_stp.png -append $result_dir/ctype_stim_stp.png
convert $result_dir/ctype_stim_static.png $result_dir/ctype_stim_stp.png -append $result_dir/ctype_stim.png
rm $result_dir/ctype_stim_*.png

# Cell-type-specific stimulation (L4 SOM)
convert ctype_stim_6_static_adjust=0.png ctype_stim_6_static_adjust=1.png +append $result_dir/L4_SOM.png

# PSC
convert psc_static.png psc_stp.png +append $result_dir/supp_psc.png

# Others
cp model-overview.png $result_dir
cp dimensions.png $result_dir
cp conn_probs.png $result_dir
cp vpm_fit.png $result_dir
cp supp_decay.png $result_dir

# cd $result_dir
# mogrify -format png *.png

echo "merge.sh done!"
