#!/bin/bash

result_dir="merged"
mkdir -p $result_dir

echo "Running merge.sh ..."

# Resting state
convert plotraster_10000*_static.tif fr_static.tif corr_static.tif cvisi_static.tif +append $result_dir/resting-state-static.tif
convert plotraster_10000*_stp.tif fr_stp.tif corr_stp.tif cvisi_stp.tif +append $result_dir/resting-state-stp.tif
convert $result_dir/resting-state-static.tif $result_dir/resting-state-stp.tif -append $result_dir/resting-state.tif
rm $result_dir/resting-state-*.tif

# STP
convert *L4E-L23E.tif *L5E-L6E.tif +append $result_dir/stp-tmp1.tif
convert *E-PV.tif *E-SOM.tif +append $result_dir/stp-tmp2.tif
convert $result_dir/stp-tmp1.tif $result_dir/stp-tmp2.tif +append $result_dir/stp-tmp3.tif
convert stp.tif w_mod_stp.tif +append $result_dir/stp-tmp4.tif
convert $result_dir/stp-tmp3.tif $result_dir/stp-tmp4.tif -append $result_dir/stp-abc.tif
rm $result_dir/stp-tmp*.tif

# Thalamic input
convert plotraster_10400*_static.tif psth_grand_static.tif -append $result_dir/th-tmp1.tif
convert $result_dir/th-tmp1.tif psth_static.tif +append $result_dir/th-psth_static.tif
convert plotraster_10400*_stp.tif psth_grand_stp.tif -append $result_dir/th-tmp2.tif
convert $result_dir/th-tmp2.tif psth_stp.tif +append $result_dir/th-psth_stp.tif
convert $result_dir/th-psth_static.tif $result_dir/th-psth_stp.tif +append $result_dir/th-psth.tif
convert th-latency_static.tif th-latency_stp.tif th-latency_exp.tif +append $result_dir/th-latency.tif
rm $result_dir/th-tmp*.tif

# Cell-type-specific stimulation
# L2/3
convert ctype_stim_0_static.tif ctype_stim_1_static.tif ctype_stim_2_static.tif ctype_stim_3_static.tif +append $result_dir/ctype_stim_L23_static.tif
convert ctype_stim_0_stp.tif ctype_stim_1_stp.tif ctype_stim_2_stp.tif ctype_stim_3_stp.tif +append $result_dir/ctype_stim_L23_stp.tif
# L4
convert ctype_stim_4_static.tif ctype_stim_5_static.tif ctype_stim_6_static.tif +append $result_dir/ctype_stim_L4_static.tif
convert ctype_stim_4_stp.tif ctype_stim_5_stp.tif ctype_stim_6_stp.tif +append $result_dir/ctype_stim_L4_stp.tif
# combined
convert $result_dir/ctype_stim_L23_static.tif $result_dir/ctype_stim_L4_static.tif -append $result_dir/ctype_stim_static.tif
convert $result_dir/ctype_stim_L23_stp.tif $result_dir/ctype_stim_L4_stp.tif -append $result_dir/ctype_stim_stp.tif
convert $result_dir/ctype_stim_static.tif $result_dir/ctype_stim_stp.tif -append $result_dir/ctype_stim.tif
rm $result_dir/ctype_stim_*.tif

# Cell-type-specific stimulation (L4 SOM)
convert ctype_stim_6_static_adjust=0.tif ctype_stim_6_static_adjust=1.tif +append $result_dir/L4_SOM.tif

# PSC
convert psc_static.tif psc_stp.tif +append $result_dir/supp_psc.tif

# Others
cp model-overview.tif $result_dir
cp dimensions.tif $result_dir
cp conn_probs.tif $result_dir
cp vpm_fit.tif $result_dir
cp supp_decay.tif $result_dir

# cd $result_dir
# mogrify -format png *.tif

echo "merge.sh done!"
