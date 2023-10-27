#!/bin/bash

cp ../biology/*.tif .
cp ../STP/*.tif .

sdir="merge"
mkdir -p $sdir

echo "merging ..."

# Resting state
convert plotraster_10000*_static.tif fr_static.tif corr_static.tif cvisi_static.tif +append $sdir/resting-state-static.tif
convert plotraster_10000*_stp.tif fr_stp.tif corr_stp.tif cvisi_stp.tif +append $sdir/resting-state-stp.tif
convert $sdir/resting-state-static.tif $sdir/resting-state-stp.tif -append $sdir/resting-state.tif

# STP parameters
convert *L4E-L23E*.tif *L5E-L6E*.tif +append $sdir/stp-tmp1.tif
convert *E-PV*.tif *E-SOM*.tif +append $sdir/stp-tmp2.tif
convert $sdir/stp-tmp1.tif $sdir/stp-tmp2.tif +append $sdir/stp-tmp3.tif
convert stp.tif w_mod_stp.tif +append $sdir/stp-tmp4.tif
convert $sdir/stp-tmp3.tif $sdir/stp-tmp4.tif -append $sdir/stp-abc.tif
rm $sdir/stp-tmp*.tif

# Thalamic input
convert plotraster_10400*_static.tif psth_grand_static.tif -append $sdir/th-tmp1.tif
convert $sdir/th-tmp1.tif psth_static.tif +append $sdir/th-psth_static.tif
convert plotraster_10400*_stp.tif psth_grand_stp.tif -append $sdir/th-tmp2.tif
convert $sdir/th-tmp2.tif psth_stp.tif +append $sdir/th-psth_stp.tif
convert $sdir/th-psth_static.tif $sdir/th-psth_stp.tif +append $sdir/th-psth.tif
convert th-latency_static.tif th-latency_stp.tif th-latency_exp.tif +append $sdir/th-latency.tif
rm $sdir/th-tmp*.tif

# Cell-type-specific stimulation
# L2/3
convert ctype_stim_0_static.tif ctype_stim_1_static.tif ctype_stim_2_static.tif ctype_stim_3_static.tif +append $sdir/ctype_stim_L23_static.tif
convert ctype_stim_0_stp.tif ctype_stim_1_stp.tif ctype_stim_2_stp.tif ctype_stim_3_stp.tif +append $sdir/ctype_stim_L23_stp.tif
# L4
convert ctype_stim_4_static.tif ctype_stim_5_static.tif ctype_stim_6_static.tif +append $sdir/ctype_stim_L4_static.tif
convert ctype_stim_4_stp.tif ctype_stim_5_stp.tif ctype_stim_6_stp.tif +append $sdir/ctype_stim_L4_stp.tif
# combined
convert $sdir/ctype_stim_L23_static.tif $sdir/ctype_stim_L4_static.tif -append $sdir/ctype_stim_static.tif
convert $sdir/ctype_stim_L23_stp.tif $sdir/ctype_stim_L4_stp.tif -append $sdir/ctype_stim_stp.tif
convert $sdir/ctype_stim_static.tif $sdir/ctype_stim_stp.tif -append $sdir/ctype_stim.tif
rm $sdir/ctype_stim_L23_static.tif $sdir/ctype_stim_L23_stp.tif $sdir/ctype_stim_L4_static.tif $sdir/ctype_stim_L4_stp.tif

# Cell-type-specific stimulation (L4 SOM)
convert ctype_stim_6_static.tif ctype_stim_6_static_adjusted.tif +append $sdir/L4_SOM.tif

# PSC
convert psc_static.tif psc_stp.tif +append $sdir/supp_psc.tif
