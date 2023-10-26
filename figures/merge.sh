#!/bin/bash

cp ../biology/*.png .
cp ../STP/*.png .

sdir="merge"
mkdir -p $sdir

echo "merging ..."

# Resting state
convert plotraster_10000*_static.png fr_static.png corr_static.png cvisi_static.png +append $sdir/resting-state-static.png
convert plotraster_10000*_stp.png fr_stp.png corr_stp.png cvisi_stp.png +append $sdir/resting-state-stp.png

# STP parameters
convert *L4E-L23E*.png *L5E-L6E*.png +append $sdir/stp-tmp1.png
convert *E-PV*.png *E-SOM*.png +append $sdir/stp-tmp2.png
convert $sdir/stp-tmp1.png $sdir/stp-tmp2.png +append $sdir/stp-tmp3.png
convert stp.png w_mod_stp.png +append $sdir/stp-tmp4.png
convert $sdir/stp-tmp3.png $sdir/stp-tmp4.png -append $sdir/stp-fit-abc.png
rm $sdir/stp-tmp*.png

# Thalamic input
convert plotraster_10400*_static.png psth_grand_static.png -append $sdir/th-tmp1.png
convert $sdir/th-tmp1.png psth_static.png +append $sdir/th-psth_static.png
convert plotraster_10400*_stp.png psth_grand_stp.png -append $sdir/th-tmp2.png
convert $sdir/th-tmp2.png psth_stp.png +append $sdir/th-psth_stp.png
convert th-latency_static.png th-latency_stp.png th-latency_exp.png +append $sdir/th-latency.png
rm $sdir/th-tmp*.png

# Cell-type-specific stimulation
# L2/3
convert ptb_set_ptb_0_static.png ptb_set_ptb_1_static.png ptb_set_ptb_2_static.png ptb_set_ptb_3_static.png +append $sdir/ptb-L23-static.png
convert ptb_set_ptb_0_stp.png ptb_set_ptb_1_stp.png ptb_set_ptb_2_stp.png ptb_set_ptb_3_stp.png +append $sdir/ptb-L23-stp.png
# L4
convert ptb_set_ptb_4_static.png ptb_set_ptb_5_static.png ptb_set_ptb_6_static.png +append $sdir/ptb-L4-static.png
convert ptb_set_ptb_4_stp.png ptb_set_ptb_5_stp.png ptb_set_ptb_6_stp.png +append $sdir/ptb-L4-stp.png
# combined
convert $sdir/ptb-L23-static.png $sdir/ptb-L4-static.png -append $sdir/ptb-static.png
convert $sdir/ptb-L23-stp.png $sdir/ptb-L4-stp.png -append $sdir/ptb-stp.png
rm $sdir/ptb-L23-static.png $sdir/ptb-L23-stp.png $sdir/ptb-L4-static.png $sdir/ptb-L4-stp.png

# Cell-type-specific stimulation (L4 SOM)
convert ptb_set_ptb_6_static_original.png ptb_set_ptb_6_static_adjusted.png +append $sdir/L4_SOM.png

