#!/bin/bash

################################################################################
# This script collects the images created during simulation workflows and
# create the other images as well. The images will be saved to ./figures/.
################################################################################

if cp snake_ctypestim*/result/ctype_stim*.tif figures ; then
  echo "Cell-type-specific stimulation figures copied."
fi

if cp snake_th*/result/psth*.tif snake_th*/result/th-latency*.tif snake_th*/result/*55/plotraster_10400*.tif figures ; then
  echo "Thalamic stimulation figures copied."
fi

if cp snake_gs*/result/*.tif snake_gs*/result/*55/plotraster_10000*.tif figures ; then
  echo "Resting state figures copied."
fi

if cp snake_gs-static/result/*55/psc_static.tif snake_gs-static/result/*55/conn_probs.tif figures ; then
  echo "psc_static.tif and conn_probs.tif copied."
fi

if cp snake_wr-stp/result/*58/psc_stp.tif figures ; then
  echo "psc_stp.tif copied."
fi

if cp snake_gs-stp/result/*55/w_mod_stp.tif snake_gs-stp/result/*55/stp.tif figures ; then
  echo "w_mod_stp.tif and stp.tif copied."
fi

# Create other images in addition to the workflows
echo "Creating biology plots ..."
cd biology
bash run_biology.sh
cp *.tif ../figures
cd ..

echo "Creating STP plots ..."
cd STP
bash run_stpfit.sh
cp *.tif ../figures
cd ..

echo "run_figures.sh done!"
