#!/bin/bash

echo "Running cp2figures.sh ..."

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

if cp snake_gs-stp/result/*55/w_mod_stp.tif figures ; then
  echo "w_mod_stp.tif copied."
fi

echo "cp2figures.sh done!"
