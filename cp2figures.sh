#!/bin/bash

echo "Running cp2figures.sh ..."

if cp snake_ctypestim*/result/ctype_stim*.png figures ; then
  echo "Cell-type-specific stimulation figures copied."
fi

if cp snake_th*/result/psth*.png snake_th*/result/th-latency*.png snake_th*/result/*55/plotraster_10400*.png figures ; then
  echo "Thalamic stimulation figures copied."
fi

if cp snake_gs*/result/*.png snake_gs*/result/*55/plotraster_10000*.png figures ; then
  echo "Resting state figures copied."
fi

if cp snake_gs-static/result/*55/psc_static.png snake_gs-static/result/*55/conn_probs.png figures ; then
  echo "psc_static.png and conn_probs.png copied."
fi

if cp snake_wr-stp/result/*58/psc_stp.png figures ; then
  echo "psc_stp.png copied."
fi

if cp snake_gs-stp/result/*55/w_mod_stp.png figures ; then
  echo "w_mod_stp.png copied."
fi

echo "cp2figures.sh done!"
