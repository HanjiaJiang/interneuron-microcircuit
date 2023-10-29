#!/bin/bash

echo "Running run_biology.sh ..."

cd th-latency/
python latency.py
cp th-latency_exp.tif ..

cd ../vpm/
python vpm.py
cp vpm_fit.tif ..

cd ..

echo "run_biology.sh done!"
