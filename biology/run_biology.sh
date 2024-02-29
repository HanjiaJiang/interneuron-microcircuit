#!/bin/bash

echo "Running run_biology.sh ..."

cd th-latency/
python latency.py
cp th-latency_exp.png ..

cd ../vpm/
python vpm.py
cp vpm_fit.png ..

cd ..

echo "run_biology.sh done!"
