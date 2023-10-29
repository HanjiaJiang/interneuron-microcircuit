#!/bin/bash

cd th-latency/
python latency.py
cp th-latency_exp.tif ..

cd ../vpm/
python vpm.py
cp vpm_fit.tif ..

cd ..
