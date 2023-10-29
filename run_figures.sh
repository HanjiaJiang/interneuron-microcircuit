#!/bin/bash

cd biology
bash run_biology.sh
cp *.tif ../figures
cd ..

cd STP
bash run_stpfit.sh
cp *.tif ../figures
cd ..

cd figures
bash merge.sh

echo "run_figures.sh done!"
