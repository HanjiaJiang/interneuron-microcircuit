#!/bin/bash

bash cp2figures.sh

echo "Making biology plots ..."
cd biology
bash run_biology.sh
cp *.tif ../figures
cd ..

echo "Making STP plots ..."
cd STP
bash run_stpfit.sh
cp *.tif ../figures
cd ..

echo "Merging all figures ..."
cd figures
bash merge.sh

bash cp2home.sh
echo "run_figures.sh done!"
