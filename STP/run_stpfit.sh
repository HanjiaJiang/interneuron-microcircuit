#!/bin/bash

echo "Running run_stpfit.sh ..."

python -W ignore stpfit.py

cp plot/*E-PV.tif plot/*E-SOM.tif plot/*L4E-L23E.tif plot/*L5E-L6E.tif .

echo "run_stpfit.sh done!"
