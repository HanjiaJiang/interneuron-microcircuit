#!/bin/bash

echo "Running run_stpfit.sh ..."

python -W ignore stp.py
python -W ignore stpfit.py

cp plot/*E-PV.* plot/*E-SOM.* plot/*L4E-L23E.* plot/*L5E-L6E.* .

echo "run_stpfit.sh done!"
