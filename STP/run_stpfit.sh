#!/bin/bash

echo "Running run_stpfit.sh ..."

python -W ignore stpfit.py

cp plot/*E-PV.png plot/*E-SOM.png plot/*L4E-L23E.png plot/*L5E-L6E.png .

echo "run_stpfit.sh done!"
