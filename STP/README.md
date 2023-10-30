# STP

This folder contains the Python functions for the implementation of short-term plasticity (STP). [stp.py](stp.py) reads the STP parameters specified in [stp.json](stp.json) and adds them to the model. It also plots all the STP parameters (Fig. 5B in the [publication](https://www.biorxiv.org/content/10.1101/2023.10.26.563698v1)). [stpfit.py](stpfit) plots examples of simulated PSPs with STP (Fig. 5A in the publication) and compares them with experimental data (in [exp](exp)). [stpwfit.py](stpwfit.py) handles synaptic weight scaling for STP (Fig. 5C in the publication).
