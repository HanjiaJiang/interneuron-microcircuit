# biology

This folder contains the biological data to create figures or compare with simulation results in the [publication](https://www.biorxiv.org/content/10.1101/2023.10.26.563698v1).

- [biology_conn-flags.csv](biology_conn-flags.csv) marks the type of connection probability data (0=assumption, 1=experimental data, 2=algorithmic estimation). These data are used in Fig. 3 in the publication.

- [biology_psth-grand.csv](biology_psth-grand.csv) and [biology_psth-layer.csv](biology_psth-layer.csv) include the data of PSTH peaks of cortical neurons in response to whisker sensory input, digitized from Fig. 3F of [Yu et al. (2019)](https://doi.org/10.1016/j.neuron.2019.07.027). These data are used in Fig. 9 in the publication.

- [th-latency](th-latency) and [biology_latency-peaks.csv](biology_latency-peaks.csv) include the spike latency data of cortical neurons in response to whisker sensory input, digitized from Fig. 1 of [Constantinople & Bruno (2013)](https://doi.org/10.1126/science.1236425). These data are used to compare with simulations and create [th-latency_exp.png](th-latency_exp.png) (Fig. 10C in the publication). [th-latency](th-latency) includes the script to create the .csv file and the figure.

- [vpm](vpm) includes the script and data to create [vpm_fit.png](vpm_fit.png) (Fig. 4 in the publication). These data are digitized from Fig. 3F of [Yu et al. (2019)](https://doi.org/10.1016/j.neuron.2019.07.027) and used for the thalamic stimulation in the model.

- [supp_decay.png](supp_decay.png) shows exponential fits to experimental data of decaying connection probabilities, by Jasper Albers and Anno Kurth (personal communication). This figure is used in Fig. S2 in the publication.
