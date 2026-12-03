# Cooperative functioning of voltage-gated sodium channels in lipid rafts and its role in epileptogenesis

[![DOI](https://shields.io)](https://dx.doi.org/10.64898/2026.11.30.770193)

Official repository and computational model for the paper **"Cooperative functioning of voltage-gated sodium channels in lipid rafts and its role in epileptogenesis"** by Jose L. Hernandez-Caceres et al.

## 📌 Overview
The model relies on a channel-to-channel micro-saltatory mechanism and uses it to quantify the thermodynamic magnitude of cooperative bias as a function of the number of interacting channels. The continuous Hodgkin-Huxley equations for sodium channel activation were mapped onto a 9-state discrete Markov chain (three closed, one open, four inactivated states). Cooperativity is implemented as an effective-voltage shift V(eff, i) = V(appl) + J n(open, i), where J is the coupling strength and n(open, i) is the number of open neighbors in a linear chain; if J is positive, the neighboring channel becomes closer to the open state. The simulated system is evolved with the exact Gillespie stochastic simulation algorithm for cluster sizes N=2 to 691 at J=4.0 mV. The shift in half-activation voltage is converted to an apparent free-energy change, ΔG = zFΔV(1/2).

## ⚙️ Requirements 

The model was developed and tested using **MATLAB**.

## 📝 Citation

If you use this model in your research, please cite our paper:

```bibtex
@article{HernandezCaceres2026,
  title = {Cooperative functioning of voltage-gated sodium channels in lipid rafts and its role in epileptogenesis},
  url = {http://dx.doi.org/10.64898/2026.11.30.770193},
  DOI = {10.64898/2026.11.30.770193},
  publisher = {openRxiv},
  author = {Hernandez-Caceres,  Jose L. and Galan-Garcia,  Lidice and Iglesias-Fuster,  Jorge and Ostroumova,  Olga S. and Nechipurenko,  Yury D.},
  year = {2026},
  month = Dec 
}
```
