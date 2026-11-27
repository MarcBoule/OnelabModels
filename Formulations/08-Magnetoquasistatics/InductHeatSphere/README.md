# Induction Heating
This folder contains 2D and 3D examples for the induction heating of a metal sphere. 

Notes:

1. The source current is imposed by a stranded and fully-packed multi-conductor ring, in which induction effects are neglected;
1. Allows the selection of a fictitious weakly magnetizable linear metal or 1018 steel for the sphere; 
1. The nonlinear steel is solved using a fixed-point iteration method with a prescribed number of solution passes (for a more advanced approach see GetDP tutorial 3);
1. Temperature effects are not modeled;
1. Assumes the H field is harmonic also in nonlinear materials (i.e higher order harmonics are not modeled).

![IM](InductHeatSphere.png)
