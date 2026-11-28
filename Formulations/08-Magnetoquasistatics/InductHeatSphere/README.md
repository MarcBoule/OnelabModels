# Induction Heating
This folder contains 2D and 3D examples for the induction heating of a metal sphere. 

Notes:

1. The source current is imposed by a stranded and fully-packed multi-conductor ring, in which the overall current density is specified and induction effects are neglected;
1. Two choices are provided for the metal of the sphere: a fictitious weakly magnetizable linear metal or 1018 steel (nonlinear); 
1. The nonlinear steel is solved using the substitution fixed-point iteration method with a prescribed number of solution passes (for an automatic stopping criterion, see GetDP tutorial 3);
1. If the source current in the ring is to be increased beyond its current value, the Newton-Raphson fixed-point iteration method needs to be implemented (see GetDP tutorial 3);
1. Temperature effects on permeability and conductivity are not modeled;
1. Any harmonic content beyond the fundamental frequency caused by nonlinear materials is not modeled;
1. When steel is used for the sphere, the current mesh size is not refined enough for an accurate result given the very small skin depth.

![IM](InductHeatSphere.png)
