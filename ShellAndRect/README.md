# Shell and Rect transformation benchmarking

This directory contains 2D examples for studying the rectangular shell (called rect) and circular shell (called shell) transformations in [GetDP](https://getdp.info/). 

More specifically, the 2D potential flow is simulated for a [fixed cylinder in a moving fluid of infinite extent](https://en.wikipedia.org/wiki/Potential_flow_around_a_circular_cylinder). The maximum fluid speed should be twice the speed at infinity.

Modeling approach: for the Laplace equation, the reference frame is moved from the cylinder to the unperturbed fluid flow (such that the far fluid is stationary and the cylinder moves in opposite direction). This reference change is then undone in all post-processing. The analytical solution take into account the fact that v=-Grad(phi) is used instead of v=Grad(phi).


![IM](flow.png)

The normalized L2 error norms for second order simulations are as follows:

| Mesh size | Shell | Rect |
| ---- | ---- | ---- |
| 0.5 cm | 0.000380 | 0.000344 |
| 0.15 cm | 3.50e-05 | 3.16e-05 |
| 0.05 cm | 3.90e-06 | 3.51e-06 |


If any errors are observed in the above results and/or the simulation files, please open a github issue.
