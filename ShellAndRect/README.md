# Shell and Rect transformation benchmarking

This directory contains examples for studying the rectangular shell (called rect) and spherical shell (called shell) transformations in [GetDP](https://getdp.info/). 

More specifically, the 2D potential flow is simulated for a [fixed cylinder in a moving fluid of infinite extent](https://en.wikipedia.org/wiki/Potential_flow_around_a_circular_cylinder), where the maximum fluid speed should be twice the speed at infinity. The potential flow is also simulated for a sphere in a 3D fluid of infinite extent, where the maximum fluid speed should be 3/2 the speed at infinity. 

Modeling approach: for the Laplace equation, the reference frame is moved from the cylinder/sphere to the unperturbed fluid flow (such that the far fluid is stationary and the cylinder/sphere moves in opposite direction). This change of reference is then undone in all post-processing. The analytical solutions take into account the fact that _v_=-Grad(_phi_) was used instead of _v_=Grad(_phi_), where _v_ is the velocity and _phi_ is the potential.


![IM](flow.png)

The normalized L2 error norms over the interior region for second order simulations are as follows:

### Cylinder (2D):

| Mesh size | Shell | Rect |
| ---- | ---- | ---- |
| 0.5 cm  | 0.000380 | 0.000344 |
| 0.15 cm | 3.50e-05 | 3.16e-05 |
| 0.05 cm | 3.90e-06 | 3.50e-06 |

### Sphere (3D):

| Mesh size | Shell | Rect |
| ---- | ---- | ---- |
| 0.8 cm | 0.001012 | 0.000749 |
| 0.5 cm | 0.000408 | 0.000298 |
| 0.4 cm | 0.000263 | 0.000193 |


If any errors are observed in the above results and/or the simulation files, please open a github issue.
