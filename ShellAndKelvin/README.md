# Shell and Kelvin transformation benchmarking

This directory contains examples for studying the Kelvin (inversion) and shell transformations in [GetDP](https://getdp.info/). The examples cover the following cases on Form0 (scalar potential) function spaces:

* [3D-Spherical](#3Dsperical)

* [3D-Cylindrical](#3Dcylindrical)

* [2D-Axisymmetric](#2Daxisymmetric)

* [2D-Planar](#2Dplanar)

More specifically, the electrostatic potential is simulated for a single perfectly conducting sphere, or a pair of perfectly conducting parallel cylindrical conductors (called wirepair); given the symmetry that is exploited, only one of the two wires is visible in the geometric model of the wirepair.

The electric field energy in the entire unbounded space is computed in both geometries, from which the capacitance can then be established. For the cylindrical case, it is the capacitance between the two wires, and in the spherical case, it is the capacitance with respect to infinity (i.e. an outer sphere at infinity).

## Simulation considerations

### Meshing

The meshing is kept as simple as possible and is generally uniform. In the interior region it is identical in both the shell and Kelvin cases. In the exterior region, the mesh becomes coarser near the outer boundary in the shell case, while it is kept uniform in the Kelvin case. This is done in order to keep the number of degrees of freedom generally comparable between both cases.

### Number of integration points

Open-boundary simulations sometimes require a careful choice of the number of integration points to use, given that some elements' boundaries are at infinity. 

The number of integration points is adjusted to strike a good balance between a sufficient interpolation order and also to keep the quadrature points far from the element boundaries (faces of a tetrahedron or edges of a triangle). It can be roughly expected that the greater the number of integration points, the closer some of them will be to the boundary. Hence GetDP's automatic integration rules are not used. It was observed that degree 3 was suitable for the wirepair simulations, while degree 4 was used for the sphere simulations (given its more demanding spatial distortion, especially in the Kelvin transformation).


## Test cases


<a id="3Dsperical"></a>
### 3D Spherical

3D model of the capacitance of a single sphere (with respect to infinity), with the shell (pictured) and Kelvin transformations. 

![IM](img/3Dspherical.jpg)

Relative difference in the capacitance of the simulation, when compared to the analytical calculation:

| Transform:	| Rel. diff.:	| Dofs:	|
| ---- | ---- | ---- |
| Kelvin		| -0.0773%	| 69288	|
| Shell			| 0.000779%	| 100879 |


<a id="3Dcylindrical"></a>
### 3D Cylindrical

3D model of the capacitance of a pair of parallel wires, with the Kelvin (pictured) and shell transformations.

![IM](img/3Dcylindrical.jpg)

Relative difference in the capacitance of the simulation, when compared to the analytical calculation:

| Transform:	| Rel. diff.:	| Dofs:	|
| ---- | ---- | ---- |
| Kelvin		| 0.00265%	| 87700	|
| Shell			| 0.00304% 	| 91549	|


<a id="2Daxisymmetric"></a>
### 2D Axisymmetric

2D model of the capacitance of a single sphere (with respect to infinity), with the shell (pictured) and Kelvin transformations.

![IM](img/2Daxisymmetric.jpg)

Relative difference in the capacitance of the simulation, when compared to the analytical calculation:

| Transform:	| Rel. diff.: | Dofs:	|
| ---- | ---- | ---- |
| Kelvin		| -0.0554%		| 3431	|
| Shell			| 0.000235%		| 4084	|


<a id="2Dplanar"></a>
### 2D Planar

2D model of the capacitance of a pair of parallel wires, with the Kelvin (pictured) and shell transformations.

![IM](img/2Dplanar.jpg)

Relative difference in the capacitance of the simulation, when compared to the analytical calculation: 

| Transform:	| Rel. diff.:	| Dofs:	|
| ---- | ---- | ---- |
| Kelvin		| 0.000523% 	| 2971	|
| Shell			| 0.000534%		| 3647	|


# Conclusion

From the results presented above, we see that the Kelvin transformation with the conducting sphere is the most challenging in terms of accuracy.

It should be emphasized that these results and conclusions are based on single simulations with fixed parameters, and that the results could potentially behave a bit differently as the different parameters (model dimensions, meshing, etc.) are varied. It is left to the reader to explore this further.

If any errors are observed in the above results and/or the simulation files, please open a github issue.
