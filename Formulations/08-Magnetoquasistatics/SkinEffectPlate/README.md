# Skin Effect - Plate
This folder contains 2D and 3D examples for the skin effect present when a current flows in a large copper plate. 

Notes:

1. The exact solution is based on section 14.2 in "_Introductory Engineering Electromagnetics_", by Branko D. Popovic, Addison-Wesley, 1971;
1. Includes computation of the relative L2 error norm;
1. Since there are no curved surfaces, the geometrical order is hard-coded to 1 in order to show how second order basis (interpolation) functions must be explicitly added to _all_ function spaces when `order=2`.

![IM](SkinEffectPlate.png)
