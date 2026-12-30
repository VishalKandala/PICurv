- **Velocity at immersed bodies (experimental).** The cells next to a body take their velocity from its
  surface and their donors, on a straight line in wall distance, in every boundary pass of all three
  momentum solvers (page 07).
  - The net flux through each body is removed before the pressure solve, and `immersed_bodies.csv`
    (`picurv summarize --table immersed-bodies`) records it.
  - The divergence report counts the fluid cells beside a body.
  - `surface_velocity` gives a surface that moves along itself, such as a cylinder turning about its axis.
  - Order of accuracy and drag are not measured yet.
