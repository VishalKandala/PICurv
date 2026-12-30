- **Force and torque on immersed bodies (experimental).** `immersed_bodies.csv` gains the wetted area, the
  pressure and friction forces and the torque of each body, in physical units, every step (page 07).
  - A surface that extends past a domain face or a periodic span counts only its part in the domain, and
    surface inside another body does not count.
  - Between two cylinders, the inner one turning, the velocity error falls with order 1.8 to 2.0 and the torque
    comes within 2.3 percent on 256 cells a side.
