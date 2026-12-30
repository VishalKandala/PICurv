- **Stationary immersed bodies (experimental).** `case.yml -> immersed_bodies` places closed STL
  surfaces in the grid (page 07).
  - Setup computes `SurfaceDistance`, sets `CellType` on every multigrid level, and records the wall
    point and donors of each cell next to a body.
  - The flow is blocked at the cell faces next to a body. No velocity is interpolated at the wall, so
    the wall lies up to about a cell outside the surface.
  - Open or badly wound surfaces, bodies outside the grid, fluid regions that do not connect, and
    particles beside a body are refused.
  - Each setup stage reports what it did at `DEBUG`; the nearest-point search can be timed on its own with
    `profiling.helpers`.
  - New input kind `immersed-surface` and precomputed asset `immersed-surfaces`.
  - A restart takes the cell types from the case instead of the checkpoint, and warns with the number of
    cells that differ.
