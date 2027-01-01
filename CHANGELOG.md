# Changelog

## 0.2.0

- Restriction maps now go from the face stalk to the cell stalk (rows = cell stalk). Maps written the old way must be transposed.
- `verify_functoriality` now checks composition; before, it looked up keys that never existed.
- `SheafCohomology::compute` and `coboundary_matrix` return `Result`: missing, misshapen or non-finite maps, non-simplicial complexes and very large stalks are errors.
- Signs follow the vertex order of the faces; `image_basis` no longer reads the wrong columns; eigenvalues use cyclic Jacobi and are NaN when not known.
- A face with a zero stalk now counts as a zero map when compositions are compared.
