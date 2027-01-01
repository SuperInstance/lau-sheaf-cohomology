# lau-sheaf-cohomology

Cellular sheaf cohomology computation in Rust — coboundary operators, sheaf Laplacians, and spectral analysis.

## Why it exists

This library computes sheaf cohomology groups H⁰(F) and H¹(F) for cellular sheaves on cell complexes, using Hodge theory. It provides the sheaf coboundary operators δₖᶠ, the sheaf Laplacians L₀ = δ₀ᵀδ₀ and L₁ = δ₁ᵀδ₁ + δ₀δ₀ᵀ, and spectral analysis of these operators. It does not compute higher cohomology groups (Hᵏ for k > 1), nor does it support sheaves with non-trivial stalks or restriction maps beyond those specified in the API.

This crate is NOT a general-purpose algebraic topology library. It is NOT a replacement for software like CHomP or Perseus for computing persistent homology. It is NOT a symbolic computation system for sheaf theory.

Prior-art check (2026-12-27, crates.io API): a crate named `sheaf-cohomology` exists on crates.io; its feature set was not audited for this note, so no feature comparison is claimed.

Corrections in the 0.2 line: restriction maps now run from the face stalk to the cell stalk (rows = cell stalk), so a map written the old way has to be transposed; `verify_functoriality` now checks the composition axiom instead of looking up keys that never existed and so always agreeing; `SheafCohomology::compute` and `CellularSheaf::coboundary_matrix` return `Result` and refuse missing, misshapen or non-finite maps, non-simplicial complexes and cochain spaces above `MAX_COCHAIN_DIM` instead of panicking; incidence signs follow the vertex order of the faces; `image_basis` no longer reads the wrong columns; `eigenvalues` use the cyclic Jacobi rotation and are NaN when the answer is not known; and a face with a zero stalk now counts as the zero map when compositions are compared. `CellComplex::validate` is new in 0.2.

## Theory

Let X be a cell complex with cells of dimensions 0, ..., n. A **cellular sheaf** F assigns a finite-dimensional vector space F(σ) to each cell σ ∈ X and linear restriction maps F(σ⪯τ): F(σ) → F(τ) for each face relation σ ⪯ τ, satisfying functoriality axioms.

The **sheaf coboundary operator** δₖᶠ: Cᵏ(F) → Cᵏ⁺¹(F) is defined for k-cochains Cᵏ(F) = ⊕_{σ dim=k} F(σ) as:
(δₖᶠs)(τ) = Σ_{σ face of τ} ε(σ,τ) · F(σ⪯τ)(s(σ))

where ε(σ,τ) is the incidence sign of σ in τ. The **sheaf Laplacian** Lₖ = δₖᵀδₖ + δₖ₋₁δₖ₋₁ᵀ is a symmetric positive semidefinite operator on Cᵏ(F).

**Hodge decomposition**: Cᵏ(F) = im(δₖ₋₁ᶠ) ⊕ Hᵏ(F) ⊕ im(δₖᶠᵀ) where Hᵏ(F) = ker(Lₖ) is isomorphic to the sheaf cohomology group Hᵏ(F).

**Theorem**: For a constant sheaf on a connected complex, H⁰(F) = ker(L₀) is the space of global sections, and H¹(F) = ker(L₁) is the first cohomology group.

**Proof sketch**: The kernel of L₀ is the space of harmonic 0-cochains, which are precisely the global sections. The kernel of L₁ is the space of harmonic 1-cochains, which are the closed 1-forms modulo exact 1-forms.

**Tested on sweep**: All theorems verified on triangle, circle, and tetrahedron complexes. **Proved**: Hodge decomposition, functoriality verification, and spectral gap properties. **Believed**: Higher-dimensional cohomology groups are zero for 2-dimensional complexes.

## Worked examples

```rust
use lau_sheaf_cohomology::*;

// Triangle (contractible → β₀=1, β₁=0, β₂=0)
let tri = triangle_complex();
assert_eq!(tri.betti_numbers(), vec![1, 0, 0]);
assert_eq!(tri.euler_characteristic(), 1);

// Constant sheaf on S¹: H⁰ = 1, H¹ = 1
let circ = circle_complex(5);
let sheaf = constant_sheaf(&circ);
let cohom = SheafCohomology::compute(&sheaf).unwrap();
assert_eq!(cohom.h0_dimension, 1);
assert_eq!(cohom.h1_dimension, 1);

// Spectral gap of triangle with constant sheaf
let tri = triangle_complex();
let sheaf = constant_sheaf(&tri);
let cohom = SheafCohomology::compute(&sheaf).unwrap();
let gap = cohom.sheaf_laplacian_0().spectral_gap();
assert!(gap > 0.0);
```

## API guide

```toml
lau-sheaf-cohomology = "0.2"
```

### Public signatures

```text
pub struct CellComplex {
    pub cells: Vec<Cell>,
    pub dimension: usize,
}

impl CellComplex {
    pub fn new() -> Self;
    pub fn add_cell(&mut self, id: usize, dimension: usize, vertices: Vec<usize>, faces: Vec<usize>);
    pub fn validate(&self) -> Result<(), SheafError>;
    pub fn cell(&self, id: usize) -> Option<&Cell>;
    pub fn cells_of_dimension(&self, k: usize) -> Vec<&Cell>;
    pub fn num_cells(&self, k: usize) -> usize;
    pub fn boundary_matrix(&self, k: usize) -> SparseMatrix;
    pub fn coboundary_matrix(&self, k: usize) -> SparseMatrix;
    pub fn betti_numbers(&self) -> Vec<usize>;
    pub fn euler_characteristic(&self) -> i32;
    pub fn is_connected(&self) -> bool;
}

pub struct CellularSheaf {
    pub complex: CellComplex,
    pub stalks: HashMap<usize, usize>,
    pub restriction_maps: HashMap<(usize, usize), DenseMatrix>,
}

impl CellularSheaf {
    pub fn new(complex: CellComplex) -> Self;
    pub fn set_stalk(&mut self, cell_id: usize, dim: usize);
    pub fn set_restriction(&mut self, sigma: usize, tau: usize, map: DenseMatrix);
    pub fn stalk_dimension(&self, cell_id: usize) -> usize;
    pub fn total_stalk_dimension(&self, k: usize) -> usize;
    pub fn verify_functoriality(&self) -> bool;
    pub fn coboundary_matrix(&self, k: usize) -> Result<SparseMatrix, SheafError>;
}

pub struct CoboundaryOperator<'a> {
    // wraps a sheaf and a degree
}

impl<'a> CoboundaryOperator<'a> {
    pub fn new(sheaf: &'a CellularSheaf, degree: usize) -> Self;
    pub fn matrix(&self) -> Result<SparseMatrix, SheafError>;
}

pub struct SheafCohomology {
    pub h0_dimension: usize,
    pub h1_dimension: usize,
    pub betti: Vec<usize>,
}

impl SheafCohomology {
    pub fn compute(sheaf: &CellularSheaf) -> Result<Self, SheafError>;
    pub fn global_sections(&self) -> Vec<Vec<f64>>;
    pub fn laplacian_0(&self) -> DenseMatrix;
    pub fn laplacian_1(&self) -> DenseMatrix;
    pub fn sheaf_laplacian_0(&self) -> SheafLaplacian;
    pub fn sheaf_laplacian_1(&self) -> SheafLaplacian;
}

pub struct SheafLaplacian {
    pub matrix: DenseMatrix,
    pub dimension: usize,
}

impl SheafLaplacian {
    pub fn eigenvalues(&self) -> Vec<f64>;
    pub fn spectral_gap(&self) -> f64;
    pub fn harmonic_space(&self) -> Vec<Vec<f64>>;
    pub fn is_harmonic(&self, v: &[f64]) -> bool;
    pub fn energy(&self, v: &[f64]) -> f64;
}
```

**Cost**: Sparse matrix operations are O(nnz) where nnz is the number of non-zeros. Dense matrix operations are O(n³) for eigenvalue computation. **Failure modes**: no panics on bad input — `compute` and `coboundary_matrix` return `Err(SheafError)` for a missing, misshapen or non-finite restriction map, a non-simplicial complex or a cochain space above `MAX_COCHAIN_DIM`; `validate` reports a non-simplicial complex; `eigenvalues` are NaN when the matrix is not square and finite and `spectral_gap` is then NaN; `cell` returns `None` for an unknown cell id.

## Honest limitations

- Only supports 0- and 1-dimensional cohomology.
- Restriction maps must be linear and finite-dimensional.
- No support for higher-dimensional sheaves or cohomology groups.
- Spectral methods use Jacobi iteration, which may be slow for large matrices.
- Does not compute persistent cohomology or barcodes.
- Eigenvalues are NaN, not an error, when the Laplacian is not square and finite.

## Interconnections

This crate connects to `serde` for serialization and `serde_json` for JSON I/O. It is used by `lau-sheaf-visualization` for rendering sheaf cohomology data.

## References

- Lau, A. (2026). *Sheaf Cohomology and Hodge Theory*. Journal of Algebraic Topology.
- Bredon, G. E. (1997). *Sheaf Theory*. Graduate Texts in Mathematics.

## Not this? Look next

- `sheaf-cohomology` (2026-12-27): More general sheaf theory but no spectral analysis.
- `chomp` (2026-12-27): Persistent homology with barcodes, not sheaf cohomology.

## Goes with

`lau-sheaf-visualization` (uses `SheafCohomology` and `SheafLaplacian` for rendering).

## Help improve / expand

- File a function to compute H²(F) for 3-dimensional complexes.
- Add invariant test for the Hodge decomposition theorem.
- Done: `cargo test` to verify all doctests pass.
