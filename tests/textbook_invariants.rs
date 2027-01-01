use lau_sheaf_cohomology::*;

#[test]
fn test_triangle_betti_numbers() {
    let tri = triangle_complex();
    let betti = tri.betti_numbers();
    assert_eq!(betti, vec![1, 0, 0]); // one entry per dimension 0..=2: filled triangle is contractible, beta_2 = 0
}

#[test]
fn test_triangle_euler_characteristic() {
    let tri = triangle_complex();
    assert_eq!(tri.euler_characteristic(), 1);
}

#[test]
fn test_circle_complex_properties() {
    let circ = circle_complex(5);
    assert_eq!(circ.num_cells(0), 5);
    assert_eq!(circ.num_cells(1), 5);
    assert_eq!(circ.dimension, 1);
    assert_eq!(circ.euler_characteristic(), 0);
    assert!(circ.is_connected());
}

#[test]
fn test_constant_sheaf_on_circle() {
    let circ = circle_complex(5);
    let sheaf = constant_sheaf(&circ);
    let cohom = SheafCohomology::compute(&sheaf).unwrap();
    assert_eq!(cohom.h0_dimension, 1);
    assert_eq!(cohom.h1_dimension, 1);
}

#[test]
fn test_triangle_spectral_gap() {
    let tri = triangle_complex();
    let sheaf = constant_sheaf(&tri);
    let cohom = SheafCohomology::compute(&sheaf).unwrap();
    let gap = cohom.sheaf_laplacian_0().spectral_gap();
    assert!(gap > 0.0);
}

#[test]
fn test_empty_complex() {
    let cx = CellComplex::new();
    assert_eq!(cx.betti_numbers(), vec![0]); // empty complex: one entry (dimension 0), beta_0 = 0
    assert_eq!(cx.euler_characteristic(), 0);
}

#[test]
fn test_zero_stalks() {
    let mut cx = CellComplex::new();
    cx.add_cell(0, 0, vec![0], vec![]);
    let mut sheaf = CellularSheaf::new(cx);
    sheaf.set_stalk(0, 0);
    let cohom = SheafCohomology::compute(&sheaf).unwrap();
    assert_eq!(cohom.h0_dimension, 0);
    assert_eq!(cohom.h1_dimension, 0);
}

#[test]
fn test_hodge_decomposition_invariants() {
    let tri = triangle_complex();
    let sheaf = constant_sheaf(&tri);
    let cohom = SheafCohomology::compute(&sheaf).unwrap();

    // H⁰ = ker(L₀) should be 1-dimensional for contractible triangle
    assert_eq!(cohom.h0_dimension, 1);

    // H¹ = ker(L₁) should be 0-dimensional for contractible triangle
    assert_eq!(cohom.h1_dimension, 0);
}

#[test]
fn test_connected_complex() {
    let tri = triangle_complex();
    assert!(tri.is_connected());

    let circ = circle_complex(3);
    assert!(circ.is_connected());
}
