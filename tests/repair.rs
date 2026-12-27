use lau_sheaf_cohomology::*;

/// Path or graph complex: vertices 0..n, then one cell per edge.
fn graph(n: usize, edges: &[(usize, usize)]) -> CellComplex {
    let mut cx = CellComplex::new();
    for i in 0..n {
        cx.add_cell(i, 0, vec![i], vec![]);
    }
    for (k, &(a, b)) in edges.iter().enumerate() {
        cx.add_cell(n + k, 1, vec![a, b], vec![a, b]);
    }
    cx
}

/// Rank over the rationals by fraction-free elimination.
fn exact_rank(mut m: Vec<Vec<i128>>) -> usize {
    let cols = m.first().map_or(0, Vec::len);
    let (mut r, mut prev) = (0, 1i128);
    for c in 0..cols {
        let Some(p) = (r..m.len()).find(|&i| m[i][c] != 0) else {
            continue;
        };
        m.swap(r, p);
        for i in r + 1..m.len() {
            for j in c + 1..cols {
                m[i][j] = (m[i][j] * m[r][c] - m[i][c] * m[r][j]) / prev;
            }
            m[i][c] = 0;
        }
        prev = m[r][c];
        r += 1;
    }
    r
}

#[test]
fn non_square_maps_face_to_coface_match_exact_rank() {
    let mut seed = 7u64;
    let mut next = move |m: u64| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 33) % m
    };
    for _ in 0..300 {
        let n = 2 + next(4) as usize;
        let mut edges: Vec<(usize, usize)> = (0..next(6))
            .map(|_| {
                let a = next(n as u64) as usize;
                (a, (a + 1 + next(n as u64 - 1) as usize) % n)
            })
            .collect();
        edges.sort_by_key(|&(a, b)| (a.min(b), a.max(b)));
        edges.dedup_by_key(|&mut (a, b)| (a.min(b), a.max(b)));
        let cx = graph(n, &edges);
        let mut sheaf = CellularSheaf::new(cx);
        let dim: Vec<usize> = (0..n + edges.len()).map(|_| 1 + next(3) as usize).collect();
        for (c, &d) in dim.iter().enumerate() {
            sheaf.set_stalk(c, d);
        }
        let off: Vec<usize> = (0..n).map(|v| dim[..v].iter().sum()).collect();
        let total: usize = dim[..n].iter().sum();
        let mut exact = Vec::new();
        for (k, &(a, b)) in edges.iter().enumerate() {
            let e = n + k;
            let mut rows = vec![vec![0i128; total]; dim[e]];
            for (v, sign) in [(a, -1i128), (b, 1)] {
                let data: Vec<i64> = (0..dim[e] * dim[v]).map(|_| next(3) as i64 - 1).collect();
                for i in 0..dim[e] {
                    for j in 0..dim[v] {
                        rows[i][off[v] + j] += sign * data[i * dim[v] + j] as i128;
                    }
                }
                let data = data.iter().map(|&x| x as f64).collect();
                sheaf.set_restriction(v, e, DenseMatrix::from_vec(dim[e], dim[v], data));
            }
            exact.extend(rows);
        }
        let rank = exact_rank(exact);
        let edim: usize = dim[n..].iter().sum();
        let c = SheafCohomology::compute(&sheaf).unwrap();
        assert_eq!(
            (c.h0_dimension, c.h1_dimension),
            (total - rank, edim - rank)
        );
    }
}

#[test]
fn composition_law_is_checked() {
    let cx = triangle_complex();
    let mut sheaf = constant_sheaf(&cx);
    sheaf.set_restriction(0, 3, DenseMatrix::from_vec(1, 1, vec![2.0]));
    assert!(!sheaf.verify_functoriality());
    // on a 2-cell the sign-twisted maps do not commute
    assert!(!orientation_sheaf(&cx).verify_functoriality());
}

#[test]
fn face_vertex_order_does_not_change_the_answer() {
    let mut cx = CellComplex::new();
    for i in 0..3 {
        cx.add_cell(i, 0, vec![i], vec![]);
    }
    cx.add_cell(3, 1, vec![1, 0], vec![0, 1]);
    cx.add_cell(4, 1, vec![1, 2], vec![1, 2]);
    cx.add_cell(5, 1, vec![0, 2], vec![0, 2]);
    cx.add_cell(6, 2, vec![0, 1, 2], vec![3, 4, 5]);
    let dd = cx.boundary_matrix(1).multiply(&cx.boundary_matrix(2));
    assert!(dd.entries.is_empty(), "{:?}", dd.entries);
    assert_eq!(cx.betti_numbers(), vec![1, 0, 0]);
}

#[test]
fn image_basis_of_a_tall_matrix() {
    let m = DenseMatrix::from_vec(3, 1, vec![0.0, 0.0, 2.0]);
    assert_eq!(m.image_basis(), vec![vec![0.0, 0.0, 2.0]]);
}

#[test]
fn missing_or_misshapen_input_is_an_error() {
    let cx = triangle_complex();
    let mut sheaf = constant_sheaf(&cx);
    sheaf.restriction_maps.remove(&(0, 3));
    assert!(matches!(
        SheafCohomology::compute(&sheaf),
        Err(SheafError::BadMap(_))
    ));
    sheaf = constant_sheaf(&cx);
    sheaf.set_restriction(0, 3, DenseMatrix::from_vec(1, 1, vec![f64::NAN]));
    assert!(SheafCohomology::compute(&sheaf).is_err());
    sheaf.set_stalk(0, usize::MAX);
    assert_eq!(
        sheaf.coboundary_matrix(0).unwrap_err(),
        SheafError::TooLarge
    );
    let ragged = r#"{"rows":2,"cols":2,"data":[[1.0]]}"#;
    assert!(serde_json::from_str::<DenseMatrix>(ragged).is_err());
    let outside = r#"{"rows":1,"cols":1,"entries":[[[5,0],1.0]]}"#;
    assert!(serde_json::from_str::<SparseMatrix>(outside).is_err());
}

#[test]
fn a_zero_stalk_path_must_agree_with_the_other_paths() {
    // Edge 3 carries nothing, so vertex 0 reaches the face as zero through it
    // and as the identity through edge 5: not a sheaf.
    let mut sheaf =
        lau_sheaf_cohomology::CellularSheaf::new(lau_sheaf_cohomology::triangle_complex());
    for id in 0..7 {
        sheaf.set_stalk(id, usize::from(id != 3));
    }
    let complex = sheaf.complex.clone();
    for cell in &complex.cells {
        for &face in &cell.faces {
            if face != 3 && cell.id != 3 {
                sheaf.set_restriction(
                    face,
                    cell.id,
                    lau_sheaf_cohomology::DenseMatrix::identity(1),
                );
            }
        }
    }
    assert!(!sheaf.verify_functoriality());
    assert!(lau_sheaf_cohomology::SheafCohomology::compute(&sheaf).is_err());
}
