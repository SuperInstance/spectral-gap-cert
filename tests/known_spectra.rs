use spectral_gap_cert::{certify, verify, Graph};

fn approx(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() < tol, "{a} != {b}");
}

#[test]
fn cycle_exact_cheeger_and_enclosure() {
    for n in [6usize, 10, 12] {
        let g = Graph::cycle(n);
        let cert = certify(&g).unwrap();
        // h(C_n) = 2 / (2*floor(n/2)) for even n.
        approx(cert.cheeger, 1.0 / (n / 2) as f64, 1e-12);
        let lambda2 = 1.0 - (2.0 * std::f64::consts::PI / n as f64).cos();
        assert!(
            cert.lambda2_lo <= lambda2 && lambda2 <= cert.lambda2_hi,
            "n={n} lambda2={lambda2} not in [{}, {}]",
            cert.lambda2_lo,
            cert.lambda2_hi
        );
        assert!(cert.certifies_connected());
        assert!(verify(&g, &cert));
        println!(
            "C{n}: h={:.4} lambda2={lambda2:.4} enclosure width={:.2e}",
            cert.cheeger,
            cert.width()
        );
    }
}

#[test]
fn complete_graph() {
    let g = Graph::complete(5);
    let cert = certify(&g).unwrap();
    approx(cert.cheeger, 0.75, 1e-12);
    // lambda2(K_n) = n/(n-1) = 1.25
    assert!(cert.lambda2_lo <= 1.25 && 1.25 <= cert.lambda2_hi);
    assert!(verify(&g, &cert));
}

#[test]
fn barbell_bottleneck() {
    let g = Graph::barbell(4);
    let cert = certify(&g).unwrap();
    approx(cert.cheeger, 1.0 / 13.0, 1e-12);
    // Witness cut is one clique.
    let side = cert.witness_cut.iter().filter(|&&x| x).count();
    assert!(side == 4);
    assert!(
        cert.lambda2_hi < 0.2,
        "barbell gap should be small: {}",
        cert.lambda2_hi
    );
    assert!(verify(&g, &cert));
}

#[test]
fn disconnected_graph_gap_zero() {
    // Two disjoint edges: h = 0, lambda2 = 0, not certified connected.
    let g = Graph::from_edges(4, &[(0, 1, 1.0), (2, 3, 1.0)]).unwrap();
    let cert = certify(&g).unwrap();
    approx(cert.cheeger, 0.0, 1e-12);
    approx(cert.lambda2_lo, 0.0, 1e-12);
    assert!(!cert.certifies_connected());
    assert!(verify(&g, &cert));
}

#[test]
fn cheeger_inequalities_hold_on_random_graphs() {
    // Deterministic pseudo-random graphs; check lambda2 (residual
    // enclosure centre) satisfies h^2/2 <= lambda2 <= 2h.
    let mut state = 0x9e37_79b9u64;
    let mut rnd = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for _trial in 0..20 {
        let n = 8;
        let mut edges = Vec::new();
        for i in 0..n {
            edges.push((i, (i + 1) % n, 1.0)); // keep connected
            for j in (i + 2)..n {
                if rnd() % 3 == 0 {
                    edges.push((i, j, 0.5 + (rnd() % 100) as f64 / 100.0));
                }
            }
        }
        let g = Graph::from_edges(n, &edges).unwrap();
        let cert = certify(&g).unwrap();
        assert!(cert.lambda2_lo <= cert.lambda2_hi);
        assert!(cert.lambda2_lo >= cert.cheeger * cert.cheeger / 2.0 - 1e-12);
        assert!(cert.lambda2_hi <= 2.0 * cert.cheeger + 1e-12);
        assert!(verify(&g, &cert));
    }
}

#[test]
fn invalid_graphs_rejected() {
    assert!(Graph::new(vec![vec![0.0, 1.0], vec![0.0, 0.0]]).is_err()); // asymmetric
    assert!(Graph::from_edges(3, &[(0, 1, 1.0)]).is_err()); // isolated vertex
}

#[test]
fn tampered_certificate_fails_verify() {
    let g = Graph::cycle(10);
    let mut cert = certify(&g).unwrap();
    cert.cheeger = 0.9; // claim far better expansion than truth
    assert!(!verify(&g, &cert));
}
