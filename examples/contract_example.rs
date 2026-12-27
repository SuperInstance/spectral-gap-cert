// Compile-verified copy of the CONTRACT.md example.
fn main() {
    use spectral_gap_cert::{certify, verify, Graph};
    let g = Graph::cycle(10); // exact conductance h = 0.2
    let cert = certify(&g).unwrap();
    assert!((cert.cheeger - 0.2).abs() < 1e-12);
    assert!(cert.lambda2_lo <= 0.19098300562505255 && 0.19098300562505255 <= cert.lambda2_hi); // 1-cos(2pi/10)
    assert!(verify(&g, &cert) && cert.certifies_connected());
}
