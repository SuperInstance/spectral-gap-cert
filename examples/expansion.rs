//! Expansion certificates for canonical graph families.
use spectral_gap_cert::{certify, verify, Graph};

fn main() {
    let graphs: Vec<(&str, Graph)> = vec![
        ("path P12", Graph::path(12)),
        ("cycle C12", Graph::cycle(12)),
        ("barbell 2xK6", Graph::barbell(6)),
        ("complete K8", Graph::complete(8)),
    ];
    for (name, g) in &graphs {
        let cert = certify(g).unwrap();
        println!(
            "{name:<14} h={:.4}  lambda2 in [{:.4}, {:.4}]  width={:.2e}  verify={}",
            cert.cheeger,
            cert.lambda2_lo,
            cert.lambda2_hi,
            cert.width(),
            verify(g, &cert)
        );
    }
}
