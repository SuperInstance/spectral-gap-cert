# spectral-gap-cert

**Certified spectral gap / Cheeger bounds.** Exact conductance with
a witnessing cut, λ₂ enclosures from the Cheeger inequalities,
residual eigenvalue enclosures, and an independent `verify`.

```toml
[dependencies]
spectral-gap-cert = "0.1"
```

## Why this exists

Float eigensolvers return a number for λ₂. They do not return a
certificate: an interval guaranteed to contain λ₂, the conductance
it implies, and a way for a sceptic to check. The 2026-12-27
SuperInstance scouting report (`synergy-brainstorming/SCOUTING.md`)
found no external Cheeger/graph-Laplacian certification crate in
Rust — scalars (`faer`, `petgraph`, `nalgebra`) are well served,
checkable claims about spectra are not. Expansion is exactly the
kind of claim agent fleets make about gossip topologies and sheaf
graphs; it should travel with evidence.

## Quick start

```rust
use spectral_gap_cert::{certify, verify, Graph};

let g = Graph::cycle(10);
let cert = certify(&g).unwrap();
assert!((cert.cheeger - 0.2).abs() < 1e-12); // exact, witness cut included
let lambda2 = 1.0 - (2.0 * std::f64::consts::PI / 10.0).cos();
assert!(cert.lambda2_lo <= lambda2 && lambda2 <= cert.lambda2_hi);
assert!(verify(&g, &cert));
```

## What is certified

- **`cheeger_exact`** — minimum conductance
  `h(G) = min_S cut(S,Sᶜ)/min(vol S, vol Sᶜ)` over all subsets
  (n ≤ 24), with the achieving cut as witness. Not an
  approximation: the minimum, or a refusal for large n.
- **Cheeger enclosure** — for the symmetric normalized Laplacian,
  `λ₂/2 ≤ h ≤ √(2λ₂)`, i.e. `h²/2 ≤ λ₂ ≤ 2h`. An exact `h`
  encloses λ₂ with no eigensolver involved.
- **Residual enclosure** — deflated power iteration produces an
  approximate eigenpair `(θ, v)`; the residual `‖Lv − θv‖`
  guarantees an eigenvalue in `[θ−r, θ+r]`. The residual is what
  turns an iterate into a certificate.
- **Combined certificate** — intersection of the two enclosures
  (falling back to Cheeger alone if they are disjoint, never
  emitting an empty claim), with `width()` stated and
  `certifies_connected()` when the enclosure excludes 0.
- **`verify`** — recomputes witness conductance, exact `h`, and
  enclosure consistency from the graph alone. Tampered
  certificates fail it (tested).

Known-spectra tests: cycles (`λ₂ = 1 − cos(2π/n)`, `h = 2/n`),
complete graphs (`λ₂ = n/(n−1)`), barbells (bottleneck `h = 1/13`
for 2×K₄, witness = one clique), disconnected graphs (`h = λ₂ = 0`,
connectivity *not* certified), and Cheeger inequalities on random
weighted graphs.

## Honest limitations

- Exact conductance is exponential: n ≤ 24, refused beyond rather
  than approximated. For large graphs, sweep cuts from a Fiedler
  vector give upper bounds on `h` — a different, weaker claim,
  not silently substituted here.
- The residual interval contains *some* eigenvalue; identifying it
  as λ₂ rests on the deflation + Cheeger intersection, which is
  why the certificate carries both enclosures separately.
- `f64` arithmetic with stated tolerances: numerical
  certification, not interval-arithmetic proof.
- Undirected weighted graphs only; directed expansion is a
  different theory.

## Not this? Look next

- Need λ₂ enclosure for larger graphs without exact conductance? Use [certified-spectral-gap](https://github.com/SuperInstance/certified-spectral-gap) (residual enclosure, Cheeger bounds, cannot-certify). Here exact conductance is exponential: n≤24, refused beyond rather than approximated.
- Need Markov mixing time? [mixing-certificates](https://github.com/SuperInstance/mixing-certificates). Need Cayley closed forms? [spectral-cayley](https://github.com/SuperInstance/spectral-cayley). Undirected weighted only; f64 numerical certification, not interval proof.

## Goes with

Recipe: `Graph` → `certify(g) -> Result<SpectralCertificate, GraphError>` (witnessing cut + both enclosures carried separately) → independent `verify(g, cert)` → mixing bound via [mixing-certificates](https://github.com/SuperInstance/mixing-certificates) or diffusion pricing in [conservation-core](https://github.com/SuperInstance/conservation-core).

## Help improve / expand

- Fiedler sweep-cut upper bounds for n>24 as a separately named, weaker certificate type — never silently substituted for exact h.
- Interval-arithmetic enclosure: state tolerance improvement measured on C₂₀/K₈.
- A certificate whose witnessing cut conductance disagrees with stated h falsifies it — submit the graph.

## Where this fits

The graph member of the certificate-and-honesty family:
`mixing-certificates` certifies the same expansion story in time
domain (Doeblin/Dobrushin mixing bounds for the random walk),
`exact-int-linalg` certifies integer structure (Smith/Hermite),
`manski-bounds` bounds identification, `proof-carrying-generation`
certifies traces, `escrow-crdt`/`linear-budget` conserve budgets.

Zero dependencies. MIT. `cargo run --example expansion` certifies
path/cycle/barbell/complete families side by side.
