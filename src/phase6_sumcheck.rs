// =============================================================================
// PHASE 6: The Sumcheck Protocol
// =============================================================================
//
// THE PROBLEM
// ============
// Given a multilinear polynomial f̃ of n variables (represented as f_vec of
// length 2^n), and a claimed sum S, the PROVER wants to convince the VERIFIER:
//
//   Σ_{b ∈ {0,1}^n} f̃(b_0, ..., b_{n-1}) = S
//
// The verifier cannot evaluate all 2^n terms directly (too expensive).
// The sumcheck protocol reduces this to a SINGLE ORACLE QUERY to f̃.
//
// PROTOCOL OVERVIEW (n rounds)
// ==============================
// Round 1:
//   Prover sends: g_1(X_0) = Σ_{b_1,...,b_{n-1} ∈ {0,1}} f̃(X_0, b_1, ..., b_{n-1})
//   (g_1 is a UNIVARIATE polynomial of degree ≤ 1 since f̃ is multilinear)
//
//   Verifier checks: g_1(0) + g_1(1) = S    (consistency with the claim)
//   Verifier sends: random r_1 ∈ F
//   New claim: g_1(r_1) = S'
//
// Round 2:
//   Prover sends: g_2(X_1) = Σ_{b_2,...,b_{n-1} ∈ {0,1}} f̃(r_1, X_1, b_2, ..., b_{n-1})
//   Verifier checks: g_2(0) + g_2(1) = S'
//   Verifier sends: r_2, New claim: g_2(r_2) = S''
//
// ...continuing for n rounds...
//
// Final:
//   Prover has no more variables to sum.
//   The claim becomes: f̃(r_1, r_2, ..., r_n) = S_final
//   Verifier checks this with a SINGLE evaluation of f̃.
//
// DEGREE-1 ROUND POLYNOMIAL
// ===========================
// In each round, g_i(X) is a LINEAR (degree-1) polynomial:
//   g_i(X) = c_0 + c_1 · X
//
// Sending g_i requires only 2 field elements: g_i(0) and g_i(1).
// (These determine the line uniquely.)
//
// The verifier checks: g_i(0) + g_i(1) = current_claim
// Then evaluates: g_i(r_i) = g_i(0) + r_i * (g_i(1) - g_i(0))
//
// COMPUTING g_i(0) AND g_i(1) (Prover's work)
// =============================================
// At round i, the "effective" polynomial is f̃ with first (i-1) variables fixed:
//   h(X_i, b_{i+1}, ..., b_{n-1}) = f̃(r_1,...,r_{i-1}, X_i, b_{i+1}, ..., b_{n-1})
//
// After partial_eval's in Rounds 1..i-1, we have a folded vector h_vec.
//
//   g_i(0) = Σ_{b ∈ {0,1}^{n-i}} h_vec[2*j]       (sum over even-indexed halves)
//   g_i(1) = Σ_{b ∈ {0,1}^{n-i}} h_vec[2*j + 1]   (sum over odd-indexed halves)
//
// ┌────────────────────────────────────────────────────────────────────────┐
// │  Indexing convention (LITTLE-ENDIAN, i.e., x_0 is LSB):               │
// │                                                                        │
// │  x_0 = 0: even indices (bit 0 = 0) → h_vec[0], h_vec[2], h_vec[4]...│
// │  x_0 = 1: odd indices  (bit 0 = 1) → h_vec[1], h_vec[3], h_vec[5]...│
// │                                                                        │
// │  After fixing x_0 = r_0, the new vector is partial_eval(h_vec, r_0)  │
// │  which computes new[i] = h_vec[2*i]*(1-r_0) + h_vec[2*i+1]*r_0      │
// └────────────────────────────────────────────────────────────────────────┘
//
// QUADRATIC SUMCHECK (for inner products)
// ========================================
// WHIR uses a variant where f̃(x) = a(x) · b(x), a product of two MLEs.
// The round polynomial g_i(X) is then QUADRATIC (degree 2).
//
// SENDING g_i: we send g_i(0), g_i(1), and g_i evaluated at one more point
// (e.g., g_i(2)) to determine the degree-2 polynomial uniquely.
// Or equivalently: send the coefficient of X^2 separately (c_2), since
// c_0 = g_i(0) and c_1 is determined by c_0 + c_1 + c_2 = S_current.
//
// In practice: send (g_i(0), g_i(2)) — the verifier derives g_i(1) from the claim.
//
// FIAT-SHAMIR TRANSFORMATION
// ============================
// In the non-interactive version (used in WHIR), the verifier's random challenges
// are replaced by a cryptographic hash of the transcript so far:
//   r_i = H(transcript prefix)
//
// For now, we simulate an interactive protocol with a simple transcript structure.

use crate::phase5_multilinear::partial_eval;
use ark_bn254::Fr;
use ark_ff::AdditiveGroup;

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 6.1 — Compute One Sumcheck Round Polynomial (Linear Case)
// ─────────────────────────────────────────────────────────────────────────────
// Given the current folded `h_vec` (length 2^m), compute (g(0), g(1)) where:
//   g(v) = Σ_{b ∈ {0,1}^{m-1}} h̃(v, b_1, ..., b_{m-1})
//
// Using the even/odd split (little-endian: x_0 is the current variable):
//   half = h_vec.len() / 2
//   g(0) = sum of h_vec[2*j]     for j = 0..half  (even indices: x_0 = 0)
//   g(1) = sum of h_vec[2*j + 1] for j = 0..half  (odd indices:  x_0 = 1)

pub fn sumcheck_round_poly(h_vec: &[Fr]) -> (Fr, Fr) {
    assert!(h_vec.len() >= 2);
    let half = h_vec.len() / 2;
    let mut g0 = Fr::ZERO;
    let mut g1 = Fr::ZERO;
    for j in 0..half {
        g0 += h_vec[2 * j]; // even indices: x_0 = 0
        g1 += h_vec[2 * j + 1]; // odd indices:  x_0 = 1
    }
    (g0, g1)
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 6.2 — Evaluate Linear Round Polynomial at a Point
// ─────────────────────────────────────────────────────────────────────────────
// Given g(0) = c0, g(1) = c1, evaluate g(r) = c0 + r * (c1 - c0).

pub fn eval_linear(c0: Fr, c1: Fr, r: Fr) -> Fr {
    c0 + r * (c1 - c0)
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 6.3 — Full Sumcheck Prover (Linear)
// ─────────────────────────────────────────────────────────────────────────────
// Simulate the full sumcheck protocol for a MULTILINEAR f̃.
//
// In this simulation, we use a DETERMINISTIC "verifier" that picks challenges
// by hashing the round messages (simplified Fiat-Shamir — just use a running
// hash or counter for now, whatever keeps it simple).
//
// For learning, we implement it as: challenges are provided as input (pre-sampled).
// The prover does:
//   - For round i (i = 0..n-1):
//     1. Compute (g_i(0), g_i(1)) from current h_vec
//     2. Record them in the proof transcript
//     3. Apply the given challenge r[i]: fold h_vec with r[i]
//   - Return: list of (g_i(0), g_i(1)) for i=0..n-1
//             and h_vec at the end (length 1, which is f̃(r_0,...,r_{n-1}))
//
// The verifier will:
//   - Check g_i(0) + g_i(1) == current_claim  at each round
//   - Update claim to g_i(r_i)
//   - At the end, check final_claim == provided oracle_eval

pub struct SumcheckProof {
    /// For each round i: (g_i(0), g_i(1))
    pub round_polys: Vec<(Fr, Fr)>,
    /// The final evaluation f̃(r_0, ..., r_{n-1})
    pub final_eval: Fr,
}

pub fn sumcheck_prove(f_vec: &[Fr], challenges: &[Fr]) -> SumcheckProof {
    let n = challenges.len();
    assert_eq!(f_vec.len(), 1 << n, "f_vec length must be 2^n");
    let mut transcript = Vec::with_capacity(n);
    let mut vector = f_vec.to_vec();

    for &challenge in challenges {
        let (g0, g1) = sumcheck_round_poly(&vector);
        transcript.push((g0, g1));
        vector = partial_eval(&vector, challenge);
    }

    SumcheckProof {
        round_polys: transcript,
        final_eval: vector[0],
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 6.4 — Sumcheck Verifier
// ─────────────────────────────────────────────────────────────────────────────
// Given:
//   - claimed_sum: the initial claim S
//   - proof: the round polynomials
//   - challenges: the random challenges r_0,...,r_{n-1}
//   - oracle_eval: f̃(r_0,...,r_{n-1}) (verified externally)
//
// Check:
//   1. For each round i: g_i(0) + g_i(1) == current_claim
//   2. Update claim: current_claim = g_i(r_i)
//   3. After all rounds: current_claim == oracle_eval

pub fn sumcheck_verify(
    claimed_sum: Fr,
    proof: &SumcheckProof,
    challenges: &[Fr],
    oracle_eval: Fr,
) -> bool {
    assert_eq!(
        proof.round_polys.len(),
        challenges.len(),
        "proof rounds must match challenges"
    );
    let mut current_claim = claimed_sum;
    for (i, (g0, g1)) in proof.round_polys.iter().enumerate() {
        if g0 + g1 != current_claim {
            return false;
        }
        current_claim = eval_linear(*g0, *g1, challenges[i]);
    }
    current_claim == oracle_eval
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 6.5 — Quadratic Sumcheck Round Polynomial
// ─────────────────────────────────────────────────────────────────────────────
// For WHIR, the sumcheck is applied to f̃(x) = a(x) · b(x).
// The round polynomial is QUADRATIC:
//   g_i(X) = Σ_b a(X, b) · b(X, b)  [both use the same folding variable]
//
// This is a degree-2 polynomial: g_i(X) = c0 + c1·X + c2·X²
//
// To compute g_i, we need:
//   g_i(0) = Σ_{b} a_lo[b] · b_lo[b]   (low half of a · low half of b)
//   g_i(1) = Σ_{b} a_hi[b] · b_hi[b]   (high half of a · high half of b)
//   g_i(2) = Σ_{b} (a_lo[b] + 2·(a_hi[b] - a_lo[b])) · (b_lo[b] + 2·(b_hi[b] - b_lo[b]))
//
// More precisely, for evaluating at X:
//   a(X, b) = a_lo[b] + X · (a_hi[b] - a_lo[b])   [linear in X]
//   b(X, b) = b_lo[b] + X · (b_hi[b] - b_lo[b])   [linear in X]
//   product = (a_lo + X·Δa) · (b_lo + X·Δb) = a_lo·b_lo + X·(...) + X²·(Δa·Δb)
//
// So the coefficients are:
//   c0 = Σ_b a_lo[b] · b_lo[b]
//   c2 = Σ_b (a_hi[b] - a_lo[b]) · (b_hi[b] - b_lo[b])
//   c1 is determined by: c0 + c1 + c2 = g_i(1) = Σ_b a_hi[b] · b_hi[b]
//
// We send (g_i(0), c_2) — the verifier derives g_i(1) from the claim.

/// Returns (g(0), c_2) for the quadratic sumcheck on inner product of a_vec and b_vec.
/// a_vec and b_vec have the same length (must be power of 2 ≥ 2).
pub fn quad_sumcheck_round_poly(a_vec: &[Fr], b_vec: &[Fr]) -> (Fr, Fr) {
    assert_eq!(a_vec.len(), b_vec.len());
    assert!(a_vec.len() >= 2);
    let half = a_vec.len() / 2;
    let mut c0 = Fr::ZERO;
    let mut c2 = Fr::ZERO;

    for j in 0..half {
        let a_even = a_vec[2 * j]; // x_0 = 0
        let a_odd = a_vec[2 * j + 1]; // x_0 = 1
        let b_even = b_vec[2 * j];
        let b_odd = b_vec[2 * j + 1];
        c0 += a_even * b_even;
        c2 += (a_odd - a_even) * (b_odd - b_even);
    }

    (c0, c2)
}

/// Fold both a_vec and b_vec simultaneously with challenge r.
pub fn fold_both(a_vec: &[Fr], b_vec: &[Fr], r: Fr) -> (Vec<Fr>, Vec<Fr>) {
    assert_eq!(a_vec.len(), b_vec.len());
    let a_folded = partial_eval(a_vec, r);
    let b_folded = partial_eval(b_vec, r);
    (a_folded, b_folded)
}

/// Evaluate the degree-2 round polynomial at `r`, given:
///   c0 = g(0), c2 = X^2 coefficient, claim = g(0) + g(1) (the sumcheck claim)
///
///   g(X) = c0 + c1*X + c2*X^2
///   g(0) = c0
///   g(1) = c0 + c1 + c2
///   claim = g(0) + g(1) = 2*c0 + c1 + c2  → c1 = claim - 2*c0 - c2
///   g(r) = c0 + c1*r + c2*r^2
pub fn eval_quadratic(c0: Fr, c2: Fr, claim: Fr, r: Fr) -> Fr {
    let c1 = claim - c0 - c0 - c2;
    c0 + c1 * r + c2 * r * r
}

// =============================================================================
// TESTS
// =============================================================================
#[cfg(test)]
mod phase6_tests {
    use super::*;
    use crate::phase5_multilinear::{mle_eval, sum_over_hypercube};
    use ark_bn254::Fr;
    use ark_ff::{AdditiveGroup, Field, UniformRand};
    use ark_std::rand::SeedableRng;

    fn rng() -> impl ark_std::rand::Rng {
        ark_std::rand::rngs::StdRng::seed_from_u64(271828)
    }

    fn rand_vec(len: usize) -> Vec<Fr> {
        let mut r = rng();
        (0..len).map(|_| Fr::rand(&mut r)).collect()
    }

    fn rand_challenges(n: usize) -> Vec<Fr> {
        rand_vec(n)
    }

    #[test]
    fn test_6_1_round_poly_sum() {
        let n = 8usize; // 2^3 entries
        let f_vec = rand_vec(n);
        let (g0, g1) = sumcheck_round_poly(&f_vec);

        let expected_sum = sum_over_hypercube(&f_vec);
        assert_eq!(
            g0 + g1,
            expected_sum,
            "g(0) + g(1) should equal the total sum"
        );
        println!("[6.1] sumcheck round poly: g(0)+g(1) == total sum: OK");
    }

    #[test]
    fn test_6_2_eval_linear() {
        let c0 = Fr::from(3u64);
        let c1 = Fr::from(5u64); // g(1) = 3 + 5 = 8 (wait, g(1) = c0 + 1*(c1-c0) = c1 for us)
                                 // g(r) = c0 + r*(c1 - c0)
        assert_eq!(eval_linear(c0, c1, Fr::ZERO), c0);
        assert_eq!(eval_linear(c0, c1, Fr::ONE), c1);
        let r = Fr::from(2u64);
        let expected = c0 + r * (c1 - c0); // = 3 + 2*(5-3) = 7
        assert_eq!(eval_linear(c0, c1, r), expected);
        println!("[6.2] eval_linear: OK");
    }

    #[test]
    fn test_6_3_6_4_prove_and_verify() {
        for log_n in [2usize, 3, 4] {
            let n = 1 << log_n;
            let f_vec = rand_vec(n);
            let challenges = rand_challenges(log_n);

            let claimed_sum = sum_over_hypercube(&f_vec);
            let proof = sumcheck_prove(&f_vec, &challenges);

            // oracle eval must match direct MLE evaluation
            let oracle = mle_eval(&f_vec, &challenges);
            assert_eq!(proof.final_eval, oracle, "final_eval must match MLE(r)");

            let ok = sumcheck_verify(claimed_sum, &proof, &challenges, oracle);
            assert!(ok, "sumcheck verify failed for n={n}");
            println!("[6.3-6.4] sumcheck prove+verify for n={n}: OK");
        }
    }

    #[test]
    fn test_6_3_tampered_proof_fails() {
        let n = 8;
        let f_vec = rand_vec(n);
        let challenges = rand_challenges(3);
        let claimed_sum = sum_over_hypercube(&f_vec);
        let mut proof = sumcheck_prove(&f_vec, &challenges);

        // Tamper with round 0
        proof.round_polys[0].0 = proof.round_polys[0].0 + Fr::ONE;

        let ok = sumcheck_verify(claimed_sum, &proof, &challenges, proof.final_eval);
        assert!(!ok, "tampered proof should fail verification");
        println!("[6.3] tampered sumcheck proof rejected: OK");
    }

    #[test]
    fn test_6_5_quad_sumcheck() {
        let n = 8;
        let a_vec = rand_vec(n);
        let b_vec = rand_vec(n);

        // Inner product <a, b>
        let claimed: Fr = a_vec.iter().zip(b_vec.iter()).map(|(&a, &b)| a * b).sum();

        let (c0, c2) = quad_sumcheck_round_poly(&a_vec, &b_vec);

        // g(0) = sum of a_lo * b_lo (even-indexed entries)
        let half = n / 2;
        let expected_c0: Fr = (0..half).map(|j| a_vec[2 * j] * b_vec[2 * j]).sum();
        assert_eq!(c0, expected_c0, "g(0) wrong");

        // g(0) + g(1) must equal claimed sum (g(1) is sum of a_hi * b_hi, odd-indexed)
        let g1: Fr = (0..half).map(|j| a_vec[2 * j + 1] * b_vec[2 * j + 1]).sum();
        assert_eq!(c0 + g1, claimed, "g(0)+g(1) should equal inner product");

        // c1 derived: c0 + c1 + c2 = g(1)
        let r = Fr::from(3u64);
        let eval_at_r = eval_quadratic(c0, c2, claimed, r);

        // Verify by folding and computing directly
        let (a_fold, b_fold) = fold_both(&a_vec, &b_vec, r);
        let direct: Fr = a_fold.iter().zip(b_fold.iter()).map(|(&a, &b)| a * b).sum();
        assert_eq!(
            eval_at_r, direct,
            "eval_quadratic at r should match folded dot product"
        );

        println!("[6.5] quadratic sumcheck round poly: OK");
    }

    #[test]
    fn test_phase6_complete() {
        println!();
        println!("════════════════════════════════════");
        println!(" Phase 6 complete!");
        println!(" You now understand:");
        println!("   ✓ The sumcheck protocol");
        println!("   ✓ Round polynomial computation");
        println!("   ✓ Sumcheck prover and verifier");
        println!("   ✓ Quadratic sumcheck for inner products");
        println!(" Next: cargo test phase7 -- --nocapture");
        println!("════════════════════════════════════");
    }
}
