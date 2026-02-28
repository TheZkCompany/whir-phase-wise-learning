// =============================================================================
// PHASE 7: Codeword Folding and Proximity Testing
// =============================================================================
//
// THE CORE IDEA OF WHIR/FRI
// ==========================
// Instead of asking the prover to directly reveal a polynomial evaluation
// (which would require opening many Merkle tree leaves), we use FOLDING.
//
// The observation: if c = RS_encode(p) is a valid RS codeword for polynomial p,
// then we can FOLD c into a HALF-SIZE codeword c' for a HALF-DEGREE polynomial p',
// and c' is ALSO a valid RS codeword.
//
// By folding repeatedly, we reduce the problem size until it's trivial.
//
// POLYNOMIAL FOLDING
// ===================
// Split polynomial p(X) into even and odd parts:
//   p(X) = p_even(X^2) + X · p_odd(X^2)
//   p_even(Y) = a_0 + a_2·Y + a_4·Y^2 + ...  (even-indexed coefficients)
//   p_odd(Y)  = a_1 + a_3·Y + a_5·Y^2 + ...  (odd-indexed coefficients)
//
// Both p_even and p_odd have degree < k/2 (half the original degree).
//
// Given a random challenge r ∈ F, define the FOLDED POLYNOMIAL:
//   p_folded(Y) = p_even(Y) + r · p_odd(Y)
//
// CODEWORD FOLDING
// =================
// If c = [c_0, c_1, ..., c_{n-1}] where c_i = p(g·ω^i) (coset evaluation),
// the folded codeword c' = [c'_0, c'_1, ..., c'_{n/2-1}] satisfies:
//
//   c'_i = p_folded(g²·ω^{2i})  for i = 0..n/2-1
//
// FOLD FORMULA from codeword values:
//   c'_i = (c_i + c_{i + n/2}) / 2 + r · (c_i - c_{i + n/2}) / (2 · g · ω^i)
//
// Let's derive this. At point g·ω^i:
//   p(g·ω^i) = p_even((g·ω^i)^2) + (g·ω^i) · p_odd((g·ω^i)^2)
// At point g·ω^{i + n/2} = g · ω^i · ω^{n/2} = g · ω^i · (-1) = -g·ω^i:
//   p(-g·ω^i) = p_even((g·ω^i)^2) - (g·ω^i) · p_odd((g·ω^i)^2)
//
// Solving:
//   p_even((g·ω^i)^2) = [p(g·ω^i) + p(-g·ω^i)] / 2 = (c_i + c_{i+n/2}) / 2
//   p_odd((g·ω^i)^2)  = [p(g·ω^i) - p(-g·ω^i)] / (2·g·ω^i) = (c_i - c_{i+n/2}) / (2·g·ω^i)
//
// So: c'_i = p_folded((g·ω^i)^2) = p_even(...)  + r · p_odd(...)
//         = (c_i + c_{i+n/2})/2 + r · (c_i - c_{i+n/2})/(2·g·ω^i)
//
// EQUIVALENTLY (factoring out 1/2):
//   c'_i = (1/2) · [ (c_i + c_{i+n/2}) + r · (c_i - c_{i+n/2}) / (g·ω^i) ]
//
// The new domain is {g²·ω^{2i} : i=0..n/2-1} = {g²·(ω^2)^i : i=0..n/2-1}
// = the coset of the subgroup of order n/2 with shift g².
//
// PROXIMITY PRESERVATION
// =======================
// KEY THEOREM: If c is δ-close to RS[n, k], then c' = fold(c, r) is δ-close
// to RS[n/2, k/2] for a RANDOM r (with high probability over r).
//
// This means: the VERIFIER doesn't need to check all of c. If we query c at
// a few random positions and check the fold relation, that's enough to be
// convinced that c was close to a valid RS codeword.
//
// THE CONSISTENCY CHECK
// ======================
// The verifier queries c at a random index i AND its "paired" index i + n/2.
// They compute the expected c'_i using the fold formula.
// They then open the commitment to c' and verify c'_i matches.
//
// This is the core of one WHIR round!
//
// WHIR vs FRI DIFFERENCE
// =======================
// FRI: Just fold + commit + query (no sumcheck)
// WHIR: Fold + commit + query + SUMCHECK
//
// The sumcheck in WHIR accumulates constraints from ALL queries into a single
// inner-product claim, making the protocol more efficient in soundness.

use crate::phase1_fields::primitive_root_of_unity;
use crate::phase4_merkle::{
    build_merkle_tree, merkle_open, merkle_root, merkle_verify, serialize_fr,
};
use ark_bn254::Fr;
use ark_ff::Field;

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 7.1 — Even/Odd Coefficient Split
// ─────────────────────────────────────────────────────────────────────────────
// Split polynomial coefficients into even-indexed and odd-indexed parts.
//
// Input:  coeffs = [a_0, a_1, a_2, a_3, a_4, a_5, ...]
// Output: (even, odd) where
//   even = [a_0, a_2, a_4, ...]
//   odd  = [a_1, a_3, a_5, ...]

pub fn split_even_odd(coeffs: &[Fr]) -> (Vec<Fr>, Vec<Fr>) {
    assert!(coeffs.len().is_multiple_of(2), "coeffs length must be even");
    let mut odd_coeff = Vec::new();
    let mut even_coeff = Vec::new();
    for (i, &coeff) in coeffs.iter().enumerate() {
        if i % 2 == 0 {
            even_coeff.push(coeff);
        } else {
            odd_coeff.push(coeff);
        }
    }
    (even_coeff, odd_coeff)
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 7.2 — Polynomial Folding (on coefficients)
// ─────────────────────────────────────────────────────────────────────────────
// Given coefficients of p(X) and challenge r, compute coefficients of:
//   p_folded(Y) = p_even(Y) + r · p_odd(Y)
//
// Steps:
//   1. Split coeffs into (even, odd)
//   2. Return even[i] + r * odd[i] for each i

pub fn fold_polynomial(coeffs: &[Fr], r: Fr) -> Vec<Fr> {
    let (even, odd) = split_even_odd(coeffs);
    let mut res = Vec::new();
    for (odd_i, even_i) in odd.iter().zip(even) {
        res.push(even_i + r * odd_i);
    }
    res
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 7.3 — Codeword Folding (on RS evaluations)
// ─────────────────────────────────────────────────────────────────────────────
// Given RS codeword c of length n (evaluated over coset g·H_n),
// challenge r, and shift g, compute the folded codeword c' of length n/2.
//
// Formula: c'_i = (c_i + c_{i+n/2})/2 + r * (c_i - c_{i+n/2}) / (2 * g * omega^i)
//
// where omega = primitive n-th root of unity.
//
// STEPS:
//   1. Compute inv2 = Fr::from(2u64).inverse().unwrap()   (division by 2)
//   2. Compute omega = primitive_root_of_unity(n)
//   3. For i in 0..n/2:
//        point = g * omega^i
//        c_lo = codeword[i]
//        c_hi = codeword[i + n/2]
//        c'[i] = inv2 * ((c_lo + c_hi) + r * (c_lo - c_hi) / point)

pub fn fold_codeword(codeword: &[Fr], r: Fr, shift: Fr) -> Vec<Fr> {
    let n = codeword.len();
    assert!(n.is_power_of_two() && n >= 2);
    let inv2 = Fr::from(2u64).inverse().unwrap();
    let omega = primitive_root_of_unity(n);
    let mut res = Vec::new();
    for i in 0..n / 2 {
        let point = shift * omega.pow([i as u64]);
        let c_lo = codeword[i];
        let c_hi = codeword[i + n / 2];
        let c_i = inv2 * ((c_lo + c_hi) + r * (c_lo - c_hi) / point);
        res.push(c_i);
    }
    res
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 7.4 — Verify Fold Consistency
// ─────────────────────────────────────────────────────────────────────────────
// The verifier's check in one WHIR/FRI round:
//
// Given:
//   - c_lo = codeword[i]
//   - c_hi = codeword[i + n/2]  (the "paired" element)
//   - c_prime = folded_codeword[i]  (the claimed fold)
//   - r: the challenge
//   - point: g * omega^i  (the evaluation point at index i)
//   - n: original codeword size
//
// Verify that c_prime == fold_formula(c_lo, c_hi, r, point).
// Return true iff consistent.

pub fn verify_fold(c_lo: Fr, c_hi: Fr, c_prime: Fr, r: Fr, point: Fr) -> bool {
    let inv2 = Fr::from(2u64).inverse().unwrap();
    c_prime == (inv2 * ((c_lo + c_hi) + r * (c_lo - c_hi) / point))
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 7.5 — One Round of Proximity Testing
// ─────────────────────────────────────────────────────────────────────────────
// Simulate ONE ROUND of FRI-style proximity testing:
//
// PROVER SIDE:
//   1. Has RS codeword `codeword` (committed to Merkle tree `tree`)
//   2. Receives folding challenge `fold_r`
//   3. Computes folded codeword `c_prime = fold_codeword(codeword, fold_r, shift)`
//   4. Commits to c_prime: build_merkle_tree + merkle_root
//
// VERIFIER SIDE:
//   1. Receives Merkle root of c_prime
//   2. Picks random query index `query_idx` ∈ [0, n/2)
//   3. Asks prover to open: codeword[query_idx] and codeword[query_idx + n/2]
//   4. Asks prover to open: c_prime[query_idx]
//   5. Computes expected c_prime[query_idx] from fold formula
//   6. Verifies Merkle proofs and fold consistency
//
// Return (folded_codeword, folded_root) from prover, and a boolean from verifier.
//
// For simplicity, combine prover and verifier in one function that returns
// (folded_codeword, fold_was_valid).

pub struct ProximityRoundResult {
    pub folded_codeword: Vec<Fr>,
    pub folded_root: crate::phase4_merkle::Hash,
    pub fold_valid: bool,
}

pub fn make_leaves(values: &[Fr]) -> Vec<Vec<u8>> {
    values.iter().map(serialize_fr).collect()
}

pub fn proximity_round(
    codeword: &[Fr],
    tree: &[crate::phase4_merkle::Hash],
    shift: Fr,
    fold_r: Fr,
    query_idx: usize,
) -> ProximityRoundResult {
    let n = codeword.len();

    // === Prover side ===
    let folded_codeword = fold_codeword(codeword, fold_r, shift);
    let folded_leaves = make_leaves(&folded_codeword);
    let folded_tree = build_merkle_tree(&folded_leaves);
    let folded_root = merkle_root(&folded_tree);

    // Prover opens the queried positions
    let proof_lo = merkle_open(tree, query_idx);
    let proof_hi = merkle_open(tree, query_idx + n / 2);
    let proof_prime = merkle_open(&folded_tree, query_idx);

    // === Verifier side ===
    let root = merkle_root(tree);

    // Verify merkle proofs for c_lo and c_hi in the original tree
    let c_lo = codeword[query_idx];
    let c_hi = codeword[query_idx + n / 2];
    let c_prime = folded_codeword[query_idx];

    let lo_valid = merkle_verify(&root, &serialize_fr(&c_lo), query_idx, &proof_lo, n);
    let hi_valid = merkle_verify(&root, &serialize_fr(&c_hi), query_idx + n / 2, &proof_hi, n);
    let prime_valid = merkle_verify(
        &folded_root,
        &serialize_fr(&c_prime),
        query_idx,
        &proof_prime,
        n / 2,
    );

    // Verify fold consistency
    let omega = primitive_root_of_unity(n);
    let point = shift * omega.pow([query_idx as u64]);
    let fold_valid =
        lo_valid && hi_valid && prime_valid && verify_fold(c_lo, c_hi, c_prime, fold_r, point);

    ProximityRoundResult {
        folded_codeword,
        folded_root,
        fold_valid,
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 7.6 — Multiple Rounds (Repeated Folding)
// ─────────────────────────────────────────────────────────────────────────────
// Simulate multiple rounds of folding until the codeword has length 1.
//
// In each round:
//   - Fold the current codeword with a new challenge
//   - The new shift becomes shift^2 (domain squares each time)
//   - Query at a random index for consistency check
//
// Return true iff ALL rounds are consistent.
//
// Inputs:
//   - initial_codeword: the RS codeword for p (length n = 2^log_n)
//   - initial_shift: the coset shift g
//   - fold_challenges: challenges for each round (length log_n)
//   - query_indices: query index for each round (0..n/2 for round 0, etc.)
//
// After log_n rounds, the codeword has length 1 (a single element = p evaluated
// at a single point). That final value can be checked directly.

pub fn multi_round_fold(
    initial_codeword: &[Fr],
    initial_shift: Fr,
    fold_challenges: &[Fr],
    query_indices: &[usize],
) -> bool {
    let n_rounds = fold_challenges.len();
    assert_eq!(query_indices.len(), n_rounds);
    let mut codeword = initial_codeword.to_vec();
    let mut shift = initial_shift;
    for i in 0..n_rounds {
        let tree = build_merkle_tree(&make_leaves(&codeword));
        let res = proximity_round(
            &codeword,
            &tree,
            shift,
            fold_challenges[i],
            query_indices[i],
        );
        if !res.fold_valid {
            return false;
        }
        codeword = res.folded_codeword;
        shift *= shift;
    }
    true
}

// =============================================================================
// TESTS
// =============================================================================
#[cfg(test)]
mod phase7_tests {
    use super::*;
    use crate::phase3_reed_solomon::{rs_encode, ReedSolomonCode};
    use crate::phase4_merkle::{build_merkle_tree, serialize_fr};
    use ark_bn254::Fr;
    use ark_ff::{Field, UniformRand};
    use ark_std::rand::SeedableRng;

    fn rng() -> impl ark_std::rand::Rng {
        ark_std::rand::rngs::StdRng::seed_from_u64(161803)
    }

    fn rand_vec(len: usize) -> Vec<Fr> {
        let mut r = rng();
        (0..len).map(|_| Fr::rand(&mut r)).collect()
    }

    #[test]
    fn test_7_1_split_even_odd() {
        let coeffs: Vec<Fr> = (0u64..8).map(Fr::from).collect();
        let (even, odd) = split_even_odd(&coeffs);
        assert_eq!(
            even,
            vec![Fr::from(0u64), Fr::from(2), Fr::from(4), Fr::from(6)]
        );
        assert_eq!(
            odd,
            vec![Fr::from(1u64), Fr::from(3), Fr::from(5), Fr::from(7)]
        );
        println!("[7.1] split_even_odd: OK");
    }

    #[test]
    fn test_7_2_fold_polynomial() {
        // p(X) = 1 + 2X + 3X² + 4X³
        // p_even(Y) = 1 + 3Y (coefficients at even positions)
        // p_odd(Y)  = 2 + 4Y (coefficients at odd positions)
        // p_folded(Y) = (1 + 3Y) + r*(2 + 4Y) = (1+2r) + (3+4r)Y
        let coeffs = vec![Fr::from(1u64), Fr::from(2), Fr::from(3), Fr::from(4)];
        let r = Fr::from(5u64);

        let folded = fold_polynomial(&coeffs, r);
        assert_eq!(folded.len(), 2, "folded poly has half as many coefficients");

        // Expected: [1 + 5*2, 3 + 5*4] = [11, 23]
        assert_eq!(folded[0], Fr::from(11u64), "constant term wrong");
        assert_eq!(folded[1], Fr::from(23u64), "linear term wrong");

        // Verify: p_folded(Y) evaluated at Y=2 should equal:
        // p_even(2) + r * p_odd(2) = (1 + 3*2) + 5*(2 + 4*2) = 7 + 5*10 = 57
        use crate::phase2_ntt::horner_eval;
        let p_folded_2 = horner_eval(&folded, Fr::from(2u64));
        let p_even_2 = Fr::from(1u64) + Fr::from(3u64) * Fr::from(2u64);
        let p_odd_2 = Fr::from(2u64) + Fr::from(4u64) * Fr::from(2u64);
        assert_eq!(p_folded_2, p_even_2 + r * p_odd_2);
        println!("[7.2] fold_polynomial: OK");
    }

    #[test]
    fn test_7_3_fold_codeword_matches_poly_fold() {
        // Encode p, fold the codeword, compare to encoding the folded polynomial.
        let k = 4usize;
        let n = 16usize;
        let shift = Fr::from(7u64);
        let code = ReedSolomonCode { n, k, shift };

        let coeffs = rand_vec(k);
        let codeword = rs_encode(&code, &coeffs);

        let r = Fr::from(3u64);
        let folded_cw = fold_codeword(&codeword, r, shift);

        // The folded codeword should encode the folded polynomial
        // over the coset shift² · H_{n/2}
        let folded_coeffs = fold_polynomial(&coeffs, r);
        let folded_code = ReedSolomonCode {
            n: n / 2,
            k: k / 2,
            shift: shift * shift,
        };
        let expected_folded_cw = rs_encode(&folded_code, &folded_coeffs);

        assert_eq!(
            folded_cw, expected_folded_cw,
            "folded codeword should match encoding of folded polynomial"
        );
        println!("[7.3] fold_codeword consistent with poly fold: OK");
    }

    #[test]
    fn test_7_4_verify_fold() {
        let n = 8usize;
        let shift = Fr::from(7u64);
        let codeword = rand_vec(n);
        let r = Fr::from(11u64);
        let folded = fold_codeword(&codeword, r, shift);

        let omega = primitive_root_of_unity(n);

        for i in 0..n / 2 {
            let point = shift * omega.pow([i as u64]);
            let c_lo = codeword[i];
            let c_hi = codeword[i + n / 2];
            let c_prime = folded[i];

            assert!(
                verify_fold(c_lo, c_hi, c_prime, r, point),
                "fold verification failed at index {i}"
            );

            // Tamper: flipping c_hi should break verification
            let bad_hi = c_hi + Fr::ONE;
            assert!(
                !verify_fold(c_lo, bad_hi, c_prime, r, point),
                "tampered fold should fail at index {i}"
            );
        }
        println!("[7.4] verify_fold: OK");
    }

    #[test]
    fn test_7_5_proximity_round() {
        let k = 4usize;
        let n = 16usize;
        let shift = Fr::from(7u64);
        let code = ReedSolomonCode { n, k, shift };

        let coeffs = rand_vec(k);
        let codeword = rs_encode(&code, &coeffs);

        // Build Merkle tree over codeword
        let leaves: Vec<Vec<u8>> = codeword.iter().map(serialize_fr).collect();
        let tree = build_merkle_tree(&leaves);

        let fold_r = Fr::from(42u64);
        let query_idx = 3usize;

        let result = proximity_round(&codeword, &tree, shift, fold_r, query_idx);

        assert!(
            result.fold_valid,
            "proximity round should succeed for valid codeword"
        );
        assert_eq!(result.folded_codeword.len(), n / 2);
        println!("[7.5] proximity_round: OK");
    }

    #[test]
    fn test_7_6_multi_round() {
        let k = 2usize;
        let n = 16usize;
        let shift = Fr::from(7u64);
        let code = ReedSolomonCode { n, k, shift };

        let coeffs = rand_vec(k);
        let codeword = rs_encode(&code, &coeffs);

        // 3 rounds: 16 → 8 → 4 → 2 (still not length 1, adjust if needed)
        // Actually: log2(16/2) = 3 rounds to get to length 2
        // Let's do log2(n) - 1 = 3 rounds (to length 2)
        let fold_challenges = vec![Fr::from(3u64), Fr::from(5u64), Fr::from(7u64)];
        let query_indices = vec![1usize, 0usize, 0usize];

        let valid = multi_round_fold(&codeword, shift, &fold_challenges, &query_indices);
        assert!(
            valid,
            "multi-round folding should be consistent for valid codeword"
        );
        println!("[7.6] multi_round_fold: OK");
    }

    #[test]
    fn test_phase7_complete() {
        println!();
        println!("════════════════════════════════════");
        println!(" Phase 7 complete!");
        println!(" You now understand:");
        println!("   ✓ Polynomial even/odd splitting");
        println!("   ✓ Polynomial folding with a challenge");
        println!("   ✓ Codeword folding from RS evaluations");
        println!("   ✓ Fold consistency verification");
        println!("   ✓ One round of proximity testing");
        println!("   ✓ Multiple folding rounds");
        println!(" Next: cargo test phase8 -- --nocapture");
        println!("════════════════════════════════════");
    }
}
