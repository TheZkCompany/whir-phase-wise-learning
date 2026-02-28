// =============================================================================
// PHASE 3: Reed-Solomon Codes
// =============================================================================
//
// WHAT IS A REED-SOLOMON CODE?
// =============================
// A Reed-Solomon code RS[n, k] over field F is defined by:
//   - MESSAGE: a polynomial p(X) of degree < k (i.e., k coefficients)
//   - CODEWORD: the evaluations of p at n fixed distinct points D = {d_0, ..., d_{n-1}}
//
//                p(X) = a_0 + a_1·X + ... + a_{k-1}·X^{k-1}
//
//   RS_encode: F^k → F^n
//              (a_0,...,a_{k-1}) ↦ (p(d_0), p(d_1), ..., p(d_{n-1}))
//
// RATE: ρ = k/n  (fraction of "information symbols" vs total codeword length)
//   - Small ρ = lots of redundancy = better error correction = more expensive
//   - In WHIR: ρ ≈ 1/4 to 1/8 (rate 1/4 means n = 4k)
//
// DISTANCE PROPERTY (MDS):
// RS codes are MAXIMUM DISTANCE SEPARABLE codes. Any two distinct codewords
// c ≠ c' differ in at least n - k + 1 positions.
//   Δ(c, c') ≥ n - k + 1   (the "minimum distance")
//
// WHY? Two distinct degree-<k polynomials can agree on at most k-1 points
// (a non-zero degree-<k polynomial has at most k-1 roots).
// So they differ in ≥ n - (k-1) = n - k + 1 positions.
//
// RATE-DISTANCE TRADEOFF:
//   Minimum distance = n - k + 1 = n(1 - ρ) + 1 ≈ n(1 - ρ)
//   Higher rate → shorter distance (less redundancy)
//
// PROXIMITY TO A CODE
// ====================
// A vector w ∈ F^n is δ-CLOSE to the RS code if:
//   Δ(w, c) / n ≤ δ   for some codeword c
// (i.e., w and c differ in at most δ·n coordinates)
//
// w is δ-FAR from the RS code if for ALL codewords c:
//   Δ(w, c) / n > δ
//
// WHIR PROXIMITY TESTING:
// The verifier wants to check that a committed vector is "close" to a
// Reed-Solomon codeword, WITHOUT reading all n positions (there are too many).
// This is what the proximity test in Phase 7 achieves.
//
// EVALUATION DOMAIN (COSET)
// ==========================
// In WHIR, we DON'T use arbitrary points D. We use a COSET:
//   D = g · H_n = {g, g·ω, g·ω^2, ..., g·ω^{n-1}}
//
// This lets us use the NTT (Phase 2) to encode in O(n log n) instead of O(n·k).
//
// ENCODING ALGORITHM (using NTT):
//   Input: k coefficients (k = n/blowup_factor, must be a power of 2)
//   1. Zero-pad to length n: coeffs = [a_0,...,a_{k-1}, 0,...,0]
//   2. Coset-NTT of zero-padded coefficients with shift g
//   Output: n evaluations p(g·ω^i) for i=0..n-1
//
// BLOWUP FACTOR: n/k  (e.g., blowup=4 means n=4k, rate=1/4)

use crate::phase2_ntt::{coset_ntt, intt_inplace};
use ark_bn254::Fr;
use ark_ff::{AdditiveGroup, Field};

/// Reed-Solomon code parameters
pub struct ReedSolomonCode {
    /// n: codeword length (must be power of 2)
    pub n: usize,
    /// k: message length / number of coefficients (must divide n)
    pub k: usize,
    /// Coset shift for evaluation domain
    pub shift: Fr,
}

impl ReedSolomonCode {
    /// Rate ρ = k/n
    pub fn rate_num(&self) -> usize {
        self.k
    }
    pub fn rate_den(&self) -> usize {
        self.n
    }

    /// Blowup factor = n/k
    pub fn blowup(&self) -> usize {
        self.n / self.k
    }

    /// Minimum distance = n - k + 1
    pub fn min_distance(&self) -> usize {
        self.n - self.k + 1
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 3.1 — RS Encoding via Coset NTT
// ─────────────────────────────────────────────────────────────────────────────
// Given k message coefficients, produce a codeword of length n.
//
// Steps:
//   1. Assert coeffs.len() == code.k
//   2. Zero-pad coeffs to length n: append (n-k) zeros
//   3. Run coset_ntt on the padded coefficients with shift = code.shift
//
// The output is [p(shift·ω^0), p(shift·ω^1), ..., p(shift·ω^{n-1})]
// where p is the polynomial with the given coefficients.

pub fn rs_encode(code: &ReedSolomonCode, coeffs: &[Fr]) -> Vec<Fr> {
    assert_eq!(coeffs.len(), code.k, "message length must equal k");
    let mut padded_coeffs = coeffs.to_vec();
    let diff = code.n - code.k;
    let mut zero_vec = Vec::new();
    for _ in 0..diff {
        zero_vec.push(Fr::ZERO);
    }
    padded_coeffs.extend_from_slice(&zero_vec);
    coset_ntt(&padded_coeffs, code.shift)
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 3.2 — Verify Minimum Distance Property
// ─────────────────────────────────────────────────────────────────────────────
// Given two different messages m1 ≠ m2 (of length k), encode both and
// count positions where their codewords differ. Verify the count ≥ min_distance.
//
// HAMMING DISTANCE: |{i : c1[i] ≠ c2[i]}|

pub fn hamming_distance(c1: &[Fr], c2: &[Fr]) -> usize {
    assert_eq!(c1.len(), c2.len());
    let mut count = 0;
    for (comp1, comp2) in c1.iter().zip(c2) {
        if comp1 != comp2 {
            count += 1;
        }
    }
    count
}

/// Returns true if the min-distance property holds for the two codewords.
pub fn check_min_distance(code: &ReedSolomonCode, msg1: &[Fr], msg2: &[Fr]) -> bool {
    assert_ne!(msg1, msg2, "messages must differ");
    let c1 = rs_encode(code, msg1);
    let c2 = rs_encode(code, msg2);
    let dist = hamming_distance(&c1, &c2);
    dist >= code.min_distance()
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 3.3 — Decoding: Recover Coefficients from Codeword
// ─────────────────────────────────────────────────────────────────────────────
// Given a (noise-free) codeword of length n, recover the k coefficients.
//
// Since encode = coset_ntt, decode = coset_intt:
//   1. Run inverse NTT on the codeword (this recovers the zero-padded coefficients)
//   2. But we used a COSET shift! The inverse coset NTT is:
//        a. Run INTT to get twisted coefficients: c'[i] = shift^{-i} · c[i]... wait
//
// THINK CAREFULLY:
//   encode: padded_coeffs[i] *= shift^i, then NTT
//   decode should reverse this:
//     a. INTT the codeword → get "twisted" padded coefficients (with shift^i factors)
//     b. Divide result[i] by shift^i → recover original coefficients
//     c. The last (n-k) entries should be (close to) zero
//
// Return only the first k coefficients.

pub fn rs_decode(code: &ReedSolomonCode, codeword: &[Fr]) -> Vec<Fr> {
    assert_eq!(codeword.len(), code.n);
    let mut c = codeword.to_vec();
    intt_inplace(&mut c);
    let mut shift = Fr::ONE;
    for elem in &mut c {
        *elem /= shift;
        shift *= code.shift;
    }
    c[..code.k].to_vec()
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 3.4 — Proximity Check (Idealized)
// ─────────────────────────────────────────────────────────────────────────────
// A vector w is δ-close to the RS code if it agrees with SOME codeword on
// at least (1 - δ)·n positions.
//
// For a given w and distance threshold δ (as a fraction):
//   1. Decode w as if it were a codeword (run rs_decode)
//   2. Re-encode the decoded message to get candidate codeword c
//   3. Count agreements: positions where w[i] == c[i]
//   4. Return true if agreements ≥ (1 - delta) * n
//
// NOTE: This only works because RS decoding is unique up to (n-k)/2 errors
//       (the error-correction radius). In WHIR, proximity is tested DIFFERENTLY
//       (via folding and query), but this gives intuition.

pub fn proximity_check(code: &ReedSolomonCode, w: &[Fr], delta: f64) -> bool {
    assert_eq!(w.len(), code.n);
    let decoded = rs_decode(code, w);
    let c = rs_encode(code, &decoded);
    let mut agreements = 0;
    for (a, b) in w.iter().zip(&c) {
        if a == b {
            agreements += 1;
        }
    }
    agreements as f64 >= (1.0 - delta) * code.n as f64
}

// =============================================================================
// TESTS
// =============================================================================
#[cfg(test)]
mod phase3_tests {
    use super::*;
    use crate::phase1_fields::primitive_root_of_unity;
    use crate::phase2_ntt::horner_eval;
    use ark_bn254::Fr;
    use ark_ff::{Field, UniformRand};
    use ark_std::rand::SeedableRng;

    fn rng() -> impl ark_std::rand::Rng {
        ark_std::rand::rngs::StdRng::seed_from_u64(777)
    }

    fn rand_msg(k: usize) -> Vec<Fr> {
        let mut r = rng();
        (0..k).map(|_| Fr::rand(&mut r)).collect()
    }

    fn make_code(k: usize, blowup: usize) -> ReedSolomonCode {
        ReedSolomonCode {
            n: k * blowup,
            k,
            shift: Fr::from(7u64),
        }
    }

    #[test]
    fn test_3_1_encoding() {
        let code = make_code(4, 4); // k=4, n=16, blowup=4
        let msg = rand_msg(code.k);
        let codeword = rs_encode(&code, &msg);

        assert_eq!(codeword.len(), code.n, "codeword length should be n");

        // Verify: codeword[i] == p(shift * omega^i)
        let omega = primitive_root_of_unity(code.n);
        for i in 0..code.n {
            let point = code.shift * omega.pow([i as u64]);
            let expected = horner_eval(&msg, point);
            assert_eq!(codeword[i], expected, "codeword[{i}] incorrect");
        }
        println!("[3.1] RS encoding: OK");
    }

    #[test]
    fn test_3_2_min_distance() {
        let code = make_code(4, 4);
        let msg1 = rand_msg(code.k);
        let mut msg2 = rand_msg(code.k);
        // Make sure msg2 ≠ msg1
        msg2[0] = msg1[0] + Fr::ONE;

        assert!(
            check_min_distance(&code, &msg1, &msg2),
            "min distance property violated!"
        );
        println!(
            "[3.2] min distance ≥ {} for n={}, k={}: OK",
            code.min_distance(),
            code.n,
            code.k
        );
    }

    #[test]
    fn test_3_3_hamming_distance_identical() {
        let code = make_code(4, 4);
        let msg = rand_msg(code.k);
        let cw = rs_encode(&code, &msg);
        assert_eq!(
            hamming_distance(&cw, &cw),
            0,
            "distance from self should be 0"
        );
    }

    #[test]
    fn test_3_4_decode_roundtrip() {
        let code = make_code(8, 4);
        let msg = rand_msg(code.k);
        let codeword = rs_encode(&code, &msg);
        let recovered = rs_decode(&code, &codeword);

        assert_eq!(recovered.len(), code.k);
        assert_eq!(recovered, msg, "decoded message differs from original");
        println!("[3.4] RS encode → decode roundtrip: OK");
    }

    #[test]
    fn test_3_5_proximity_valid_codeword() {
        let code = make_code(4, 4);
        let msg = rand_msg(code.k);
        let codeword = rs_encode(&code, &msg);

        // A valid codeword is 0-close to the code
        assert!(
            proximity_check(&code, &codeword, 0.0),
            "valid codeword should be 0-close"
        );
        println!("[3.5] proximity check: OK");
    }

    #[test]
    fn test_phase3_complete() {
        println!();
        println!("════════════════════════════════════");
        println!(" Phase 3 complete!");
        println!(" You now understand:");
        println!("   ✓ Reed-Solomon encoding (coset NTT)");
        println!("   ✓ Minimum distance property");
        println!("   ✓ Hamming distance");
        println!("   ✓ RS decoding (coset INTT)");
        println!("   ✓ Proximity to RS codes");
        println!(" Next: cargo test phase4 -- --nocapture");
        println!("════════════════════════════════════");
    }
}
