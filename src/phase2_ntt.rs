// =============================================================================
// PHASE 2: Polynomials and the Number Theoretic Transform (NTT)
// =============================================================================
//
// WHY DO WE NEED FAST POLYNOMIAL EVALUATION?
// ===========================================
// Reed-Solomon codes (Phase 3) require evaluating a degree-k polynomial at
// n >> k points. Naive evaluation is O(n·k). With n = 2^20 and k = 2^18,
// this is ~10^11 operations. The NTT does this in O(n log n) ≈ 10^7 ops.
//
// POLYNOMIAL REPRESENTATION
// =========================
// We represent p(X) = a_0 + a_1·X + a_2·X^2 + ... + a_{n-1}·X^{n-1}
// as a coefficient vector: coeffs = [a_0, a_1, ..., a_{n-1}]  (ascending degree)
//
// EVALUATING AT ONE POINT — HORNER'S METHOD
// ==========================================
// Naive evaluation: O(n) multiplications (n-1 muls + n-1 adds)
// Horner's form rewrites: a_0 + x·(a_1 + x·(a_2 + x·(... + x·a_{n-1})...))
//
// EVALUATING AT ALL ROOTS OF UNITY — THE NTT
// ===========================================
// Given polynomial p of degree < n (n = 2^k), we want to compute:
//   [p(ω^0), p(ω^1), p(ω^2), ..., p(ω^{n-1})]
// where ω is the primitive n-th root of unity.
//
// DIVIDE AND CONQUER:
// Split p into even/odd parts:
//   p(X) = p_even(X^2) + X · p_odd(X^2)
//   p_even(Y) = a_0 + a_2·Y + a_4·Y^2 + ...    (degree < n/2)
//   p_odd(Y)  = a_1 + a_3·Y + a_5·Y^2 + ...    (degree < n/2)
//
// At ω^k (for k = 0..n-1):
//   p(ω^k) = p_even((ω^k)^2) + ω^k · p_odd((ω^k)^2)
//           = p_even(ω^{2k}) + ω^k · p_odd(ω^{2k})
//
// Note: ω^2 is a primitive (n/2)-th root of unity, so this becomes
// two NTTs of size n/2 on p_even and p_odd.
//
// THE BUTTERFLY OPERATION (heart of NTT):
// ----------------------------------------
// After recursion, for k = 0..n/2-1:
//   y_even[k] = NTT_{n/2}(p_even)[k] = p_even(ω^{2k})
//   y_odd[k]  = NTT_{n/2}(p_odd)[k]  = p_odd(ω^{2k})
//
//   output[k]       = y_even[k] + ω^k · y_odd[k]   (ω^k called "twiddle factor")
//   output[k + n/2] = y_even[k] - ω^k · y_odd[k]   (uses ω^{k+n/2} = -ω^k)
//
// This is the COOLEY-TUKEY BUTTERFLY.
//
// ITERATIVE VERSION (avoids recursion overhead):
// -----------------------------------------------
// 1. Bit-reverse permute the input
// 2. For each "stage" s = 1, 2, ..., log_n:
//      m = 2^s  (current butterfly size)
//      ω_m = primitive m-th root of unity
//      For each group of m elements starting at index k:
//        For j = 0..m/2-1:
//          t = ω_m^j · a[k + j + m/2]
//          u = a[k + j]
//          a[k + j]       = u + t
//          a[k + j + m/2] = u - t
//
// COSET NTT
// =========
// Instead of evaluating at {ω^0, ..., ω^{n-1}}, evaluate at a COSET:
//   {g·ω^0, g·ω^1, ..., g·ω^{n-1}}
//
// Trick: if coeffs'[i] = coeffs[i] · g^i, then
//   NTT(coeffs')[k] = Σ_i coeffs[i]·g^i·ω^{ik} = p(g·ω^k)
//
// So: coset NTT = standard NTT after multiplying coefficients by powers of g.
//
// ┌─────────────────────────────────────────────────────────────────┐
// │  Bit-reversal permutation:                                      │
// │  For n=8 (3 bits): index 0b110 = 6 swaps with 0b011 = 3        │
// │  Reverse the binary representation of each index               │
// │                                                                 │
// │  fn bit_reverse_index(i: usize, log_n: usize) -> usize          │
// │      i.reverse_bits() >> (usize::BITS as usize - log_n)         │
// └─────────────────────────────────────────────────────────────────┘

use crate::phase1_fields::{primitive_root_of_unity, subgroup_elements};
use ark_bn254::Fr;
use ark_ff::{AdditiveGroup, Field};

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 2.1 — Horner's Method
// ─────────────────────────────────────────────────────────────────────────────
// Evaluate p(x) = coeffs[0] + coeffs[1]*x + ... + coeffs[n-1]*x^{n-1}
// using Horner's method in O(n) operations.
//
// Horner: p(x) = coeffs[0] + x*(coeffs[1] + x*(coeffs[2] + x*(...)))
// Start from the highest coefficient and work down.

pub fn horner_eval(coeffs: &[Fr], x: Fr) -> Fr {
    if coeffs.is_empty() {
        return Fr::ZERO;
    }
    let mut coeff_rev = coeffs.to_vec();
    coeff_rev.reverse();

    let mut prev = coeff_rev[0];
    for c in coeff_rev.iter().skip(1) {
        prev = (prev * x) + c;
    }

    prev
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 2.2 — Naive DFT (O(n²))
// ─────────────────────────────────────────────────────────────────────────────
// Compute [p(ω^0), p(ω^1), ..., p(ω^{n-1})] by directly calling horner_eval
// at each of the n roots of unity. This is O(n²) but easy to understand.
// n = coeffs.len() must be a power of 2.

pub fn naive_dft(coeffs: &[Fr]) -> Vec<Fr> {
    let n = coeffs.len();
    assert!(n.is_power_of_two());
    let roots_of_unity = subgroup_elements(n);
    roots_of_unity
        .iter()
        .map(|&val| horner_eval(coeffs, val))
        .collect()
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 2.3 — Bit-Reversal Permutation
// ─────────────────────────────────────────────────────────────────────────────
// In-place bit-reverse permutation of a slice of length n = 2^log_n.
// Swap element at index i with element at index bit_reverse(i, log_n).
// Only swap when i < bit_reverse(i) to avoid double-swapping.

pub fn bit_reverse_permute(a: &mut [Fr]) {
    let n = a.len();
    assert!(n.is_power_of_two());
    let log_n = n.trailing_zeros() as usize;
    for i in 0..a.len() {
        let bit_rev = i < bit_reverse_index(i, log_n);
        if bit_rev {
            let idx = bit_reverse_index(i, log_n);
            (a[idx], a[i]) = (a[i], a[idx]);
        }
    }
}

// Helper: reverse the low `log_n` bits of `i`
pub fn bit_reverse_index(i: usize, log_n: usize) -> usize {
    i.reverse_bits() >> (usize::BITS as usize - log_n)
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 2.4 — Iterative Cooley-Tukey NTT (O(n log n))
// ─────────────────────────────────────────────────────────────────────────────
// In-place NTT. After this call, a[k] = p(ω^k) for k = 0..n-1.
//
// Steps:
//   1. Bit-reverse permute a (reorder elements for butterfly access pattern)
//   2. For s = 1, 2, ..., log_n:
//        m = 2^s
//        ω_m = primitive_root_of_unity(m)  (or its inverse for INTT)
//        For k = 0, m, 2m, ..., n-m:
//          ω_power = Fr::ONE
//          For j = 0..m/2-1:
//            t = ω_power * a[k + j + m/2]
//            u = a[k + j]
//            a[k + j]       = u + t
//            a[k + j + m/2] = u - t
//            ω_power *= ω_m

pub fn ntt_inplace(a: &mut [Fr]) {
    let n = a.len();
    bit_reverse_permute(a);
    assert!(n.is_power_of_two());
    let log_n = n.trailing_zeros() as usize;
    for s in 1..=log_n {
        let m = 1 << s;
        let omega_m = primitive_root_of_unity(m);
        for k in (0..n).step_by(m) {
            let mut omega_power = Fr::ONE;
            for j in 0..m / 2 {
                let t = omega_power * a[k + j + m / 2];
                let u = a[k + j];
                a[k + j] = u + t;
                a[k + j + m / 2] = u - t;
                omega_power *= omega_m;
            }
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 2.5 — Inverse NTT (INTT)
// ─────────────────────────────────────────────────────────────────────────────
// Given evaluations [p(ω^0), ..., p(ω^{n-1})], recover the coefficients.
//
// THEORY: NTT is a linear map. The inverse is:
//   coeffs[k] = (1/n) · Σ_j evals[j] · ω^{-jk}
//
// TRICK: INTT = (1/n) · NTT with ω replaced by ω^{-1}.
// ω^{-1} = primitive_root_of_unity(n).inverse()  or equivalently ω^{n-1}
//
// Steps:
//   1. Run the same butterfly NTT but using ω_m^{-1} as the twiddle factor
//   2. Divide every element by n (multiply by Fr::from(n as u64).inverse())

pub fn intt_inplace(a: &mut [Fr]) {
    let n = a.len();
    bit_reverse_permute(a);
    assert!(n.is_power_of_two());
    let log_n = n.trailing_zeros() as usize;
    for s in 1..=log_n {
        let m = 1 << s;
        let omega_m = primitive_root_of_unity(m).inverse().unwrap();
        for k in (0..n).step_by(m) {
            let mut omega_power = Fr::ONE;
            for j in 0..m / 2 {
                let t = omega_power * a[k + j + m / 2];
                let u = a[k + j];
                a[k + j] = u + t;
                a[k + j + m / 2] = u - t;
                omega_power *= omega_m;
            }
        }
    }
    let inv_n = Fr::from(n as u64).inverse().unwrap();
    for x in a.iter_mut() {
        *x *= inv_n;
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 2.6 — Coset NTT
// ─────────────────────────────────────────────────────────────────────────────
// Evaluate p at the coset {shift·ω^0, shift·ω^1, ..., shift·ω^{n-1}}.
//
// Algorithm:
//   1. Multiply coeffs[i] by shift^i  (twist by powers of shift)
//   2. Run standard NTT on the twisted coefficients
//
// Result: output[k] = p(shift · ω^k)

pub fn coset_ntt(coeffs: &[Fr], shift: Fr) -> Vec<Fr> {
    let n = coeffs.len();
    assert!(n.is_power_of_two());
    let mut shift_power = Fr::ONE;
    let mut twisted: Vec<Fr> = coeffs
        .iter()
        .map(|c| {
            let prod = c * &shift_power;
            shift_power *= shift;
            prod
        })
        .collect();
    ntt_inplace(&mut twisted);
    twisted
}

// =============================================================================
// TESTS
// =============================================================================
#[cfg(test)]
mod phase2_tests {
    use super::*;
    use crate::phase1_fields::coset_elements;
    use ark_bn254::Fr;
    use ark_ff::{AdditiveGroup, Field, UniformRand};
    use ark_std::rand::SeedableRng;

    fn rng() -> impl ark_std::rand::Rng {
        ark_std::rand::rngs::StdRng::seed_from_u64(1337)
    }

    fn random_coeffs(n: usize) -> Vec<Fr> {
        let mut r = rng();
        (0..n).map(|_| Fr::rand(&mut r)).collect()
    }

    #[test]
    fn test_2_1_horner() {
        // p(x) = 1 + 2x + 3x^2, evaluate at x=5
        // p(5) = 1 + 10 + 75 = 86
        let coeffs = vec![Fr::from(1u64), Fr::from(2u64), Fr::from(3u64)];
        let x = Fr::from(5u64);
        let result = horner_eval(&coeffs, x);
        let expected = Fr::from(86u64);
        assert_eq!(result, expected, "horner eval wrong");

        // constant polynomial
        let c = vec![Fr::from(7u64)];
        assert_eq!(horner_eval(&c, Fr::from(99u64)), Fr::from(7u64));

        // empty poly (degree -1): should be 0
        let empty: Vec<Fr> = vec![];
        assert_eq!(horner_eval(&empty, Fr::from(1u64)), Fr::ZERO);

        println!("[2.1] Horner eval: OK");
    }

    #[test]
    fn test_2_2_naive_dft() {
        let n = 8;
        let coeffs = random_coeffs(n);
        let evals = naive_dft(&coeffs);

        assert_eq!(evals.len(), n);

        // Verify each evaluation by direct horner eval
        let omega = primitive_root_of_unity(n);
        for k in 0..n {
            let point = omega.pow([k as u64]);
            let expected = horner_eval(&coeffs, point);
            assert_eq!(evals[k], expected, "DFT wrong at index {k}");
        }
        println!("[2.2] naive DFT: OK");
    }

    #[test]
    fn test_2_3_bit_reverse() {
        // n=8, log_n=3:  index 1 (001) <-> 4 (100), index 2 (010) <-> 4... let's check
        // bit_reverse(1, 3) = 100 = 4
        // bit_reverse(2, 3) = 010 reversed = 010 = 2 → wait, 010 reversed is 010 so 2 maps to 2? No:
        // reverse bits of 010 in 3 bits: 010 -> 010 (palindrome)... let me check:
        // 2 in binary (3 bits): 0,1,0 -> reversed: 0,1,0 -> 2. Yes, 2 maps to itself.
        // 3 in binary: 0,1,1 -> reversed: 1,1,0 -> 6. So 3 <-> 6.
        assert_eq!(bit_reverse_index(0, 3), 0);
        assert_eq!(bit_reverse_index(1, 3), 4);
        assert_eq!(bit_reverse_index(2, 3), 2);
        assert_eq!(bit_reverse_index(3, 3), 6);
        assert_eq!(bit_reverse_index(4, 3), 1);
        assert_eq!(bit_reverse_index(5, 3), 5);
        assert_eq!(bit_reverse_index(6, 3), 3);
        assert_eq!(bit_reverse_index(7, 3), 7);

        let mut a: Vec<Fr> = (0u64..8).map(Fr::from).collect();
        let original = a.clone();
        bit_reverse_permute(&mut a);
        // Applying bit-reversal twice returns original
        bit_reverse_permute(&mut a);
        assert_eq!(a, original, "double bit-reversal should be identity");

        println!("[2.3] bit-reversal permutation: OK");
    }

    #[test]
    fn test_2_4_ntt_matches_naive_dft() {
        for log_n in [2, 3, 4, 5] {
            let n = 1 << log_n;
            let coeffs = random_coeffs(n);

            let naive = naive_dft(&coeffs);
            let mut fast = coeffs.clone();
            ntt_inplace(&mut fast);

            assert_eq!(naive, fast, "NTT != naive DFT for n={n}");
            println!("[2.4] NTT matches naive DFT for n={n}: OK");
        }
    }

    #[test]
    fn test_2_5_intt_roundtrip() {
        for log_n in [2, 3, 4, 5] {
            let n = 1 << log_n;
            let original = random_coeffs(n);

            let mut a = original.clone();
            ntt_inplace(&mut a);
            intt_inplace(&mut a);

            assert_eq!(a, original, "NTT -> INTT should recover original for n={n}");
            println!("[2.5] INTT round-trip for n={n}: OK");
        }
    }

    #[test]
    fn test_2_6_coset_ntt() {
        let n = 8;
        let shift = Fr::from(7u64);
        let coeffs = random_coeffs(n);

        let evals = coset_ntt(&coeffs, shift);
        assert_eq!(evals.len(), n);

        // Verify by direct horner eval at coset points
        let coset = coset_elements(n, shift);
        for (k, &point) in coset.iter().enumerate() {
            let expected = horner_eval(&coeffs, point);
            assert_eq!(evals[k], expected, "coset NTT wrong at index {k}");
        }
        println!("[2.6] coset NTT: OK");
    }

    #[test]
    fn test_phase2_complete() {
        println!();
        println!("════════════════════════════════════");
        println!(" Phase 2 complete!");
        println!(" You now understand:");
        println!("   ✓ Horner's method for poly evaluation");
        println!("   ✓ DFT over roots of unity");
        println!("   ✓ Cooley-Tukey butterfly NTT (O(n log n))");
        println!("   ✓ Inverse NTT");
        println!("   ✓ Coset NTT");
        println!(" Next: cargo test phase3 -- --nocapture");
        println!("════════════════════════════════════");
    }
}
