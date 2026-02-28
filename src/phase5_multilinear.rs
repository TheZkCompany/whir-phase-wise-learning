// =============================================================================
// PHASE 5: Multilinear Polynomials and the MLE
// =============================================================================
//
// WHY MULTILINEAR POLYNOMIALS?
// =============================
// WHIR works with MULTILINEAR POLYNOMIALS — polynomials that are linear
// (degree ≤ 1) in each variable separately.
//
// Example (2 variables):
//   f(x_0, x_1) = a + b·x_0 + c·x_1 + d·x_0·x_1
//   This is linear in x_0 (for fixed x_1) and linear in x_1 (for fixed x_0).
//   (Note: x_0² does NOT appear — that would make it quadratic in x_0)
//
// THE BOOLEAN HYPERCUBE {0,1}^n
// ==============================
// The BOOLEAN HYPERCUBE is the set {0,1}^n = {all n-bit binary strings}.
// It has 2^n points: (0,0,...,0), (0,0,...,1), ..., (1,1,...,1).
//
// REPRESENTATION:
// Any function f: {0,1}^n → F can be stored as a vector of 2^n values:
//   f_vec[i] = f(bits(i))
// where bits(i) is the binary representation of i, e.g., bits(5) = (1,0,1) for n=3.
//
// CONVENTION: we use LITTLE-ENDIAN bit ordering.
//   Index i = b_0 + 2·b_1 + 4·b_2 + ...  (b_0 is least significant)
//   So: f_vec[0] = f(0,0,...,0), f_vec[1] = f(1,0,...,0), f_vec[2] = f(0,1,...,0), ...
//
// MULTILINEAR EXTENSION (MLE)
// ============================
// The MULTILINEAR EXTENSION of a function f: {0,1}^n → F is the unique
// multilinear polynomial f̃: F^n → F that agrees with f on {0,1}^n.
//
// Formula (Lagrange over the hypercube):
//   f̃(x_0,...,x_{n-1}) = Σ_{b ∈ {0,1}^n} f(b) · χ_b(x)
//
//   where χ_b(x) = Π_{i=0}^{n-1} (b_i · x_i + (1 - b_i) · (1 - x_i))
//                = Π_{i: b_i=1} x_i  ·  Π_{i: b_i=0} (1 - x_i)
//
// χ_b is the "equality polynomial" for b: χ_b(b) = 1, χ_b(b') = 0 for b' ≠ b.
//
// THE EQUALITY POLYNOMIAL eq(a, b)
// ==================================
// For two points a, b ∈ F^n:
//   eq(a, b) = Π_{i=0}^{n-1} (a_i · b_i + (1 - a_i) · (1 - b_i))
//
// Key property: on the boolean hypercube, eq(a, b) = [a == b] (1 if equal, 0 if not).
// Off the hypercube, eq is a multilinear polynomial in both a and b.
//
// USE IN MLE: f̃(x) = Σ_{b ∈ {0,1}^n} f_vec[index(b)] · eq(b, x)
//
// PARTIAL EVALUATION (FOLDING)
// ==============================
// Fixing the first variable x_0 = r:
//   f̃(r, x_1, ..., x_{n-1}) = g(x_1, ..., x_{n-1})
//
// g is an MLE in n-1 variables. In terms of f_vec (little-endian: x_0 is LSB):
//   g_vec[i] = f_vec[2*i] · (1 - r) + f_vec[2*i + 1] · r
//              (for i = 0..2^{n-1}-1)
//
// This is the FOLDING operation! It halves the vector size.
// WHY: at x_0=0, χ_b picks up (1-b_0)·..., and at x_0=1, it picks up b_0·...
//
// SUMMING OVER THE HYPERCUBE
// ============================
// Σ_{b ∈ {0,1}^n} f̃(b) = Σ_i f_vec[i]  (just sum all entries!)
// This is used in sumcheck: we want to prove a claim about this sum.

use ark_bn254::Fr;
use ark_ff::{AdditiveGroup, Field};

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 5.1 — Evaluate MLE at a Boolean Point
// ─────────────────────────────────────────────────────────────────────────────
// Given f_vec of length 2^n and a boolean point b = (b_0,...,b_{n-1}) ∈ {0,1}^n,
// return f_vec[index(b)] where index(b) = Σ_i b_i · 2^i.
//
// This is trivial: just convert the boolean vector to an integer index.

pub fn eval_at_boolean(f_vec: &[Fr], b: &[bool]) -> Fr {
    let n = b.len();
    assert_eq!(f_vec.len(), 1 << n, "f_vec must have length 2^n");
    let mut index = 0;
    for (i, &bit) in b.iter().enumerate() {
        index += bit as usize * (1 << i);
    }
    f_vec[index]
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 5.2 — The Equality Polynomial
// ─────────────────────────────────────────────────────────────────────────────
// Compute eq(a, b) = Π_{i} (a[i]·b[i] + (1 - a[i])·(1 - b[i]))
//
// Recall: for a_i, b_i ∈ {0,1}:
//   if a_i == b_i == 0: factor = (1-0)(1-0) = 1
//   if a_i == b_i == 1: factor = 1·1 = 1
//   if a_i ≠ b_i:       factor = 0
// So eq(a,b) = 1 iff a == b, else 0.
//
// For general a_i, b_i ∈ F, this is a multilinear polynomial.

pub fn eq_poly(a: &[Fr], b: &[Fr]) -> Fr {
    assert_eq!(a.len(), b.len());
    let mut res = Fr::ONE;
    for (&ai, &bi) in a.iter().zip(b) {
        res *= ai * bi + (Fr::ONE - ai) * (Fr::ONE - bi);
    }
    res
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 5.3 — MLE Evaluation at Arbitrary Point
// ─────────────────────────────────────────────────────────────────────────────
// Evaluate f̃(x) = Σ_{b ∈ {0,1}^n} f_vec[index(b)] · eq(b, x)
//
// NAIVE implementation: iterate over all 2^n boolean points b,
// convert each to a field-vector, compute eq(b, x), multiply by f_vec[index(b)].
//
// This is O(n · 2^n).

pub fn mle_eval_naive(f_vec: &[Fr], x: &[Fr]) -> Fr {
    let n = x.len();
    assert_eq!(f_vec.len(), 1 << n);
    let mut acc = Fr::ZERO;
    for b in 0..(1 << n) {
        let mut b_vec = vec![Fr::ONE; n];
        for (i, elem) in b_vec.iter_mut().enumerate() {
            let bit: u64 = (b >> i) & 1;
            *elem = if bit == 0 { Fr::ZERO } else { Fr::ONE };
        }
        acc += f_vec[b as usize] * eq_poly(&b_vec, x);
    }
    acc
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 5.4 — MLE Evaluation (Efficient via Streaming Eq Weights)
// ─────────────────────────────────────────────────────────────────────────────
// The naive approach computes eq(b, x) for each b independently (O(n) per b).
// We can compute all 2^n eq weights in O(2^n) total using a "bookkeeping" trick:
//
// Initialize: eq_weights = [1]  (length 1)
// For i = 0..n-1 (extending one coordinate at a time):
//   For each existing weight w at index j:
//     new weight for j           = w * (1 - x[i])   (b_i = 0 case)
//     new weight for j + half    = w * x[i]          (b_i = 1 case)
// where half = current length
//
// After n iterations: eq_weights[j] = eq(bits(j), x)  for all j.
//
// Then: f̃(x) = dot(f_vec, eq_weights)
//
// This is O(2^n) total — much better than O(n · 2^n).

pub fn mle_eval(f_vec: &[Fr], x: &[Fr]) -> Fr {
    let n = x.len();
    assert_eq!(f_vec.len(), 1 << n);
    let mut eq_weights = vec![Fr::ONE];
    for &xi in x {
        let half = eq_weights.len();
        let mut new_weights = vec![Fr::ZERO; 2 * half];
        for j in 0..half {
            new_weights[j] = eq_weights[j] * (Fr::ONE - xi);
            new_weights[j + half] = eq_weights[j] * xi;
        }
        eq_weights = new_weights;
    }
    let mut result = Fr::ZERO;
    for (&f, &w) in f_vec.iter().zip(eq_weights.iter()) {
        result += f * w;
    }
    result
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 5.5 — Partial Evaluation (Folding)
// ─────────────────────────────────────────────────────────────────────────────
// Fix x_0 = r and return the new f_vec for the resulting (n-1)-variable MLE.
//
// New f_vec has length 2^{n-1}:
//   new_f[i] = f_vec[i] * (1 - r) + f_vec[i + 2^{n-1}] * r
//
// Geometrically: we're "folding" the vector in half using r as the blending ratio.
// The element at "low" index i and "high" index i + half are combined as:
//   new = low * (1-r) + high * r  = low + r * (high - low)

pub fn partial_eval(f_vec: &[Fr], r: Fr) -> Vec<Fr> {
    let n_full = f_vec.len();
    assert!(n_full.is_power_of_two() && n_full >= 2);
    let new_f_len = n_full / 2;
    let mut new_f = vec![Fr::ZERO; new_f_len];
    for i in 0..new_f_len {
        new_f[i] = f_vec[2 * i] * (Fr::ONE - r) + f_vec[2 * i + 1] * r;
    }
    new_f
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 5.6 — Full Evaluation via Repeated Partial Evaluation
// ─────────────────────────────────────────────────────────────────────────────
// Evaluate f̃(r_0, r_1, ..., r_{n-1}) by:
//   1. Fold with r_0:  f1 = partial_eval(f_vec, r[0])
//   2. Fold with r_1:  f2 = partial_eval(f1, r[1])
//   ...
//   n. Result is f_n[0]  (a length-1 vector)
//
// This must agree with mle_eval(f_vec, r).

pub fn mle_eval_via_folding(f_vec: &[Fr], r: &[Fr]) -> Fr {
    let n = r.len();
    assert_eq!(f_vec.len(), 1 << n);
    let mut res = f_vec.to_vec();
    for &ri in r {
        res = partial_eval(&res, ri);
    }
    res[0]
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 5.7 — Sum Over the Hypercube
// ─────────────────────────────────────────────────────────────────────────────
// Compute Σ_{b ∈ {0,1}^n} f̃(b) = Σ_i f_vec[i]
// (The MLE evaluates to f_vec[i] at the i-th boolean point by definition.)

pub fn sum_over_hypercube(f_vec: &[Fr]) -> Fr {
    f_vec.iter().copied().sum()
}

// =============================================================================
// TESTS
// =============================================================================
#[cfg(test)]
mod phase5_tests {
    use super::*;
    use ark_bn254::Fr;
    use ark_ff::{AdditiveGroup, Field, UniformRand};
    use ark_std::rand::SeedableRng;

    fn rng() -> impl ark_std::rand::Rng {
        ark_std::rand::rngs::StdRng::seed_from_u64(314159)
    }

    fn rand_vec(len: usize) -> Vec<Fr> {
        let mut r = rng();
        (0..len).map(|_| Fr::rand(&mut r)).collect()
    }

    fn rand_point(n: usize) -> Vec<Fr> {
        rand_vec(n)
    }

    #[test]
    fn test_5_1_eval_at_boolean() {
        // f_vec = [0, 1, 2, 3] for n=2
        let f_vec: Vec<Fr> = (0u64..4).map(Fr::from).collect();

        // (b0=0, b1=0) → index 0
        assert_eq!(eval_at_boolean(&f_vec, &[false, false]), Fr::from(0u64));
        // (b0=1, b1=0) → index 1
        assert_eq!(eval_at_boolean(&f_vec, &[true, false]), Fr::from(1u64));
        // (b0=0, b1=1) → index 2
        assert_eq!(eval_at_boolean(&f_vec, &[false, true]), Fr::from(2u64));
        // (b0=1, b1=1) → index 3
        assert_eq!(eval_at_boolean(&f_vec, &[true, true]), Fr::from(3u64));

        println!("[5.1] eval_at_boolean: OK");
    }

    #[test]
    fn test_5_2_eq_poly() {
        // On boolean inputs: eq(a, a) = 1, eq(a, b) = 0 for a ≠ b
        let a = vec![Fr::ONE, Fr::ZERO, Fr::ONE];
        let b = vec![Fr::ONE, Fr::ONE, Fr::ONE];
        assert_eq!(eq_poly(&a, &a), Fr::ONE);
        assert_eq!(eq_poly(&b, &b), Fr::ONE);
        assert_eq!(eq_poly(&a, &b), Fr::ZERO);
        assert_eq!(eq_poly(&b, &a), Fr::ZERO);

        // Symmetry: eq(a, b) == eq(b, a)
        let r1 = rand_point(4);
        let r2 = rand_point(4);
        assert_eq!(eq_poly(&r1, &r2), eq_poly(&r2, &r1));

        println!("[5.2] eq_poly: OK");
    }

    #[test]
    fn test_5_3_5_4_mle_eval_agree() {
        // Both naive and efficient must agree
        for log_n in [2, 3, 4] {
            let n = 1 << log_n;
            let f_vec = rand_vec(n);
            let x = rand_point(log_n);

            let naive = mle_eval_naive(&f_vec, &x);
            let fast = mle_eval(&f_vec, &x);
            assert_eq!(naive, fast, "naive and fast MLE eval disagree for n={n}");

            // At a boolean point, should equal f_vec[index]
            let bool_point: Vec<Fr> = vec![Fr::ZERO, Fr::ONE, Fr::ZERO];
            if log_n == 3 {
                // index = 0 + 1*2 + 0*4 = 2
                let expected = f_vec[2];
                assert_eq!(mle_eval(&f_vec, &bool_point), expected);
            }
            println!("[5.3-5.4] MLE eval naive==fast for n={n}: OK");
        }
    }

    #[test]
    fn test_5_5_partial_eval() {
        let n = 4usize; // log_n=2
        let f_vec = rand_vec(n);
        let mut r = rng();
        let r0 = Fr::rand(&mut r);

        let folded = partial_eval(&f_vec, r0);
        assert_eq!(folded.len(), n / 2);

        // Evaluate the folded MLE at a point and compare to original MLE
        // f_folded(x_1) should equal f̃(r0, x_1)
        let x1 = Fr::rand(&mut r);
        let folded_eval = mle_eval(&folded, &[x1]);
        let original_eval = mle_eval(&f_vec, &[r0, x1]);
        assert_eq!(
            folded_eval, original_eval,
            "partial eval inconsistent with full MLE"
        );
        println!("[5.5] partial_eval: OK");
    }

    #[test]
    fn test_5_6_eval_via_folding() {
        for log_n in [2, 3, 4] {
            let n = 1 << log_n;
            let f_vec = rand_vec(n);
            let r = rand_point(log_n);

            let via_mle = mle_eval(&f_vec, &r);
            let via_fold = mle_eval_via_folding(&f_vec, &r);
            assert_eq!(
                via_mle, via_fold,
                "folding and direct MLE disagree for n={n}"
            );
            println!("[5.6] mle_eval_via_folding == mle_eval for n={n}: OK");
        }
    }

    #[test]
    fn test_5_7_sum_over_hypercube() {
        let f_vec = rand_vec(8);
        let expected: Fr = f_vec.iter().copied().sum();
        let got = sum_over_hypercube(&f_vec);
        assert_eq!(got, expected);
        println!("[5.7] sum_over_hypercube: OK");
    }

    #[test]
    fn test_phase5_complete() {
        println!();
        println!("════════════════════════════════════");
        println!(" Phase 5 complete!");
        println!(" You now understand:");
        println!("   ✓ Boolean hypercube and indexing");
        println!("   ✓ The equality polynomial eq(a,b)");
        println!("   ✓ Multilinear extension (MLE)");
        println!("   ✓ Efficient O(2^n) MLE evaluation");
        println!("   ✓ Partial evaluation = folding");
        println!("   ✓ Sum over hypercube");
        println!(" Next: cargo test phase6 -- --nocapture");
        println!("════════════════════════════════════");
    }
}
