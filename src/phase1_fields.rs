// =============================================================================
// PHASE 1: Field Arithmetic with Arkworks
// =============================================================================
//
// WHAT IS A FINITE FIELD?
// ========================
// A field F is a set with two operations (+, *) where:
//   - Both are associative and commutative
//   - Distributive law holds: a*(b+c) = a*b + a*c
//   - Additive identity 0 and multiplicative identity 1 exist
//   - Every element has an additive inverse: a + (-a) = 0
//   - Every NON-ZERO element has a multiplicative inverse: a * a^{-1} = 1
//
// A PRIME FIELD F_p = {0, 1, 2, ..., p-1} with arithmetic mod p.
// The field we use: BN254's scalar field Fr, with p a 254-bit prime.
//
// In arkworks: field elements are `Fr`, operations are +, -, *, and `.inverse()`.
//
// ┌─────────────────────────────────────────────────────────────────┐
// │  Arkworks cheat sheet for this phase:                           │
// │                                                                 │
// │  use ark_ff::{Field, FftField, PrimeField, UniformRand};        │
// │  use ark_bn254::Fr;                                             │
// │                                                                 │
// │  Fr::ZERO, Fr::ONE           additive/multiplicative identities │
// │  Fr::from(42u64)             construct from integer             │
// │  a + b, a - b, a * b        field ops (operator overloading)   │
// │  -a                         additive inverse                    │
// │  a.inverse()                returns Option<Fr> (None if a==0)  │
// │  a.pow([n as u64])          a^n, takes &[u64] limbs            │
// │  Fr::rand(&mut rng)         random field element                │
// │                                                                 │
// │  Fr::TWO_ADICITY             largest k s.t. 2^k | (p-1)        │
// │  Fr::TWO_ADIC_ROOT_OF_UNITY  ω with ω^{2^TWO_ADICITY} = 1      │
// └─────────────────────────────────────────────────────────────────┘
//
// MULTIPLICATIVE SUBGROUPS
// ========================
// F* = F \ {0} is a cyclic group of order p-1.
// Because 2^28 | (p-1) for BN254's Fr, F* contains a unique subgroup
// of order 2^k for every k ≤ 28.
//
// The subgroup of order n = 2^k is the set of all n-th roots of unity:
//   H_n = { x ∈ F : x^n = 1 }
//       = { ω^0, ω^1, ..., ω^{n-1} }
// where ω is a PRIMITIVE n-th root of unity (ω^n = 1, ω^j ≠ 1 for 0 < j < n).
//
// To get ω_n from TWO_ADIC_ROOT_OF_UNITY (which has order 2^TWO_ADICITY):
//   ω_n = TWO_ADIC_ROOT_OF_UNITY ^ (2^{TWO_ADICITY - k})
//
// COSETS
// ======
// A coset of H_n shifted by g is: g·H_n = { g·ω^i : i = 0..n-1 }
// Cosets partition F*. Distinct cosets are disjoint.
//
// WHIR evaluates polynomials over a COSET (not the subgroup itself).
// Reason: if we used H_n itself, the vanishing polynomial would be X^n - 1,
// which could cause issues. The coset domain avoids structural degeneracies.

use ark_bn254::Fr;
use ark_ff::{AdditiveGroup, FftField, Field};
use ark_std::log2;

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 1.1 — Basic Field Arithmetic
// ─────────────────────────────────────────────────────────────────────────────
// Implement the four arithmetic operations.
// Return (a+b, a-b, a*b, a/b). Assume b ≠ 0.

pub fn field_arithmetic(a: Fr, b: Fr) -> (Fr, Fr, Fr, Fr) {
    (a + b, a - b, a * b, a * b.inverse().unwrap())
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 1.2 — Fermat's Little Theorem
// ─────────────────────────────────────────────────────────────────────────────
// Fermat's Little Theorem: for any a ≠ 0 in F_p,  a^{p-1} = 1.
//
// This is also how inversion is computed: a^{-1} = a^{p-2}.
//
// Your task: verify both facts for a given `a`.
//   1. Check that a * a.inverse().unwrap() == Fr::ONE
//   2. Check that a^{p-2} == a.inverse().unwrap()
//
// For (2), you need the exponent p-2 as [u64] limbs. The modulus of BN254 Fr is:
//   p = 21888242871839275222246405745257275088548364400416034343698204186575808495617
// In little-endian u64 limbs: [0x43e1f593f0000001, 0x2833e84879b97091, 0xb85045b68181585d, 0x30644e72e131a029]
// So p-2 limbs are: [0x43e1f593efffffff, 0x2833e84879b97091, 0xb85045b68181585d, 0x30644e72e131a029]
//
// Hint: a.pow(&[l0, l1, l2, l3])

pub fn verify_fermat(a: Fr) -> bool {
    let cond1 = a * a.inverse().unwrap() == Fr::ONE;
    let p_minus_2 = [
        0x43e1f593efffffff,
        0x2833e84879b97091,
        0xb85045b68181585d,
        0x30644e72e131a029,
    ];
    let cond2 = a.pow(p_minus_2) == a.inverse().unwrap();
    cond1 & cond2
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 1.3 — Primitive n-th Root of Unity
// ─────────────────────────────────────────────────────────────────────────────
// Return ω_n, the primitive n-th root of unity, where n must be a power of 2.
//
// Formula: ω_n = TWO_ADIC_ROOT_OF_UNITY ^ (2^{TWO_ADICITY - log2(n)})
//
// Verify your answer: ω_n^n == 1  and  ω_n^{n/2} == -1  (for n > 1)

pub fn primitive_root_of_unity(n: usize) -> Fr {
    assert!(n.is_power_of_two(), "n must be a power of 2");
    assert!(n.trailing_zeros() <= Fr::TWO_ADICITY, "n > 2^TWO_ADICITY");

    let two_adicity = Fr::TWO_ADICITY as u64;
    let log_2_n = log2(n) as u64;
    let two_power = 1u64 << (two_adicity - log_2_n);
    let omega_n = Fr::TWO_ADIC_ROOT_OF_UNITY.pow([two_power]);

    assert!(omega_n.pow([n as u64]) == Fr::ONE);
    if n > 1 {
        assert!(omega_n.pow([n as u64 / 2]) == -Fr::ONE);
    }

    omega_n
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 1.4 — Enumerate the Multiplicative Subgroup
// ─────────────────────────────────────────────────────────────────────────────
// Return [ω^0, ω^1, ..., ω^{n-1}] where ω = primitive_root_of_unity(n).
// Build the list by repeated multiplication (don't call .pow() n times).

pub fn subgroup_elements(n: usize) -> Vec<Fr> {
    let omega_n = primitive_root_of_unity(n);
    let mut omegas = vec![Fr::ONE];
    for _ in 0..n - 1 {
        omegas.push(omegas.last().unwrap() * &omega_n);
    }
    omegas
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 1.5 — Compute a Coset
// ─────────────────────────────────────────────────────────────────────────────
// Return the coset shift · H_n = [shift·ω^0, shift·ω^1, ..., shift·ω^{n-1}].

pub fn coset_elements(n: usize, shift: Fr) -> Vec<Fr> {
    let mut subgroup = subgroup_elements(n);
    for elem in &mut subgroup {
        *elem = shift * *elem;
    }
    subgroup
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 1.6 — Lagrange Interpolation (Naive O(n²))
// ─────────────────────────────────────────────────────────────────────────────
// Given (points[i], evals[i]) pairs, evaluate the unique interpolating polynomial
// of degree < n at `query_x`.
//
// LAGRANGE FORMULA:
//   p(x) = Σ_i evals[i] · L_i(x)
//
//   where L_i(x) = Π_{j ≠ i} (x - points[j]) / (points[i] - points[j])
//
// This is O(n²): for each of n terms, we compute a product of n-1 factors.
// We implement this now to build intuition; Phase 2 gives the O(n log n) version.

pub fn lagrange_interpolate(points: &[Fr], evals: &[Fr], query_x: Fr) -> Fr {
    assert_eq!(points.len(), evals.len());
    let mut p = Fr::ZERO;
    for i in 0..points.len() {
        let mut l_i = Fr::ONE;
        for j in 0..points.len() {
            if i != j {
                l_i *= (query_x - points[j]) * (points[i] - points[j]).inverse().unwrap();
            }
        }
        p += evals[i] * l_i;
    }
    p
}

// =============================================================================
// TESTS
// =============================================================================
#[cfg(test)]
mod phase1_tests {
    use super::*;
    use ark_bn254::Fr;
    use ark_ff::{AdditiveGroup, Field, UniformRand};
    use ark_serialize::CanonicalSerialize;
    use ark_std::rand::SeedableRng;

    fn rng() -> impl ark_std::rand::Rng {
        ark_std::rand::rngs::StdRng::seed_from_u64(42)
    }

    fn rand_nonzero() -> Fr {
        let mut r = rng();
        loop {
            let x = Fr::rand(&mut r);
            if x != Fr::ZERO {
                return x;
            }
        }
    }

    #[test]
    fn test_1_1_field_arithmetic() {
        let mut r = rng();
        let a = Fr::rand(&mut r);
        let b = rand_nonzero();

        let (sum, diff, prod, quot) = field_arithmetic(a, b);

        assert_eq!(sum, a + b);
        assert_eq!(diff, a - b);
        assert_eq!(prod, a * b);
        assert_eq!(quot, a * b.inverse().unwrap());
        // cross-check: (a+b) - b == a
        assert_eq!(sum - b, a);
        println!("[1.1] basic field arithmetic: OK");
    }

    #[test]
    fn test_1_2_fermat() {
        let a = rand_nonzero();
        assert!(verify_fermat(a));
        println!("[1.2] Fermat's little theorem: OK");
    }

    #[test]
    fn test_1_3_primitive_root() {
        for log_n in [1u32, 2, 3, 4, 8, 16] {
            let n = 1usize << log_n;
            let omega = primitive_root_of_unity(n);

            // ω^n == 1
            assert_eq!(omega.pow([n as u64]), Fr::ONE, "ω^n ≠ 1 for n={n}");

            // ω^{n/2} == -1  (primitive means no smaller order)
            if n > 1 {
                assert_eq!(
                    omega.pow([n as u64 / 2]),
                    -Fr::ONE,
                    "ω not primitive for n={n}"
                );
            }
            println!("[1.3] primitive {n}-th root of unity: OK");
        }
    }

    #[test]
    fn test_1_4_subgroup() {
        let n = 8usize;
        let elems = subgroup_elements(n);

        assert_eq!(elems.len(), n);
        // First element is 1
        assert_eq!(elems[0], Fr::ONE);
        // Every element satisfies x^n = 1
        for (i, &x) in elems.iter().enumerate() {
            assert_eq!(
                x.pow([n as u64]),
                Fr::ONE,
                "elem {i} not n-th root of unity"
            );
        }
        // All distinct
        let mut seen = std::collections::HashSet::new();
        for x in &elems {
            let mut buf = vec![];
            x.serialize_compressed(&mut buf).unwrap();
            assert!(seen.insert(buf), "duplicate element in subgroup");
        }
        // Consecutive ratio equals ω
        let omega = primitive_root_of_unity(n);
        for i in 1..n {
            assert_eq!(elems[i], elems[i - 1] * omega, "wrong ratio at index {i}");
        }
        println!("[1.4] subgroup of order {n}: OK");
    }

    #[test]
    fn test_1_5_coset() {
        let n = 8usize;
        let shift = Fr::from(7u64);
        let coset = coset_elements(n, shift);

        assert_eq!(coset.len(), n);
        assert_eq!(coset[0], shift);

        let omega = primitive_root_of_unity(n);
        for (i, &c) in coset.iter().enumerate() {
            let expected = shift * omega.pow([i as u64]);
            assert_eq!(c, expected, "coset[{i}] wrong");
        }
        println!("[1.5] coset of order {n} with shift=7: OK");
    }

    #[test]
    fn test_1_6_lagrange() {
        // polynomial: p(x) = 1 + 2x + 3x^2
        let coeffs = [Fr::from(1u64), Fr::from(2u64), Fr::from(3u64)];
        let n = 4usize; // use 4-point domain (degree-2 poly, 4 > 3 points = overdetermined but OK)
        let points = subgroup_elements(n);

        // evaluate p at each point
        let evals: Vec<Fr> = points
            .iter()
            .map(|&x| coeffs[0] + coeffs[1] * x + coeffs[2] * x * x)
            .collect();

        // test at a fresh point
        let test_x = Fr::from(99u64);
        let expected = coeffs[0] + coeffs[1] * test_x + coeffs[2] * test_x * test_x;
        let got = lagrange_interpolate(&points, &evals, test_x);
        assert_eq!(got, expected, "lagrange interpolation wrong at test_x");
        println!("[1.6] Lagrange interpolation: OK");
    }

    #[test]
    fn test_phase1_complete() {
        println!();
        println!("════════════════════════════════════");
        println!(" Phase 1 complete!");
        println!(" You now understand:");
        println!("   ✓ Field arithmetic in F_p");
        println!("   ✓ Fermat's little theorem");
        println!("   ✓ Roots of unity and subgroups");
        println!("   ✓ Cosets");
        println!("   ✓ Lagrange interpolation");
        println!(" Next: cargo test phase2 -- --nocapture");
        println!("════════════════════════════════════");
    }
}
