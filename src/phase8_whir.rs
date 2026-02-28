// =============================================================================
// PHASE 8: The WHIR Protocol
// =============================================================================
//
// WHAT DOES WHIR PROVE?
// ======================
// WHIR is a POLYNOMIAL COMMITMENT SCHEME for MULTILINEAR POLYNOMIALS.
//
// Setup: Prover has a multilinear polynomial f: {0,1}^ν → F stored as f_vec (length 2^ν).
//
// The prover wants to prove:
//   Σ_{b ∈ {0,1}^ν} f(b) · eq(z, b) = v
// for public points z_1,...,z_m ∈ F^ν and values v_1,...,v_m ∈ F.
//
// This is equivalent to claiming: f̃(z_i) = v_i for each i.
//
// KEY INSIGHT: f̃(z) = Σ_{b} f(b) · eq(z, b) is an INNER PRODUCT of f_vec
// with the equality polynomial weights eq(z, ·). So WHIR proves inner products.
//
// PROTOCOL OVERVIEW
// ==================
//
// ┌─────────────────────────────────────────────────────────────────────┐
// │                                                                     │
// │  COMMIT PHASE                                                       │
// │  ──────────────────────────────────────────────────────────────────│
// │  1. Encode f_vec as RS codeword C = RS_encode(f_vec)               │
// │     (f_vec of length 2^ν treated as polynomial coefficients)       │
// │  2. Build Merkle tree over C; publish root                         │
// │                                                                     │
// │  PROVING PHASE (ν rounds)                                           │
// │  ──────────────────────────────────────────────────────────────────│
// │  Round 0 (initial):                                                 │
// │    Prover: Compute initial inner product weights for claims         │
// │    Prover: Send sumcheck round messages for this variable           │
// │    Verifier: Check & send random challenge r_0                      │
// │                                                                     │
// │  Round i (i = 1..ν-1):                                             │
// │    Prover: Fold C with r_{i-1} → C_i (commit C_i to Merkle tree)  │
// │    Verifier: Query C_{i-1} at random positions, verify fold        │
// │    Prover: Run sumcheck for the accumulated constraint              │
// │    Verifier: Send r_i                                               │
// │                                                                     │
// │  FINAL CHECK                                                        │
// │  ──────────────────────────────────────────────────────────────────│
// │    After ν rounds, the "polynomial" is a constant.                 │
// │    The prover reveals it; the verifier checks it satisfies the     │
// │    accumulated constraint.                                          │
// │                                                                     │
// └─────────────────────────────────────────────────────────────────────┘
//
// COMBINING CLAIMS (Batching)
// ============================
// If there are m evaluation claims f̃(z_1)=v_1, ..., f̃(z_m)=v_m, the prover
// combines them with a RANDOM LINEAR COMBINATION:
//
//   α ← H(transcript)   (random challenge)
//   combined_claim = Σ_i α^i · v_i
//   combined_weights[b] = Σ_i α^i · eq(z_i, b)
//
// Now: prove Σ_b f(b) · combined_weights[b] = combined_claim
// (a single inner product claim)
//
// SUMCHECK WITHIN WHIR
// =====================
// WHIR uses the QUADRATIC SUMCHECK (Phase 6) to prove the inner product.
// After each fold, the weight vector is also folded:
//   new_weights[i] = weights[i] * (1-r) + weights[i+half] * r
// This is exactly partial_eval on the weights!
//
// After ν rounds of folding and sumcheck, we're left with a single value
// f_folded[0] · weight_folded[0] = accumulated_claim, which is trivially verifiable.
//
// OOD (Out-Of-Domain) SAMPLING
// ==============================
// For soundness, the actual WHIR protocol also includes OOD samples:
// the verifier asks for p evaluated at a random point outside the domain.
// For this learning exercise, we OMIT OOD samples and focus on the core structure.
//
// SIMPLIFIED WHIR WE IMPLEMENT
// ==============================
// This phase implements a SIMPLIFIED version that captures the core ideas:
// 1. RS commitment (Merkle tree)
// 2. One evaluation claim (no batching)
// 3. Sumcheck to reduce claim to a single inner product
// 4. Repeated folding with fold consistency checks
// 5. Final trivial check
//
// This is NOT the full production WHIR (which adds OOD, PoW, batching, etc.)
// but gives you the complete algorithmic understanding.

use crate::phase1_fields::primitive_root_of_unity;
use crate::phase3_reed_solomon::{rs_encode, ReedSolomonCode};
use crate::phase4_merkle::{
    build_merkle_tree, merkle_open, merkle_root, merkle_verify, serialize_fr, Hash,
};
use crate::phase5_multilinear::partial_eval;
use crate::phase6_sumcheck::{eval_quadratic, fold_both, quad_sumcheck_round_poly};
use crate::phase7_folding::{fold_codeword, make_leaves, verify_fold};
use ark_bn254::Fr;
use ark_ff::{AdditiveGroup, Field};

// ─────────────────────────────────────────────────────────────────────────────
// DATA STRUCTURES
// ─────────────────────────────────────────────────────────────────────────────

/// Parameters for the simplified WHIR protocol.
pub struct WhirParams {
    /// Number of variables ν (polynomial lives on {0,1}^ν, vector length 2^ν)
    pub num_vars: usize,
    /// RS blowup factor (n = blowup * 2^ν)
    pub blowup: usize,
    /// Coset shift for RS encoding
    pub shift: Fr,
    /// Number of query repetitions per round for soundness
    pub num_queries: usize,
}

/// The prover's witness (secret data after commitment)
pub struct WhirWitness {
    pub f_vec: Vec<Fr>,
    pub codeword: Vec<Fr>,
    pub tree: Vec<Hash>,
}

/// The commitment (public, sent to verifier)
pub struct WhirCommitment {
    pub root: Hash,
    pub codeword_len: usize,
}

/// A single query opening: original codeword values + folded codeword value + Merkle proofs.
#[derive(Clone)]
pub struct QueryOpening {
    pub c_lo: Fr,
    pub proof_lo: Vec<Hash>,
    pub c_hi: Fr,
    pub proof_hi: Vec<Hash>,
    pub c_fold: Fr,
    pub proof_fold: Vec<Hash>,
}

/// One round of the WHIR proof
#[derive(Clone)]
pub struct WhirRound {
    /// (g(0), c2) for the quadratic sumcheck in this round
    pub sumcheck_msg: (Fr, Fr),
    /// Root of the folded codeword's Merkle tree
    pub folded_root: Hash,
    /// Query openings for this round
    pub queries: Vec<QueryOpening>,
}

/// A complete WHIR proof
pub struct WhirProof {
    pub rounds: Vec<WhirRound>,
    /// Final leaf value after all folds (single element)
    pub final_value: Fr,
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 8.1 — WHIR Commit
// ─────────────────────────────────────────────────────────────────────────────
// Given f_vec of length 2^ν:
//   1. RS-encode f_vec (treat as coefficients of a degree-<2^ν polynomial)
//   2. Build Merkle tree over the codeword
//   3. Return (commitment, witness)

pub fn whir_commit(params: &WhirParams, f_vec: Vec<Fr>) -> (WhirCommitment, WhirWitness) {
    let n_msg = f_vec.len();
    assert_eq!(n_msg, 1 << params.num_vars);
    let code = ReedSolomonCode {
        n: n_msg * params.blowup,
        k: n_msg,
        shift: params.shift,
    };
    let encoded_poly = rs_encode(&code, &f_vec);
    let tree = build_merkle_tree(&make_leaves(&encoded_poly));
    (
        WhirCommitment {
            root: merkle_root(&tree),
            codeword_len: code.n,
        },
        WhirWitness {
            f_vec,
            codeword: encoded_poly,
            tree,
        },
    )
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 8.2 — Build the Equality Weight Vector
// ─────────────────────────────────────────────────────────────────────────────
// Given evaluation point z ∈ F^ν, compute the weight vector:
//   weights[i] = eq(z, bits(i))   for i = 0..2^ν - 1
//
// This is exactly the eq_weights from the efficient MLE eval (Phase 5, Ex 5.4):
// Initialize weights = [1], then for each z_i:
//   new weights[j]        = weights[j] * (1 - z[i])
//   new weights[j + half] = weights[j] * z[i]

pub fn build_eq_weights(z: &[Fr]) -> Vec<Fr> {
    let mut eq_weights = vec![Fr::ONE];
    for &zi in z {
        let half = eq_weights.len();
        let mut new_weights = vec![Fr::ZERO; 2 * half];
        for j in 0..half {
            new_weights[j] = eq_weights[j] * (Fr::ONE - zi);
            new_weights[j + half] = eq_weights[j] * zi;
        }
        eq_weights = new_weights;
    }
    eq_weights
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 8.3 — WHIR Prove
// ─────────────────────────────────────────────────────────────────────────────
// Given:
//   - params, witness (from commit)
//   - z: the evaluation point (length = num_vars)
//   - claimed_v: the claimed evaluation f̃(z) = v
//   - challenges: pre-sampled Fiat-Shamir challenges (fold_r for each round)
//   - query_indices: for each round, the set of query positions
//
// Produce a WhirProof as follows:
//
// Initialize:
//   current_f    = witness.f_vec.clone()          (length 2^ν)
//   current_cw   = witness.codeword.clone()        (length n = blowup * 2^ν)
//   current_tree = witness.tree.clone()
//   current_shift = params.shift
//   weights      = build_eq_weights(z)             (length 2^ν)
//   current_claim = claimed_v  (we'll track this through sumcheck reductions)
//
// For each round i (0..num_vars):
//   A) SUMCHECK ROUND:
//      Compute (g0, g2) = quad_sumcheck_round_poly(&current_f, &weights)
//      Record (g0, g2) in the round.
//      Fold both: (current_f, weights) = fold_both(&current_f, &weights, challenges[i])
//      Update claim: current_claim = eval_quadratic(g0, g2, current_claim, challenges[i])
//
//   B) FOLD CODEWORD:
//      new_cw = fold_codeword(&current_cw, challenges[i], current_shift)
//      Build new Merkle tree for new_cw
//      Record folded_root in round.
//
//   C) QUERY OPENINGS (for each query index q in query_indices[i]):
//      Open current_cw[q] and current_cw[q + n/2]:
//        proof_lo = merkle_open(&current_tree, q)
//        proof_hi = merkle_open(&current_tree, q + n/2)
//      Record (cw[q], proof_lo, cw[q+n/2], proof_hi)
//
//   D) Update state:
//      current_cw    = new_cw
//      current_tree  = new_tree
//      current_shift = current_shift * current_shift (domain squares)
//
// Final: current_f has length 1, weights has length 1.
//   final_value = current_f[0]
//   Verify that final_value * weights[0] == current_claim (prover internal check)

pub fn whir_prove(
    params: &WhirParams,
    witness: &WhirWitness,
    z: &[Fr],
    claimed_v: Fr,
    challenges: &[Fr],
    query_indices: &[Vec<usize>],
) -> WhirProof {
    assert_eq!(z.len(), params.num_vars);
    assert_eq!(challenges.len(), params.num_vars);
    assert_eq!(query_indices.len(), params.num_vars);

    let mut current_f = witness.f_vec.clone();
    let mut current_codeword = witness.codeword.clone();
    let mut current_tree = witness.tree.clone();
    let mut shift = params.shift;
    let mut weights = build_eq_weights(z);
    let mut current_claim = claimed_v;

    let mut whir_rounds = Vec::new();

    for i in 0..params.num_vars {
        // sumcheck
        let (g0, g2) = quad_sumcheck_round_poly(&current_f, &weights);
        let (folded_f_vec, folded_weights) = fold_both(&current_f, &weights, challenges[i]);
        current_claim = eval_quadratic(g0, g2, current_claim, challenges[i]);
        current_f = folded_f_vec;
        weights = folded_weights;

        // fold codeword
        let folded_code = fold_codeword(&current_codeword, challenges[i], shift);
        let folded_merkle_tree = build_merkle_tree(&make_leaves(&folded_code));
        let folded_merkle_root = merkle_root(&folded_merkle_tree);

        // queries: open current codeword (lo + hi) and folded codeword
        let n = current_codeword.len();
        let mut queries = Vec::new();
        for query in query_indices[i].clone() {
            assert!(query < n / 2, "query index must be < n/2");
            queries.push(QueryOpening {
                c_lo: current_codeword[query],
                proof_lo: merkle_open(&current_tree, query),
                c_hi: current_codeword[query + n / 2],
                proof_hi: merkle_open(&current_tree, query + n / 2),
                c_fold: folded_code[query],
                proof_fold: merkle_open(&folded_merkle_tree, query),
            });
        }

        let whir_round = WhirRound {
            sumcheck_msg: (g0, g2),
            folded_root: folded_merkle_root,
            queries,
        };

        whir_rounds.push(whir_round);

        current_codeword = folded_code;
        current_tree = folded_merkle_tree;
        shift = shift * shift;
    }

    assert_eq!(current_f[0] * weights[0], current_claim);

    WhirProof {
        rounds: whir_rounds,
        final_value: current_f[0],
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 8.4 — WHIR Verify
// ─────────────────────────────────────────────────────────────────────────────
// Verify a WHIR proof without knowledge of f_vec.
//
// INPUTS:
//   - params, commitment (Merkle root + codeword length)
//   - z: evaluation point, claimed_v: claimed f~(z) = v
//   - challenges: the folding challenges r_0, ..., r_{v-1}
//   - query_indices: query positions for each round
//   - proof: the WhirProof (sumcheck messages, folded roots, query openings)
//
// INITIALIZE:
//   current_root  = commitment.root
//   current_n     = commitment.codeword_len
//   current_shift = params.shift
//   current_claim = claimed_v
//   weights       = build_eq_weights(z)   (verifier rebuilds these independently)
//
// FOR EACH ROUND i = 0..num_vars-1:
//
//   A) SUMCHECK — update the running claim:
//      (c0, c2) = proof.rounds[i].sumcheck_msg
//      current_claim = eval_quadratic(c0, c2, current_claim, challenges[i])
//      Fold weights: weights = partial_eval(&weights, challenges[i])
//
//   B) FOLD VERIFICATION — for each query q in query_indices[i]:
//      Extract from proof: (c_lo, proof_lo, c_hi, proof_hi)
//
//      1. Verify Merkle proofs against current_root:
//         merkle_verify(&current_root, serialize(c_lo), q,                proof_lo, current_n)
//         merkle_verify(&current_root, serialize(c_hi), q + current_n/2, proof_hi, current_n)
//
//      2. Check fold consistency (no folded-side Merkle opening in this simplified version):
//         point = current_shift * omega^q   (omega = primitive_root_of_unity(current_n))
//         The fold formula gives expected_fold from c_lo, c_hi, challenges[i], point.
//         (Full WHIR would also open the folded codeword at q and verify against folded_root.)
//
//   C) UPDATE STATE:
//      current_root  = proof.rounds[i].folded_root
//      current_n    /= 2
//      current_shift = current_shift * current_shift   (domain squares)
//
// FINAL CHECK:
//   After all rounds, weights has length 1.
//   Check: proof.final_value * weights[0] == current_claim
//   This verifies the accumulated inner-product claim is consistent.

pub fn whir_verify(
    params: &WhirParams,
    commitment: &WhirCommitment,
    z: &[Fr],
    claimed_v: Fr,
    challenges: &[Fr],
    query_indices: &[Vec<usize>],
    proof: &WhirProof,
) -> bool {
    assert_eq!(z.len(), params.num_vars);
    assert_eq!(challenges.len(), params.num_vars);
    let mut current_root = commitment.root;
    let mut current_n = commitment.codeword_len;
    let mut current_shift = params.shift;
    let mut current_claim = claimed_v;
    let mut weights = build_eq_weights(z);

    for i in 0..params.num_vars {
        // A) Sumcheck: update running claim and fold weights
        let (c0, c2) = proof.rounds[i].sumcheck_msg;
        current_claim = eval_quadratic(c0, c2, current_claim, challenges[i]);
        weights = partial_eval(&weights, challenges[i]);

        // B) Fold verification: check Merkle proofs and fold consistency
        let omega = primitive_root_of_unity(current_n);
        let folded_root = proof.rounds[i].folded_root;
        for (j, &q) in query_indices[i].iter().enumerate() {
            let opening = &proof.rounds[i].queries[j];

            // Verify Merkle proofs for c_lo and c_hi against current root
            if !merkle_verify(
                &current_root,
                &serialize_fr(&opening.c_lo),
                q,
                &opening.proof_lo,
                current_n,
            ) {
                return false;
            }
            if !merkle_verify(
                &current_root,
                &serialize_fr(&opening.c_hi),
                q + current_n / 2,
                &opening.proof_hi,
                current_n,
            ) {
                return false;
            }

            // Verify Merkle proof for c_fold against folded root
            if !merkle_verify(
                &folded_root,
                &serialize_fr(&opening.c_fold),
                q,
                &opening.proof_fold,
                current_n / 2,
            ) {
                return false;
            }

            // Check fold consistency: c_fold must equal the fold formula applied to c_lo, c_hi
            let point = current_shift * omega.pow([q as u64]);
            if !verify_fold(
                opening.c_lo,
                opening.c_hi,
                opening.c_fold,
                challenges[i],
                point,
            ) {
                return false;
            }
        }

        // C) Update state
        current_root = proof.rounds[i].folded_root;
        current_n /= 2;
        current_shift = current_shift * current_shift;
    }

    // Final check: f_folded[0] * weights_folded[0] == accumulated claim
    proof.final_value * weights[0] == current_claim
}

// =============================================================================
// TESTS
// =============================================================================
#[cfg(test)]
mod phase8_tests {
    use super::*;
    use crate::phase5_multilinear::{eq_poly, mle_eval};
    use ark_bn254::Fr;
    use ark_ff::{Field, UniformRand};
    use ark_std::rand::SeedableRng;

    fn rng() -> impl ark_std::rand::Rng {
        ark_std::rand::rngs::StdRng::seed_from_u64(299792)
    }

    fn rand_vec(len: usize) -> Vec<Fr> {
        let mut r = rng();
        (0..len).map(|_| Fr::rand(&mut r)).collect()
    }

    fn default_params(num_vars: usize) -> WhirParams {
        WhirParams {
            num_vars,
            blowup: 4,
            shift: Fr::from(7u64),
            num_queries: 2,
        }
    }

    #[test]
    fn test_8_1_commit() {
        let params = default_params(3);
        let f_vec = rand_vec(1 << params.num_vars);
        let (_comm, witness) = whir_commit(&params, f_vec.clone());

        assert_eq!(
            witness.codeword.len(),
            (1 << params.num_vars) * params.blowup
        );
        assert_eq!(witness.f_vec, f_vec);
        println!("[8.1] whir_commit: OK");
    }

    #[test]
    fn test_8_2_eq_weights() {
        let z = vec![Fr::from(2u64), Fr::from(3u64), Fr::from(5u64)];
        let weights = build_eq_weights(&z);

        assert_eq!(weights.len(), 1 << z.len());

        // Verify: eq(z, bits(i)) == weights[i] for all i
        for i in 0..(1usize << z.len()) {
            let b: Vec<Fr> = (0..z.len())
                .map(|bit| Fr::from(((i >> bit) & 1) as u64))
                .collect();
            let expected = eq_poly(&z, &b);
            assert_eq!(weights[i], expected, "weights[{i}] wrong");
        }

        // Also verify: mle_eval(f_vec, z) == dot(f_vec, weights) for any f_vec
        let f_vec = rand_vec(weights.len());
        let mle: Fr = mle_eval(&f_vec, &z);
        let dot: Fr = f_vec.iter().zip(weights.iter()).map(|(&f, &w)| f * w).sum();
        assert_eq!(mle, dot, "dot(f, eq_weights) should equal MLE(f, z)");

        println!("[8.2] build_eq_weights: OK");
    }

    #[test]
    fn test_8_3_8_4_prove_and_verify_small() {
        let num_vars = 3usize;
        let params = default_params(num_vars);
        let f_vec = rand_vec(1 << num_vars);

        // Evaluation point and claim
        let z = rand_vec(num_vars);
        let claimed_v = mle_eval(&f_vec, &z);

        // Pre-sample challenges and query indices (in real WHIR, derived from transcript hash)
        let challenges = rand_vec(num_vars);
        let n = (1 << num_vars) * params.blowup;
        let query_indices: Vec<Vec<usize>> = (0..num_vars)
            .scan(n, |current_n, _| {
                let qs = vec![0usize, 1usize]; // query indices 0 and 1 each round
                *current_n /= 2;
                Some(qs.into_iter().filter(|&q| q < *current_n).collect())
            })
            .collect();

        // Commit
        let (commitment, witness) = whir_commit(&params, f_vec.clone());

        // Prove
        let proof = whir_prove(
            &params,
            &witness,
            &z,
            claimed_v,
            &challenges,
            &query_indices,
        );

        // Verify
        let ok = whir_verify(
            &params,
            &commitment,
            &z,
            claimed_v,
            &challenges,
            &query_indices,
            &proof,
        );
        assert!(ok, "WHIR verification failed!");
        println!("[8.3-8.4] WHIR prove+verify: OK");
    }

    #[test]
    fn test_8_5_wrong_claim_rejected() {
        let num_vars = 3usize;
        let params = default_params(num_vars);
        let f_vec = rand_vec(1 << num_vars);

        let z = rand_vec(num_vars);
        let correct_v = mle_eval(&f_vec, &z);
        let wrong_v = correct_v + Fr::ONE; // deliberately wrong

        let challenges = rand_vec(num_vars);
        let n = (1 << num_vars) * params.blowup;
        let query_indices: Vec<Vec<usize>> = (0..num_vars)
            .scan(n, |current_n, _| {
                let qs = vec![0usize];
                *current_n /= 2;
                Some(qs.into_iter().filter(|&q| q < *current_n).collect())
            })
            .collect();

        let (commitment, witness) = whir_commit(&params, f_vec.clone());

        // Prove with the WRONG value — the proof will be internally inconsistent
        // (or we generate proof with correct value but verify with wrong)
        let proof = whir_prove(
            &params,
            &witness,
            &z,
            correct_v,
            &challenges,
            &query_indices,
        );

        // Verify with the WRONG claimed value — should fail
        let ok = whir_verify(
            &params,
            &commitment,
            &z,
            wrong_v,
            &challenges,
            &query_indices,
            &proof,
        );
        assert!(!ok, "Wrong claim should be rejected by WHIR verifier");
        println!("[8.5] wrong claim rejected: OK");
    }

    #[test]
    fn test_phase8_complete() {
        println!();
        println!("════════════════════════════════════════════════");
        println!(" Phase 8 complete! You have built WHIR!");
        println!(" You now understand:");
        println!("   ✓ RS commitment (codeword + Merkle tree)");
        println!("   ✓ Equality weight vector for MLE evaluation claims");
        println!("   ✓ WHIR prover: sumcheck + fold + query per round");
        println!("   ✓ WHIR verifier: sumcheck check + fold verify per round");
        println!("   ✓ End-to-end completeness and soundness");
        println!();
        println!(" WHAT THIS SIMPLIFIED WHIR IS MISSING vs PRODUCTION:");
        println!("   - OOD (out-of-domain) sampling for soundness amplification");
        println!("   - Proof-of-work (PoW) grinding");
        println!("   - Batching multiple evaluation claims efficiently");
        println!("   - Extension field challenges");
        println!("   - Interleaved RS (IRS) for batch efficiency");
        println!("   - Fiat-Shamir via a cryptographic hash (sponge)");
        println!();
        println!(" Now read the WHIR paper and production code with fresh eyes!");
        println!("════════════════════════════════════════════════");
    }
}
