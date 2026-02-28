// =============================================================================
// PHASE 4: Merkle Tree Commitments
// =============================================================================
//
// WHAT IS A COMMITMENT SCHEME?
// =============================
// A commitment scheme lets you commit to a value without revealing it,
// and later reveal it with a proof that it matches the commitment.
//
// Properties:
//   - HIDING:   the commitment reveals nothing about the value
//   - BINDING:  you can't open a commitment to two different values
//
// VECTOR COMMITMENTS
// ====================
// We want to commit to a VECTOR v = [v_0, v_1, ..., v_{n-1}] such that:
//   - Commit:  produce a short "root" string C that depends on all v_i
//   - Open(i): prove that v[i] = x for some index i (without revealing other entries)
//
// MERKLE TREES
// =============
// A Merkle tree is a binary tree where:
//   - LEAVES:  hash(v[i])  for each element v[i]
//   - NODES:   hash(left_child || right_child)  (|| = concatenation)
//   - ROOT:    the root node = the commitment
//
// Structure for n=8 leaves (indices 0-7):
//
//                    [root]
//                   /      \
//              [01]          [23]
//             /    \        /    \
//          [0]    [1]    [2]    [3]
//         /   \  /   \  /   \  /   \
//        L0  L1 L2  L3 L4  L5 L6  L7
//
// (L_i = hash(v[i]))
//
// OPENING PROOF (Merkle path)
// ============================
// To prove v[i] is in the tree, provide the SIBLING HASHES along the path
// from leaf i to the root. The verifier can recompute the root from:
//   - The leaf hash: hash(v[i])
//   - The sibling hashes at each level
//
// Example: open index 2 (L4) in the tree above:
//   Proof = [L5 (sibling of L4), [1] (sibling of [0]), [23] (sibling of [01])]
//   Verifier computes:
//     hash(L4, L5)    → [2]
//     hash([0], [2]) → wait, sibling of [2] in the above example...
//
// Let me use a cleaner numbering. For n leaves stored at indices 0..n-1:
//   Level 0 (leaves): nodes[n..2n-1]
//   Level 1:          nodes[n/2..n-1]
//   ...
//   Root:             nodes[1]   (1-indexed, root at index 1)
//   Parent of node i: i / 2
//   Left child of i:  2 * i
//   Right child of i: 2 * i + 1
//   Sibling of i:     i ^ 1   (XOR with 1 flips the last bit)
//
// INDEX MAPPING: leaf index j (0-based) → tree node index j + n
//
// HASH FUNCTION
// ==============
// We use SHA-256. Each node stores a 32-byte hash.
// Leaf hash:   SHA256(serialize(v[i]))
// Node hash:   SHA256(left_hash || right_hash)  (64 bytes input)

use sha2::{Digest, Sha256};

pub type Hash = [u8; 32];

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 4.1 — Hash a Leaf Value
// ─────────────────────────────────────────────────────────────────────────────
// Given a byte slice representing a field element, return SHA256(data).

pub fn hash_leaf(data: &[u8]) -> Hash {
    let digest = Sha256::digest(data);
    let mut hash = [0u8; 32];
    hash.copy_from_slice(&digest);
    hash
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 4.2 — Hash Two Children to Get a Parent
// ─────────────────────────────────────────────────────────────────────────────
// Return SHA256(left || right)  (concatenate the two 32-byte hashes).

pub fn hash_nodes(left: &Hash, right: &Hash) -> Hash {
    let mut hasher = Sha256::new();
    hasher.update(left);
    hasher.update(right);
    let mut hash = [0u8; 32];
    hash.copy_from_slice(&hasher.finalize());
    hash
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 4.3 — Build the Merkle Tree
// ─────────────────────────────────────────────────────────────────────────────
// Given serialized leaves (each a Vec<u8>), build the complete Merkle tree.
//
// Use the 1-indexed array layout:
//   nodes[1]   = root
//   nodes[2], nodes[3]   = children of root
//   nodes[n..2n-1]       = leaves  (where n = leaves.len(), must be power of 2)
//
// Build bottom-up:
//   1. Fill nodes[n..2n-1] with hash_leaf(leaves[i - n])  for i = n..2n
//   2. For i from n-1 down to 1:  nodes[i] = hash_nodes(nodes[2i], nodes[2i+1])
//
// Returns: the flat node array (length 2*n, index 0 unused).

pub fn build_merkle_tree(leaves: &[Vec<u8>]) -> Vec<Hash> {
    let n = leaves.len();
    assert!(n.is_power_of_two(), "number of leaves must be a power of 2");
    assert!(n >= 2, "need at least 2 leaves");
    let mut nodes = vec![Hash::default(); 2 * n];
    for i in n..2 * n {
        nodes[i] = hash_leaf(&leaves[i - n]);
    }
    for i in (1..n).rev() {
        nodes[i] = hash_nodes(&nodes[2 * i], &nodes[2 * i + 1]);
    }
    nodes
}

/// Returns the root of a pre-built tree.
pub fn merkle_root(tree: &[Hash]) -> Hash {
    tree[1]
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 4.4 — Generate an Opening Proof
// ─────────────────────────────────────────────────────────────────────────────
// Return the Merkle path (sibling hashes from leaf to root) for index `leaf_idx`.
//
// The path is a Vec<Hash> from leaf level up to (but not including) the root.
// Length = log2(n).
//
// Algorithm:
//   node_idx = leaf_idx + n  (tree node index for this leaf)
//   While node_idx > 1:
//     sibling = node_idx ^ 1   (flip last bit = sibling in 1-indexed tree)
//     path.push(tree[sibling])
//     node_idx = node_idx / 2  (move to parent)

pub fn merkle_open(tree: &[Hash], leaf_idx: usize) -> Vec<Hash> {
    let n = tree.len() / 2;
    assert!(leaf_idx < n, "leaf index out of range");
    let mut path = Vec::new();
    let mut node_idx = leaf_idx + n;
    while node_idx > 1 {
        let sibling = node_idx ^ 1;
        path.push(tree[sibling]);
        node_idx /= 2;
    }
    path
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 4.5 — Verify an Opening Proof
// ─────────────────────────────────────────────────────────────────────────────
// Given:
//   - root: the committed Merkle root
//   - leaf_data: the raw bytes of the claimed leaf value
//   - leaf_idx: the index being opened
//   - proof: the sibling hashes (output of merkle_open)
//   - n: total number of leaves
//
// Recompute the root from the leaf and proof, check it equals `root`.
//
// Algorithm:
//   current = hash_leaf(leaf_data)
//   node_idx = leaf_idx + n
//   For each sibling_hash in proof:
//     if node_idx is even (left child): current = hash_nodes(current, sibling_hash)
//     if node_idx is odd  (right child): current = hash_nodes(sibling_hash, current)
//     node_idx /= 2
//   Return current == root

pub fn merkle_verify(
    root: &Hash,
    leaf_data: &[u8],
    leaf_idx: usize,
    proof: &[Hash],
    n: usize,
) -> bool {
    let mut current = hash_leaf(leaf_data);
    let mut node_idx = leaf_idx + n;
    for sibling_hash in proof {
        if node_idx.is_multiple_of(2) {
            current = hash_nodes(&current, sibling_hash);
        } else {
            current = hash_nodes(sibling_hash, &current);
        }
        node_idx /= 2;
    }
    current == *root
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 4.6 — Batch Opening
// ─────────────────────────────────────────────────────────────────────────────
// Open multiple leaf indices at once. The naive approach is just calling
// merkle_open for each index separately. That's fine for now.
//
// Return: Vec of (leaf_data, proof) pairs.
//
// Note: In practice, batch opening can de-duplicate shared path nodes
// to save bandwidth (Merkle multi-proof). That optimization is NOT required here.

pub fn merkle_batch_open(
    tree: &[Hash],
    leaves: &[Vec<u8>],
    indices: &[usize],
) -> Vec<(Vec<u8>, Vec<Hash>)> {
    let mut result = Vec::new();
    for leaf_idx in indices {
        let proof = merkle_open(tree, *leaf_idx);
        result.push((leaves[*leaf_idx].clone(), proof));
    }
    result
}

// ─────────────────────────────────────────────────────────────────────────────
// EXERCISE 4.7 — Batch Verify
// ─────────────────────────────────────────────────────────────────────────────
// Verify all openings in a batch. Return true iff ALL are valid.

pub fn merkle_batch_verify(
    root: &Hash,
    openings: &[(Vec<u8>, Vec<Hash>)],
    indices: &[usize],
    n: usize,
) -> bool {
    let mut res = true;
    for ((leaf_data, proof), idx) in openings.iter().zip(indices) {
        res &= merkle_verify(root, leaf_data, *idx, proof, n);
    }
    res
}

// Helper: serialize a field element for hashing
// (just converts Fr to bytes via canonical serialization)
pub fn serialize_fr(x: &ark_bn254::Fr) -> Vec<u8> {
    use ark_serialize::CanonicalSerialize;
    let mut buf = vec![];
    x.serialize_compressed(&mut buf).unwrap();
    buf
}

// =============================================================================
// TESTS
// =============================================================================
#[cfg(test)]
mod phase4_tests {
    use super::*;
    use ark_bn254::Fr;
    use ark_ff::UniformRand;
    use ark_std::rand::SeedableRng;

    fn rng() -> impl ark_std::rand::Rng {
        ark_std::rand::rngs::StdRng::seed_from_u64(2024)
    }

    fn rand_fr_vec(n: usize) -> Vec<Fr> {
        let mut r = rng();
        (0..n).map(|_| Fr::rand(&mut r)).collect()
    }

    fn make_leaves(values: &[Fr]) -> Vec<Vec<u8>> {
        values.iter().map(serialize_fr).collect()
    }

    #[test]
    fn test_4_1_hash_leaf_deterministic() {
        let data = b"hello world";
        let h1 = hash_leaf(data);
        let h2 = hash_leaf(data);
        assert_eq!(h1, h2, "hash is not deterministic");
        assert_eq!(h1.len(), 32);
        println!("[4.1] hash_leaf: OK");
    }

    #[test]
    fn test_4_2_hash_nodes_order_matters() {
        let left = hash_leaf(b"left");
        let right = hash_leaf(b"right");
        let lr = hash_nodes(&left, &right);
        let rl = hash_nodes(&right, &left);
        assert_ne!(lr, rl, "hash_nodes should not be commutative");
        println!("[4.2] hash_nodes order sensitivity: OK");
    }

    #[test]
    fn test_4_3_build_tree() {
        let values = rand_fr_vec(8);
        let leaves = make_leaves(&values);
        let tree = build_merkle_tree(&leaves);

        // Tree should have 2*n nodes (indices 0..2n, index 0 unused)
        assert_eq!(tree.len(), 16, "tree length should be 2*n");

        // Leaves should be at indices n..2n
        let n = 8;
        for i in 0..n {
            let expected = hash_leaf(&leaves[i]);
            assert_eq!(tree[n + i], expected, "leaf {i} hash wrong");
        }
        println!("[4.3] build_merkle_tree: OK");
    }

    #[test]
    fn test_4_4_open_and_4_5_verify() {
        let values = rand_fr_vec(8);
        let leaves = make_leaves(&values);
        let tree = build_merkle_tree(&leaves);
        let root = merkle_root(&tree);

        for idx in 0..8 {
            let proof = merkle_open(&tree, idx);
            assert_eq!(
                proof.len(),
                3,
                "proof length should be log2(8)=3 for idx {idx}"
            );
            assert!(
                merkle_verify(&root, &leaves[idx], idx, &proof, 8),
                "verification failed for idx {idx}"
            );

            // Tamper with leaf data → should fail
            let mut bad_data = leaves[idx].clone();
            bad_data[0] ^= 0xff;
            assert!(
                !merkle_verify(&root, &bad_data, idx, &proof, 8),
                "tampered leaf should fail verification at idx {idx}"
            );
        }
        println!("[4.4-4.5] open & verify all 8 leaves: OK");
    }

    #[test]
    fn test_4_6_batch_open_and_4_7_verify() {
        let values = rand_fr_vec(16);
        let leaves = make_leaves(&values);
        let tree = build_merkle_tree(&leaves);
        let root = merkle_root(&tree);

        let indices = vec![0, 3, 7, 12, 15];
        let openings = merkle_batch_open(&tree, &leaves, &indices);

        assert_eq!(openings.len(), indices.len());
        assert!(
            merkle_batch_verify(&root, &openings, &indices, 16),
            "batch verify failed"
        );

        // Tamper with one opening
        let mut bad_openings = openings.clone();
        bad_openings[0].0[0] ^= 0xff;
        assert!(
            !merkle_batch_verify(&root, &bad_openings, &indices, 16),
            "tampered batch should fail"
        );

        println!("[4.6-4.7] batch open & verify: OK");
    }

    #[test]
    fn test_phase4_complete() {
        println!();
        println!("════════════════════════════════════");
        println!(" Phase 4 complete!");
        println!(" You now understand:");
        println!("   ✓ Merkle tree construction");
        println!("   ✓ Opening proofs (Merkle paths)");
        println!("   ✓ Proof verification");
        println!("   ✓ Batch openings");
        println!(" Next: cargo test phase5 -- --nocapture");
        println!("════════════════════════════════════");
    }
}
