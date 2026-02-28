// Each phase builds on earlier phases: field arithmetic → NTT → Reed-Solomon →
// Merkle trees → multilinear polynomials → sumcheck → codeword folding → WHIR.

pub mod phase1_fields;
pub mod phase2_ntt;
pub mod phase3_reed_solomon;
pub mod phase4_merkle;
pub mod phase5_multilinear;
pub mod phase6_sumcheck;
pub mod phase7_folding;
pub mod phase8_whir;
