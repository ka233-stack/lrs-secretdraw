use ark_ec::pairing::Pairing;
use ark_serialize::CanonicalSerialize;
use ark_std::UniformRand;
use blake2::Blake2s;
use digest::consts::U32;
use digest::{Digest, Output};
use rand::SeedableRng;
use rand_chacha::ChaChaRng;

/// Helper for H1([SK(tau)]_1, dpk).
pub fn hash_to_field_from_sk_commitment<E: Pairing>(
    cm_sk0: &E::G1Affine,
    dpk: &E::G1Affine,
    cm_r: &E::G1Affine,
    cm_eta_l1: &E::G1Affine,
) -> E::ScalarField {
    let mut hasher = Blake2s::<U32>::new();
    hasher.update(b"draw-h1-v3");

    let mut cm_sk0_bytes = Vec::new();
    cm_sk0.serialize_uncompressed(&mut cm_sk0_bytes).unwrap();
    hasher.update(&(cm_sk0_bytes.len() as u64).to_le_bytes());
    hasher.update(&cm_sk0_bytes);

    let mut dpk_bytes = Vec::new();
    dpk.serialize_uncompressed(&mut dpk_bytes).unwrap();
    hasher.update(&dpk_bytes);

    let mut cm_r_bytes = Vec::new();
    cm_r.serialize_uncompressed(&mut cm_r_bytes).unwrap();
    hasher.update(&cm_r_bytes);

    let mut cm_eta_l1_bytes = Vec::new();
    cm_eta_l1
        .serialize_uncompressed(&mut cm_eta_l1_bytes)
        .unwrap();
    hasher.update(&cm_eta_l1_bytes);

    let hash: Output<Blake2s<U32>> = hasher.finalize();
    let mut seed = [0u8; 32];
    seed.copy_from_slice(&hash);

    let mut rng = ChaChaRng::from_seed(seed);
    E::ScalarField::rand(&mut rng)
}
