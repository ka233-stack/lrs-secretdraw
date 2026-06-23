use crate::sigma::SigmaProof;
use ark_ec::{pairing::Pairing, AffineRepr, CurveGroup, PrimeGroup};
use ark_std::UniformRand;

pub(crate) struct SigmaVerifier;

impl SigmaVerifier {
    #[allow(non_snake_case)]
    pub(crate) fn verify<E: Pairing>(
        s: &E::G1Affine,
        v: &E::G1Affine,
        cm_alpha: &E::G1Affine,
        cm_r: &E::G1Affine,
        cm_alpha_r: &E::G1Affine,
        cm_L1: &E::G1Affine,
        cm_eta_L1: &E::G1Affine,
        proof: &SigmaProof<E>,
    ) -> bool {
        let e = Self::compute_challenge::<E>(
            s,
            v,
            cm_alpha,
            cm_r,
            cm_alpha_r,
            cm_L1,
            cm_eta_L1,
            &proof.cm_alpha_tilde,
            &proof.cm_r_tilde,
            &proof.cm_alpha_r_tilde,
            &proof.cm_eta_L1_tilde,
            &proof.v_tilde,
        );

        let generator = E::G1::generator();
        let cm_r_proj = cm_r.into_group();
        let cm_alpha_proj = cm_alpha.into_group();
        let cm_alpha_r_proj = cm_alpha_r.into_group();
        let cm_L1_proj = cm_L1.into_group();
        let cm_eta_L1_proj = cm_eta_L1.into_group();
        let s_proj = s.into_group();
        let v_proj = v.into_group();

        let lhs1 = generator * proof.z_r;
        let rhs1 = proof.cm_r_tilde.into_group() + cm_r_proj * e;
        if lhs1.into_affine() != rhs1.into_affine() {
            return false;
        }

        let lhs2 = generator * proof.z_alpha;
        let rhs2 = proof.cm_alpha_tilde.into_group() + cm_alpha_proj * e;
        if lhs2.into_affine() != rhs2.into_affine() {
            return false;
        }

        let lhs3 = cm_r_proj * proof.z_alpha;
        let rhs3 = proof.cm_alpha_r_tilde.into_group() + cm_alpha_r_proj * e;
        if lhs3.into_affine() != rhs3.into_affine() {
            return false;
        }

        let lhs4 = cm_L1_proj * proof.z_eta;
        let rhs4 = proof.cm_eta_L1_tilde.into_group() + cm_eta_L1_proj * e;
        if lhs4.into_affine() != rhs4.into_affine() {
            return false;
        }

        let lhs5 = s_proj * proof.z_r;
        let rhs5 = proof.v_tilde.into_group() + v_proj * e + cm_alpha_r_proj * proof.z_eta;
        if lhs5.into_affine() != rhs5.into_affine() {
            return false;
        }

        true
    }

    #[allow(non_snake_case)]
    fn compute_challenge<E: Pairing>(
        s: &E::G1Affine,
        v: &E::G1Affine,
        cm_alpha: &E::G1Affine,
        cm_r: &E::G1Affine,
        cm_alpha_r: &E::G1Affine,
        cm_L1: &E::G1Affine,
        cm_eta_L1: &E::G1Affine,
        cm_alpha_tilde: &E::G1Affine,
        cm_r_tilde: &E::G1Affine,
        cm_alpha_r_tilde: &E::G1Affine,
        cm_eta_L1_tilde: &E::G1Affine,
        v_tilde: &E::G1Affine,
    ) -> E::ScalarField {
        use ark_serialize::CanonicalSerialize;
        use blake2::Blake2s;
        use digest::{consts::U32, Digest};

        let mut hasher = Blake2s::<U32>::new();
        let mut bytes = Vec::new();

        s.serialize_uncompressed(&mut bytes).unwrap();
        v.serialize_uncompressed(&mut bytes).unwrap();
        cm_alpha.serialize_uncompressed(&mut bytes).unwrap();
        cm_r.serialize_uncompressed(&mut bytes).unwrap();
        cm_alpha_r.serialize_uncompressed(&mut bytes).unwrap();
        cm_L1.serialize_uncompressed(&mut bytes).unwrap();
        cm_eta_L1.serialize_uncompressed(&mut bytes).unwrap();
        cm_alpha_tilde.serialize_uncompressed(&mut bytes).unwrap();
        cm_r_tilde.serialize_uncompressed(&mut bytes).unwrap();
        cm_alpha_r_tilde.serialize_uncompressed(&mut bytes).unwrap();
        cm_eta_L1_tilde.serialize_uncompressed(&mut bytes).unwrap();
        v_tilde.serialize_uncompressed(&mut bytes).unwrap();

        hasher.update(&bytes);
        let hash = hasher.finalize();

        let mut seed = [0u8; 32];
        seed.copy_from_slice(&hash);
        use rand::SeedableRng;
        use rand_chacha::ChaChaRng;
        let mut rng = ChaChaRng::from_seed(seed);
        E::ScalarField::rand(&mut rng)
    }
}
