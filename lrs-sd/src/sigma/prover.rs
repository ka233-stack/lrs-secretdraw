use crate::kzg::PowersOfTau;
use crate::sigma::SigmaProof;
use ark_ec::{pairing::Pairing, AffineRepr, CurveGroup, PrimeGroup};
use ark_serialize::CanonicalSerialize;
use ark_std::UniformRand;
use blake2::Blake2s;
use digest::{consts::U32, Digest};
use rand::RngCore;

pub struct SigmaProver;

impl SigmaProver {
    /// Generates the Sigma proof used inside SecretDraw.
    ///
    /// The proof binds the following relations:
    /// - [r]_1 = r * [1]_1
    /// - [alpha]_1 = alpha * [1]_1
    /// - [alpha * r]_1 = alpha * [r]_1
    /// - [eta * L_1^H(tau)]_1 = eta * [L_1^H(tau)]_1
    /// - v = r * s - eta * [alpha * r]_1
    #[allow(non_snake_case)]
    pub fn prove<E: Pairing, R: RngCore>(
        rng: &mut R,
        _srs: &PowersOfTau<E>,
        s: &E::G1Affine,
        v: &E::G1Affine,
        cm_alpha: &E::G1Affine,
        cm_r: &E::G1Affine,
        cm_alpha_r: &E::G1Affine,
        cm_L1: &E::G1Affine,
        cm_eta_L1: &E::G1Affine,
        alpha: &E::ScalarField,
        r: &E::ScalarField,
        eta: &E::ScalarField,
    ) -> SigmaProof<E> {
        let alpha_tilde = E::ScalarField::rand(rng);
        let r_tilde = E::ScalarField::rand(rng);
        let eta_tilde = E::ScalarField::rand(rng);

        let generator = E::G1::generator();
        let cm_r_proj = cm_r.into_group();
        let cm_L1_proj = cm_L1.into_group();
        let cm_alpha_r_proj = cm_alpha_r.into_group();
        let s_proj = s.into_group();

        let cm_alpha_tilde = (generator * alpha_tilde).into_affine();
        let cm_r_tilde = (generator * r_tilde).into_affine();
        let cm_alpha_r_tilde = (cm_r_proj * alpha_tilde).into_affine();
        let cm_eta_L1_tilde = (cm_L1_proj * eta_tilde).into_affine();
        let v_tilde = (s_proj * r_tilde - cm_alpha_r_proj * eta_tilde).into_affine();

        let e = Self::compute_challenge::<E>(
            s,
            v,
            cm_alpha,
            cm_r,
            cm_alpha_r,
            cm_L1,
            cm_eta_L1,
            &cm_alpha_tilde,
            &cm_r_tilde,
            &cm_alpha_r_tilde,
            &cm_eta_L1_tilde,
            &v_tilde,
        );

        let z_alpha = alpha_tilde + e * alpha;
        let z_r = r_tilde + e * r;
        let z_eta = eta_tilde + e * eta;

        SigmaProof {
            cm_alpha_tilde,
            cm_r_tilde,
            cm_alpha_r_tilde,
            cm_eta_L1_tilde,
            v_tilde,
            z_alpha,
            z_r,
            z_eta,
        }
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
