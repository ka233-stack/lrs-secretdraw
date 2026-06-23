#![allow(non_snake_case)]

use crate::bip::key_pair::{PublicKey, SecretKey};
use crate::bip::precompute::{
    precompute_register_hints_with_lagrange_polys,
    precompute_register_hints_with_lagrange_polys_serial,
    precompute_register_hints_with_tau_and_lagrange_polys, RegisterPrecomp,
};
use crate::dleq::DLEQProof;
use crate::draw::precompute::DomainPrecompute;
use crate::draw::{DrawArgument, DrawProof, DrawProverKey, DrawVerifierKey};
use crate::error::Error;
use crate::kzg::PowersOfTau;
use crate::rng::FiatShamirRng;
use crate::setup::{universal_setup, universal_setup_with_tau};
use ark_ec::{pairing::Pairing, CurveGroup, PrimeGroup};
use ark_ff::PrimeField;
use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};
use ark_std::rand::RngCore;
use blake2::Blake2s;
use digest::{consts::U32, Digest};
use std::marker::PhantomData;

#[derive(Clone)]
pub struct LRSParams<E: Pairing> {
    pub srs: PowersOfTau<E>,
    pub N: usize,
}

#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct LRSProverKey<E: Pairing> {
    pub draw_prover_key: DrawProverKey<E>,
}

#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct LRSVerifierKey<E: Pairing> {
    pub draw_verifier_key: DrawVerifierKey<E>,
}

#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct LRSSignature<E: Pairing> {
    pub dk: E::G1Affine,
    pub l: E::G1Affine,
    pub draw_proof: DrawProof<E>,
    pub dleq_proof: DLEQProof<E>,
}

pub struct LinkableRingSignature<E: Pairing, FS: FiatShamirRng> {
    _marker: PhantomData<(E, FS)>,
}

impl<E: Pairing, FS: FiatShamirRng> LinkableRingSignature<E, FS> {
    pub fn domain_precompute(params: &LRSParams<E>) -> DomainPrecompute<E> {
        DomainPrecompute::<E>::new(params.N)
    }

    pub fn setup<R: RngCore>(rng: &mut R, N: usize) -> Result<LRSParams<E>, Error> {
        let srs = universal_setup::<E, _>(rng, N + 2, N + 2)?;
        Ok(LRSParams { srs, N })
    }

    pub fn setup_with_tau<R: RngCore>(
        rng: &mut R,
        N: usize,
    ) -> Result<(LRSParams<E>, E::ScalarField), Error> {
        let (srs, tau) = universal_setup_with_tau::<E, _>(rng, N + 2, N + 2)?;
        Ok((LRSParams { srs, N }, tau))
    }

    pub fn register_precompute_serial(params: &LRSParams<E>) -> RegisterPrecomp<E> {
        let domain_precompute = Self::domain_precompute(params);
        Self::register_precompute_with_domain_serial(params, &domain_precompute)
    }

    pub fn register_precompute(params: &LRSParams<E>) -> RegisterPrecomp<E> {
        let domain_precompute = Self::domain_precompute(params);
        Self::register_precompute_with_domain_parallel(params, &domain_precompute)
    }

    pub fn register_precompute_parallel(params: &LRSParams<E>) -> RegisterPrecomp<E> {
        let domain_precompute = Self::domain_precompute(params);
        Self::register_precompute_with_domain_parallel(params, &domain_precompute)
    }

    pub fn register_precompute_with_domain_serial(
        params: &LRSParams<E>,
        domain_precompute: &DomainPrecompute<E>,
    ) -> RegisterPrecomp<E> {
        precompute_register_hints_with_lagrange_polys_serial::<E>(
            &params.srs,
            &domain_precompute.lagrange_polynomials,
        )
    }

    pub fn register_precompute_with_domain(
        params: &LRSParams<E>,
        domain_precompute: &DomainPrecompute<E>,
    ) -> RegisterPrecomp<E> {
        precompute_register_hints_with_lagrange_polys::<E>(
            &params.srs,
            &domain_precompute.lagrange_polynomials,
        )
    }

    pub fn register_precompute_with_domain_parallel(
        params: &LRSParams<E>,
        domain_precompute: &DomainPrecompute<E>,
    ) -> RegisterPrecomp<E> {
        precompute_register_hints_with_lagrange_polys::<E>(
            &params.srs,
            &domain_precompute.lagrange_polynomials,
        )
    }

    pub fn register_precompute_with_tau(
        params: &LRSParams<E>,
        tau: &E::ScalarField,
    ) -> RegisterPrecomp<E> {
        let domain_precompute = Self::domain_precompute(params);
        Self::register_precompute_with_tau_and_domain(params, tau, &domain_precompute)
    }

    pub fn register_precompute_with_tau_and_domain(
        params: &LRSParams<E>,
        tau: &E::ScalarField,
        domain_precompute: &DomainPrecompute<E>,
    ) -> RegisterPrecomp<E> {
        precompute_register_hints_with_tau_and_lagrange_polys::<E>(
            tau,
            &params.srs,
            &domain_precompute.lagrange_polynomials,
            &domain_precompute.zh_poly,
        )
    }

    pub fn keygen<R: RngCore>(
        rng: &mut R,
        id: usize,
        register_precomp: &RegisterPrecomp<E>,
    ) -> (SecretKey<E>, PublicKey<E>) {
        let sk = SecretKey::<E>::new(rng);
        let pk = sk.get_pk_with_precomp(id, register_precomp);
        (sk, pk)
    }

    pub fn index(
        params: &LRSParams<E>,
        ring: &Vec<PublicKey<E>>,
    ) -> (LRSProverKey<E>, LRSVerifierKey<E>) {
        let domain_precompute = Self::domain_precompute(params);
        Self::index_with_domain(params, ring, &domain_precompute)
    }

    pub fn index_serial(
        params: &LRSParams<E>,
        ring: &Vec<PublicKey<E>>,
    ) -> (LRSProverKey<E>, LRSVerifierKey<E>) {
        let domain_precompute = Self::domain_precompute(params);
        Self::index_with_domain_serial(params, ring, &domain_precompute)
    }

    pub fn index_parallel(
        params: &LRSParams<E>,
        ring: &Vec<PublicKey<E>>,
    ) -> (LRSProverKey<E>, LRSVerifierKey<E>) {
        let domain_precompute = Self::domain_precompute(params);
        Self::index_with_domain(params, ring, &domain_precompute)
    }

    pub fn index_with_domain_serial(
        params: &LRSParams<E>,
        ring: &Vec<PublicKey<E>>,
        domain_precompute: &DomainPrecompute<E>,
    ) -> (LRSProverKey<E>, LRSVerifierKey<E>) {
        let (draw_prover_key, draw_verifier_key) =
            DrawArgument::<E, FS>::precompute_with_domain_serial(
                &params.srs,
                ring,
                domain_precompute,
            );
        (
            LRSProverKey { draw_prover_key },
            LRSVerifierKey { draw_verifier_key },
        )
    }

    pub fn index_with_domain(
        params: &LRSParams<E>,
        ring: &Vec<PublicKey<E>>,
        domain_precompute: &DomainPrecompute<E>,
    ) -> (LRSProverKey<E>, LRSVerifierKey<E>) {
        let (draw_prover_key, draw_verifier_key) =
            DrawArgument::<E, FS>::precompute_with_domain(&params.srs, ring, domain_precompute);
        (
            LRSProverKey { draw_prover_key },
            LRSVerifierKey { draw_verifier_key },
        )
    }

    pub fn index_with_domain_parallel(
        params: &LRSParams<E>,
        ring: &Vec<PublicKey<E>>,
        domain_precompute: &DomainPrecompute<E>,
    ) -> (LRSProverKey<E>, LRSVerifierKey<E>) {
        Self::index_with_domain(params, ring, domain_precompute)
    }

    pub fn index_with_tau(
        params: &LRSParams<E>,
        tau: &E::ScalarField,
        sk_scalars: &Vec<E::ScalarField>,
    ) -> (LRSProverKey<E>, LRSVerifierKey<E>) {
        let domain_precompute = Self::domain_precompute(params);
        Self::index_with_tau_and_domain(params, tau, sk_scalars, &domain_precompute)
    }

    pub fn index_with_tau_and_domain(
        params: &LRSParams<E>,
        tau: &E::ScalarField,
        sk_scalars: &Vec<E::ScalarField>,
        domain_precompute: &DomainPrecompute<E>,
    ) -> (LRSProverKey<E>, LRSVerifierKey<E>) {
        let (draw_prover_key, draw_verifier_key) =
            DrawArgument::<E, FS>::precompute_with_tau_and_domain(
                &params.srs,
                tau,
                sk_scalars,
                domain_precompute,
            );
        (
            LRSProverKey { draw_prover_key },
            LRSVerifierKey { draw_verifier_key },
        )
    }

    pub fn sign<R: RngCore>(
        rng: &mut R,
        params: &LRSParams<E>,
        prover_key: &LRSProverKey<E>,
        ring: &Vec<PublicKey<E>>,
        scope: &[u8],
        _message: &[u8],
        sk: &SecretKey<E>,
    ) -> Result<LRSSignature<E>, Error> {
        let raw_pk_list = Self::raw_pk_list(ring);
        let (signer_index, sk_scalar) = Self::canonicalize_signer(&raw_pk_list, sk)?;

        let (dk, draw_proof) = DrawArgument::<E, FS>::draw(
            rng,
            &params.srs,
            params.N,
            &prover_key.draw_prover_key,
            &raw_pk_list,
            signer_index,
        )?;

        let h = Self::hash_scope_to_g1(scope);
        let l = (h * sk_scalar).into_affine();
        let dleq_proof = DLEQProof::new(draw_proof.cm_r, dk, h, l, sk_scalar, rng);

        Ok(LRSSignature {
            dk,
            l,
            draw_proof,
            dleq_proof,
        })
    }

    pub fn verify<R: RngCore>(
        rng: &mut R,
        params: &LRSParams<E>,
        verifier_key: &LRSVerifierKey<E>,
        _ring: &Vec<PublicKey<E>>,
        scope: &[u8],
        _message: &[u8],
        signature: &LRSSignature<E>,
    ) -> Result<bool, Error> {
        let b1 = DrawArgument::<E, FS>::verify(
            rng,
            &params.srs,
            &verifier_key.draw_verifier_key,
            params.N,
            &signature.draw_proof,
            &signature.dk,
        )?;

        let h = Self::hash_scope_to_g1(scope);
        let b2 =
            signature
                .dleq_proof
                .verify(signature.draw_proof.cm_r, signature.dk, h, signature.l);

        Ok(b1 && b2)
    }

    pub fn link(_scope: &[u8], left: &LRSSignature<E>, right: &LRSSignature<E>) -> bool {
        left.l == right.l
    }

    fn raw_pk_list(ring: &Vec<PublicKey<E>>) -> Vec<E::G1Affine> {
        ring.iter().map(|pk| pk.pk).collect()
    }

    fn canonicalize_signer(
        raw_pk_list: &Vec<E::G1Affine>,
        sk: &SecretKey<E>,
    ) -> Result<(usize, E::ScalarField), Error> {
        let signer_pk = (E::G1::generator() * sk.sk).into_affine();
        let signer_index = raw_pk_list
            .iter()
            .position(|pk| *pk == signer_pk)
            .ok_or(Error)?;
        Ok((signer_index, sk.sk))
    }

    fn hash_scope_to_g1(scope: &[u8]) -> E::G1Affine {
        let hash = Blake2s::<U32>::digest(scope);
        let scalar = E::ScalarField::from_be_bytes_mod_order(hash.as_ref());
        (E::G1::generator() * scalar).into_affine()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::SimpleHashFiatShamirRng;
    use ark_bn254::Bn254;
    use ark_std::test_rng;
    use blake2::Blake2s;
    use digest::consts::U32;
    use rand_chacha::ChaChaRng;

    type FS = SimpleHashFiatShamirRng<Blake2s<U32>, ChaChaRng>;

    #[test]
    fn test_full_precompute_parallel_roundtrip_n16() {
        let mut rng = test_rng();
        let N = 16;

        let params = LinkableRingSignature::<Bn254, FS>::setup(&mut rng, N).unwrap();
        let domain_precompute = LinkableRingSignature::<Bn254, FS>::domain_precompute(&params);

        let register_parallel =
            LinkableRingSignature::<Bn254, FS>::register_precompute_with_domain_parallel(
                &params,
                &domain_precompute,
            );

        let sk_list: Vec<_> = (0..N - 1)
            .map(|_| SecretKey::<Bn254>::new(&mut rng))
            .collect();
        let ring_parallel: Vec<_> = (1..N)
            .map(|id| sk_list[id - 1].get_pk_with_precomp(id, &register_parallel))
            .collect();
        let (ek_parallel, vk_parallel) =
            LinkableRingSignature::<Bn254, FS>::index_with_domain_parallel(
                &params,
                &ring_parallel,
                &domain_precompute,
            );

        let scope = b"new-precompute-scope";
        let message = b"new-precompute-message";
        let sig_parallel = LinkableRingSignature::<Bn254, FS>::sign(
            &mut rng,
            &params,
            &ek_parallel,
            &ring_parallel,
            scope,
            message,
            &sk_list[3],
        )
        .unwrap();
        assert!(LinkableRingSignature::<Bn254, FS>::verify(
            &mut rng,
            &params,
            &vk_parallel,
            &ring_parallel,
            scope,
            message,
            &sig_parallel,
        )
        .unwrap());
    }

    #[test]
    fn test_lrs_roundtrip_and_link() {
        let mut rng = test_rng();
        let N = 16;

        let (params, tau) =
            LinkableRingSignature::<Bn254, FS>::setup_with_tau(&mut rng, N).unwrap();
        let register_precomp =
            LinkableRingSignature::<Bn254, FS>::register_precompute_with_tau(&params, &tau);

        let mut sk_list = Vec::with_capacity(N - 1);
        let mut sk_scalars = Vec::with_capacity(N - 1);
        let mut ring = Vec::with_capacity(N - 1);
        for id in 1..N {
            let (sk, pk) =
                LinkableRingSignature::<Bn254, FS>::keygen(&mut rng, id, &register_precomp);
            sk_scalars.push(sk.sk);
            sk_list.push(sk);
            ring.push(pk);
        }

        let (ek, vk) =
            LinkableRingSignature::<Bn254, FS>::index_with_tau(&params, &tau, &sk_scalars);

        let scope = b"scope-1";
        let sig1 = LinkableRingSignature::<Bn254, FS>::sign(
            &mut rng,
            &params,
            &ek,
            &ring,
            scope,
            b"message-1",
            &sk_list[3],
        )
        .unwrap();
        let sig2 = LinkableRingSignature::<Bn254, FS>::sign(
            &mut rng,
            &params,
            &ek,
            &ring,
            scope,
            b"message-2",
            &sk_list[3],
        )
        .unwrap();
        let sig3 = LinkableRingSignature::<Bn254, FS>::sign(
            &mut rng,
            &params,
            &ek,
            &ring,
            scope,
            b"message-3",
            &sk_list[5],
        )
        .unwrap();

        assert!(LinkableRingSignature::<Bn254, FS>::verify(
            &mut rng,
            &params,
            &vk,
            &ring,
            scope,
            b"message-1",
            &sig1
        )
        .unwrap());
        assert!(LinkableRingSignature::<Bn254, FS>::verify(
            &mut rng,
            &params,
            &vk,
            &ring,
            scope,
            b"message-2",
            &sig2
        )
        .unwrap());
        assert!(LinkableRingSignature::<Bn254, FS>::verify(
            &mut rng,
            &params,
            &vk,
            &ring,
            scope,
            b"message-3",
            &sig3
        )
        .unwrap());

        assert!(LinkableRingSignature::<Bn254, FS>::link(
            scope, &sig1, &sig2
        ));
        assert!(!LinkableRingSignature::<Bn254, FS>::link(
            scope, &sig1, &sig3
        ));
        assert!(!LinkableRingSignature::<Bn254, FS>::verify(
            &mut rng,
            &params,
            &vk,
            &ring,
            b"wrong-scope",
            b"message-1",
            &sig1
        )
        .unwrap());
    }
}
