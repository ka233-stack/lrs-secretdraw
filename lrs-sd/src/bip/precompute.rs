use crate::bip::key_pair::PublicKey;
use crate::bip::verifier::BIP;
use crate::error::Error;
use crate::kzg::PowersOfTau;
use crate::utils::{
    batch_mul_g1_affine, batch_mul_g2_affine, compute_all_lagrange_polynomials,
    compute_tau_domain_evals, kzg_commit, kzg_commit_g2,
};
use ark_ec::pairing::Pairing;
use ark_ec::{AffineRepr, CurveGroup};
use ark_poly::{
    univariate::DensePolynomial, DenseUVPolynomial, EvaluationDomain, Radix2EvaluationDomain,
};
use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};
use ark_std::Zero;
use rayon::prelude::*;

#[allow(non_snake_case)]
#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct BIPProveKey<E: Pairing> {
    pub n: usize,
    pub cm_li_2: Vec<E::G2Affine>,
    pub cm_sk0: E::G1Affine,
    pub cm_tau_sk0: E::G1Affine,
    pub cm_L1: E::G1Affine,
    pub cm_tau_L1: E::G1Affine,
    pub d1: E::G1Affine,      // D^{(1)}
    pub d2: E::G1Affine,      // D^{(2)}
    pub d3: E::G1Affine,      // D^{(3)}
    pub d4: E::G1Affine,      // D^{(4)}
    pub c1: Vec<E::G1Affine>, // C^{(1)}_i, i in [2, N]
    pub c2: Vec<E::G1Affine>, // C^{(2)}_i, i in [2, N]
    pub c3: Vec<E::G1Affine>, // C^{(3)}_i, i in [2, N]
    pub c4: Vec<E::G1Affine>, // C^{(4)}_i, i in [1, N-1]
    pub vk: BIPVerifyKey<E>,
}

#[allow(non_snake_case)]
#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct BIPVerifyKey<E: Pairing> {
    pub cm_sk0: E::G1Affine,
    pub cm_L1: E::G1Affine,
    pub cm_ZH_2: E::G2Affine,
}

#[allow(non_snake_case)]
impl<E: Pairing> BIP<E> {
    pub fn precompute(
        srs: &PowersOfTau<E>,
        N: usize,
        pk: &Vec<PublicKey<E>>,
    ) -> Result<(BIPProveKey<E>, BIPVerifyKey<E>), Error> {
        let n_pk = pk.len(); // N-1
        assert_eq!(n_pk, N - 1, "pk_list should have N-1 elements");
        let domain = Radix2EvaluationDomain::<E::ScalarField>::new(N).unwrap();
        let lagrange_polynomials = compute_all_lagrange_polynomials(domain);
        let zh_poly = DensePolynomial::from(domain.vanishing_polynomial());
        let cm_ZH_2 = kzg_commit_g2::<E>(&srs.powers_of_h, &zh_poly);

        let cm_sk0 = pk
            .par_iter()
            .map(|p| p.sk_li_plus_1.into_group())
            .reduce(E::G1::zero, |a, b| a + b);

        let cm_tau_sk0 = pk
            .par_iter()
            .map(|p| p.sk_tau_li_plus_1.into_group())
            .reduce(E::G1::zero, |a, b| a + b);
        let cm_tau_sk0 = cm_tau_sk0.into_affine();

        let cm_L1 = kzg_commit::<E>(&srs.powers_of_g, &lagrange_polynomials[0]);

        let mut L1_times_tau = lagrange_polynomials[0].clone();
        L1_times_tau.coeffs.insert(0, E::ScalarField::zero());
        let cm_tau_L1 = kzg_commit::<E>(&srs.powers_of_g, &L1_times_tau);

        let mut c1 = Vec::with_capacity(N - 1);
        let mut c2 = Vec::with_capacity(N - 1);
        let mut c3 = Vec::with_capacity(N - 1);
        let mut c4 = Vec::with_capacity(N - 1);

        let L1_minus_L1_0_div_tau =
            DensePolynomial::from_coefficients_vec(lagrange_polynomials[0].coeffs[1..].to_vec());
        let d1 = kzg_commit::<E>(&srs.powers_of_g, &L1_minus_L1_0_div_tau);

        let mut L1_minus_L1_0_times_tau = lagrange_polynomials[0].clone();
        if !L1_minus_L1_0_times_tau.coeffs.is_empty() {
            L1_minus_L1_0_times_tau.coeffs[0] = E::ScalarField::zero();
        }
        L1_minus_L1_0_times_tau
            .coeffs
            .insert(0, E::ScalarField::zero());
        let d2 = kzg_commit::<E>(&srs.powers_of_g, &L1_minus_L1_0_times_tau);

        let L1_sq_minus_L1 =
            &lagrange_polynomials[0] * &lagrange_polynomials[0] - &lagrange_polynomials[0];
        let c3_1 = L1_sq_minus_L1.divide_by_vanishing_poly(domain).0;
        let d3 = kzg_commit::<E>(&srs.powers_of_g, &c3_1);

        let mut c4_1_sum = E::G1::zero();
        for j in 1..N {
            c4_1_sum += pk[j - 1].skj_li_ljplus1_z[0];
        }
        let d4 = c4_1_sum.into_affine();

        for i in 1..N {
            let pk_idx = i - 1;
            c1.push(pk[pk_idx].sk_li_plus_1_x);

            c2.push(pk[pk_idx].sk_x_li_plus_1_minus0);

            let c3_head = pk[pk_idx].sk_liplus1_pow_2_minus_li_z.into_group();

            let mut c4_i_sum = E::G1::zero();
            for j in 1..N {
                if j == i {
                    continue;
                }
                c4_i_sum += pk[j - 1].skj_li_ljplus1_z[i];
            }
            c3.push((c3_head + c4_i_sum).into_affine());

            let L1_Li = &lagrange_polynomials[0] * &lagrange_polynomials[i];
            let L1_Li_div_ZH = L1_Li.divide_by_vanishing_poly(domain).0;
            c4.push(kzg_commit::<E>(&srs.powers_of_g, &L1_Li_div_ZH));
        }

        let cm_li_2: Vec<E::G2Affine> = (0..N)
            .into_par_iter()
            .map(|i| kzg_commit_g2::<E>(&srs.powers_of_h, &lagrange_polynomials[i]))
            .collect();

        let verifier_key = BIPVerifyKey {
            cm_sk0: cm_sk0.into_affine(),
            cm_L1,
            cm_ZH_2,
        };

        let prover_key = BIPProveKey {
            n: N,
            cm_sk0: cm_sk0.into_affine(),
            cm_tau_sk0,
            cm_L1,
            cm_tau_L1,
            d1,
            d2,
            d3,
            d4,
            c1,
            c2,
            c3,
            c4,
            cm_li_2,
            vk: verifier_key.clone(),
        };

        Ok((prover_key, verifier_key))
    }

    pub fn precompute_with_domain(
        pk: &[PublicKey<E>],
        srs: &PowersOfTau<E>,
        lagrange_polynomials: &Vec<DensePolynomial<E::ScalarField>>,
    ) -> Result<(BIPProveKey<E>, BIPVerifyKey<E>), Error> {
        let N = pk.len() + 1;
        let domain = Radix2EvaluationDomain::<E::ScalarField>::new(N).unwrap();

        let zh_poly = DensePolynomial::from(domain.vanishing_polynomial());
        let cm_ZH_2 = kzg_commit_g2::<E>(&srs.powers_of_h, &zh_poly);

        let cm_sk0 = pk
            .par_iter()
            .map(|p| p.sk_li_plus_1.into_group())
            .reduce(E::G1::zero, |a, b| a + b);

        let cm_tau_sk0 = pk
            .par_iter()
            .map(|p| p.sk_tau_li_plus_1.into_group())
            .reduce(E::G1::zero, |a, b| a + b);
        let cm_tau_sk0 = cm_tau_sk0.into_affine();

        let cm_L1 = kzg_commit::<E>(&srs.powers_of_g, &lagrange_polynomials[0]);

        let mut L1_times_tau = lagrange_polynomials[0].clone();
        L1_times_tau.coeffs.insert(0, E::ScalarField::zero());
        let cm_tau_L1 = kzg_commit::<E>(&srs.powers_of_g, &L1_times_tau);

        let mut c1 = Vec::with_capacity(N - 1);
        let mut c2 = Vec::with_capacity(N - 1);
        let mut c3 = Vec::with_capacity(N - 1);
        let mut c4 = Vec::with_capacity(N - 1);

        let L1_minus_L1_0_div_tau =
            DensePolynomial::from_coefficients_vec(lagrange_polynomials[0].coeffs[1..].to_vec());
        let d1 = kzg_commit::<E>(&srs.powers_of_g, &L1_minus_L1_0_div_tau);

        let mut L1_minus_L1_0_times_tau = lagrange_polynomials[0].clone();
        if !L1_minus_L1_0_times_tau.coeffs.is_empty() {
            L1_minus_L1_0_times_tau.coeffs[0] = E::ScalarField::zero();
        }
        L1_minus_L1_0_times_tau
            .coeffs
            .insert(0, E::ScalarField::zero());
        let d2 = kzg_commit::<E>(&srs.powers_of_g, &L1_minus_L1_0_times_tau);

        let L1_sq_minus_L1 =
            &lagrange_polynomials[0] * &lagrange_polynomials[0] - &lagrange_polynomials[0];
        let c3_1 = L1_sq_minus_L1.divide_by_vanishing_poly(domain).0;
        let d3 = kzg_commit::<E>(&srs.powers_of_g, &c3_1);

        let mut c4_1_sum = E::G1::zero();
        for j in 1..N {
            c4_1_sum += pk[j - 1].skj_li_ljplus1_z[0];
        }
        let d4 = c4_1_sum.into_affine();

        for i in 1..N {
            let pk_idx = i - 1;
            c1.push(pk[pk_idx].sk_li_plus_1_x);

            c2.push(pk[pk_idx].sk_x_li_plus_1_minus0);

            let c3_head = pk[pk_idx].sk_liplus1_pow_2_minus_li_z.into_group();

            let mut c4_i_sum = E::G1::zero();
            for j in 1..N {
                if j == i {
                    continue;
                }
                c4_i_sum += pk[j - 1].skj_li_ljplus1_z[i];
            }
            c3.push((c3_head + c4_i_sum).into_affine());

            let L1_Li = &lagrange_polynomials[0] * &lagrange_polynomials[i];
            let L1_Li_div_ZH = L1_Li.divide_by_vanishing_poly(domain).0;
            c4.push(kzg_commit::<E>(&srs.powers_of_g, &L1_Li_div_ZH));
        }

        let cm_li_2: Vec<E::G2Affine> = (0..N)
            .into_par_iter()
            .map(|i| kzg_commit_g2::<E>(&srs.powers_of_h, &lagrange_polynomials[i]))
            .collect();

        let verifier_key = BIPVerifyKey {
            cm_sk0: cm_sk0.into_affine(),
            cm_L1,
            cm_ZH_2,
        };

        let prover_key = BIPProveKey {
            n: N,
            cm_sk0: cm_sk0.into_affine(),
            cm_tau_sk0,
            cm_L1,
            cm_tau_L1,
            d1,
            d2,
            d3,
            d4,
            c1,
            c2,
            c3,
            c4,
            cm_li_2,
            vk: verifier_key.clone(),
        };

        Ok((prover_key, verifier_key))
    }

    pub fn precompute_with_tau(
        // pk: Vec<PublicKey<E>>,
        srs: &PowersOfTau<E>,
        tau: &E::ScalarField,
        sk: &Vec<E::ScalarField>,
        lagrange_polys: &Vec<DensePolynomial<E::ScalarField>>,
    ) -> Result<(BIPProveKey<E>, BIPVerifyKey<E>), Error> {
        let N = sk.len() + 1;
        let tau_domain = compute_tau_domain_evals::<E::ScalarField>(N, tau);
        let li_eval_tau = tau_domain.li_at_tau;
        let li_eval_0 = vec![tau_domain.n_inv; N];
        let cm_ZH_2 = (srs.powers_of_h[0] * tau_domain.zh_at_tau).into_affine();

        let sk0_eval_tau = (0..N - 1)
            .map(|i| sk[i] * li_eval_tau[i + 1])
            .sum::<E::ScalarField>();
        let cm_sk0 = (srs.powers_of_g[0] * sk0_eval_tau).into_affine();
        let cm_tau_sk0 = (srs.powers_of_g[0] * (*tau * sk0_eval_tau)).into_affine();

        let cm_L1 = (srs.powers_of_g[0] * li_eval_tau[0]).into_affine();
        let cm_tau_L1 = (srs.powers_of_g[0] * (*tau * li_eval_tau[0])).into_affine();

        let d1 = (srs.powers_of_g[0] * ((li_eval_tau[0] - tau_domain.n_inv) * tau_domain.tau_inv))
            .into_affine();
        let d2 = (srs.powers_of_g[0] * (*tau * (li_eval_tau[0] - tau_domain.n_inv))).into_affine();
        let d3 = (srs.powers_of_g[0]
            * (li_eval_tau[0]
                * (li_eval_tau[0] - E::ScalarField::from(1u64))
                * tau_domain.zh_at_tau_inv))
            .into_affine();

        let mut c4_1_sum = E::ScalarField::zero();
        for j in 1..N {
            c4_1_sum += sk[j - 1] * li_eval_tau[0] * li_eval_tau[j] * tau_domain.zh_at_tau_inv;
        }
        let d4 = (srs.powers_of_g[0] * c4_1_sum).into_affine();

        let c1_scalars: Vec<E::ScalarField> = (1..N)
            .into_par_iter()
            .map(|i| sk[i - 1] * ((li_eval_tau[i] - li_eval_0[i]) * tau_domain.tau_inv))
            .collect();
        let c2_scalars: Vec<E::ScalarField> = (1..N)
            .into_par_iter()
            .map(|i| sk[i - 1] * *tau * (li_eval_tau[i] - li_eval_0[i]))
            .collect();
        let c3_scalars: Vec<E::ScalarField> = (1..N)
            .into_par_iter()
            .map(|i| li_eval_tau[i] * (sk0_eval_tau - sk[i - 1]) * tau_domain.zh_at_tau_inv)
            .collect();
        let c4_scalars: Vec<E::ScalarField> = (1..N)
            .into_par_iter()
            .map(|i| li_eval_tau[0] * li_eval_tau[i] * tau_domain.zh_at_tau_inv)
            .collect();

        let c1 = batch_mul_g1_affine::<E>(srs.powers_of_g[0], &c1_scalars);
        let c2 = batch_mul_g1_affine::<E>(srs.powers_of_g[0], &c2_scalars);
        let c3 = batch_mul_g1_affine::<E>(srs.powers_of_g[0], &c3_scalars);
        let c4 = batch_mul_g1_affine::<E>(srs.powers_of_g[0], &c4_scalars);
        let cm_li_2 = batch_mul_g2_affine::<E>(srs.powers_of_h[0], &li_eval_tau);

        let verifier_key = BIPVerifyKey {
            cm_sk0,
            cm_L1,
            cm_ZH_2,
        };

        let prover_key = BIPProveKey {
            n: N,
            cm_sk0,
            cm_tau_sk0,
            cm_L1,
            cm_tau_L1,
            d1,
            d2,
            d3,
            d4,
            c1,
            c2,
            c3,
            c4,
            cm_li_2,
            vk: verifier_key.clone(),
        };

        let _ = lagrange_polys;
        Ok((prover_key, verifier_key))
    }
}

#[allow(non_snake_case)]
#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct CompactLiLjZPrecomp<E: Pairing> {
    pub n: usize,
    pub upper_rows: Vec<Vec<E::G1Affine>>,
}

impl<E: Pairing> CompactLiLjZPrecomp<E> {
    fn from_upper_rows(upper_rows: Vec<Vec<E::G1Affine>>) -> Self {
        let n = upper_rows.len();
        debug_assert!(upper_rows
            .iter()
            .enumerate()
            .all(|(i, row)| row.len() == n.saturating_sub(i + 1)));
        Self { n, upper_rows }
    }

    pub fn get(&self, i: usize, j: usize) -> &E::G1Affine {
        assert!(i < self.n, "row index out of range");
        assert!(j < self.n, "column index out of range");
        assert_ne!(i, j, "diagonal terms are not stored in compact precompute");

        let (row, col) = if i < j { (i, j) } else { (j, i) };
        &self.upper_rows[row][col - row - 1]
    }
}

#[allow(non_snake_case)]
#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct RegisterPrecomp<E: Pairing> {
    pub n: usize,
    pub cm_li_g1: Vec<E::G1Affine>,
    pub cm_tau_li_g1: Vec<E::G1Affine>,
    pub cm_li_x_g1: Vec<E::G1Affine>,
    pub cm_tau_li_minus0_g1: Vec<E::G1Affine>,
    pub cm_li_pow_2_minus_li_z_g1: Vec<E::G1Affine>,
    pub cm_li_lj_z_g1: CompactLiLjZPrecomp<E>,
}

#[allow(non_snake_case)]
fn finalize_compact_cm_li_lj_z_g1_from_upper_rows<E: Pairing>(
    upper_rows: Vec<Vec<E::G1Affine>>,
) -> (Vec<E::G1Affine>, CompactLiLjZPrecomp<E>) {
    let n = upper_rows.len();
    let mut diag_sums = vec![E::G1::zero(); n];

    for (i, row) in upper_rows.iter().enumerate() {
        for (offset, commitment) in row.iter().enumerate() {
            let j = i + 1 + offset;
            let commitment_group = commitment.into_group();
            diag_sums[i] += commitment_group.clone();
            diag_sums[j] += commitment_group;
        }
    }

    let diag_commitments: Vec<E::G1Affine> = diag_sums
        .into_iter()
        .map(|sum| (-sum).into_affine())
        .collect();

    (
        diag_commitments,
        CompactLiLjZPrecomp::from_upper_rows(upper_rows),
    )
}

#[allow(non_snake_case)]
fn compute_cm_li_lj_z_g1_parallel_symmetric_from_cm_li_g1<E: Pairing>(
    cm_li_g1: &[E::G1Affine],
) -> (Vec<E::G1Affine>, CompactLiLjZPrecomp<E>) {
    use ark_ff::batch_inversion;
    use ark_poly::{EvaluationDomain, Radix2EvaluationDomain};

    let n = cm_li_g1.len();
    let domain = Radix2EvaluationDomain::<E::ScalarField>::new(n).unwrap();
    let n_scalar = E::ScalarField::from(n as u64);
    let omega_powers: Vec<E::ScalarField> = (0..n).map(|i| domain.element(i)).collect();

    let upper_rows: Vec<Vec<E::G1Affine>> = (0..n)
        .into_par_iter()
        .map(|i| {
            let omega_i = omega_powers[i];
            let js: Vec<usize> = ((i + 1)..n).collect();
            let mut inv_denoms: Vec<E::ScalarField> = js
                .iter()
                .map(|&j| n_scalar * (omega_i - omega_powers[j]))
                .collect();
            batch_inversion(&mut inv_denoms);

            js.into_iter()
                .zip(inv_denoms.into_iter())
                .map(|(j, inv)| {
                    let coeff_i = omega_powers[j] * inv;
                    let coeff_j = -(omega_i * inv);
                    (cm_li_g1[i] * coeff_i + cm_li_g1[j] * coeff_j).into_affine()
                })
                .collect::<Vec<_>>()
        })
        .collect();

    let (diag_commitments, cm_li_lj_z_g1) =
        finalize_compact_cm_li_lj_z_g1_from_upper_rows::<E>(upper_rows);

    (diag_commitments, cm_li_lj_z_g1)
}

#[allow(non_snake_case)]
fn compute_cm_li_lj_z_g1_with_tau_symmetric_from_polys<E: Pairing>(
    srs: &PowersOfTau<E>,
    li_at_tau: &[E::ScalarField],
    zh_at_tau_inv: E::ScalarField,
    _diag_commitments: &[E::G1Affine],
) -> CompactLiLjZPrecomp<E> {
    let n = li_at_tau.len();
    const TARGET_SCALARS_PER_BATCH: usize = 1 << 18;

    let mut upper_rows = Vec::with_capacity(n);
    let mut row_start = 0;
    while row_start < n {
        let mut row_end = row_start;
        let mut batch_scalar_count = 0usize;

        while row_end < n {
            let row_len = n.saturating_sub(row_end + 1);
            if row_len == 0 {
                row_end += 1;
                break;
            }
            if batch_scalar_count > 0 && batch_scalar_count + row_len > TARGET_SCALARS_PER_BATCH {
                break;
            }
            batch_scalar_count += row_len;
            row_end += 1;
            if batch_scalar_count >= TARGET_SCALARS_PER_BATCH {
                break;
            }
        }

        let mut row_lengths = Vec::with_capacity(row_end - row_start);
        let mut batch_scalars = Vec::with_capacity(batch_scalar_count);
        for i in row_start..row_end {
            let row_len = n.saturating_sub(i + 1);
            row_lengths.push(row_len);
            if row_len == 0 {
                continue;
            }

            let li_zh_inv = li_at_tau[i] * zh_at_tau_inv;
            batch_scalars.extend(
                li_at_tau[(i + 1)..]
                    .iter()
                    .map(|li_tau| li_zh_inv * *li_tau),
            );
        }

        let mut batch_points =
            batch_mul_g1_affine::<E>(srs.powers_of_g[0], &batch_scalars).into_iter();
        for row_len in row_lengths {
            upper_rows.push(batch_points.by_ref().take(row_len).collect());
        }
        debug_assert!(batch_points.next().is_none());

        row_start = row_end;
    }

    CompactLiLjZPrecomp::from_upper_rows(upper_rows)
}

#[allow(non_snake_case)]
pub fn precompute_register_hints_with_lagrange_polys<E: Pairing>(
    srs: &PowersOfTau<E>,
    li_polys: &[DensePolynomial<E::ScalarField>],
) -> RegisterPrecomp<E> {
    let n = li_polys.len();

    let cm_li_g1: Vec<E::G1Affine> = li_polys
        .par_iter()
        .map(|poly| kzg_commit::<E>(&srs.powers_of_g, poly))
        .collect();

    let cm_tau_li_g1: Vec<E::G1Affine> = li_polys
        .par_iter()
        .map(|poly| {
            let mut coeffs = Vec::with_capacity(poly.coeffs.len() + 1);
            coeffs.push(E::ScalarField::zero());
            coeffs.extend_from_slice(&poly.coeffs);
            let f = DensePolynomial::from_coefficients_vec(coeffs);
            kzg_commit::<E>(&srs.powers_of_g, &f)
        })
        .collect();

    let cm_li_x_g1: Vec<E::G1Affine> = li_polys
        .par_iter()
        .map(|poly| {
            let f = DensePolynomial::from_coefficients_vec(poly.coeffs[1..].to_vec());
            kzg_commit::<E>(&srs.powers_of_g, &f)
        })
        .collect();

    let cm_x_li_plus_1_minus0_g1: Vec<E::G1Affine> = li_polys
        .par_iter()
        .map(|poly| {
            let mut coeffs = Vec::with_capacity(poly.coeffs.len() + 1);
            coeffs.push(E::ScalarField::zero());
            if !poly.coeffs.is_empty() {
                coeffs.push(E::ScalarField::zero());
                if poly.coeffs.len() > 1 {
                    coeffs.extend_from_slice(&poly.coeffs[1..]);
                }
            }
            let f = DensePolynomial::from_coefficients_vec(coeffs);
            kzg_commit::<E>(&srs.powers_of_g, &f)
        })
        .collect();

    let (cm_liplus1_pow_2_minus_li_z_g1, cm_li_lj_z_g1) =
        compute_cm_li_lj_z_g1_parallel_symmetric_from_cm_li_g1::<E>(&cm_li_g1);

    RegisterPrecomp {
        n,
        cm_li_g1,
        cm_tau_li_g1,
        cm_li_x_g1,
        cm_tau_li_minus0_g1: cm_x_li_plus_1_minus0_g1,
        cm_li_lj_z_g1,
        cm_li_pow_2_minus_li_z_g1: cm_liplus1_pow_2_minus_li_z_g1,
    }
}

#[allow(non_snake_case)]
pub fn precompute_register_hints_with_tau_and_lagrange_polys<E: Pairing>(
    tau: &E::ScalarField,
    srs: &PowersOfTau<E>,
    li_polys: &[DensePolynomial<E::ScalarField>],
    _zh_poly: &DensePolynomial<E::ScalarField>,
) -> RegisterPrecomp<E> {
    let n = li_polys.len();
    let tau_domain = compute_tau_domain_evals::<E::ScalarField>(n, tau);

    let li_at_tau = tau_domain.li_at_tau.clone();

    let cm_li_g1 = batch_mul_g1_affine::<E>(srs.powers_of_g[0], &li_at_tau);

    let cm_tau_li_scalars: Vec<E::ScalarField> =
        li_at_tau.iter().map(|li_tau| *tau * *li_tau).collect();
    let cm_tau_li_g1 = batch_mul_g1_affine::<E>(srs.powers_of_g[0], &cm_tau_li_scalars);

    let cm_li_x_scalars: Vec<E::ScalarField> = li_at_tau
        .iter()
        .map(|li_tau| (*li_tau - tau_domain.n_inv) * tau_domain.tau_inv)
        .collect();
    let cm_li_x_g1 = batch_mul_g1_affine::<E>(srs.powers_of_g[0], &cm_li_x_scalars);

    let cm_tau_li_minus0_scalars: Vec<E::ScalarField> = li_at_tau
        .iter()
        .map(|li_tau| *tau * (*li_tau - tau_domain.n_inv))
        .collect();
    let cm_tau_li_minus0_g1 =
        batch_mul_g1_affine::<E>(srs.powers_of_g[0], &cm_tau_li_minus0_scalars);

    let cm_li_pow_2_scalars: Vec<E::ScalarField> = li_at_tau
        .iter()
        .map(|li_tau| (*li_tau * (*li_tau - E::ScalarField::from(1u64))) * tau_domain.zh_at_tau_inv)
        .collect();
    let cm_li_pow_2_minus_li_z_g1 =
        batch_mul_g1_affine::<E>(srs.powers_of_g[0], &cm_li_pow_2_scalars);

    let cm_li_lj_z_g1 = compute_cm_li_lj_z_g1_with_tau_symmetric_from_polys::<E>(
        srs,
        &li_at_tau,
        tau_domain.zh_at_tau_inv,
        &cm_li_pow_2_minus_li_z_g1,
    );

    RegisterPrecomp {
        n,
        cm_li_g1,
        cm_tau_li_g1,
        cm_li_x_g1,
        cm_tau_li_minus0_g1,
        cm_li_pow_2_minus_li_z_g1,
        cm_li_lj_z_g1,
    }
}

#[allow(non_snake_case)]
pub fn precompute_register_hints_serial<E: Pairing>(
    srs: &PowersOfTau<E>,
    n: usize,
) -> RegisterPrecomp<E> {
    let domain = Radix2EvaluationDomain::<E::ScalarField>::new(n).unwrap();
    let li_polys = compute_all_lagrange_polynomials(domain);

    precompute_register_hints_with_lagrange_polys_serial::<E>(srs, &li_polys)
}

#[allow(non_snake_case)]
pub fn precompute_register_hints_with_lagrange_polys_serial<E: Pairing>(
    srs: &PowersOfTau<E>,
    li_polys: &[DensePolynomial<E::ScalarField>],
) -> RegisterPrecomp<E> {
    let n = li_polys.len();
    let mut cm_li_g1 = Vec::with_capacity(n);
    let mut cm_tau_li_g1 = Vec::with_capacity(n);
    let mut cm_li_x_g1 = Vec::with_capacity(n);
    let mut cm_tau_li_minus0_g1 = Vec::with_capacity(n);

    for poly in li_polys {
        cm_li_g1.push(kzg_commit::<E>(&srs.powers_of_g, poly));

        let mut tau_coeffs = Vec::with_capacity(poly.coeffs.len() + 1);
        tau_coeffs.push(E::ScalarField::zero());
        tau_coeffs.extend_from_slice(&poly.coeffs);
        let tau_poly = DensePolynomial::from_coefficients_vec(tau_coeffs);
        cm_tau_li_g1.push(kzg_commit::<E>(&srs.powers_of_g, &tau_poly));

        let li_x_coeffs = if poly.coeffs.len() > 1 {
            poly.coeffs[1..].to_vec()
        } else {
            Vec::new()
        };
        let li_x_poly = DensePolynomial::from_coefficients_vec(li_x_coeffs);
        cm_li_x_g1.push(kzg_commit::<E>(&srs.powers_of_g, &li_x_poly));

        let mut tau_minus0_coeffs = Vec::with_capacity(poly.coeffs.len() + 1);
        tau_minus0_coeffs.push(E::ScalarField::zero());
        if !poly.coeffs.is_empty() {
            tau_minus0_coeffs.push(E::ScalarField::zero());
            if poly.coeffs.len() > 1 {
                tau_minus0_coeffs.extend_from_slice(&poly.coeffs[1..]);
            }
        }
        let tau_minus0_poly = DensePolynomial::from_coefficients_vec(tau_minus0_coeffs);
        cm_tau_li_minus0_g1.push(kzg_commit::<E>(&srs.powers_of_g, &tau_minus0_poly));
    }

    let (cm_li_pow_2_minus_li_z_g1, cm_li_lj_z_g1) =
        compute_cm_li_lj_z_g1_serial_symmetric_from_cm_li_g1::<E>(&cm_li_g1);

    RegisterPrecomp {
        n,
        cm_li_g1,
        cm_tau_li_g1,
        cm_li_x_g1,
        cm_tau_li_minus0_g1,
        cm_li_pow_2_minus_li_z_g1,
        cm_li_lj_z_g1,
    }
}

#[allow(non_snake_case)]
fn compute_cm_li_lj_z_g1_serial_symmetric_from_cm_li_g1<E: Pairing>(
    cm_li_g1: &[E::G1Affine],
) -> (Vec<E::G1Affine>, CompactLiLjZPrecomp<E>) {
    use ark_ff::batch_inversion;
    use ark_poly::{EvaluationDomain, Radix2EvaluationDomain};

    let n = cm_li_g1.len();
    let domain = Radix2EvaluationDomain::<E::ScalarField>::new(n).unwrap();
    let n_scalar = E::ScalarField::from(n as u64);
    let omega_powers: Vec<E::ScalarField> = (0..n).map(|i| domain.element(i)).collect();

    let mut upper_rows = Vec::with_capacity(n);
    let mut inv_denoms = Vec::with_capacity(n.saturating_sub(1));
    for i in 0..n {
        let omega_i = omega_powers[i];
        let row_len = n.saturating_sub(i + 1);
        inv_denoms.clear();
        inv_denoms.extend((i + 1..n).map(|j| n_scalar * (omega_i - omega_powers[j])));
        batch_inversion(&mut inv_denoms);

        let mut row = Vec::with_capacity(row_len);
        for (offset, inv) in inv_denoms.iter().enumerate() {
            let j = i + 1 + offset;
            let coeff_i = omega_powers[j] * inv.clone();
            let coeff_j = -(omega_i * inv.clone());
            let commitment = (cm_li_g1[i] * coeff_i + cm_li_g1[j] * coeff_j).into_affine();
            row.push(commitment);
        }
        upper_rows.push(row);
    }

    let (diag_commitments, cm_li_lj_z_g1) =
        finalize_compact_cm_li_lj_z_g1_from_upper_rows::<E>(upper_rows);

    (diag_commitments, cm_li_lj_z_g1)
}

#[allow(non_snake_case)]
impl<E: Pairing> BIP<E> {
    pub fn precompute_serial(
        srs: &PowersOfTau<E>,
        N: usize,
        pk: &Vec<PublicKey<E>>,
    ) -> Result<(BIPProveKey<E>, BIPVerifyKey<E>), Error> {
        let n_pk = pk.len();
        assert_eq!(n_pk, N - 1, "pk_list should have N-1 elements");
        let domain = Radix2EvaluationDomain::<E::ScalarField>::new(N).unwrap();
        let lagrange_polynomials = compute_all_lagrange_polynomials(domain);
        Self::precompute_with_domain_serial(pk, srs, &lagrange_polynomials)
    }

    pub fn precompute_with_domain_serial(
        pk: &[PublicKey<E>],
        srs: &PowersOfTau<E>,
        lagrange_polynomials: &Vec<DensePolynomial<E::ScalarField>>,
    ) -> Result<(BIPProveKey<E>, BIPVerifyKey<E>), Error> {
        let N = pk.len() + 1;
        let domain = Radix2EvaluationDomain::<E::ScalarField>::new(N).unwrap();

        let zh_poly = DensePolynomial::from(domain.vanishing_polynomial());
        let cm_ZH_2 = kzg_commit_g2::<E>(&srs.powers_of_h, &zh_poly);

        let cm_sk0 = pk
            .iter()
            .fold(E::G1::zero(), |acc, p| acc + p.sk_li_plus_1.into_group());
        let cm_tau_sk0 = pk.iter().fold(E::G1::zero(), |acc, p| {
            acc + p.sk_tau_li_plus_1.into_group()
        });
        let cm_tau_sk0 = cm_tau_sk0.into_affine();

        let cm_L1 = kzg_commit::<E>(&srs.powers_of_g, &lagrange_polynomials[0]);

        let mut L1_times_tau = lagrange_polynomials[0].clone();
        L1_times_tau.coeffs.insert(0, E::ScalarField::zero());
        let cm_tau_L1 = kzg_commit::<E>(&srs.powers_of_g, &L1_times_tau);

        let mut c1 = Vec::with_capacity(N - 1);
        let mut c2 = Vec::with_capacity(N - 1);
        let mut c3 = Vec::with_capacity(N - 1);
        let mut c4 = Vec::with_capacity(N - 1);

        let L1_minus_L1_0_div_tau =
            DensePolynomial::from_coefficients_vec(lagrange_polynomials[0].coeffs[1..].to_vec());
        let d1 = kzg_commit::<E>(&srs.powers_of_g, &L1_minus_L1_0_div_tau);

        let mut L1_minus_L1_0_times_tau = lagrange_polynomials[0].clone();
        if !L1_minus_L1_0_times_tau.coeffs.is_empty() {
            L1_minus_L1_0_times_tau.coeffs[0] = E::ScalarField::zero();
        }
        L1_minus_L1_0_times_tau
            .coeffs
            .insert(0, E::ScalarField::zero());
        let d2 = kzg_commit::<E>(&srs.powers_of_g, &L1_minus_L1_0_times_tau);

        let L1_sq_minus_L1 =
            &lagrange_polynomials[0] * &lagrange_polynomials[0] - &lagrange_polynomials[0];
        let c3_1 = L1_sq_minus_L1.divide_by_vanishing_poly(domain).0;
        let d3 = kzg_commit::<E>(&srs.powers_of_g, &c3_1);

        let mut c4_1_sum = E::G1::zero();
        for j in 1..N {
            c4_1_sum += pk[j - 1].skj_li_ljplus1_z[0];
        }
        let d4 = c4_1_sum.into_affine();

        for i in 1..N {
            let pk_idx = i - 1;
            c1.push(pk[pk_idx].sk_li_plus_1_x);
            c2.push(pk[pk_idx].sk_x_li_plus_1_minus0);

            let c3_head = pk[pk_idx].sk_liplus1_pow_2_minus_li_z.into_group();
            let mut c4_i_sum = E::G1::zero();
            for j in 1..N {
                if j == i {
                    continue;
                }
                c4_i_sum += pk[j - 1].skj_li_ljplus1_z[i];
            }
            c3.push((c3_head + c4_i_sum).into_affine());

            let L1_Li = &lagrange_polynomials[0] * &lagrange_polynomials[i];
            let L1_Li_div_ZH = L1_Li.divide_by_vanishing_poly(domain).0;
            c4.push(kzg_commit::<E>(&srs.powers_of_g, &L1_Li_div_ZH));
        }

        let cm_li_2: Vec<E::G2Affine> = (0..N)
            .map(|i| kzg_commit_g2::<E>(&srs.powers_of_h, &lagrange_polynomials[i]))
            .collect();

        let verifier_key = BIPVerifyKey {
            cm_sk0: cm_sk0.into_affine(),
            cm_L1,
            cm_ZH_2,
        };

        let prover_key = BIPProveKey {
            n: N,
            cm_sk0: cm_sk0.into_affine(),
            cm_tau_sk0,
            cm_L1,
            cm_tau_L1,
            d1,
            d2,
            d3,
            d4,
            c1,
            c2,
            c3,
            c4,
            cm_li_2,
            vk: verifier_key.clone(),
        };

        Ok((prover_key, verifier_key))
    }
}
