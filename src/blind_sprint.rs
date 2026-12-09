//! Blind SPRINT (B-SPRINT) module for blind threshold Schnorr signatures.
//!
//! Goals of this file:
//! - Keep the idea of the SPRINT-style backend: setup, preprocess, certified slot nonces.
//! - Add a "blind" layer in the online phase: the requester blinds the slot, the committee returns response shares.
//! - The final output is still a standard Schnorr signature `(R*, z)` with the public verification equation:
//!   `zG = R* + eS`.
//!
//! Notes:
//! - This is a simplified research implementation that simulates the flow of the algorithms.
//! - The full consensus/qualification/asynchronous parts are modelled at a minimum level.

use std::collections::{HashMap, HashSet};

use ark_ff::{Field, PrimeField, Zero};
use ark_std::UniformRand;
use rand::rngs::OsRng;
use sha3::{Digest, Sha3_256};

use crate::my_group::MyGroup;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct SlotId {
    /// Row index of the extension matrix (u).
    pub u: usize,
    /// Packed position index within the same row (v).
    pub v: usize,
}

#[derive(Debug, Clone)]
pub struct PreprocessedSlot<G: MyGroup> {
    /// Slot identifier (u,v).
    pub id: SlotId,
    /// Slot id as bytes, used for domain separation when hashing.
    pub sid: Vec<u8>,
    /// Public mitigated nonce: R_bar = R + delta*G.
    pub certified_nonce: G,
    /// Raw nonce R = r*G (kept for debugging/testing).
    pub raw_nonce: G,
    /// One-time-use flag: whether the slot has been consumed.
    pub consumed: bool,
    /// Secret share vector for each party; the secret at 0 is r_{u,v}+delta.
    pub mitigated_nonce_shares: Vec<G::ScalarField>,
}

#[derive(Debug, Clone)]
pub struct PreprocessingState<G: MyGroup> {
    /// Degree of the online response polynomial (d = t + a - 1); at least d+1 shares are needed.
    pub threshold: usize,
    /// Set of qualified parties (simplified: all parties).
    pub qual: Vec<usize>,
    /// Set of parties holding valid data (simplified: all parties).
    pub hold: Vec<usize>,
    /// Mitigation scalar binding the whole batch.
    pub delta: G::ScalarField,
    /// Table of preprocessed slots.
    pub slots: HashMap<SlotId, PreprocessedSlot<G>>,
}

#[derive(Debug, Clone)]
pub struct BlindProof<G: MyGroup> {
    /// Schnorr proof commitment (g^k).
    pub commitment: G,
    /// Schnorr proof response (k + c*alpha).
    pub response: G::ScalarField,
}

#[derive(Debug, Clone)]
pub struct BlindRequest<G: MyGroup> {
    /// Slot requested to be signed.
    pub slot: SlotId,
    /// Blinded nonce point: R* = R_bar + alpha*G.
    pub r_star: G,
    /// Challenge e = H(S,R*,m,cpt).
    pub challenge: G::ScalarField,
    /// Proof of knowledge of alpha.
    pub proof: BlindProof<G>,
}

#[derive(Debug, Clone)]
pub struct ResponseShare<G: MyGroup> {
    /// Index of the party issuing the share.
    pub party_index: usize,
    /// The corresponding slot.
    pub slot: SlotId,
    /// Response share: pi_i = rho_i + e*sigma_i.
    pub value: G::ScalarField,
    /// Challenge tied to the signed request.
    pub challenge: G::ScalarField,
    /// Commitment to rho_i, used to check the share.
    pub commitment: G,
}

pub struct ThresholdSchnorr<G: MyGroup> {
    _phantom: std::marker::PhantomData<G>,
}

impl<G: MyGroup> ThresholdSchnorr<G>
where
    G::ScalarField: PrimeField,
{
    /// Algorithm 1 - Long-term setup.
    ///
    /// Returns:
    /// - `public_key = s*G`
    /// - `shares = F(i)` for i=1..n
    /// - `commitments = shares[i]*G`
    pub fn setup(n: usize, t: usize, a: usize) -> (G, Vec<G::ScalarField>, Vec<G>) {
        // Basic parameter constraints.
        assert!(n > t, "n must be > t");
        assert!(a >= 1, "a must be >= 1");

        // Generate the root secret s.
        let mut rng = OsRng;
        let s = G::ScalarField::rand(&mut rng);

        // Packed sharing of degree d=t+a-1, forcing F(0)=F(-1)=...=s.
        let shares = Self::sample_packed_secret_shares(n, t, a, s, &mut rng);

        // Public commitment for each share.
        let commitments: Vec<G> = shares.iter().map(|&x| G::generator() * x).collect();
        // Global public key.
        let public_key = G::generator() * s;
        (public_key, shares, commitments)
    }

    /// Algorithm 7 - Dynamic/proactive refresh.
    ///
    /// Goals:
    /// - Refresh the committee's shares.
    /// - Keep the public key `S` unchanged.
    /// - Create a new batch of slots to blind-sign as usual.
    pub fn dynamic_refresh(
        n: usize,
        t: usize,
        a: usize,
        b: usize,
        old_shares: &[G::ScalarField],
        public_key: &G,
    ) -> Result<(Vec<G::ScalarField>, Vec<G>, PreprocessingState<G>), String> {
        let min_shares = t + a;
        // At least d+1=t+a old shares are needed to re-interpolate the secret.
        if old_shares.len() < min_shares {
            return Err("need at least t+a old shares for refresh".to_owned());
        }

        // Interpolate the secret at x=0 from the first d+1 shares.
        let old_indices: Vec<usize> = (1..=old_shares.len()).take(min_shares).collect();
        let old_values: Vec<G::ScalarField> = old_shares.iter().copied().take(min_shares).collect();
        let secret = Self::interpolate_at_zero(&old_values, &old_indices)?;

        // Check that the old shares really match the current public key.
        if G::generator() * secret != *public_key {
            return Err("old shares do not match provided public key".to_owned());
        }

        // Regenerate new packed shares with the same secret.
        let mut rng = OsRng;
        let refreshed_shares = Self::sample_packed_secret_shares(n, t, a, secret, &mut rng);
        let refreshed_commitments: Vec<G> = refreshed_shares
            .iter()
            .map(|&x| G::generator() * x)
            .collect();

        // Preprocess a new slot batch for the new epoch.
        let fresh_state = Self::preprocess(n, t, a, b, public_key);
        Ok((refreshed_shares, refreshed_commitments, fresh_state))
    }

    /// Algorithm 2 - Batched preprocessing.
    ///
    /// Produces:
    /// - `delta` binding the batch.
    /// - The set of public slots `R_bar(u,v)`.
    /// - The corresponding secret shares so the committee can answer online.
    pub fn preprocess(
        n: usize,
        t: usize,
        a: usize,
        b: usize,
        public_key: &G,
    ) -> PreprocessingState<G> {
        // Check the input parameters.
        assert!(a >= 1, "a must be >= 1");
        assert!(b >= 1, "b must be >= 1");
        assert!(n > t, "n must be > t");

        // Degree of the nonce polynomial as in the specification.
        let d_prime = t + 2 * a - 2;
        let mut rng = OsRng;

        // Simple model: every party is qualified and holds data.
        let qual: Vec<usize> = (1..=n).collect();
        let hold = qual.clone();

        // Each dealer generates one nonce polynomial H_i.
        let dealer_polys: Vec<Vec<G::ScalarField>> = (0..n)
            .map(|_| {
                (0..=d_prime)
                    .map(|_| G::ScalarField::rand(&mut rng))
                    .collect()
            })
            .collect();

        // Vandermonde-style extension matrix: psi_{i,u} = i^u.
        let psi: Vec<Vec<G::ScalarField>> = (1..=n)
            .map(|i| {
                let x = G::ScalarField::from(i as u64);
                (0..b)
                    .map(|u| Self::pow_scalar(x, u))
                    .collect::<Vec<G::ScalarField>>()
            })
            .collect();

        // H_u = sum_i psi_{i,u} * H_i.
        let derived_polys: Vec<Vec<G::ScalarField>> = (0..b)
            .map(|u| {
                (0..=d_prime)
                    .map(|deg| {
                        (0..n)
                            .map(|i| psi[i][u] * dealer_polys[i][deg])
                            .fold(G::ScalarField::zero(), |acc, x| acc + x)
                    })
                    .collect::<Vec<G::ScalarField>>()
            })
            .collect();

        // Extract the packed nonces at the points 0,-1,...,1-a.
        let mut raw_nonces = vec![vec![G::zero(); a]; b];
        let mut raw_nonce_scalars = vec![vec![G::ScalarField::zero(); a]; b];
        for u in 0..b {
            for v in 0..a {
                // v in [0..a-1] <=> extraction point 0,-1,...,1-a.
                let x = Self::field_from_i64(-(v as i64));
                let r_uv = Self::poly_eval_scalar(&derived_polys[u], &x);
                raw_nonce_scalars[u][v] = r_uv;
                raw_nonces[u][v] = G::generator() * r_uv;
            }
        }

        // Compute delta to bind the whole slot batch to the same public cpt.
        let mut hasher = Sha3_256::new();
        hasher.update(b"BSPRINT:delta:v1");
        hasher.update(public_key.to_bytes());
        for q in &qual {
            hasher.update((*q as u64).to_le_bytes());
        }

        for u in 0..b {
            for v in 0..a {
                let sid = Self::sid_bytes(u, v);
                hasher.update(&sid);
                hasher.update(raw_nonces[u][v].to_bytes());
            }
        }

        // delta is a scalar from a hash.
        let delta = G::ScalarField::from_le_bytes_mod_order(&hasher.finalize());
        let delta_g = G::generator() * delta;

        // Build the list of certified slots R_bar = R + delta*G.
        let mut slots = HashMap::new();
        for u in 0..b {
            for v in 0..a {
                let id = SlotId { u, v };
                let sid = Self::sid_bytes(u, v);
                let raw_nonce = raw_nonces[u][v];
                let certified_nonce = raw_nonce + delta_g;

                // Re-share the slot-local secret: secret = r_{u,v} + delta.
                // This way interpolation in the online phase yields exactly z' as in the specification.
                let slot_secret = raw_nonce_scalars[u][v] + delta;
                let mitigated_nonce_shares =
                    Self::sample_secret_shares(n, t, slot_secret, &mut rng);

                slots.insert(
                    id,
                    PreprocessedSlot {
                        id,
                        sid,
                        certified_nonce,
                        raw_nonce,
                        consumed: false,
                        mitigated_nonce_shares,
                    },
                );
            }
        }

        PreprocessingState {
            threshold: t + a - 1,
            qual,
            hold,
            delta,
            slots,
        }
    }

    /// Algorithm 3 - Blind request on the requester side.
    ///
    /// Creates:
    /// - `R* = R_bar + alpha*G`
    /// - `e = H(S,R*,m,cpt)`
    /// - a proof of knowledge of `alpha` with the relation `R* - R_bar = alpha*G`.
    pub fn blind_request(
        message: &[u8],
        cpt: &[u8],
        slot: &PreprocessedSlot<G>,
        public_key: &G,
    ) -> (BlindRequest<G>, G::ScalarField) {
        // The requester's local blinding secret.
        let mut rng = OsRng;
        let alpha = G::ScalarField::rand(&mut rng);

        // Create the blinded nonce.
        let r_star = slot.certified_nonce + G::generator() * alpha;

        // Create the signing challenge on the hidden message.
        let e = Self::hash_challenge(public_key, &r_star, message, cpt);

        // Sigma proof (Fiat-Shamir): proves knowledge of alpha.
        let k = G::ScalarField::rand(&mut rng);
        let commitment = G::generator() * k;

        let mut hasher = Sha3_256::new();
        hasher.update(b"BSPRINT:proof:v1");
        hasher.update(commitment.to_bytes());
        hasher.update(slot.certified_nonce.to_bytes());
        hasher.update(r_star.to_bytes());
        let c = G::ScalarField::from_le_bytes_mod_order(&hasher.finalize());

        // response = k + c*alpha.
        let response = k + c * alpha;
        (
            BlindRequest {
                slot: slot.id,
                r_star,
                challenge: e,
                proof: BlindProof {
                    commitment,
                    response,
                },
            },
            alpha,
        )
    }

    /// Verify the proof of knowledge of alpha in a blind request.
    pub fn verify_blind_proof(slot: &PreprocessedSlot<G>, request: &BlindRequest<G>) -> bool {
        let mut hasher = Sha3_256::new();
        hasher.update(b"BSPRINT:proof:v1");
        hasher.update(request.proof.commitment.to_bytes());
        hasher.update(slot.certified_nonce.to_bytes());
        hasher.update(request.r_star.to_bytes());
        let c = G::ScalarField::from_le_bytes_mod_order(&hasher.finalize());

        let left = G::generator() * request.proof.response;
        let right = request.proof.commitment + (request.r_star - slot.certified_nonce) * c;
        left == right
    }

    /// Algorithm 4 - The committee creates response shares.
    ///
    /// Main steps:
    /// - Check the proof.
    /// - Check the slot is unused.
    /// - Each party computes `pi_i = rho_i + e*sigma_i`.
    /// - Check the share with the group equation.
    /// - Return the set of valid shares to aggregate.
    pub fn threshold_blind_response(
        state: &PreprocessingState<G>,
        request: &BlindRequest<G>,
        shares: &[G::ScalarField],
        commitments: &[G],
        signing_party_indices: &[usize],
    ) -> Result<Vec<ResponseShare<G>>, String> {
        // Find the slot by request id.
        if signing_party_indices.len() < state.threshold + 1 {
            return Err("not enough signing parties for threshold".to_owned());
        }

        let slot = state
            .slots
            .get(&request.slot)
            .ok_or_else(|| "unknown slot".to_owned())?;

        // Prevent slot reuse.
        if slot.consumed {
            return Err("slot already consumed".to_owned());
        }
        // The requester's proof must be valid.
        if !Self::verify_blind_proof(slot, request) {
            return Err("invalid blind proof".to_owned());
        }

        // Create response shares for the list of selected signers.
        let mut out = Vec::with_capacity(signing_party_indices.len());
        let mut seen = HashSet::new();
        for &party_index in signing_party_indices {
            if !seen.insert(party_index) {
                return Err(format!("duplicate party index {party_index}"));
            }
            // Check the index is within bounds.
            if party_index == 0 || party_index > shares.len() || party_index > commitments.len() {
                return Err(format!("invalid party index {party_index}"));
            }

            // Take the party's nonce share and long-term key share.
            let rho_i = slot.mitigated_nonce_shares[party_index - 1];
            let sigma_i = shares[party_index - 1];

            // Threshold Schnorr response share formula.
            let value = rho_i + request.challenge * sigma_i;

            // Commitment to rho_i to verify the share.
            let commitment = G::generator() * rho_i;
            let lhs = G::generator() * value;
            let rhs = commitment + commitments[party_index - 1] * request.challenge;

            // Check the share is correct before accepting it.
            if lhs != rhs {
                return Err(format!("share check failed for party {party_index}"));
            }

            out.push(ResponseShare {
                party_index,
                slot: request.slot,
                value,
                challenge: request.challenge,
                commitment,
            });
        }

        Ok(out)
    }

    /// Algorithm 5 - Aggregate + unblind at the requester.
    pub fn aggregate_and_unblind(
        state: &mut PreprocessingState<G>,
        request: &BlindRequest<G>,
        response_shares: &[ResponseShare<G>],
        alpha: &G::ScalarField,
    ) -> Result<(G, G::ScalarField), String> {
        if response_shares.len() < state.threshold + 1 {
            return Err("not enough response shares for threshold".to_owned());
        }

        let slot = state
            .slots
            .get_mut(&request.slot)
            .ok_or_else(|| "unknown slot".to_owned())?;
        if slot.consumed {
            return Err("slot already consumed".to_owned());
        }

        let mut seen = HashSet::new();
        for share in response_shares {
            if share.slot != request.slot {
                return Err("response share slot mismatch".to_owned());
            }
            if share.challenge != request.challenge {
                return Err("response share challenge mismatch".to_owned());
            }
            if !seen.insert(share.party_index) {
                return Err(format!(
                    "duplicate response share index {}",
                    share.party_index
                ));
            }
        }

        // Collect the interpolation points.
        let values: Vec<G::ScalarField> = response_shares.iter().map(|s| s.value).collect();
        let indices: Vec<usize> = response_shares.iter().map(|s| s.party_index).collect();

        // Interpolate at 0 to get z' = r + delta + e*s.
        let z_prime = Self::interpolate_at_zero(&values, &indices)?;

        // Unblind: z = z' + alpha.
        let z = z_prime + *alpha;
        slot.consumed = true;
        Ok((request.r_star, z))
    }

    /// Algorithm 6 - Public verification of a standard Schnorr signature.
    pub fn verify(
        public_key: &G,
        message: &[u8],
        cpt: &[u8],
        signature: &(G, G::ScalarField),
    ) -> bool {
        let (r_star, z) = signature;
        // Recompute the challenge from public data.
        let e = Self::hash_challenge(public_key, r_star, message, cpt);
        // Check the standard Schnorr equation.
        let left = G::generator() * *z;
        let right = *r_star + *public_key * e;
        left == right
    }

    /// Challenge hash used for online signing.
    fn hash_challenge(
        public_key: &G,
        r_star: &G,
        message: &[u8],
        cpt: &[u8],
    ) -> G::ScalarField {
        let mut hasher = Sha3_256::new();
        hasher.update(b"BSPRINT:challenge:v1");
        hasher.update(public_key.to_bytes());
        hasher.update(r_star.to_bytes());
        hasher.update(message);
        hasher.update(cpt);
        G::ScalarField::from_le_bytes_mod_order(&hasher.finalize())
    }

    /// Create the sid bytes for a slot.
    fn sid_bytes(u: usize, v: usize) -> Vec<u8> {
        format!("sid:{u}:{v}").into_bytes()
    }

    /// Convert an i64 to a field element, supporting negative numbers.
    fn field_from_i64(x: i64) -> G::ScalarField {
        if x >= 0 {
            G::ScalarField::from(x as u64)
        } else {
            -G::ScalarField::from((-x) as u64)
        }
    }

    /// Scalar exponentiation x^exp (simple version).
    fn pow_scalar(x: G::ScalarField, exp: usize) -> G::ScalarField {
        if exp == 0 {
            return G::ScalarField::from(1u64);
        }
        let mut out = G::ScalarField::from(1u64);
        for _ in 0..exp {
            out *= x;
        }
        out
    }

    /// Evaluate a scalar-coefficient polynomial at the point x using Horner's rule.
    fn poly_eval_scalar(coeffs: &[G::ScalarField], x: &G::ScalarField) -> G::ScalarField {
        coeffs
            .iter()
            .rev()
            .fold(G::ScalarField::zero(), |acc, c| acc * *x + *c)
    }

    /// Build the polynomial whose roots are exactly `roots`.
    fn poly_with_roots(roots: &[G::ScalarField]) -> Vec<G::ScalarField> {
        let mut poly = vec![G::ScalarField::from(1u64)];
        for &r in roots {
            let factor = vec![-r, G::ScalarField::from(1u64)];
            poly = Self::poly_mul(&poly, &factor);
        }
        poly
    }

    /// Multiply two scalar-coefficient polynomials.
    fn poly_mul(a: &[G::ScalarField], b: &[G::ScalarField]) -> Vec<G::ScalarField> {
        if a.is_empty() || b.is_empty() {
            return vec![];
        }
        let mut out = vec![G::ScalarField::zero(); a.len() + b.len() - 1];
        for (i, ai) in a.iter().enumerate() {
            for (j, bj) in b.iter().enumerate() {
                out[i + j] += *ai * *bj;
            }
        }
        out
    }

    /// Shamir secret sharing of degree `degree`.
    ///
    /// `coeffs[0] = secret`, the remaining coefficients are random.
    fn sample_secret_shares<R: rand::Rng + ?Sized>(
        n: usize,
        degree: usize,
        secret: G::ScalarField,
        rng: &mut R,
    ) -> Vec<G::ScalarField> {
        let mut coeffs = vec![G::ScalarField::zero(); degree + 1];
        coeffs[0] = secret;
        for c in coeffs.iter_mut().skip(1) {
            *c = G::ScalarField::rand(rng);
        }
        (1..=n)
            .map(|i| Self::poly_eval_scalar(&coeffs, &G::ScalarField::from(i as u64)))
            .collect()
    }

    /// Packed secret sharing such that F(0)=F(-1)=...=F(1-a)=secret.
    ///
    /// Construction:
    /// `F(x) = secret + Z(x)W(x)` where `Z` vanishes on the packed points.
    fn sample_packed_secret_shares<R: rand::Rng + ?Sized>(
        n: usize,
        t: usize,
        a: usize,
        secret: G::ScalarField,
        rng: &mut R,
    ) -> Vec<G::ScalarField> {
        let d = t + a - 1;
        let mut coeffs = vec![G::ScalarField::zero(); d + 1];
        coeffs[0] = secret;

        // Enforce the packed constraint with the secret + Z*W technique.
        if d + 1 > a {
            let packed_points: Vec<G::ScalarField> =
                (0..a).map(|k| Self::field_from_i64(-(k as i64))).collect();
            let z_poly = Self::poly_with_roots(&packed_points);
            let w_deg = d.saturating_sub(a);
            let w_coeffs: Vec<G::ScalarField> =
                (0..=w_deg).map(|_| G::ScalarField::rand(rng)).collect();
            let zw = Self::poly_mul(&z_poly, &w_coeffs);
            for (i, c) in zw.into_iter().enumerate().take(d + 1) {
                coeffs[i] += c;
            }
        }

        (1..=n)
            .map(|i| Self::poly_eval_scalar(&coeffs, &G::ScalarField::from(i as u64)))
            .collect()
    }

    /// Lagrange interpolation at x=0.
    ///
    /// Used to recover the secret (the constant term) from shares.
    fn interpolate_at_zero(
        values: &[G::ScalarField],
        indices: &[usize],
    ) -> Result<G::ScalarField, String> {
        if values.len() != indices.len() {
            return Err("values and indices must have same length".to_owned());
        }

        // Sum formula L_i(0) * y_i.
        let mut result = G::ScalarField::zero();

        for i in 0..values.len() {
            let x_i = G::ScalarField::from(indices[i] as u64);
            let mut lambda_i = G::ScalarField::from(1u64);

            for (j, idx_j) in indices.iter().enumerate() {
                if i == j {
                    continue;
                }
                let x_j = G::ScalarField::from(*idx_j as u64);
                let numerator = -x_j;
                let denominator = x_i - x_j;
                // Same index => denominator = 0 => cannot interpolate.
                let inv = denominator
                    .inverse()
                    .ok_or_else(|| "duplicate interpolation indices".to_owned())?;
                lambda_i *= numerator * inv;
            }

            result += values[i] * lambda_i;
        }

        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type G = ark_ed25519::EdwardsProjective;

    #[test]
    fn blind_sprint_end_to_end() {
        let n = 5;
        let t = 2;
        let a = 2;
        let b = 2;

        let (public_key, shares, commitments) = ThresholdSchnorr::<G>::setup(n, t, a);
        let mut state = ThresholdSchnorr::<G>::preprocess(n, t, a, b, &public_key);

        let slot_id = SlotId { u: 0, v: 0 };
        let slot = state.slots.get(&slot_id).unwrap().clone();

        let message = b"blind sprint message";
        let cpt = b"cpt:v1";
        let (request, alpha) =
            ThresholdSchnorr::<G>::blind_request(message, cpt, &slot, &public_key);
        let signers: Vec<usize> = (1..=(state.threshold + 1)).collect();

        let shares_out = ThresholdSchnorr::<G>::threshold_blind_response(
            &state,
            &request,
            &shares,
            &commitments,
            &signers,
        )
        .unwrap();

        let sig =
            ThresholdSchnorr::<G>::aggregate_and_unblind(&mut state, &request, &shares_out, &alpha)
                .unwrap();

        assert!(ThresholdSchnorr::<G>::verify(
            &public_key,
            message,
            cpt,
            &sig,
        ));

        assert!(ThresholdSchnorr::<G>::threshold_blind_response(
            &state,
            &request,
            &shares,
            &commitments,
            &signers,
        )
        .is_err());
    }

    #[test]
    fn blind_sprint_dynamic_refresh_keeps_public_key() {
        let n = 5;
        let t = 2;
        let a = 2;
        let b = 2;

        let (public_key, shares, _commitments) = ThresholdSchnorr::<G>::setup(n, t, a);
        let (new_shares, new_commitments, mut state) =
            ThresholdSchnorr::<G>::dynamic_refresh(n, t, a, b, &shares, &public_key).unwrap();

        let slot_id = SlotId { u: 1, v: 1 };
        let slot = state.slots.get(&slot_id).unwrap().clone();
        let message = b"epoch 2";
        let cpt = b"cpt:refresh";

        let (request, alpha) =
            ThresholdSchnorr::<G>::blind_request(message, cpt, &slot, &public_key);
        let signers: Vec<usize> = (1..=(state.threshold + 1)).collect();
        let resp = ThresholdSchnorr::<G>::threshold_blind_response(
            &state,
            &request,
            &new_shares,
            &new_commitments,
            &signers,
        )
        .unwrap();
        let sig = ThresholdSchnorr::<G>::aggregate_and_unblind(&mut state, &request, &resp, &alpha)
            .unwrap();

        assert!(ThresholdSchnorr::<G>::verify(
            &public_key,
            message,
            cpt,
            &sig,
        ));
    }
}
