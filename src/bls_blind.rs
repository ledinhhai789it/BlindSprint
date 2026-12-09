//! Baseline: threshold blind BLS signatures (Boldyreva) on BLS12-381, signatures in G1.
//! Used only to measure computation cost. Hashing into G1 is by try-and-increment, then clearing the cofactor.

use ark_bls12_381::{Bls12_381, Fq, Fr, G1Affine, G1Projective, G2Affine, G2Projective};
use ark_ec::{pairing::Pairing, AffineRepr, CurveGroup, Group, VariableBaseMSM};
use ark_ff::{Field, One, PrimeField, Zero};
use ark_std::UniformRand;
use rand::rngs::OsRng;
use sha3::{Digest, Sha3_512};

pub struct Keys {
    pub pk: G2Affine,
    pub pks: Vec<G2Affine>,
    pub sks: Vec<Fr>,
}

/// Share a degree-t key among n members.
pub fn keygen(n: usize, t: usize) -> Keys {
    let f: Vec<Fr> = (0..=t).map(|_| Fr::rand(&mut OsRng)).collect();
    let eval = |x: u64| f.iter().rev().fold(Fr::zero(), |acc, c| acc * Fr::from(x) + c);
    let sks: Vec<Fr> = (1..=n as u64).map(eval).collect();
    let g2 = G2Projective::generator();
    Keys {
        pk: (g2 * f[0]).into_affine(),
        pks: sks.iter().map(|s| (g2 * s).into_affine()).collect(),
        sks,
    }
}

pub fn hash_to_g1(msg: &[u8]) -> G1Affine {
    for ctr in 0u32.. {
        let mut h = Sha3_512::new();
        h.update(b"BLS/h2c");
        h.update(ctr.to_le_bytes());
        h.update(msg);
        let d = h.finalize();
        let x = Fq::from_le_bytes_mod_order(&d);
        if let Some(p) = G1Affine::get_point_from_x_unchecked(x, d[0] & 1 == 1) {
            let q = p.mul_by_cofactor();
            if !q.is_zero() {
                return q;
            }
        }
    }
    unreachable!()
}

/// Requester: (the blinded message, the blinding factor).
pub fn blind(msg: &[u8]) -> (G1Affine, Fr) {
    let r = Fr::rand(&mut OsRng);
    ((hash_to_g1(msg) * r).into_affine(), r)
}

/// One member: check the request's subgroup membership, then multiply by the key share.
pub fn member_sign(sk: &Fr, blinded: &G1Affine) -> G1Affine {
    assert!(blinded.is_in_correct_subgroup_assuming_on_curve());
    (*blinded * sk).into_affine()
}

fn lagrange_at_zero(m: usize) -> Vec<Fr> {
    (1..=m as u64)
        .map(|j| {
            let (mut num, mut den) = (Fr::one(), Fr::one());
            for k in (1..=m as u64).filter(|&k| k != j) {
                num *= Fr::from(k);
                den *= Fr::from(k) - Fr::from(j);
            }
            num * den.inverse().expect("distinct")
        })
        .collect()
}

/// Batch-check t+1 shares (indices 1..t+1), interpolate and unblind.
pub fn combine(keys: &Keys, blinded: &G1Affine, partials: &[G1Affine], r: Fr) -> Option<G1Affine> {
    let m = partials.len();
    let w: Vec<Fr> = (0..m).map(|_| Fr::rand(&mut OsRng)).collect();
    let lhs = G1Projective::msm(partials, &w).ok()?;
    let rhs = G2Projective::msm(&keys.pks[..m], &w).ok()?;
    let check = Bls12_381::multi_pairing(
        [lhs.into_affine(), (-blinded.into_group()).into_affine()],
        [G2Affine::generator(), rhs.into_affine()],
    );
    if !check.is_zero() {
        return None;
    }
    let s = G1Projective::msm(partials, &lagrange_at_zero(m)).ok()?;
    Some((s * r.inverse()?).into_affine())
}

pub fn verify(pk: &G2Affine, msg: &[u8], sig: &G1Affine) -> bool {
    Bls12_381::multi_pairing(
        [*sig, (-hash_to_g1(msg).into_group()).into_affine()],
        [G2Affine::generator(), *pk],
    )
    .is_zero()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signs_and_verifies() {
        let k = keygen(7, 2);
        let (bm, r) = blind(b"m");
        let parts: Vec<G1Affine> = (0..3).map(|i| member_sign(&k.sks[i], &bm)).collect();
        let sig = combine(&k, &bm, &parts, r).unwrap();
        assert!(verify(&k.pk, b"m", &sig));
        assert!(!verify(&k.pk, b"m2", &sig));
        let mut bad = parts.clone();
        bad[1] = parts[0];
        assert!(combine(&k, &bm, &bad, r).is_none());
    }
}
