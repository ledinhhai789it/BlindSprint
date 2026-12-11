//! MBTS: high-throughput message-blind threshold signatures, ROS-resistant, on a SPRINT-style packed framework.
//!
//! This module implements the algorithms of the paper:
//! - Preprocessing Pi_pre: sharing with hiding commitments, after which each member publishes
//!   points (P, Q) with one Fiat-Shamir proof batched over the whole lot. Every challenge hash
//!   also covers the digest of QUAL and the commitments (strong Fiat-Shamir).
//! - Signing: the requester sends e* = beta*e; the committee opens (T, W), then returns one share for a slots.
//! - Extended verification: y* != 0 and z*G + y**h = R* + e*y**S.
//! - Public tracing (Judge).
//!
//! Limits of this research implementation:
//! - Verifiable sharing (F_deal) is only replaced by sending shares directly plus a batched check;
//!   there is no encryption and no PVSS proof.
//! - Agreement on the dealer set (F_acs) and on the row (F_agr) is not implemented;
//!   there is no network. Every measurement is computation time.
//! - No side-channel protection.

use ark_ec::{AffineRepr, CurveGroup, VariableBaseMSM};
use ark_ed25519::{EdwardsAffine, EdwardsProjective, Fr};
use ark_ff::{batch_inversion, Field, One, PrimeField, Zero};
use ark_serialize::CanonicalSerialize;
use ark_std::UniformRand;
use rand::rngs::OsRng;
use sha3::{Digest, Sha3_512};

use crate::group_polynomial::DenseGroupPolynomial;
use crate::my_group::MyGroup;
use crate::vandermonde::small_vandermonde_left_multiply;

pub type G = EdwardsProjective;

// ---------------------------------------------------------------- utilities

fn gen() -> G {
    <G as MyGroup>::generator()
}

fn ser<T: CanonicalSerialize>(x: &T, out: &mut Vec<u8>) {
    x.serialize_compressed(out).expect("serialize");
}

fn hash_scalar(tag: &str, data: &[u8]) -> Fr {
    let mut h = Sha3_512::new();
    h.update((tag.len() as u64).to_le_bytes());
    h.update(tag.as_bytes());
    h.update(data);
    Fr::from_le_bytes_mod_order(&h.finalize())
}

fn hash_nonzero(tag: &str, data: &[u8]) -> Fr {
    let mut d = data.to_vec();
    loop {
        let x = hash_scalar(tag, &d);
        if !x.is_zero() {
            return x;
        }
        d.push(0);
    }
}

/// A generator nobody knows the logarithm of (try-and-increment, then clear the cofactor).
pub fn hash_to_group(tag: &str) -> G {
    for ctr in 0u32.. {
        let mut h = Sha3_512::new();
        h.update(tag.as_bytes());
        h.update(ctr.to_le_bytes());
        let digest = h.finalize();
        if let Some(p) = EdwardsAffine::from_random_bytes(&digest[..32]) {
            let q = p.mul_by_cofactor_to_group();
            if !q.is_zero() {
                return q;
            }
        }
    }
    unreachable!()
}

fn rand_scalar() -> Fr {
    Fr::rand(&mut OsRng)
}

fn rand_nonzero() -> Fr {
    loop {
        let x = rand_scalar();
        if !x.is_zero() {
            return x;
        }
    }
}

fn rand_poly(deg: usize) -> Vec<Fr> {
    (0..=deg).map(|_| rand_scalar()).collect()
}

pub fn fi(x: i64) -> Fr {
    if x >= 0 {
        Fr::from(x as u64)
    } else {
        -Fr::from((-x) as u64)
    }
}

pub fn poly_eval(c: &[Fr], x: Fr) -> Fr {
    c.iter().rev().fold(Fr::zero(), |acc, k| acc * x + k)
}

/// Uniform polynomial of degree <= deg taking the same value s at the packing points 0,-1,...,1-a.
fn packed_constant_poly(deg: usize, a: usize, s: Fr) -> Vec<Fr> {
    let mut z = vec![Fr::one()];
    for v in 0..a {
        let root = fi(-(v as i64));
        let mut nx = vec![Fr::zero(); z.len() + 1];
        for (k, c) in z.iter().enumerate() {
            nx[k + 1] += c;
            nx[k] -= *c * root;
        }
        z = nx;
    }
    let r = rand_poly(deg - a);
    let mut out = vec![Fr::zero(); deg + 1];
    out[0] = s;
    for (i, zi) in z.iter().enumerate() {
        for (j, rj) in r.iter().enumerate() {
            out[i + j] += *zi * rj;
        }
    }
    out
}

/// Lagrange coefficients on a fixed set of nodes.
pub struct Lagrange {
    nodes: Vec<Fr>,
    weights: Vec<Fr>,
}

impl Lagrange {
    pub fn new(nodes: &[i64]) -> Self {
        let nodes: Vec<Fr> = nodes.iter().map(|&x| fi(x)).collect();
        let mut weights: Vec<Fr> = nodes
            .iter()
            .enumerate()
            .map(|(j, xj)| {
                nodes
                    .iter()
                    .enumerate()
                    .filter(|(k, _)| *k != j)
                    .fold(Fr::one(), |acc, (_, xk)| acc * (*xj - xk))
            })
            .collect();
        batch_inversion(&mut weights);
        Lagrange { nodes, weights }
    }

    pub fn at(&self, x: i64) -> Vec<Fr> {
        let x = fi(x);
        let m = self.nodes.len();
        let mut pre = vec![Fr::one(); m + 1];
        for k in 0..m {
            pre[k + 1] = pre[k] * (x - self.nodes[k]);
        }
        let mut suf = Fr::one();
        let mut out = vec![Fr::zero(); m];
        for j in (0..m).rev() {
            out[j] = pre[j] * suf * self.weights[j];
            suf *= x - self.nodes[j];
        }
        out
    }
}

fn dot(l: &[Fr], v: &[Fr]) -> Fr {
    l.iter().zip(v).map(|(a, b)| *a * b).sum()
}

fn msm(points: &[G], scalars: &[Fr]) -> G {
    let aff = G::normalize_batch(points);
    G::msm(&aff, scalars).expect("msm")
}

// ---------------------------------------------------------------- parameters

#[derive(Clone, Copy, Debug)]
pub struct Params {
    pub n: usize,
    pub t: usize,
    pub a: usize,
}

impl Params {
    pub fn new(n: usize, t: usize, a: usize) -> Self {
        assert!(a >= 1 && t >= 1 && n >= 3 * t + 2 * a - 1, "n >= 3t+2a-1");
        Params { n, t, a }
    }
    pub fn d(&self) -> usize {
        self.t + self.a - 1
    }
    pub fn dp(&self) -> usize {
        self.t + 2 * self.a - 2
    }
    pub fn qual(&self) -> usize {
        self.n - self.t
    }
    pub fn b(&self) -> usize {
        self.n - 2 * self.t
    }
}

#[derive(Clone, Copy)]
pub struct Bases {
    pub h: G,
    pub g2: G,
    pub g3: G,
    pub g4: G,
}

impl Bases {
    pub fn new() -> Self {
        Bases {
            h: hash_to_group("MBTS/h"),
            g2: hash_to_group("MBTS/g2"),
            g3: hash_to_group("MBTS/g3"),
            g4: hash_to_group("MBTS/g4"),
        }
    }
}

impl Default for Bases {
    fn default() -> Self {
        Self::new()
    }
}

// ---------------------------------------------------------------- identity signature

#[derive(Clone)]
pub struct IdKey {
    sk: Fr,
    pub pk: G,
}

#[derive(Clone, Copy)]
pub struct IdSig {
    r: G,
    s: Fr,
}

impl IdKey {
    pub fn gen() -> Self {
        let sk = rand_scalar();
        IdKey { sk, pk: gen() * sk }
    }
    pub fn sign(&self, msg: &[u8]) -> IdSig {
        let k = rand_scalar();
        let r = gen() * k;
        let c = id_challenge(&self.pk, &r, msg);
        IdSig { r, s: k + c * self.sk }
    }
}

fn id_challenge(pk: &G, r: &G, msg: &[u8]) -> Fr {
    let mut d = Vec::new();
    ser(pk, &mut d);
    ser(r, &mut d);
    d.extend_from_slice(msg);
    hash_scalar("MBTS/id", &d)
}

pub fn id_verify(pk: &G, msg: &[u8], sig: &IdSig) -> bool {
    gen() * sig.s == sig.r + *pk * id_challenge(pk, &sig.r, msg)
}

// ---------------------------------------------------------------- F_deal (replacement)

/// The private share of one member in one lot dealing.
#[derive(Clone, Copy)]
pub struct Share {
    pub h: Fr,
    pub uh: Fr,
    pub t: Fr,
    pub w: Fr,
    pub u: Fr,
}

pub struct Dealing {
    pub eh: Vec<G>,
    pub etw: Vec<G>,
    pub shares: Vec<Share>,
}

pub fn deal(p: &Params, bs: &Bases) -> Dealing {
    let dp = p.dp();
    let (h, uh, t, w, u) = (rand_poly(dp), rand_poly(dp), rand_poly(dp), rand_poly(dp), rand_poly(dp));
    let eh = (0..=dp).map(|k| bs.g2 * h[k] + bs.g4 * uh[k]).collect();
    let etw = (0..=dp).map(|k| bs.g2 * t[k] + bs.g3 * w[k] + bs.g4 * u[k]).collect();
    let shares = (1..=p.n as i64)
        .map(|j| {
            let x = fi(j);
            Share { h: poly_eval(&h, x), uh: poly_eval(&uh, x), t: poly_eval(&t, x), w: poly_eval(&w, x), u: poly_eval(&u, x) }
        })
        .collect();
    Dealing { eh, etw, shares }
}

/// Member j checks the shares of every qualified dealer in one batch with a single MSM.
pub fn check_dealings(p: &Params, bs: &Bases, dealings: &[Dealing], j: usize) -> bool {
    let x = fi(j as i64);
    let mut pows = vec![Fr::one(); p.dp() + 1];
    for k in 1..=p.dp() {
        pows[k] = pows[k - 1] * x;
    }
    let mut pts = Vec::new();
    let mut scs = Vec::new();
    let (mut s2, mut s3, mut s4) = (Fr::zero(), Fr::zero(), Fr::zero());
    for d in dealings {
        let g1 = rand_scalar();
        let g2 = rand_scalar();
        let s = d.shares[j - 1];
        s2 += g1 * s.h + g2 * s.t;
        s3 += g2 * s.w;
        s4 += g1 * s.uh + g2 * s.u;
        for k in 0..=p.dp() {
            pts.push(d.eh[k]);
            scs.push(g1 * pows[k]);
            pts.push(d.etw[k]);
            scs.push(g2 * pows[k]);
        }
    }
    pts.extend_from_slice(&[bs.g2, bs.g3, bs.g4]);
    scs.extend_from_slice(&[-s2, -s3, -s4]);
    msm(&pts, &scs).is_zero()
}

/// Super-invertible (Vandermonde) matrix of the SPRINT framework: any b rows are linearly independent;
/// psi_{i,u} = point_i^u, exactly the matrix that
/// `small_vandermonde_left_multiply` uses to mix shares.
fn psi_matrix(m: usize, b: usize) -> Vec<Vec<Fr>> {
    let zero_i = ((m - 1) / 2) as i64;
    (0..m)
        .map(|i| {
            let x = fi(i as i64 - zero_i);
            let mut row = vec![Fr::one(); b];
            for u in 1..b {
                row[u] = row[u - 1] * x;
            }
            row
        })
        .collect()
}

/// Digest of (sid, QUAL, all coefficient commitments). Computed once per lot.
pub fn lot_digest(sid: &[u8], dealings: &[Dealing]) -> Vec<u8> {
    let pts: Vec<G> = dealings.iter().flat_map(|d| d.eh.iter().chain(&d.etw).copied()).collect();
    let mut data = Vec::with_capacity(32 * pts.len() + 64);
    data.extend_from_slice(&(sid.len() as u64).to_le_bytes());
    data.extend_from_slice(sid);
    data.extend_from_slice(&(dealings.len() as u64).to_le_bytes());
    for x in G::normalize_batch(&pts) {
        ser(&x, &mut data);
    }
    let mut h = Sha3_512::new();
    h.update(b"MBTS/lot-digest");
    h.update(&data);
    h.finalize().to_vec()
}

pub fn aggregate_shares(p: &Params, dealings: &[Dealing], j: usize) -> Vec<Share> {
    let b = p.b();
    let part = |f: &dyn Fn(&Share) -> Fr| -> Vec<Fr> {
        let col: Vec<Fr> = dealings.iter().map(|d| f(&d.shares[j - 1])).collect();
        small_vandermonde_left_multiply::<Fr, Fr>(&col, b)
    };
    let (h, uh, t, w, u) = (part(&|s| s.h), part(&|s| s.uh), part(&|s| s.t), part(&|s| s.w), part(&|s| s.u));
    (0..b).map(|r| Share { h: h[r], uh: uh[r], t: t[r], w: w[r], u: u[r] }).collect()
}

// ---------------------------------------------------------------- point publication + proof

#[derive(Clone)]
pub struct PointMsg {
    pub j: usize,
    pub p: Vec<G>,
    pub q: Vec<G>,
    pub a: [G; 4],
    pub z: [Fr; 5],
    pub sig: IdSig,
}

/// The signed content of a point message; `seed` already binds (digest, j, all points).
fn point_bytes(seed: &Fr, a: &[G; 4], z: &[Fr; 5]) -> Vec<u8> {
    let mut d = b"point".to_vec();
    ser(seed, &mut d);
    for x in G::normalize_batch(a) {
        ser(&x, &mut d);
    }
    for x in z {
        ser(x, &mut d);
    }
    d
}

/// The seed binding (digest, j, all points) and the batching coefficients zeta_u derived from it.
fn batch_coeffs(digest: &[u8], j: usize, p: &[G], q: &[G]) -> (Fr, Vec<Fr>) {
    let mut d = digest.to_vec();
    d.extend_from_slice(&(j as u64).to_le_bytes());
    let pts: Vec<G> = p.iter().chain(q).copied().collect();
    for x in G::normalize_batch(&pts) {
        ser(&x, &mut d);
    }
    let seed = hash_scalar("MBTS/pt-seed", &d);
    let zeta = (0..p.len())
        .map(|u| {
            let mut e = Vec::new();
            ser(&seed, &mut e);
            e.extend_from_slice(&(u as u64).to_le_bytes());
            hash_scalar("MBTS/pt-zeta", &e)
        })
        .collect();
    (seed, zeta)
}

/// The statement is fully determined by the seed, so hashing (seed, A) is enough.
fn proof_challenge(seed: &Fr, a: &[G; 4]) -> Fr {
    let mut d = Vec::new();
    ser(seed, &mut d);
    for x in G::normalize_batch(a) {
        ser(&x, &mut d);
    }
    hash_scalar("MBTS/pt-chal", &d)
}

pub fn publish_points(bs: &Bases, id: &IdKey, digest: &[u8], j: usize, sh: &[Share]) -> PointMsg {
    let pp: Vec<G> = sh.iter().map(|s| gen() * s.h).collect();
    let qq: Vec<G> = sh.iter().map(|s| gen() * s.t + bs.h * s.w).collect();
    let (seed, zeta) = batch_coeffs(digest, j, &pp, &qq);
    let comb = |f: &dyn Fn(&Share) -> Fr| -> Fr { sh.iter().zip(&zeta).map(|(s, r)| f(s) * r).sum() };
    let x = [comb(&|s| s.h), comb(&|s| s.uh), comb(&|s| s.t), comb(&|s| s.w), comb(&|s| s.u)];
    let k: Vec<Fr> = (0..5).map(|_| rand_scalar()).collect();
    let a = [
        bs.g2 * k[0] + bs.g4 * k[1],
        gen() * k[0],
        bs.g2 * k[2] + bs.g3 * k[3] + bs.g4 * k[4],
        gen() * k[2] + bs.h * k[3],
    ];
    let c = proof_challenge(&seed, &a);
    let mut z = [Fr::zero(); 5];
    for i in 0..5 {
        z[i] = k[i] + c * x[i];
    }
    let sig = id.sign(&point_bytes(&seed, &a, &z));
    PointMsg { j, p: pp, q: qq, a, z, sig }
}

/// Batch-checks many point messages with ONE MSM, computed directly on the dealers' commitments
/// so no commitment mixing in the group is needed. Soundness error 1/p.
pub fn verify_points_batch(p: &Params, bs: &Bases, ids: &[IdKey], digest: &[u8], dealings: &[Dealing], msgs: &[&PointMsg]) -> bool {
    let (b, dp, m) = (p.b(), p.dp(), dealings.len());
    if msgs.iter().any(|x| x.p.len() != b || x.q.len() != b || x.j == 0 || x.j > p.n) {
        return false;
    }
    let psi = psi_matrix(m, b);
    let mut ch = vec![Fr::zero(); m * (dp + 1)];
    let mut ctw = vec![Fr::zero(); m * (dp + 1)];
    let (mut sg, mut sh_, mut s2, mut s3, mut s4) = (Fr::zero(), Fr::zero(), Fr::zero(), Fr::zero(), Fr::zero());
    let mut pts = Vec::new();
    let mut scs = Vec::new();
    for msg in msgs {
        let (seed, zeta) = batch_coeffs(digest, msg.j, &msg.p, &msg.q);
        let c = proof_challenge(&seed, &msg.a);
        push_sig(&ids[msg.j - 1].pk, &point_bytes(&seed, &msg.a, &msg.z), &msg.sig, &mut pts, &mut scs, &mut sg);
        let w: [Fr; 4] = [rand_scalar(), rand_scalar(), rand_scalar(), rand_scalar()];
        let z = &msg.z;
        s2 += w[0] * z[0] + w[2] * z[2];
        s3 += w[2] * z[3];
        s4 += w[0] * z[1] + w[2] * z[4];
        sg += w[1] * z[0] + w[3] * z[2];
        sh_ += w[3] * z[3];
        for i in 0..4 {
            pts.push(msg.a[i]);
            scs.push(-w[i]);
        }
        let (cp, cq) = (-w[1] * c, -w[3] * c);
        for u in 0..b {
            pts.push(msg.p[u]);
            scs.push(cp * zeta[u]);
            pts.push(msg.q[u]);
            scs.push(cq * zeta[u]);
        }
        let x = fi(msg.j as i64);
        for i in 0..m {
            let s = dot(&psi[i], &zeta);
            let mut th = -w[0] * c * s;
            let mut tt = -w[2] * c * s;
            for k in 0..=dp {
                ch[i * (dp + 1) + k] += th;
                ctw[i * (dp + 1) + k] += tt;
                th *= x;
                tt *= x;
            }
        }
    }
    for (i, d) in dealings.iter().enumerate() {
        for k in 0..=dp {
            pts.push(d.eh[k]);
            scs.push(ch[i * (dp + 1) + k]);
            pts.push(d.etw[k]);
            scs.push(ctw[i * (dp + 1) + k]);
        }
    }
    pts.extend_from_slice(&[gen(), bs.h, bs.g2, bs.g3, bs.g4]);
    scs.extend_from_slice(&[sg, sh_, s2, s3, s4]);
    msm(&pts, &scs).is_zero()
}

/// Returns the indices (into `msgs`) of the wrong messages, found by bisection.
pub fn find_bad_points(p: &Params, bs: &Bases, ids: &[IdKey], digest: &[u8], dealings: &[Dealing], msgs: &[&PointMsg]) -> Vec<usize> {
    if msgs.is_empty() || verify_points_batch(p, bs, ids, digest, dealings, msgs) {
        return Vec::new();
    }
    if msgs.len() == 1 {
        return vec![0];
    }
    let mid = msgs.len() / 2;
    let mut left = find_bad_points(p, bs, ids, digest, dealings, &msgs[..mid]);
    left.extend(find_bad_points(p, bs, ids, digest, dealings, &msgs[mid..]).into_iter().map(|i| i + mid));
    left
}

/// The public data of a lot.
pub struct Lot {
    /// nonce[u][v] = (R_bar, B)
    pub nonce: Vec<Vec<(G, G)>>,
    /// pj[u][i-1], qj[u][i-1]: the point received from member i; None if i did not send.
    pub pj: Vec<Vec<Option<G>>>,
    pub qj: Vec<Vec<Option<G>>>,
}

impl Lot {
    pub fn p_at(&self, p: &Params, u: usize, j: usize) -> G {
        point_at(p, &self.pj[u], j)
    }
    pub fn q_at(&self, p: &Params, u: usize, j: usize) -> G {
        point_at(p, &self.qj[u], j)
    }
}

/// The point of member j: received, or interpolated in the exponent from d'+1 received points.
fn point_at(p: &Params, known: &[Option<G>], j: usize) -> G {
    if let Some(x) = known[j - 1] {
        return x;
    }
    let have: Vec<(i64, G)> = known
        .iter()
        .enumerate()
        .filter_map(|(i, x)| x.map(|x| (i as i64 + 1, x)))
        .take(p.dp() + 1)
        .collect();
    let nodes: Vec<i64> = have.iter().map(|x| x.0).collect();
    let vals: Vec<G> = have.iter().map(|x| x.1).collect();
    msm(&vals, &Lagrange::new(&nodes).at(j as i64))
}

/// Value of a polynomial of degree <= len-1 at the consecutive points just before the given node run,
/// using only point subtraction (finite differences).
fn extend_back(vals: &[G], steps: usize) -> Vec<G> {
    let m = vals.len();
    let mut t = vals.to_vec();
    // t[k] <- forward difference of order k at the first node
    for k in 1..m {
        for i in (k..m).rev() {
            let prev = t[i - 1];
            t[i] -= prev;
        }
    }
    (0..steps)
        .map(|_| {
            for k in (0..m - 1).rev() {
                let next = t[k + 1];
                t[k] -= next;
            }
            t[0]
        })
        .collect()
}

/// Start position of a run of `len` consecutive indices in a sorted list.
fn consecutive_run(js: &[usize], len: usize) -> Option<usize> {
    (0..=js.len().checked_sub(len)?).find(|&s| js[s + len - 1] - js[s] == len - 1)
}

/// How to interpolate at the a packing points, shared by all rows because the index set is the same.
enum Packed {
    /// there is a run of d'+1 consecutive indices: (start position of the run, first index of the run)
    Run(usize, usize),
    /// there is none: Lagrange coefficients at each packing point over the first d'+1 indices
    Lagrange(Vec<Vec<Fr>>),
}

impl Packed {
    /// `js`: indices of the members that sent points, sorted, at least d'+1.
    fn new(p: &Params, js: &[usize]) -> Self {
        let len = p.dp() + 1;
        assert!(js.len() >= len);
        match consecutive_run(js, len) {
            Some(s) => Packed::Run(s, js[s]),
            None => {
                let nodes: Vec<i64> = js[..len].iter().map(|&x| x as i64).collect();
                let lg = Lagrange::new(&nodes);
                Packed::Lagrange((0..p.a).map(|v| lg.at(-(v as i64))).collect())
            }
        }
    }

    /// `vals`: the points of one row, in the same order as `js`.
    fn row(&self, p: &Params, vals: &[G]) -> Vec<G> {
        let len = p.dp() + 1;
        match self {
            Packed::Run(s, lo) => {
                let back = extend_back(&vals[*s..*s + len], lo - 1 + p.a);
                (0..p.a).map(|v| back[lo - 1 + v]).collect()
            }
            Packed::Lagrange(c) => {
                let aff = G::normalize_batch(&vals[..len]);
                c.iter().map(|l| G::msm(&aff, l).expect("msm")).collect()
            }
        }
    }
}

fn known_row(n: usize, js: &[usize], vals: &[G]) -> Vec<Option<G>> {
    let mut full = vec![None; n];
    for (&j, &v) in js.iter().zip(vals) {
        full[j - 1] = Some(v);
    }
    full
}

/// Builds the lot from all valid point messages received (at least d'+1).
pub fn derive_lot(p: &Params, msgs: &[&PointMsg]) -> Lot {
    let mut sorted: Vec<&PointMsg> = msgs.to_vec();
    sorted.sort_by_key(|m| m.j);
    let js: Vec<usize> = sorted.iter().map(|m| m.j).collect();
    let packed = Packed::new(p, &js);
    let mut lot = Lot { nonce: Vec::new(), pj: Vec::new(), qj: Vec::new() };
    for u in 0..p.b() {
        let pv: Vec<G> = sorted.iter().map(|m| m.p[u]).collect();
        let qv: Vec<G> = sorted.iter().map(|m| m.q[u]).collect();
        lot.nonce.push(packed.row(p, &pv).into_iter().zip(packed.row(p, &qv)).collect());
        lot.pj.push(known_row(p.n, &js, &pv));
        lot.qj.push(known_row(p.n, &js, &qv));
    }
    lot
}

// ---------------------------------------------------------------- long-term key

pub struct Keys {
    pub s_pub: G,
    pub sj: Vec<G>,
    pub sigma: Vec<Fr>,
    pub ids: Vec<IdKey>,
}

/// Distributed key generation: each qualified dealer shares a constant polynomial on the packing points,
/// then the members publish S_j = sigma_j*G (this function returns the state of the whole committee).
pub fn dkg(p: &Params) -> Keys {
    let d = p.d();
    let mut sigma = vec![Fr::zero(); p.n];
    for _ in 0..p.qual() {
        let f = packed_constant_poly(d, p.a, rand_scalar());
        for j in 0..p.n {
            sigma[j] += poly_eval(&f, fi(j as i64 + 1));
        }
    }
    let sj: Vec<G> = sigma.iter().map(|&x| gen() * x).collect();
    let nodes: Vec<i64> = (1..=d as i64 + 1).collect();
    let s_pub = msm(&sj[..d + 1], &Lagrange::new(&nodes).at(0));
    Keys { s_pub, sj, sigma, ids: (0..p.n).map(|_| IdKey::gen()).collect() }
}

// ---------------------------------------------------------------- signing

pub fn challenge(s: &G, r: &G, msg: &[u8]) -> Fr {
    let mut d = Vec::new();
    ser(s, &mut d);
    ser(r, &mut d);
    d.extend_from_slice(msg);
    hash_nonzero("MBTS/sig", &d)
}

pub struct ReqState {
    pub alpha: Fr,
    pub beta: Fr,
    pub kappa: Fr,
    pub r_star: G,
    pub e: Fr,
    pub e_star: Fr,
}

/// Algorithm 3.
pub fn blind(s: &G, nonce: &(G, G), msg: &[u8]) -> ReqState {
    let (alpha, beta, kappa) = (rand_nonzero(), rand_nonzero(), rand_scalar());
    let r_star = gen() * kappa + nonce.0 * (alpha * beta.inverse().unwrap()) + nonce.1 * alpha;
    let e = challenge(s, &r_star, msg);
    ReqState { alpha, beta, kappa, r_star, e, e_star: beta * e }
}

#[derive(Clone, Copy)]
pub struct OpenMsg {
    pub j: usize,
    pub chi: Fr,
    pub omega: Fr,
    pub sig: IdSig,
}

#[derive(Clone)]
pub struct RespMsg {
    pub j: usize,
    pub e: Vec<Fr>,
    pub pi: Fr,
    pub sig: IdSig,
}

pub fn open_bytes(sid: &[u8], u: usize, j: usize, chi: &Fr, omega: &Fr) -> Vec<u8> {
    let mut d = b"open".to_vec();
    d.extend_from_slice(sid);
    d.extend_from_slice(&(u as u64).to_le_bytes());
    d.extend_from_slice(&(j as u64).to_le_bytes());
    ser(chi, &mut d);
    ser(omega, &mut d);
    d
}

pub fn resp_bytes(sid: &[u8], u: usize, j: usize, e: &[Fr], pi: &Fr) -> Vec<u8> {
    let mut d = b"resp".to_vec();
    d.extend_from_slice(sid);
    d.extend_from_slice(&(u as u64).to_le_bytes());
    d.extend_from_slice(&(j as u64).to_le_bytes());
    for x in e {
        ser(x, &mut d);
    }
    ser(pi, &mut d);
    d
}

/// Algorithm 4, opening step.
pub fn member_open(key: &IdKey, sid: &[u8], u: usize, j: usize, sh: &Share) -> OpenMsg {
    OpenMsg { j, chi: sh.t, omega: sh.w, sig: key.sign(&open_bytes(sid, u, j, &sh.t, &sh.w)) }
}

fn open_valid(p: &Params, bs: &Bases, lot: &Lot, u: usize, m: &OpenMsg) -> bool {
    gen() * m.chi + bs.h * m.omega == lot.q_at(p, u, m.j)
}

/// Adds one identity-signature equation to the batched MSM check.
fn push_sig(pk: &G, msg: &[u8], sig: &IdSig, pts: &mut Vec<G>, scs: &mut Vec<Fr>, base: &mut Fr) {
    let w = rand_scalar();
    *base += w * sig.s;
    pts.push(sig.r);
    scs.push(-w);
    pts.push(*pk);
    scs.push(-w * id_challenge(pk, &sig.r, msg));
}

/// Filters d'+1 valid opening shares by checking each share against Q. An opening share authenticates itself via Q;
/// the identity signature on it is only checked when building evidence (Judge).
fn valid_opens<'a>(p: &Params, bs: &Bases, lot: &Lot, u: usize, opens: &'a [OpenMsg]) -> Option<Vec<&'a OpenMsg>> {
    let v: Vec<&OpenMsg> = opens.iter().filter(|m| open_valid(p, bs, lot, u, m)).take(p.dp() + 1).collect();
    (v.len() == p.dp() + 1).then_some(v)
}

/// B_{u,v} = tau_v*G + y_v*h for all v, checked in batch with one MSM on a+2 points.
fn opening_matches(bs: &Bases, lot: &Lot, u: usize, tau: &[Fr], y: &[Fr]) -> bool {
    let (mut pts, mut scs) = (Vec::new(), Vec::new());
    let (mut g, mut h) = (Fr::zero(), Fr::zero());
    for v in 0..tau.len() {
        let w = rand_scalar();
        g += w * tau[v];
        h += w * y[v];
        pts.push(lot.nonce[u][v].1);
        scs.push(-w);
    }
    pts.push(gen());
    scs.push(g);
    pts.push(bs.h);
    scs.push(h);
    msm(&pts, &scs).is_zero()
}

/// (tau, y) of row u. Fast path: interpolate from the first d'+1 shares, then compare with B (the Pedersen
/// binding guarantees the value is correct). Only when they do not match, filter each share against Q.
fn row_opening(p: &Params, bs: &Bases, lot: &Lot, u: usize, opens: &[OpenMsg]) -> Option<(Vec<Fr>, Vec<Fr>)> {
    let first: Vec<&OpenMsg> = opens.iter().take(p.dp() + 1).collect();
    if first.len() == p.dp() + 1 {
        let (tau, y) = recover_opening(p, &first);
        if opening_matches(bs, lot, u, &tau, &y) {
            return Some((tau, y));
        }
    }
    let v = valid_opens(p, bs, lot, u, opens)?;
    Some(recover_opening(p, &v))
}

/// (tau_v, y_v) at the packing points.
fn recover_opening(p: &Params, opens: &[&OpenMsg]) -> (Vec<Fr>, Vec<Fr>) {
    let nodes: Vec<i64> = opens.iter().map(|m| m.j as i64).collect();
    let lg = Lagrange::new(&nodes);
    let chi: Vec<Fr> = opens.iter().map(|m| m.chi).collect();
    let om: Vec<Fr> = opens.iter().map(|m| m.omega).collect();
    let mut tau = Vec::new();
    let mut y = Vec::new();
    for v in 0..p.a {
        let l = lg.at(-(v as i64));
        tau.push(dot(&l, &chi));
        y.push(dot(&l, &om));
    }
    (tau, y)
}

/// Z(j) where Z has degree <= a-1 and takes f_v at the point 1-v.
fn z_at(a: usize, f: &[Fr], j: usize) -> Fr {
    let nodes: Vec<i64> = (0..a).map(|v| -(v as i64)).collect();
    dot(&Lagrange::new(&nodes).at(j as i64), f)
}

fn z_values(p: &Params, e: &[Fr], y: &[Fr]) -> Vec<Fr> {
    e.iter().zip(y).take(p.a).map(|(a, b)| *a * b).collect()
}

/// Algorithm 4, response step.
#[allow(clippy::too_many_arguments)]
pub fn member_respond(
    p: &Params, bs: &Bases, lot: &Lot, ids: &[IdKey], sid: &[u8], u: usize, j: usize,
    e_vec: &[Fr], sh: &Share, sigma: Fr, opens: &[OpenMsg],
) -> Option<RespMsg> {
    let (_, y) = row_opening(p, bs, lot, u, opens)?;
    let pi = sh.h + z_at(p.a, &z_values(p, e_vec, &y), j) * sigma;
    let sig = ids[j - 1].sign(&resp_bytes(sid, u, j, e_vec, &pi));
    Some(RespMsg { j, e: e_vec.to_vec(), pi, sig })
}

#[derive(Clone, Copy)]
pub struct Signature {
    pub r: G,
    pub z: Fr,
    pub y: Fr,
}

/// Algorithm 5 for a whole row: returns the signatures of the a slots and the list of excluded members.
#[allow(clippy::too_many_arguments)]
pub fn combine_row(
    p: &Params, bs: &Bases, lot: &Lot, keys: &Keys, sid: &[u8], u: usize,
    reqs: &[ReqState], opens: &[OpenMsg], resps: &[RespMsg],
) -> Option<(Vec<Signature>, Vec<usize>)> {
    let e_vec: Vec<Fr> = reqs.iter().map(|r| r.e_star).collect();
    let (tau, y) = row_opening(p, bs, lot, u, opens)?;
    let f = z_values(p, &e_vec, &y);
    let interpolate = |set: &[&RespMsg]| -> Vec<Fr> {
        let nodes: Vec<i64> = set.iter().map(|m| m.j as i64).collect();
        let lg = Lagrange::new(&nodes);
        let pis: Vec<Fr> = set.iter().map(|m| m.pi).collect();
        (0..p.a).map(|v| dot(&lg.at(-(v as i64)), &pis)).collect()
    };
    // Combiner, fast path: z'_v G = R_v + f_v S for all v, one MSM on a+2 points.
    let matches = |zp: &[Fr]| -> bool {
        let (mut pts, mut scs) = (Vec::new(), Vec::new());
        let (mut g, mut s) = (Fr::zero(), Fr::zero());
        for v in 0..p.a {
            let w = rand_scalar();
            g += w * zp[v];
            s -= w * f[v];
            pts.push(lot.nonce[u][v].0);
            scs.push(-w);
        }
        pts.push(gen());
        scs.push(g);
        pts.push(keys.s_pub);
        scs.push(s);
        msm(&pts, &scs).is_zero()
    };
    let mut bad = Vec::new();
    let first: Vec<&RespMsg> = resps.iter().take(p.dp() + 1).collect();
    let fast = (first.len() == p.dp() + 1 && first.iter().all(|m| m.e == e_vec))
        .then(|| interpolate(&first))
        .filter(|zp| matches(zp));
    let zps = match fast {
        Some(zp) => zp,
        None => {
            // some share is wrong: check each share to exclude and record it
            let mut good: Vec<&RespMsg> = Vec::new();
            for m in resps {
                if good.len() == p.dp() + 1 {
                    break;
                }
                let ok = id_verify(&keys.ids[m.j - 1].pk, &resp_bytes(sid, u, m.j, &m.e, &m.pi), &m.sig)
                    && m.e == e_vec
                    && gen() * m.pi == lot.p_at(p, u, m.j) + keys.sj[m.j - 1] * z_at(p.a, &f, m.j);
                if ok {
                    good.push(m);
                } else {
                    bad.push(m.j);
                }
            }
            if good.len() < p.dp() + 1 {
                return None;
            }
            interpolate(&good)
        }
    };
    // The requester of each slot checks its own part, then unblinds.
    let mut out = Vec::new();
    for (v, r) in reqs.iter().enumerate() {
        let zp = zps[v];
        let (rb, b) = lot.nonce[u][v];
        if y[v].is_zero() || gen() * tau[v] + bs.h * y[v] != b || gen() * zp != rb + keys.s_pub * (r.e_star * y[v]) {
            return None;
        }
        let z = r.kappa + r.alpha * r.beta.inverse().unwrap() * zp + r.alpha * tau[v];
        out.push(Signature { r: r.r_star, z, y: r.alpha * y[v] });
    }
    Some((out, bad))
}

/// Algorithm 6.
pub fn verify(bs: &Bases, s: &G, msg: &[u8], sig: &Signature) -> bool {
    if sig.y.is_zero() {
        return false;
    }
    let e = challenge(s, &sig.r, msg);
    gen() * sig.z + bs.h * sig.y == sig.r + *s * (e * sig.y)
}

// ---------------------------------------------------------------- tracing

pub enum Evidence<'a> {
    Open(OpenMsg),
    WrongVector(RespMsg),
    WrongResponse(RespMsg, Vec<&'a OpenMsg>),
}

/// Judge procedure for the signing phase. `agreed` is the output of F_agr for row u.
#[allow(clippy::too_many_arguments)]
pub fn judge(p: &Params, bs: &Bases, lot: &Lot, keys: &Keys, sid: &[u8], u: usize, agreed: &[Fr], j: usize, ev: &Evidence) -> bool {
    let sig_ok = |m: &RespMsg| m.j == j && id_verify(&keys.ids[j - 1].pk, &resp_bytes(sid, u, j, &m.e, &m.pi), &m.sig);
    match ev {
        Evidence::Open(m) => {
            m.j == j
                && id_verify(&keys.ids[j - 1].pk, &open_bytes(sid, u, j, &m.chi, &m.omega), &m.sig)
                && gen() * m.chi + bs.h * m.omega != lot.q_at(p, u, j)
        }
        Evidence::WrongVector(m) => sig_ok(m) && m.e != agreed,
        Evidence::WrongResponse(m, opens) => {
            if !sig_ok(m) || m.e != agreed || opens.len() != p.dp() + 1 {
                return false;
            }
            let mut idx: Vec<usize> = opens.iter().map(|o| o.j).collect();
            idx.sort_unstable();
            idx.dedup();
            if idx.len() != p.dp() + 1
                || !opens.iter().all(|o| open_valid(p, bs, lot, u, o))
            {
                return false;
            }
            let (_, y) = recover_opening(p, opens);
            gen() * m.pi != lot.p_at(p, u, j) + keys.sj[j - 1] * z_at(p.a, &z_values(p, agreed, &y), j)
        }
    }
}

// ---------------------------------------------------------------- B-SPRINT (single signer)

/// B-SPRINT: the single signer of the figure "B-SPRINT blind signature scheme". The requester side
/// (`blind`) and the verifier side (`verify`) are shared with S-SPRINT and MBTS.
pub mod bsprint {
    use super::*;

    pub fn keygen() -> (Fr, G) {
        let s = rand_scalar();
        (s, gen() * s)
    }

    /// The secret state of one session.
    pub struct Secret {
        r: Fr,
        tau: Fr,
        y: Fr,
    }

    /// Commit: returns (R, B) = (rG, tau*G + y*h) with y != 0.
    pub fn commit(bs: &Bases) -> (Secret, (G, G)) {
        let (r, tau, y) = (rand_scalar(), rand_scalar(), rand_nonzero());
        (Secret { r, tau, y }, (gen() * r, gen() * tau + bs.h * y))
    }

    /// BResp: returns (tau, y, z' = r + e* y s). The state is consumed.
    pub fn respond(s: Fr, st: Secret, e_star: Fr) -> (Fr, Fr, Fr) {
        (st.tau, st.y, st.r + e_star * st.y * s)
    }

    /// Unblind, with all three checks.
    pub fn unblind(
        bs: &Bases, s_pub: &G, nonce: &(G, G), req: &ReqState, resp: (Fr, Fr, Fr),
    ) -> Option<Signature> {
        let (tau, y, zp) = resp;
        if y.is_zero()
            || gen() * tau + bs.h * y != nonce.1
            || gen() * zp != nonce.0 + *s_pub * (req.e_star * y)
        {
            return None;
        }
        let z = req.kappa + req.alpha * req.beta.inverse().unwrap() * zp + req.alpha * tau;
        Some(Signature { r: req.r_star, z, y: req.alpha * y })
    }
}

// ---------------------------------------------------------------- SPRINT baseline (non-blind)

pub mod baseline {
    use super::*;

    pub struct Dealing {
        pub c: Vec<G>,
        pub shares: Vec<Fr>,
    }

    pub fn deal(p: &Params) -> Dealing {
        let h = rand_poly(p.dp());
        Dealing {
            c: h.iter().map(|&x| gen() * x).collect(),
            shares: (1..=p.n as i64).map(|j| poly_eval(&h, fi(j))).collect(),
        }
    }

    pub fn check_dealings(p: &Params, ds: &[Dealing], j: usize) -> bool {
        let x = fi(j as i64);
        let mut pows = vec![Fr::one(); p.dp() + 1];
        for k in 1..=p.dp() {
            pows[k] = pows[k - 1] * x;
        }
        let mut pts = Vec::new();
        let mut scs = Vec::new();
        let mut s = Fr::zero();
        for d in ds {
            let g = rand_scalar();
            s += g * d.shares[j - 1];
            for k in 0..=p.dp() {
                pts.push(d.c[k]);
                scs.push(g * pows[k]);
            }
        }
        pts.push(gen());
        scs.push(-s);
        msm(&pts, &scs).is_zero()
    }

    pub struct Lot {
        pub nonce: Vec<Vec<G>>,
        pub pj: Vec<Vec<Option<G>>>,
    }

    pub fn aggregate(p: &Params, ds: &[Dealing], j: usize) -> (Lot, Vec<Fr>) {
        let b = p.b();
        let mut rows = vec![Vec::with_capacity(p.dp() + 1); b];
        for k in 0..=p.dp() {
            let col: Vec<G> = ds.iter().map(|d| d.c[k]).collect();
            for (u, v) in small_vandermonde_left_multiply::<Fr, G>(&col, b).into_iter().enumerate() {
                rows[u].push(v);
            }
        }
        let col: Vec<Fr> = ds.iter().map(|d| d.shares[j - 1]).collect();
        let sh = small_vandermonde_left_multiply::<Fr, Fr>(&col, b);
        let mut lot = Lot { nonce: Vec::new(), pj: Vec::new() };
        for c in rows {
            let poly = DenseGroupPolynomial { coeffs: c };
            lot.nonce.push((0..p.a).map(|v| poly.evaluate_small(-(v as i32))).collect());
            lot.pj.push((1..=p.n).map(|i| Some(poly.evaluate_small(i as i32))).collect());
        }
        (lot, sh)
    }

    // ----- the same baseline but using exactly the two MBTS optimisations: members publish points,
    // batch check on the Feldman commitments, then interpolate by finite differences.
    pub fn publish_points(sh: &[Fr]) -> Vec<G> {
        sh.iter().map(|&x| gen() * x).collect()
    }

    pub fn shares(p: &Params, ds: &[Dealing], j: usize) -> Vec<Fr> {
        let col: Vec<Fr> = ds.iter().map(|d| d.shares[j - 1]).collect();
        small_vandermonde_left_multiply::<Fr, Fr>(&col, p.b())
    }

    pub fn verify_points_batch(p: &Params, ds: &[Dealing], msgs: &[(usize, Vec<G>)]) -> bool {
        let (b, dp, m) = (p.b(), p.dp(), ds.len());
        let psi = psi_matrix(m, b);
        let mut cc = vec![Fr::zero(); m * (dp + 1)];
        let mut pts = Vec::new();
        let mut scs = Vec::new();
        for (j, pv) in msgs {
            let zeta: Vec<Fr> = (0..b).map(|_| rand_scalar()).collect();
            for u in 0..b {
                pts.push(pv[u]);
                scs.push(zeta[u]);
            }
            let x = fi(*j as i64);
            for i in 0..m {
                let mut t = -dot(&psi[i], &zeta);
                for k in 0..=dp {
                    cc[i * (dp + 1) + k] += t;
                    t *= x;
                }
            }
        }
        for (i, d) in ds.iter().enumerate() {
            for k in 0..=dp {
                pts.push(d.c[k]);
                scs.push(cc[i * (dp + 1) + k]);
            }
        }
        msm(&pts, &scs).is_zero()
    }

    /// `msgs` is sorted by index.
    pub fn derive_lot(p: &Params, msgs: &[(usize, Vec<G>)]) -> Lot {
        let js: Vec<usize> = msgs.iter().map(|m| m.0).collect();
        let packed = Packed::new(p, &js);
        let mut lot = Lot { nonce: Vec::new(), pj: Vec::new() };
        for u in 0..p.b() {
            let v: Vec<G> = msgs.iter().map(|(_, pv)| pv[u]).collect();
            lot.nonce.push(packed.row(p, &v));
            lot.pj.push(known_row(p.n, &js, &v));
        }
        lot
    }

    pub fn respond(p: &Params, e: &[Fr], j: usize, rho: Fr, sigma: Fr) -> Fr {
        rho + z_at(p.a, e, j) * sigma
    }

    pub fn combine_row(p: &Params, lot: &Lot, keys: &Keys, u: usize, e: &[Fr], resps: &[(usize, Fr)]) -> Option<Vec<(G, Fr)>> {
        let interpolate = |set: &[&(usize, Fr)]| -> Vec<Fr> {
            let nodes: Vec<i64> = set.iter().map(|m| m.0 as i64).collect();
            let lg = Lagrange::new(&nodes);
            let pis: Vec<Fr> = set.iter().map(|m| m.1).collect();
            (0..p.a).map(|v| dot(&lg.at(-(v as i64)), &pis)).collect()
        };
        let matches = |zp: &[Fr]| -> bool {
            let (mut pts, mut scs) = (Vec::new(), Vec::new());
            let (mut g, mut s) = (Fr::zero(), Fr::zero());
            for v in 0..p.a {
                let w = rand_scalar();
                g += w * zp[v];
                s -= w * e[v];
                pts.push(lot.nonce[u][v]);
                scs.push(-w);
            }
            pts.push(gen());
            scs.push(g);
            pts.push(keys.s_pub);
            scs.push(s);
            msm(&pts, &scs).is_zero()
        };
        let first: Vec<&(usize, Fr)> = resps.iter().take(p.dp() + 1).collect();
        let fast = (first.len() == p.dp() + 1).then(|| interpolate(&first)).filter(|zp| matches(zp));
        let zps = match fast {
            Some(zp) => zp,
            None => {
                let good: Vec<&(usize, Fr)> = resps
                    .iter()
                    .filter(|(j, pi)| gen() * pi == point_at(p, &lot.pj[u], *j) + keys.sj[j - 1] * z_at(p.a, e, *j))
                    .take(p.dp() + 1)
                    .collect();
                if good.len() < p.dp() + 1 {
                    return None;
                }
                interpolate(&good)
            }
        };
        Some((0..p.a).map(|v| (lot.nonce[u][v], zps[v])).collect())
    }

    pub fn verify(s: &G, msg: &[u8], sig: &(G, Fr)) -> bool {
        gen() * sig.1 == sig.0 + *s * challenge(s, &sig.0, msg)
    }
}

// ---------------------------------------------------------------- Snowblind (signer side)

/// The work of ONE Snowblind signer for ONE signature, following Figure 7 of the Snowblind paper
/// (instantiating f(c,y)=c*y), used to compare costs on the same group library.
pub mod snowblind {
    use super::*;

    pub struct Peer {
        pub y: Fr,
        pub cm: Fr,
        pub sig: IdSig,
    }

    pub fn commitment(sid: &[u8], i: usize, y: &Fr) -> Fr {
        let mut d = sid.to_vec();
        d.extend_from_slice(&(i as u64).to_le_bytes());
        ser(y, &mut d);
        hash_scalar("SB/cm", &d)
    }

    pub fn round2_message(sid: &[u8], c: &Fr, cms: &[Fr]) -> Vec<u8> {
        let mut d = sid.to_vec();
        ser(c, &mut d);
        for x in cms {
            ser(x, &mut d);
        }
        d
    }

    /// The data of the |S| signers in one session (so the measured party can check).
    pub fn peers(keys: &[IdKey], sid: &[u8], c: &Fr) -> Vec<Peer> {
        let ys: Vec<Fr> = keys.iter().map(|_| rand_nonzero()).collect();
        let cms: Vec<Fr> = ys.iter().enumerate().map(|(i, y)| commitment(sid, i + 1, y)).collect();
        let msg = round2_message(sid, c, &cms);
        keys.iter().zip(ys.iter().zip(&cms)).map(|(k, (y, cm))| Peer { y: *y, cm: *cm, sig: k.sign(&msg) }).collect()
    }

    /// The three rounds of one signer.
    pub fn signer(h: &G, keys: &[IdKey], peers: &[Peer], sid: &[u8], c: &Fr, sk: &Fr) -> Fr {
        // round 1
        let (a, b, y) = (rand_scalar(), rand_scalar(), rand_nonzero());
        std::hint::black_box((gen() * a, gen() * b + *h * y, commitment(sid, 1, &y)));
        // round 2
        let cms: Vec<Fr> = peers.iter().map(|p| p.cm).collect();
        let msg = round2_message(sid, c, &cms);
        std::hint::black_box(keys[0].sign(&msg));
        // round 3: check the commitments, batch-check the |S| signatures
        assert!(peers.iter().enumerate().all(|(i, p)| commitment(sid, i + 1, &p.y) == p.cm));
        let (mut pts, mut scs) = (Vec::new(), Vec::new());
        let mut base = Fr::zero();
        for (k, p) in keys.iter().zip(peers) {
            push_sig(&k.pk, &msg, &p.sig, &mut pts, &mut scs, &mut base);
        }
        pts.push(gen());
        scs.push(base);
        assert!(msm(&pts, &scs).is_zero());
        let y_all: Fr = peers.iter().map(|p| p.y).sum();
        let nodes: Vec<i64> = (1..=peers.len() as i64).collect();
        a + *c * y_all * Lagrange::new(&nodes).at(0)[0] * sk
    }
}

// ---------------------------------------------------------------- tests

#[cfg(test)]
mod tests {
    use super::*;

    struct World {
        p: Params,
        bs: Bases,
        keys: Keys,
        lot: Lot,
        shares: Vec<Vec<Share>>,
        digest: Vec<u8>,
        msgs: Vec<PointMsg>,
        dealings: Vec<Dealing>,
    }

    fn world(n: usize, t: usize, a: usize) -> World {
        let p = Params::new(n, t, a);
        let bs = Bases::new();
        let keys = dkg(&p);
        let dealings: Vec<Dealing> = (0..p.qual()).map(|_| deal(&p, &bs)).collect();
        let digest = lot_digest(b"lot", &dealings);
        let shares: Vec<Vec<Share>> = (1..=p.n).map(|j| aggregate_shares(&p, &dealings, j)).collect();
        let msgs: Vec<PointMsg> = (1..=p.n).map(|j| publish_points(&bs, &keys.ids[j - 1], &digest, j, &shares[j - 1])).collect();
        let refs: Vec<&PointMsg> = msgs.iter().collect();
        let lot = derive_lot(&p, &refs);
        World { p, bs, keys, lot, shares, digest, msgs, dealings }
    }

    fn row(w: &World, u: usize) -> (Vec<ReqState>, Vec<OpenMsg>, Vec<RespMsg>) {
        let reqs: Vec<ReqState> = (0..w.p.a)
            .map(|v| blind(&w.keys.s_pub, &w.lot.nonce[u][v], format!("m{u}-{v}").as_bytes()))
            .collect();
        let e: Vec<Fr> = reqs.iter().map(|r| r.e_star).collect();
        let opens: Vec<OpenMsg> = (1..=w.p.n)
            .map(|j| member_open(&w.keys.ids[j - 1], b"lot", u, j, &w.shares[j - 1][u]))
            .collect();
        let resps: Vec<RespMsg> = (1..=w.p.n)
            .map(|j| member_respond(&w.p, &w.bs, &w.lot, &w.keys.ids, b"lot", u, j, &e, &w.shares[j - 1][u], w.keys.sigma[j - 1], &opens).unwrap())
            .collect();
        (reqs, opens, resps)
    }

    #[test]
    fn preprocessing_is_consistent() {
        let w = world(8, 2, 1);
        assert!((1..=w.p.n).all(|j| check_dealings(&w.p, &w.bs, &w.dealings, j)));
        let all: Vec<&PointMsg> = w.msgs.iter().collect();
        assert!(verify_points_batch(&w.p, &w.bs, &w.keys.ids, &w.digest, &w.dealings, &all));
        // every set of d'+1 messages gives the same lot
        let back: Vec<&PointMsg> = w.msgs.iter().rev().collect();
        let other = derive_lot(&w.p, &back);
        assert!(w.lot.nonce == other.nonce && w.lot.pj == other.pj && w.lot.qj == other.qj);
    }

    #[test]
    fn point_message_needs_the_senders_signature() {
        let w = world(10, 2, 2);
        let mut m = w.msgs[0].clone();
        m.sig = w.keys.ids[1].sign(b"khac");
        assert!(!verify_points_batch(&w.p, &w.bs, &w.keys.ids, &w.digest, &w.dealings, &[&m]));
    }

    #[test]
    fn wrong_points_and_bad_dealing_are_rejected() {
        let mut w = world(10, 2, 2);
        let mut m = w.msgs[0].clone();
        m.p[0] += gen();
        assert!(!verify_points_batch(&w.p, &w.bs, &w.keys.ids, &w.digest, &w.dealings, &[&m]));
        let mut all: Vec<&PointMsg> = w.msgs.iter().collect();
        all[0] = &m;
        assert_eq!(find_bad_points(&w.p, &w.bs, &w.keys.ids, &w.digest, &w.dealings, &all), vec![0]);
        let mut m = w.msgs[1].clone();
        m.q[1] += w.bs.h;
        assert!(!verify_points_batch(&w.p, &w.bs, &w.keys.ids, &w.digest, &w.dealings, &[&m]));
        w.dealings[0].shares[0].w += Fr::one();
        assert!(!check_dealings(&w.p, &w.bs, &w.dealings, 1));
    }

    #[test]
    fn sign_and_verify_every_slot() {
        for (n, t, a) in [(8, 2, 1), (10, 2, 2), (16, 3, 4)] {
            let w = world(n, t, a);
            for u in 0..w.p.b() {
                let (reqs, opens, resps) = row(&w, u);
                let (sigs, bad) = combine_row(&w.p, &w.bs, &w.lot, &w.keys, b"lot", u, &reqs, &opens, &resps).unwrap();
                assert!(bad.is_empty());
                for (v, s) in sigs.iter().enumerate() {
                    let msg = format!("m{u}-{v}");
                    assert!(verify(&w.bs, &w.keys.s_pub, msg.as_bytes(), s));
                    assert!(!verify(&w.bs, &w.keys.s_pub, b"khac", s));
                }
            }
        }
    }

    #[test]
    fn faults_are_traced_and_honest_members_are_not_framed() {
        let w = world(16, 3, 4);
        let (reqs, mut opens, mut resps) = row(&w, 0);
        let e: Vec<Fr> = reqs.iter().map(|r| r.e_star).collect();
        // member 1: wrong opening share; member 2: wrong response share; member 3: wrong vector
        let chi = opens[0].chi + Fr::one();
        opens[0].chi = chi;
        opens[0].sig = w.keys.ids[0].sign(&open_bytes(b"lot", 0, 1, &chi, &opens[0].omega));
        let pi = resps[1].pi + Fr::one();
        resps[1].pi = pi;
        resps[1].sig = w.keys.ids[1].sign(&resp_bytes(b"lot", 0, 2, &resps[1].e, &pi));
        resps[2].e[0] += Fr::one();
        resps[2].sig = w.keys.ids[2].sign(&resp_bytes(b"lot", 0, 3, &resps[2].e, &resps[2].pi));
        let (sigs, bad) = combine_row(&w.p, &w.bs, &w.lot, &w.keys, b"lot", 0, &reqs, &opens, &resps).unwrap();
        assert_eq!(sigs.len(), w.p.a);
        assert_eq!(bad, vec![2, 3]);
        // a wrong opening share inside the first d'+1 shares: the member still computes the same share as without the fault
        let again = member_respond(&w.p, &w.bs, &w.lot, &w.keys.ids, b"lot", 0, 4, &e, &w.shares[3][0], w.keys.sigma[3], &opens).unwrap();
        assert!(again.pi == resps[3].pi);
        let good = valid_opens(&w.p, &w.bs, &w.lot, 0, &opens).unwrap();
        let j = |i: usize, ev: Evidence| judge(&w.p, &w.bs, &w.lot, &w.keys, b"lot", 0, &e, i, &ev);
        assert!(j(1, Evidence::Open(opens[0])));
        assert!(j(2, Evidence::WrongResponse(resps[1].clone(), good.clone())));
        assert!(j(3, Evidence::WrongVector(resps[2].clone())));
        for i in 4..=w.p.n {
            assert!(!j(i, Evidence::Open(opens[i - 1])));
            assert!(!j(i, Evidence::WrongVector(resps[i - 1].clone())));
            assert!(!j(i, Evidence::WrongResponse(resps[i - 1].clone(), good.clone())));
        }
        // the evidence of one member cannot be used against another
        assert!(!j(5, Evidence::Open(opens[0])));
    }

    /// Finite differences (fast path) must equal direct Lagrange interpolation, including when
    /// members are silent at the start, at the end, or scattered.
    #[test]
    fn lot_does_not_depend_on_the_subset() {
        let w = world(16, 3, 4);
        let silent: [&[usize]; 4] = [&[1, 2, 3], &[14, 15, 16], &[2, 7, 12], &[1, 9, 16]];
        for out in silent {
            let part: Vec<&PointMsg> = w.msgs.iter().filter(|m| !out.contains(&m.j)).collect();
            let other = derive_lot(&w.p, &part);
            assert!(w.lot.nonce == other.nonce);
            for u in 0..w.p.b() {
                for j in 1..=w.p.n {
                    assert!(other.p_at(&w.p, u, j) == w.lot.p_at(&w.p, u, j));
                    assert!(other.q_at(&w.p, u, j) == w.lot.q_at(&w.p, u, j));
                }
            }
        }
        for u in 0..w.p.b() {
            for j in 1..=w.p.n {
                assert!(w.lot.p_at(&w.p, u, j) == gen() * w.shares[j - 1][u].h);
            }
        }
    }

    /// Regression for the weak Fiat-Shamir bug: member j picks wrong points, asks for zeta, and only then
    /// picks the final dealing. When zeta hashes the commitments too, a coefficient asked for beforehand is no longer usable.
    #[test]
    fn late_dealing_cannot_make_false_points_pass() {
        let p = Params::new(16, 3, 4);
        let bs = Bases::new();
        let (j, dp, b) = (1usize, p.dp(), p.b());
        let mut dealings: Vec<Dealing> = (0..p.qual()).map(|_| deal(&p, &bs)).collect();
        let zero = Share { h: Fr::zero(), uh: Fr::zero(), t: Fr::zero(), w: Fr::zero(), u: Fr::zero() };
        *dealings.last_mut().unwrap() = Dealing { eh: vec![G::zero(); dp + 1], etw: vec![G::zero(); dp + 1], shares: vec![zero; p.n] };
        let hon = aggregate_shares(&p, &dealings, j);
        let bad: Vec<Fr> = (0..b).map(|_| rand_scalar()).collect();
        let pp: Vec<G> = bad.iter().map(|&x| gen() * x).collect();
        let qq: Vec<G> = bad.iter().map(|&x| gen() * x).collect();
        let early = lot_digest(b"lot", &dealings);
        let (_, zeta) = batch_coeffs(&early, j, &pp, &qq);
        let psi = psi_matrix(p.qual(), b);
        let denom = dot(&psi[p.qual() - 1], &zeta).inverse().unwrap();
        let fix = |f: &dyn Fn(&Share) -> Fr| -> Fr { (0..b).map(|u| zeta[u] * (bad[u] - f(&hon[u]))).sum::<Fr>() * denom };
        let (h, t) = (fix(&|s| s.h), fix(&|s| s.t));
        let w_ = (0..b).map(|u| -zeta[u] * hon[u].w).sum::<Fr>() * denom;
        let (uh, uu) = (rand_scalar(), rand_scalar());
        let konst = |c: G| { let mut v = vec![G::zero(); dp + 1]; v[0] = c; v };
        *dealings.last_mut().unwrap() = Dealing {
            eh: konst(bs.g2 * h + bs.g4 * uh),
            etw: konst(bs.g2 * t + bs.g3 * w_ + bs.g4 * uu),
            shares: vec![Share { h, uh, t, w: w_, u: uu }; p.n],
        };
        assert!((1..=p.n).all(|i| check_dealings(&p, &bs, &dealings, i)));
        let digest = lot_digest(b"lot", &dealings);
        // "most honest possible" proof for the wrong points
        let sh = aggregate_shares(&p, &dealings, j);
        let (seed, zeta2) = batch_coeffs(&digest, j, &pp, &qq);
        let comb = |f: &dyn Fn(&Share) -> Fr| -> Fr { sh.iter().zip(&zeta2).map(|(s, r)| f(s) * r).sum() };
        let x = [comb(&|s| s.h), comb(&|s| s.uh), comb(&|s| s.t), comb(&|s| s.w), comb(&|s| s.u)];
        let k: Vec<Fr> = (0..5).map(|_| rand_scalar()).collect();
        let a = [bs.g2 * k[0] + bs.g4 * k[1], gen() * k[0], bs.g2 * k[2] + bs.g3 * k[3] + bs.g4 * k[4], gen() * k[2] + bs.h * k[3]];
        let c = proof_challenge(&seed, &a);
        let mut z = [Fr::zero(); 5];
        for i in 0..5 {
            z[i] = k[i] + c * x[i];
        }
        let ids: Vec<IdKey> = (0..p.n).map(|_| IdKey::gen()).collect();
        let sig = ids[j - 1].sign(&point_bytes(&seed, &a, &z));
        let evil = PointMsg { j, p: pp, q: qq, a, z, sig };
        assert!(!verify_points_batch(&p, &bs, &ids, &digest, &dealings, &[&evil]));
    }

    #[test]
    fn baseline_optimised_matches_sprint_style() {
        let p = Params::new(16, 3, 4);
        let ds: Vec<baseline::Dealing> = (0..p.qual()).map(|_| baseline::deal(&p)).collect();
        let msgs: Vec<(usize, Vec<G>)> = (1..=p.n).map(|j| (j, baseline::publish_points(&baseline::shares(&p, &ds, j)))).collect();
        assert!(baseline::verify_points_batch(&p, &ds, &msgs));
        let fast = baseline::derive_lot(&p, &msgs);
        let (slow, _) = baseline::aggregate(&p, &ds, 1);
        assert!(fast.nonce == slow.nonce && fast.pj == slow.pj);
        // silent members scattered
        let part: Vec<(usize, Vec<G>)> = msgs.iter().filter(|m| ![2, 7, 12].contains(&m.0)).cloned().collect();
        assert!(baseline::derive_lot(&p, &part).nonce == slow.nonce);
    }

    #[test]
    fn baseline_sprint_signs() {
        let p = Params::new(16, 3, 4);
        let keys = dkg(&p);
        let ds: Vec<baseline::Dealing> = (0..p.qual()).map(|_| baseline::deal(&p)).collect();
        assert!(baseline::check_dealings(&p, &ds, 3));
        let per: Vec<_> = (1..=p.n).map(|j| baseline::aggregate(&p, &ds, j)).collect();
        let lot = &per[0].0;
        let e: Vec<Fr> = (0..p.a).map(|v| challenge(&keys.s_pub, &lot.nonce[0][v], b"m")).collect();
        let resps: Vec<(usize, Fr)> = (1..=p.n).map(|j| (j, baseline::respond(&p, &e, j, per[j - 1].1[0], keys.sigma[j - 1]))).collect();
        let sigs = baseline::combine_row(&p, lot, &keys, 0, &e, &resps).unwrap();
        assert!(sigs.iter().all(|s| baseline::verify(&keys.s_pub, b"m", s)));
    }

    #[test]
    fn bsprint_signs_and_rejects_bad_response() {
        let bs = Bases::new();
        let (s, s_pub) = bsprint::keygen();
        let (st, nonce) = bsprint::commit(&bs);
        let req = blind(&s_pub, &nonce, b"m");
        let resp = bsprint::respond(s, st, req.e_star);
        let sig = bsprint::unblind(&bs, &s_pub, &nonce, &req, resp).unwrap();
        assert!(verify(&bs, &s_pub, b"m", &sig));
        assert!(!verify(&bs, &s_pub, b"m2", &sig));
        let wrong = (resp.0, resp.1, resp.2 + Fr::from(1u64));
        assert!(bsprint::unblind(&bs, &s_pub, &nonce, &req, wrong).is_none());
    }

    #[test]
    fn ssprint_is_the_a_equals_one_case() {
        let w = world(10, 3, 1);
        assert_eq!((w.p.d(), w.p.dp()), (3, 3));
        let (reqs, opens, resps) = row(&w, 0);
        let (sigs, bad) =
            combine_row(&w.p, &w.bs, &w.lot, &w.keys, b"lot", 0, &reqs, &opens, &resps).unwrap();
        assert!(bad.is_empty() && sigs.len() == 1);
        assert!(verify(&w.bs, &w.keys.s_pub, b"m0-0", &sigs[0]));
    }
}
