//! Measurement program for the paper: the time of each algorithm of B-SPRINT, S-SPRINT,
//! MBTS and the baselines (median, P95, confidence interval), plus end-to-end
//! throughput (number of valid signatures / elapsed time).
//!
//! Run:   cargo run --release --bin mbts_eval -- ops results/ops.csv
//!        cargo run --release --bin mbts_eval -- e2e results/e2e.csv
//!
//! `ci_lo`, `ci_hi`: at least 95% confidence interval of the median, from order statistics.

use std::fs;
use std::hint::black_box;
use std::time::Instant;

use ark_ed25519::Fr;
use ark_serialize::CanonicalSerialize;
use blindsprint::bls_blind;
use blindsprint::mbts::*;


const SIGN_SAMPLES: usize = 100;
const WARMUP: usize = 2;

struct Out {
    csv: String,
}

impl Out {
    fn record(&mut self, scheme: &str, p: &Params, metric: &str, mut xs: Vec<f64>) -> f64 {
        xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let m = xs.len();
        let median = if m % 2 == 1 { xs[m / 2] } else { (xs[m / 2 - 1] + xs[m / 2]) / 2.0 };
        let p95 = xs[((m as f64 * 0.95).ceil() as usize).clamp(1, m) - 1];
        let k = ci_rank(m);
        let (lo, hi) = (xs[k - 1], xs[m - k]);
        let line = format!(
            "{scheme},{},{},{},{},{metric},{median:.1},{p95:.1},{m},{lo:.1},{hi:.1}",
            p.n, p.t, p.a, p.b()
        );
        println!("{line}");
        self.csv.push_str(&line);
        self.csv.push('\n');
        median
    }
}

/// The largest index k (counted from 1) such that P[Bin(m,1/2) < k] <= 0.025.
fn ci_rank(m: usize) -> usize {
    let (mut pmf, mut cdf, mut k) = (0.5f64.powi(m as i32), 0.0f64, 0usize);
    while k < m / 2 {
        cdf += pmf;
        if cdf > 0.025 {
            break;
        }
        pmf *= (m - k) as f64 / (k + 1) as f64;
        k += 1;
    }
    k.max(1)
}

fn sample(count: usize, mut f: impl FnMut()) -> Vec<f64> {
    for _ in 0..WARMUP.min(count) {
        f();
    }
    (0..count)
        .map(|_| {
            let t = Instant::now();
            f();
            t.elapsed().as_secs_f64() * 1e6
        })
        .collect()
}

fn bench(p: Params, pre_samples: usize, out: &mut Out) {
    eprintln!("n={} t={} a={} ...", p.n, p.t, p.a);
    let bs = Bases::new();
    let keys = dkg(&p);
    let sid: &[u8] = b"bench-lot";
    let me = 1usize;

    // ---------- MBTS preprocessing: the work of one member
    let dealings: Vec<Dealing> = (0..p.qual()).map(|_| deal(&p, &bs)).collect();
    let digest = lot_digest(sid, &dealings);
    let shares: Vec<Vec<Share>> = (1..=p.n).map(|j| aggregate_shares(&p, &dealings, j)).collect();
    let msgs: Vec<PointMsg> = (1..=p.n).map(|j| publish_points(&bs, &keys.ids[j - 1], &digest, j, &shares[j - 1])).collect();
    let used: Vec<&PointMsg> = msgs.iter().collect();
    // t silent members, spread evenly so that no run of consecutive indices remains (worst case)
    let step = p.n / p.t;
    let part: Vec<&PointMsg> = msgs.iter().filter(|m| !(m.j % step == 0 && m.j / step <= p.t)).collect();
    assert_eq!(part.len(), p.n - p.t);

    let a1 = out.record("mbts", &p, "pre_deal", sample(pre_samples, || {
        black_box(deal(&p, &bs));
    }));
    let a2 = out.record("mbts", &p, "pre_check_dealings", sample(pre_samples, || {
        assert!(check_dealings(&p, &bs, &dealings, me));
    }));
    let a3 = out.record("mbts", &p, "pre_mix_shares", sample(pre_samples, || {
        black_box(lot_digest(sid, &dealings));
        black_box(aggregate_shares(&p, &dealings, me));
    }));
    let a4 = out.record("mbts", &p, "pre_publish_points", sample(pre_samples, || {
        black_box(publish_points(&bs, &keys.ids[me - 1], &digest, me, &shares[me - 1]));
    }));
    let a5 = out.record("mbts", &p, "pre_verify_points", sample(pre_samples, || {
        assert!(verify_points_batch(&p, &bs, &keys.ids, &digest, &dealings, &used));
    }));
    let a6 = out.record("mbts", &p, "pre_derive_lot", sample(pre_samples, || {
        black_box(derive_lot(&p, &used));
    }));
    out.record("mbts", &p, "pre_total_of_medians", vec![a1 + a2 + a3 + a4 + a5 + a6]);
    let s5 = out.record("mbts", &p, "pre_verify_points_t_silent", sample(pre_samples, || {
        assert!(verify_points_batch(&p, &bs, &keys.ids, &digest, &dealings, &part));
    }));
    let s6 = out.record("mbts", &p, "pre_derive_lot_t_silent", sample(pre_samples.min(7), || {
        black_box(derive_lot(&p, &part));
    }));
    out.record("mbts", &p, "pre_total_t_silent", vec![a1 + a2 + a3 + a4 + s5 + s6]);

    // ---------- MBTS signing
    let lot = derive_lot(&p, &used);
    let u = 0usize;
    let msg = b"measurement message";
    let reqs: Vec<ReqState> = (0..p.a).map(|v| blind(&keys.s_pub, &lot.nonce[u][v], msg)).collect();
    let e: Vec<Fr> = reqs.iter().map(|r| r.e_star).collect();
    let opens: Vec<OpenMsg> = (1..=p.n).map(|j| member_open(&keys.ids[j - 1], sid, u, j, &shares[j - 1][u])).collect();
    let resps: Vec<RespMsg> = (1..=p.n)
        .map(|j| member_respond(&p, &bs, &lot, &keys.ids, sid, u, j, &e, &shares[j - 1][u], keys.sigma[j - 1], &opens).unwrap())
        .collect();
    let (sigs, bad) = combine_row(&p, &bs, &lot, &keys, sid, u, &reqs, &opens, &resps).unwrap();
    assert!(bad.is_empty() && sigs.iter().all(|s| verify(&bs, &keys.s_pub, msg, s)));

    out.record("mbts", &p, "sign_request_per_sig", sample(SIGN_SAMPLES, || {
        black_box(blind(&keys.s_pub, &lot.nonce[u][0], msg));
    }));
    let o = out.record("mbts", &p, "sign_open_per_row", sample(SIGN_SAMPLES, || {
        black_box(member_open(&keys.ids[me - 1], sid, u, me, &shares[me - 1][u]));
    }));
    let r = out.record("mbts", &p, "sign_respond_per_row", sample(SIGN_SAMPLES, || {
        black_box(member_respond(&p, &bs, &lot, &keys.ids, sid, u, me, &e, &shares[me - 1][u], keys.sigma[me - 1], &opens));
    }));
    let c = out.record("mbts", &p, "sign_combine_per_row", sample(SIGN_SAMPLES, || {
        black_box(combine_row(&p, &bs, &lot, &keys, sid, u, &reqs, &opens, &resps).unwrap());
    }));
    out.record("mbts", &p, "sign_member_per_sig", vec![(o + r) / p.a as f64]);
    out.record("mbts", &p, "sign_combine_per_sig", vec![c / p.a as f64]);
    out.record("mbts", &p, "verify", sample(SIGN_SAMPLES, || {
        assert!(verify(&bs, &keys.s_pub, msg, &sigs[0]));
    }));
    let id = &keys.ids[0];
    let idsig = id.sign(msg);
    out.record("mbts", &p, "id_sign", sample(SIGN_SAMPLES, || {
        black_box(id.sign(msg));
    }));
    out.record("mbts", &p, "id_verify", sample(SIGN_SAMPLES, || {
        assert!(id_verify(&id.pk, msg, &idsig));
    }));

    // ---------- non-blind SPRINT baseline
    let ds: Vec<baseline::Dealing> = (0..p.qual()).map(|_| baseline::deal(&p)).collect();
    let b1 = out.record("sprint", &p, "pre_deal", sample(pre_samples, || {
        black_box(baseline::deal(&p));
    }));
    let b2 = out.record("sprint", &p, "pre_check_dealings", sample(pre_samples, || {
        assert!(baseline::check_dealings(&p, &ds, me));
    }));
    let b3 = out.record("sprint", &p, "pre_aggregate", sample(pre_samples, || {
        black_box(baseline::aggregate(&p, &ds, me));
    }));
    out.record("sprint", &p, "pre_total_of_medians", vec![b1 + b2 + b3]);
    let opt: Vec<(usize, Vec<G>)> = (1..=p.n).map(|j| (j, baseline::publish_points(&baseline::shares(&p, &ds, j)))).collect();
    let o3 = out.record("sprint_opt", &p, "pre_publish_points", sample(pre_samples, || {
        black_box(baseline::publish_points(&baseline::shares(&p, &ds, me)));
    }));
    let o4 = out.record("sprint_opt", &p, "pre_verify_points", sample(pre_samples, || {
        assert!(baseline::verify_points_batch(&p, &ds, &opt));
    }));
    let o5 = out.record("sprint_opt", &p, "pre_derive_lot", sample(pre_samples, || {
        black_box(baseline::derive_lot(&p, &opt));
    }));
    out.record("sprint_opt", &p, "pre_total_of_medians", vec![b1 + b2 + o3 + o4 + o5]);
    let per: Vec<_> = (1..=p.n).map(|j| baseline::aggregate(&p, &ds, j)).collect();
    let blot = &per[0].0;
    let be: Vec<Fr> = (0..p.a).map(|v| challenge(&keys.s_pub, &blot.nonce[0][v], msg)).collect();
    let br: Vec<(usize, Fr)> = (1..=p.n)
        .map(|j| (j, baseline::respond(&p, &be, j, per[j - 1].1[0], keys.sigma[j - 1])))
        .collect();
    let bsigs = baseline::combine_row(&p, blot, &keys, 0, &be, &br).unwrap();
    out.record("sprint", &p, "sign_request_per_sig", sample(SIGN_SAMPLES, || {
        black_box(challenge(&keys.s_pub, &blot.nonce[0][0], msg));
    }));
    let br_t = out.record("sprint", &p, "sign_respond_per_row", sample(SIGN_SAMPLES, || {
        black_box(baseline::respond(&p, &be, me, per[me - 1].1[0], keys.sigma[me - 1]));
    }));
    let bc = out.record("sprint", &p, "sign_combine_per_row", sample(SIGN_SAMPLES, || {
        black_box(baseline::combine_row(&p, blot, &keys, 0, &be, &br).unwrap());
    }));
    out.record("sprint", &p, "sign_member_per_sig", vec![br_t / p.a as f64]);
    out.record("sprint", &p, "sign_combine_per_sig", vec![bc / p.a as f64]);
    out.record("sprint", &p, "verify", sample(SIGN_SAMPLES, || {
        assert!(baseline::verify(&keys.s_pub, msg, &bsigs[0]));
    }));

    // ---------- sizes (bytes), written to the median column
    let size = |x: &Fr| x.compressed_size() as f64;
    let sc = size(&sigs[0].z);
    let pt = sigs[0].r.compressed_size() as f64;
    out.record("mbts", &p, "bytes_signature", vec![pt + 2.0 * sc]);
    out.record("mbts", &p, "bytes_online_per_sig_no_id", vec![3.0 * sc / p.a as f64]);
    out.record("mbts", &p, "bytes_online_per_sig_with_id", vec![(3.0 * sc + 2.0 * (pt + sc)) / p.a as f64]);
    out.record("mbts", &p, "bytes_pre_points_per_member", vec![(2.0 * p.b() as f64 + 4.0) * pt + 5.0 * sc + pt + sc]);
    out.record("mbts", &p, "bytes_pre_dealing_commitments", vec![2.0 * (p.dp() + 1) as f64 * pt]);
    out.record("sprint", &p, "bytes_online_per_sig_no_id", vec![sc / p.a as f64]);
}

fn snowblind_signer(t: usize, out: &mut Out, p: &Params) -> f64 {
    let bs = Bases::new();
    let keys: Vec<IdKey> = (0..=t).map(|_| IdKey::gen()).collect();
    let sid: &[u8] = b"sb-session";
    let c = challenge(&keys[0].pk, &keys[0].pk, b"m");
    let peers = snowblind::peers(&keys, sid, &c);
    let sk = c;
    out.record("snowblind", p, "sign_member_per_sig", sample(SIGN_SAMPLES, || {
        black_box(snowblind::signer(&bs.h, &keys, &peers, sid, &c, &sk));
    }))
}

/// Per-operation measurements of threshold blind BLS (the pairing-based baseline).
fn bls_ops(p: &Params, out: &mut Out) {
    let keys = bls_blind::keygen(p.n, p.t);
    let msg = b"measurement message";
    out.record("bls", p, "sign_request_per_sig", sample(SIGN_SAMPLES, || {
        black_box(bls_blind::blind(msg));
    }));
    let (bm, r) = bls_blind::blind(msg);
    out.record("bls", p, "sign_member_per_sig", sample(SIGN_SAMPLES, || {
        black_box(bls_blind::member_sign(&keys.sks[0], &bm));
    }));
    let parts: Vec<_> = (0..=p.t).map(|i| bls_blind::member_sign(&keys.sks[i], &bm)).collect();
    out.record("bls", p, "sign_combine_per_sig", sample(SIGN_SAMPLES, || {
        black_box(bls_blind::combine(&keys, &bm, &parts, r).unwrap());
    }));
    let sig = bls_blind::combine(&keys, &bm, &parts, r).unwrap();
    out.record("bls", p, "verify", sample(SIGN_SAMPLES, || {
        assert!(bls_blind::verify(&keys.pk, msg, &sig));
    }));
}

/// Number of signatures per run for the schemes without a lot (cost linear in the number of signatures).
const UNBATCHED_SIGS: usize = 32;

/// Snowblind end to end on one core: each signature consists of a request, t+1 signers (three rounds) and verification.
/// The data of the other signers is prepared off the clock; the combiner is not counted.
fn e2e_snowblind(p: &Params, bs: &Bases) -> (f64, f64, usize) {
    let ids: Vec<IdKey> = (0..=p.t).map(|_| IdKey::gen()).collect();
    let sid: &[u8] = b"sb-session";
    let (sk, s_pub) = bsprint::keygen();
    let mut on = 0.0;
    for i in 0..UNBATCHED_SIGS {
        let c = challenge(&s_pub, &s_pub, &i.to_le_bytes());
        let peers = snowblind::peers(&ids, sid, &c);
        let (st, nonce) = bsprint::commit(bs);
        let text = format!("m{i}");
        let t0 = Instant::now();
        let req = blind(&s_pub, &nonce, text.as_bytes());
        for _ in 0..=p.t {
            black_box(snowblind::signer(&bs.h, &ids, &peers, sid, &c, &sk));
        }
        on += t0.elapsed().as_secs_f64();
        // the signature is built with the single-signer scheme so that there is a verifiable output
        let resp = bsprint::respond(sk, st, req.e_star);
        let t1 = Instant::now();
        let sig = bsprint::unblind(bs, &s_pub, &nonce, &req, resp).expect("unblind");
        assert!(verify(bs, &s_pub, text.as_bytes(), &sig));
        on += t1.elapsed().as_secs_f64();
    }
    (0.0, on, UNBATCHED_SIGS)
}

/// Threshold blind BLS end to end on one core.
fn e2e_bls(p: &Params, keys: &bls_blind::Keys) -> (f64, f64, usize) {
    let t0 = Instant::now();
    let mut done = 0;
    for i in 0..UNBATCHED_SIGS {
        let text = format!("m{i}");
        let (bm, r) = bls_blind::blind(text.as_bytes());
        let parts: Vec<_> = (0..=p.t).map(|j| bls_blind::member_sign(&keys.sks[j], &bm)).collect();
        let sig = bls_blind::combine(keys, &bm, &parts, r).expect("combine");
        done += bls_blind::verify(&keys.pk, text.as_bytes(), &sig) as usize;
    }
    (0.0, t0.elapsed().as_secs_f64(), done)
}

/// Sweep the packing factor with n, t fixed.
fn sweep_packing(n: usize, t: usize, scale: usize, out: &mut Out) {
    for a in [1usize, 2, 4, 8, 12, 16] {
        let p = Params::new(n, t, a);
        eprintln!("sweep a={a} ...");
        let bs = Bases::new();
        let keys = dkg(&p);
        let sid: &[u8] = b"sweep-lot";
        let me = 1usize;
        let dealings: Vec<Dealing> = (0..p.qual()).map(|_| deal(&p, &bs)).collect();
        let digest = lot_digest(sid, &dealings);
        let shares: Vec<Vec<Share>> = (1..=p.n).map(|j| aggregate_shares(&p, &dealings, j)).collect();
        let msgs: Vec<PointMsg> = (1..=p.n).map(|j| publish_points(&bs, &keys.ids[j - 1], &digest, j, &shares[j - 1])).collect();
        let used: Vec<&PointMsg> = msgs.iter().collect();
        let pre = out.record("mbts", &p, "sweep_pre_total", sample(3 * scale, || {
            black_box(deal(&p, &bs));
            assert!(check_dealings(&p, &bs, &dealings, me));
            black_box(lot_digest(sid, &dealings));
            black_box(aggregate_shares(&p, &dealings, me));
            black_box(publish_points(&bs, &keys.ids[me - 1], &digest, me, &shares[me - 1]));
            assert!(verify_points_batch(&p, &bs, &keys.ids, &digest, &dealings, &used));
            black_box(derive_lot(&p, &used));
        }));
        out.record("mbts", &p, "sweep_pre_per_slot", vec![pre / (p.a * p.b()) as f64]);
        let ds: Vec<baseline::Dealing> = (0..p.qual()).map(|_| baseline::deal(&p)).collect();
        let opt: Vec<(usize, Vec<G>)> = (1..=p.n).map(|j| (j, baseline::publish_points(&baseline::shares(&p, &ds, j)))).collect();
        let bpre = out.record("sprint_opt", &p, "sweep_pre_total", sample(3 * scale, || {
            black_box(baseline::deal(&p));
            assert!(baseline::check_dealings(&p, &ds, me));
            black_box(baseline::publish_points(&baseline::shares(&p, &ds, me)));
            assert!(baseline::verify_points_batch(&p, &ds, &opt));
            black_box(baseline::derive_lot(&p, &opt));
        }));
        out.record("sprint_opt", &p, "sweep_pre_per_slot", vec![bpre / (p.a * p.b()) as f64]);

        let lot = derive_lot(&p, &used);
        let msg = b"sweep";
        let reqs: Vec<ReqState> = (0..p.a).map(|v| blind(&keys.s_pub, &lot.nonce[0][v], msg)).collect();
        let e: Vec<Fr> = reqs.iter().map(|r| r.e_star).collect();
        let opens: Vec<OpenMsg> = (1..=p.n).map(|j| member_open(&keys.ids[j - 1], sid, 0, j, &shares[j - 1][0])).collect();
        let resps: Vec<RespMsg> = (1..=p.n)
            .map(|j| member_respond(&p, &bs, &lot, &keys.ids, sid, 0, j, &e, &shares[j - 1][0], keys.sigma[j - 1], &opens).unwrap())
            .collect();
        let o = out.record("mbts", &p, "sweep_open_per_row", sample(SIGN_SAMPLES, || {
            black_box(member_open(&keys.ids[me - 1], sid, 0, me, &shares[me - 1][0]));
        }));
        let r = out.record("mbts", &p, "sweep_respond_per_row", sample(SIGN_SAMPLES, || {
            black_box(member_respond(&p, &bs, &lot, &keys.ids, sid, 0, me, &e, &shares[me - 1][0], keys.sigma[me - 1], &opens));
        }));
        out.record("mbts", &p, "sweep_member_per_sig", vec![(o + r) / a as f64]);
        let c = out.record("mbts", &p, "sweep_combine_per_row", sample(SIGN_SAMPLES, || {
            black_box(combine_row(&p, &bs, &lot, &keys, sid, 0, &reqs, &opens, &resps).unwrap());
        }));
        out.record("mbts", &p, "sweep_combine_per_sig", vec![c / a as f64]);
        snowblind_signer(t, out, &p);
    }
}

/// Time to combine one row when the first f response shares are wrong.
fn sweep_faults(p: Params, out: &mut Out) {
    eprintln!("sweep faults ...");
    let bs = Bases::new();
    let keys = dkg(&p);
    let sid: &[u8] = b"fault-lot";
    let dealings: Vec<Dealing> = (0..p.qual()).map(|_| deal(&p, &bs)).collect();
    let digest = lot_digest(sid, &dealings);
    let shares: Vec<Vec<Share>> = (1..=p.n).map(|j| aggregate_shares(&p, &dealings, j)).collect();
    let msgs: Vec<PointMsg> = (1..=p.dp() + 1).map(|j| publish_points(&bs, &keys.ids[j - 1], &digest, j, &shares[j - 1])).collect();
    let used: Vec<&PointMsg> = msgs.iter().collect();
    let lot = derive_lot(&p, &used);
    let msg = b"fault";
    let reqs: Vec<ReqState> = (0..p.a).map(|v| blind(&keys.s_pub, &lot.nonce[0][v], msg)).collect();
    let e: Vec<Fr> = reqs.iter().map(|r| r.e_star).collect();
    let opens: Vec<OpenMsg> = (1..=p.n).map(|j| member_open(&keys.ids[j - 1], sid, 0, j, &shares[j - 1][0])).collect();
    let resps: Vec<RespMsg> = (1..=p.n)
        .map(|j| member_respond(&p, &bs, &lot, &keys.ids, sid, 0, j, &e, &shares[j - 1][0], keys.sigma[j - 1], &opens).unwrap())
        .collect();
    for f in [0usize, 1, p.t / 3, 2 * p.t / 3, p.t] {
        let mut bad = resps.clone();
        for m in bad.iter_mut().take(f) {
            m.pi += Fr::from(1u64);
            m.sig = keys.ids[m.j - 1].sign(&resp_bytes(sid, 0, m.j, &m.e, &m.pi));
        }
        out.record("mbts", &p, &format!("fault_combine_per_row_f{f}"), sample(SIGN_SAMPLES / 2, || {
            let (sigs, traced) = combine_row(&p, &bs, &lot, &keys, sid, 0, &reqs, &opens, &bad).unwrap();
            assert!(sigs.len() == p.a && traced.len() == f);
        }));
    }
}

/// One end-to-end run of MBTS: one lot, every member does all of its work, every row is signed.
/// One thread, one process, no network. Returns (preprocessing s, online s, number of valid signatures).
fn e2e_mbts(p: &Params, bs: &Bases, keys: &Keys, sid: &[u8]) -> (f64, f64, usize) {
    let t0 = Instant::now();
    let mut dealings: Vec<Dealing> = (0..p.n).map(|_| deal(p, bs)).collect();
    dealings.truncate(p.qual());
    let mut shares = Vec::with_capacity(p.n);
    let mut msgs = Vec::with_capacity(p.n);
    for j in 1..=p.n {
        assert!(check_dealings(p, bs, &dealings, j));
        let digest = lot_digest(sid, &dealings);
        shares.push(aggregate_shares(p, &dealings, j));
        msgs.push(publish_points(bs, &keys.ids[j - 1], &digest, j, &shares[j - 1]));
    }
    let used: Vec<&PointMsg> = msgs.iter().collect();
    let digest = lot_digest(sid, &dealings);
    let mut lot = None;
    for _ in 1..=p.n {
        assert!(verify_points_batch(p, bs, &keys.ids, &digest, &dealings, &used));
        lot = Some(derive_lot(p, &used));
    }
    let lot = lot.unwrap();
    let pre = t0.elapsed().as_secs_f64();

    let t1 = Instant::now();
    let mut done = 0usize;
    for u in 0..p.b() {
        let texts: Vec<String> = (0..p.a).map(|v| format!("m{u}-{v}")).collect();
        let reqs: Vec<ReqState> = (0..p.a).map(|v| blind(&keys.s_pub, &lot.nonce[u][v], texts[v].as_bytes())).collect();
        let e: Vec<Fr> = reqs.iter().map(|r| r.e_star).collect();
        let opens: Vec<OpenMsg> = (1..=p.n).map(|j| member_open(&keys.ids[j - 1], sid, u, j, &shares[j - 1][u])).collect();
        let resps: Vec<RespMsg> = (1..=p.n)
            .map(|j| member_respond(p, bs, &lot, &keys.ids, sid, u, j, &e, &shares[j - 1][u], keys.sigma[j - 1], &opens).unwrap())
            .collect();
        let (sigs, bad) = combine_row(p, bs, &lot, keys, sid, u, &reqs, &opens, &resps).unwrap();
        assert!(bad.is_empty());
        done += sigs.iter().zip(&texts).filter(|(s, m)| verify(bs, &keys.s_pub, m.as_bytes(), s)).count();
    }
    (pre, t1.elapsed().as_secs_f64(), done)
}

/// The same scenario for the optimised non-blind baseline.
fn e2e_sprint_opt(p: &Params, keys: &Keys) -> (f64, f64, usize) {
    let t0 = Instant::now();
    let mut ds: Vec<baseline::Dealing> = (0..p.n).map(|_| baseline::deal(p)).collect();
    ds.truncate(p.qual());
    let mut shares = Vec::with_capacity(p.n);
    let mut msgs: Vec<(usize, Vec<G>)> = Vec::with_capacity(p.n);
    for j in 1..=p.n {
        assert!(baseline::check_dealings(p, &ds, j));
        shares.push(baseline::shares(p, &ds, j));
        msgs.push((j, baseline::publish_points(&shares[j - 1])));
    }
    let mut lot = None;
    for _ in 1..=p.n {
        assert!(baseline::verify_points_batch(p, &ds, &msgs));
        lot = Some(baseline::derive_lot(p, &msgs));
    }
    let lot = lot.unwrap();
    let pre = t0.elapsed().as_secs_f64();

    let t1 = Instant::now();
    let mut done = 0usize;
    for u in 0..p.b() {
        let texts: Vec<String> = (0..p.a).map(|v| format!("m{u}-{v}")).collect();
        let e: Vec<Fr> = (0..p.a).map(|v| challenge(&keys.s_pub, &lot.nonce[u][v], texts[v].as_bytes())).collect();
        let resps: Vec<(usize, Fr)> = (1..=p.n)
            .map(|j| (j, baseline::respond(p, &e, j, shares[j - 1][u], keys.sigma[j - 1])))
            .collect();
        let sigs = baseline::combine_row(p, &lot, keys, u, &e, &resps).unwrap();
        done += sigs.iter().zip(&texts).filter(|(s, m)| baseline::verify(&keys.s_pub, m.as_bytes(), s)).count();
    }
    (pre, t1.elapsed().as_secs_f64(), done)
}

fn run_e2e(path: &str, configs: &[(usize, usize, usize, usize)]) {
    let mut out = Out { csv: String::from("scheme,n,t,a,b,metric,median,p95,samples,ci_lo,ci_hi\n") };
    for &(n, t, a, trials) in configs {
        let p = Params::new(n, t, a);
        let bs = Bases::new();
        let keys = dkg(&p);
        let bls_keys = bls_blind::keygen(p.n, p.t);
        for scheme in ["mbts", "sprint_opt", "snowblind", "bls"] {
            eprintln!("e2e {scheme} n={n} t={t} a={a} ...");
            let (mut pre, mut on, mut total, mut thr) = (vec![], vec![], vec![], vec![]);
            for i in 0..trials {
                let sid = format!("e2e-{i}");
                let (x, y, done) = match scheme {
                    "mbts" => e2e_mbts(&p, &bs, &keys, sid.as_bytes()),
                    "sprint_opt" => e2e_sprint_opt(&p, &keys),
                    "snowblind" => e2e_snowblind(&p, &bs),
                    _ => e2e_bls(&p, &bls_keys),
                };
                let expected = if scheme == "mbts" || scheme == "sprint_opt" { p.a * p.b() } else { UNBATCHED_SIGS };
                assert_eq!(done, expected, "invalid signature present");
                pre.push(x);
                on.push(y * 1e3);
                total.push(x + y);
                thr.push(done as f64 / (x + y));
            }
            out.record(scheme, &p, "e2e_pre_s", pre);
            out.record(scheme, &p, "e2e_online_ms", on);
            out.record(scheme, &p, "e2e_total_s", total);
            out.record(scheme, &p, "e2e_throughput_sig_per_s", thr);
            fs::write(path, &out.csv).expect("write csv");
        }
    }
}

/// B-SPRINT (single signer) and S-SPRINT (a = 1): time of each algorithm.
fn bench_constructions(out: &mut Out) {
    eprintln!("B-SPRINT ...");
    let bs = Bases::new();
    let msg = b"measurement message";
    let one = Params { n: 1, t: 0, a: 1 };
    let (s, s_pub) = bsprint::keygen();
    out.record("bsprint", &one, "commit", sample(SIGN_SAMPLES, || {
        black_box(bsprint::commit(&bs));
    }));
    let (_, nonce) = bsprint::commit(&bs);
    out.record("bsprint", &one, "blind", sample(SIGN_SAMPLES, || {
        black_box(blind(&s_pub, &nonce, msg));
    }));
    let (mut tr, mut tu) = (Vec::new(), Vec::new());
    let mut last = None;
    for _ in 0..SIGN_SAMPLES {
        let (st, nonce) = bsprint::commit(&bs);
        let req = blind(&s_pub, &nonce, msg);
        let t0 = Instant::now();
        let resp = black_box(bsprint::respond(s, st, req.e_star));
        tr.push(t0.elapsed().as_secs_f64() * 1e6);
        let t1 = Instant::now();
        let sig = bsprint::unblind(&bs, &s_pub, &nonce, &req, resp).unwrap();
        tu.push(t1.elapsed().as_secs_f64() * 1e6);
        last = Some(sig);
    }
    out.record("bsprint", &one, "respond", tr);
    out.record("bsprint", &one, "unblind", tu);
    let sig = last.unwrap();
    out.record("bsprint", &one, "verify", sample(SIGN_SAMPLES, || {
        assert!(verify(&bs, &s_pub, msg, &sig));
    }));

    for (n, t) in [(32, 9), (64, 15), (128, 31)] {
        let p = Params::new(n, t, 1);
        eprintln!("S-SPRINT n={n} t={t} ...");
        let keys = dkg(&p);
        let sid: &[u8] = b"ssprint-lot";
        let me = 1usize;
        let dealings: Vec<Dealing> = (0..p.qual()).map(|_| deal(&p, &bs)).collect();
        let digest = lot_digest(sid, &dealings);
        let shares: Vec<Vec<Share>> = (1..=p.n).map(|j| aggregate_shares(&p, &dealings, j)).collect();
        let msgs: Vec<PointMsg> = (1..=p.n).map(|j| publish_points(&bs, &keys.ids[j - 1], &digest, j, &shares[j - 1])).collect();
        let used: Vec<&PointMsg> = msgs.iter().collect();
        let pre = out.record("ssprint", &p, "pre_total", sample(7, || {
            black_box(deal(&p, &bs));
            assert!(check_dealings(&p, &bs, &dealings, me));
            black_box(lot_digest(sid, &dealings));
            black_box(aggregate_shares(&p, &dealings, me));
            black_box(publish_points(&bs, &keys.ids[me - 1], &digest, me, &shares[me - 1]));
            assert!(verify_points_batch(&p, &bs, &keys.ids, &digest, &dealings, &used));
            black_box(derive_lot(&p, &used));
        }));
        out.record("ssprint", &p, "pre_per_slot", vec![pre / p.b() as f64]);
        let lot = derive_lot(&p, &used);
        let reqs = vec![blind(&keys.s_pub, &lot.nonce[0][0], msg)];
        let e = vec![reqs[0].e_star];
        let opens: Vec<OpenMsg> = (1..=p.n).map(|j| member_open(&keys.ids[j - 1], sid, 0, j, &shares[j - 1][0])).collect();
        let resps: Vec<RespMsg> = (1..=p.n)
            .map(|j| member_respond(&p, &bs, &lot, &keys.ids, sid, 0, j, &e, &shares[j - 1][0], keys.sigma[j - 1], &opens).unwrap())
            .collect();
        out.record("ssprint", &p, "open", sample(SIGN_SAMPLES, || {
            black_box(member_open(&keys.ids[me - 1], sid, 0, me, &shares[me - 1][0]));
        }));
        out.record("ssprint", &p, "respond", sample(SIGN_SAMPLES, || {
            black_box(member_respond(&p, &bs, &lot, &keys.ids, sid, 0, me, &e, &shares[me - 1][0], keys.sigma[me - 1], &opens));
        }));
        out.record("ssprint", &p, "combine_unblind", sample(SIGN_SAMPLES, || {
            black_box(combine_row(&p, &bs, &lot, &keys, sid, 0, &reqs, &opens, &resps).unwrap());
        }));
        let (sigs, _) = combine_row(&p, &bs, &lot, &keys, sid, 0, &reqs, &opens, &resps).unwrap();
        out.record("ssprint", &p, "verify", sample(SIGN_SAMPLES, || {
            assert!(verify(&bs, &keys.s_pub, msg, &sigs[0]));
        }));
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).cloned().unwrap_or_else(|| "ops".to_owned());
    let path = args.get(2).cloned().unwrap_or_else(|| format!("{mode}.csv"));
    if mode == "e2e" {
        run_e2e(&path, &[(32, 9, 3, 20), (64, 15, 10, 11), (128, 31, 17, 7)]);
        return;
    }
    // The two large configurations only (the (32, 9, 3) run is in results/e2e.csv).
    // Seven trials: [X(1), X(7)] covers the median with probability 1 - 2^-6 > 0.98.
    if mode == "e2e_large" {
        run_e2e(&path, &[(64, 15, 10, 7), (128, 31, 17, 7)]);
        return;
    }
    let scale: usize = 1;
    let mut out = Out { csv: String::from("scheme,n,t,a,b,metric,median_us,p95_us,samples,ci_lo,ci_hi\n") };
    // (n, t, a, number of preprocessing samples)
    for (n, t, a, pre) in [(32, 9, 3, 30), (64, 15, 10, 21), (128, 31, 17, 11)] {
        let p = Params::new(n, t, a);
        bench(p, pre * scale, &mut out);
        snowblind_signer(t, &mut out, &p);
        bls_ops(&p, &mut out);
        fs::write(&path, &out.csv).expect("write csv");
    }
    sweep_packing(64, 10, scale, &mut out);
    fs::write(&path, &out.csv).expect("write csv");
    sweep_faults(Params::new(64, 15, 10), &mut out);
    fs::write(&path, &out.csv).expect("write csv");
    bench_constructions(&mut out);
    fs::write(&path, &out.csv).expect("write csv");
}
