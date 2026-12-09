use ark_ed25519::EdwardsProjective;
use ark_serialize::CanonicalSerialize;
use blindsprint::blind_sprint::{SlotId, ThresholdSchnorr};
use blindsprint::my_group::MyGroup;
use std::time::Instant;

type G = EdwardsProjective;
type F = ark_ed25519::Fr;

fn interpolate_at_zero(values: &[F], indices: &[usize]) -> F {
    use ark_ff::{Field, Zero};
    let mut result = F::zero();
    for i in 0..values.len() {
        let x_i = F::from(indices[i] as u64);
        let mut lambda_i = F::from(1u64);
        for (j, idx_j) in indices.iter().enumerate() {
            if i == j {
                continue;
            }
            let x_j = F::from(*idx_j as u64);
            let numerator = -x_j;
            let denominator = x_i - x_j;
            let inv = denominator.inverse().expect("duplicate indices");
            lambda_i *= numerator * inv;
        }
        result += values[i] * lambda_i;
    }
    result
}

fn scalar_len_bytes(x: &F) -> usize {
    let mut out = Vec::new();
    x.serialize_compressed(&mut out)
        .expect("scalar serialization failed");
    out.len()
}

fn main() {
    // Larger parameter set to compare performance per signature with SPRINT.
    let n = 32;
    let t = 10;
    let a = 4;
    let b = 8;

    let t0 = Instant::now();
    let (public_key, shares, commitments) = ThresholdSchnorr::<G>::setup(n, t, a);
    let setup_ms = t0.elapsed().as_millis();

    let t1 = Instant::now();
    let mut state = ThresholdSchnorr::<G>::preprocess(n, t, a, b, &public_key);
    let preprocess_ms = t1.elapsed().as_millis();

    // Choose a preprocessed slot.
    let slot_id = SlotId { u: 0, v: 0 };
    let slot = state
        .slots
        .get(&slot_id)
        .expect("preprocessed slot not found")
        .clone();

    let message = b"xin chao blind sprint";
    let cpt = b"cpt:demo:testblind";

    // Requester creates the blind request.
    let t2 = Instant::now();
    let (request, alpha) =
        ThresholdSchnorr::<G>::blind_request(message, cpt, &slot, &public_key);
    let blind_req_ms = t2.elapsed().as_millis();
    let signers: Vec<usize> = (1..=(state.threshold + 1)).collect();

    // Committee returns response shares from the minimum number of parties needed to interpolate (d+1).
    let t3 = Instant::now();
    let response_shares = ThresholdSchnorr::<G>::threshold_blind_response(
        &state,
        &request,
        &shares,
        &commitments,
        &signers,
    )
    .expect("could not create response shares");
    let resp_ms = t3.elapsed().as_millis();

    // 4b) Print the signature information of each signer.
    println!("--- Step 4: Signer response shares ---");
    for rs in &response_shares {
        let party = rs.party_index;
        let s_i = commitments[party - 1];
        let lhs = G::generator() * rs.value;
        let rhs = rs.commitment + s_i * rs.challenge;
        println!(
            "party #{party}: share_valid={}, pi_i={:?}, P_i_len={} bytes",
            lhs == rhs,
            rs.value,
            rs.commitment.to_bytes().len()
        );
    }

    // 5a) Collect the shares to get z' (before unblinding)
    let t4 = Instant::now();
    let values: Vec<F> = response_shares.iter().map(|s| s.value).collect();
    let indices: Vec<usize> = response_shares.iter().map(|s| s.party_index).collect();
    let z_prime = interpolate_at_zero(&values, &indices);
    let aggregate_ms = t4.elapsed().as_millis();

    // 5b) Unblind: z = z' + alpha
    let t5 = Instant::now();
    let z = z_prime + alpha;
    let unblind_ms = t5.elapsed().as_millis();

    // Call the library function to consume the slot and obtain the official signature.
    let t5b = Instant::now();
    let signature_lib = ThresholdSchnorr::<G>::aggregate_and_unblind(
        &mut state,
        &request,
        &response_shares,
        &alpha,
    )
    .expect("could not aggregate/unblind");
    let aggregate_unblind_api_ms = t5b.elapsed().as_millis();

    let signature = (request.r_star, z);
    assert_eq!(signature, signature_lib, "manual signature and API signature do not match");

    // Verify the Schnorr signature publicly.
    let t6 = Instant::now();
    let ok = ThresholdSchnorr::<G>::verify(&public_key, message, cpt, &signature);
    let verify_ms = t6.elapsed().as_millis();

    println!("=== Blind SPRINT demo ===");
    println!("n={n}, t={t}, a={a}, b={b}");
    println!(
        "threshold degree d=t+a-1={}, signers needed={}",
        state.threshold,
        state.threshold + 1
    );
    println!("slots per preprocess = a*b = {}", a * b);
    println!("slot: (u={}, v={})", slot_id.u, slot_id.v);
    println!("response shares: {}", response_shares.len());
    println!("--- Step 5: Aggregate & Unblind ---");
    println!("z' (aggregate) = {:?}", z_prime);
    println!("alpha (blind)  = {:?}", alpha);
    println!("z (unblind)    = {:?}", z);
    println!("--- Step 6: Verify ---");
    println!("verify: {}", if ok { "OK" } else { "FAIL" });
    println!("--- Signature size ---");
    println!("|R*| = {} bytes", signature.0.to_bytes().len());
    println!("|z|  = {} bytes", scalar_len_bytes(&signature.1));
    println!(
        "|sig|= {} bytes (Schnorr standard format)",
        signature.0.to_bytes().len() + scalar_len_bytes(&signature.1)
    );
    println!("--- Timing (ms) ---");
    println!("setup: {setup_ms}");
    println!("preprocess: {preprocess_ms}");
    println!("blind_request: {blind_req_ms}");
    println!("threshold_response: {resp_ms}");
    println!("aggregate_only: {aggregate_ms}");
    println!("unblind_only: {unblind_ms}");
    println!("aggregate_unblind_api: {aggregate_unblind_api_ms}");
    println!("verify: {verify_ms}");

    // Run many rounds to get average figures for the online phase.
    let mut state_bench = ThresholdSchnorr::<G>::preprocess(n, t, a, b, &public_key);
    let rounds = 20usize.min(a * b);
    let mut req_total = 0u128;
    let mut resp_total = 0u128;
    let mut agg_total = 0u128;
    let mut ver_total = 0u128;
    let mut ok_count = 0usize;

    for r in 0..rounds {
        let u = r / a;
        let v = r % a;
        let slot = state_bench
            .slots
            .get(&SlotId { u, v })
            .expect("slot not found")
            .clone();

        let msg = format!("blind-bench-msg-{r}");
        let cpt = b"cpt:bench";

        let tr = Instant::now();
        let (req, alpha_r) =
            ThresholdSchnorr::<G>::blind_request(msg.as_bytes(), cpt, &slot, &public_key);
        req_total += tr.elapsed().as_micros();

        let ts = Instant::now();
        let shares_r = ThresholdSchnorr::<G>::threshold_blind_response(
            &state_bench,
            &req,
            &shares,
            &commitments,
            &signers,
        )
        .expect("response failed");
        resp_total += ts.elapsed().as_micros();

        let ta = Instant::now();
        let sig_r = ThresholdSchnorr::<G>::aggregate_and_unblind(
            &mut state_bench,
            &req,
            &shares_r,
            &alpha_r,
        )
        .expect("aggregate failed");
        agg_total += ta.elapsed().as_micros();

        let tv = Instant::now();
        let ok_r = ThresholdSchnorr::<G>::verify(&public_key, msg.as_bytes(), cpt, &sig_r);
        ver_total += tv.elapsed().as_micros();
        if ok_r {
            ok_count += 1;
        }
    }

    println!("--- Online benchmark summary ---");
    println!("rounds: {rounds}, ok: {ok_count}/{rounds}");
    println!("avg blind_request: {} us", req_total / rounds as u128);
    println!("avg threshold_response: {} us", resp_total / rounds as u128);
    println!("avg aggregate_unblind: {} us", agg_total / rounds as u128);
    println!("avg verify: {} us", ver_total / rounds as u128);

    if !ok {
        std::process::exit(1);
    }
}

