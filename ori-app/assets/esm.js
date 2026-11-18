// Protein scoring with ESM-2, in the tab.
//
// ESM-2 is a language model trained on ~65M natural protein sequences. Give it
// a protein and it says, for each position, which amino acid it expects there.
// Where it is certain, evolution has been keeping that residue fixed, so the
// position is load-bearing; where it is unsure, the position tolerates change.
// That is the whole signal: no structure prediction, no folding.
//
// Everything it needs ships with Ori, in `assets/protein/` (fetched and
// verified by `tools/fetch_protein_model.py`): transformers.js, the ONNX
// runtime, and the 35 MB of weights. They are served from Ori's own origin,
// so scoring works offline and the page contacts no other host — remote
// models are switched off below, so a missing file is an error rather than a
// quiet download from somewhere else. The protein never leaves the machine.
//
// Loaded by `protein.rs` through `document::eval`, which runs this as a module
// via dynamic import and passes the folder's URL to `ensure`.

const MODEL = "Xenova/esm2_t12_35M_UR50D";
let BASE = null; // the URL of assets/protein, given by the first `ensure`

// ESM-2 is trained with 1024 positions. Longer proteins are scored in
// overlapping windows so a 2 kb CDS still gets a full strip.
const WINDOW = 1000;
const STEP = 900;

const AA = "ACDEFGHIKLMNPQRSTVWY";
const LOG2_20 = Math.log2(20);

let model = null;
let tokenizer = null;
let ready = null;
let keep = null; // non-amino-acid vocabulary entries, worked out once
let maskId = null; // the <mask> token's id, read out of the vocabulary

/** Load and start the model. Safe to call repeatedly; loads once. */
export function ensure(onProgress, base) {
  if (ready) return ready;
  if (base) BASE = base.replace(/\/$/, "");
  ready = (async () => {
    let lib;
    try {
      lib = await import(BASE + "/transformers.min.mjs");
    } catch (e) {
      ready = null; // let a later attempt try again, e.g. once it's installed
      throw new Error("the protein model isn't installed in this copy of Ori (tools/fetch_protein_model.py)");
    }
    const { AutoTokenizer, AutoModelForMaskedLM, env } = lib;
    // Ori's own copy, and nothing else: no Hugging Face, no CDN.
    env.allowRemoteModels = false;
    env.allowLocalModels = true;
    env.localModelPath = BASE + "/models/";
    env.backends.onnx.wasm.wasmPaths = BASE + "/";
    // The files are already local; the browser's model cache would only keep
    // a second 58 MB copy of them in the profile.
    env.useBrowserCache = false;
    // Single-threaded: threads need cross-origin isolation, which would mean
    // serving Ori with COOP/COEP headers. Scoring is sub-second anyway.
    env.backends.onnx.wasm.numThreads = 1;

    // transformers.js reports progress per file; the 35 MB weights dominate,
    // so track whichever file is largest and ignore the rest.
    let biggest = 0;
    const cb = (e) => {
      if (e.status !== "progress" || !e.total) return;
      if (e.total < biggest) return;
      biggest = e.total;
      onProgress(Math.max(0, Math.min(99, Math.round((e.loaded / e.total) * 100))));
    };

    tokenizer = await AutoTokenizer.from_pretrained(MODEL, { progress_callback: cb });
    model = await AutoModelForMaskedLM.from_pretrained(MODEL, {
      dtype: "q8",
      device: "wasm",
      progress_callback: cb,
    });

    // Which vocabulary slots are real amino acids, so the softmax is over 20
    // options and not over <mask>, <pad> and friends.
    const vocab = tokenizer.model.vocab;
    keep = [];
    for (let i = 0; i < vocab.length; i++) {
      if (AA.includes(vocab[i])) keep.push([i, vocab[i]]);
    }
    // This tokenizer exposes no mask_token/mask_token_id, so read the id
    // straight out of the vocabulary: a token's id is its index there.
    maskId = vocab.indexOf("<mask>");
    if (maskId < 0) maskId = null;
  })();
  return ready;
}

/**
 * The distribution over the 20 amino acids in one row of the logits.
 * Returns the probabilities in `AA` order, plus how concentrated they are
 * (1 - entropy/log2(20)), which is the constraint score.
 *
 * The order matters: `dna::AMINO_ACIDS` on the Rust side indexes into this.
 */
function distribution(data, row) {
  let max = -Infinity;
  for (const [v] of keep) {
    const x = data[row + v];
    if (x > max) max = x;
  }
  let sum = 0;
  const raw = new Array(keep.length);
  for (let k = 0; k < keep.length; k++) {
    raw[k] = Math.exp(data[row + keep[k][0]] - max);
    sum += raw[k];
  }

  // `keep` follows the vocabulary's order, so scatter into AA order.
  const p = new Array(20).fill(0);
  let H = 0;
  for (let k = 0; k < keep.length; k++) {
    const q = raw[k] / sum;
    if (q > 1e-9) H -= q * Math.log2(q);
    p[AA.indexOf(keep[k][1])] = Math.round(q * 10000) / 10000;
  }
  return { c: Math.round((1 - H / LOG2_20) * 1000) / 1000, p };
}

/** One forward pass over `seq`; fills `out` for residues [from, to). */
async function pass(seq, from, to, out) {
  const inputs = await tokenizer(seq.slice(from, to));
  const { logits } = await model(inputs);
  const [, L, V] = logits.dims;

  // Token 0 is <cls>, so residue i of the window is at row i + 1.
  for (let i = from; i < to; i++) {
    if (i - from + 1 >= L) break;
    const d = distribution(logits.data, (i - from + 1) * V);
    out.c[i] = d.c;
    out.p[i] = d.p;
  }
}

/** The 20 standard amino acids, or X for anything the model doesn't know. */
function clean(protein) {
  return protein.toUpperCase().replace(/[^ACDEFGHIKLMNPQRSTVWY]/g, "X");
}

/** A window of up to WINDOW residues containing `i`, centred where it can be. */
function around(i, len) {
  if (len <= WINDOW) return 0;
  return Math.max(0, Math.min(i - (WINDOW >> 1), len - WINDOW));
}

/**
 * Score one protein.
 * Returns { c, p }: per residue, how constrained the position is (0 = the
 * model has no expectation, 1 = it is certain), and the probability of each
 * amino acid there, in `AA` order.
 *
 * This is the cheap reading: one forward pass, with the residue that's
 * actually there still visible. Good for "how conserved is this position",
 * biased towards the wild type for "what else could go here" — see `masked`.
 */
export async function score(protein) {
  await ensure(() => {});
  const seq = clean(protein);
  const out = { c: new Array(seq.length).fill(0), p: new Array(seq.length).fill(null) };
  if (!seq.length) return out;

  for (let from = 0; from < seq.length; from += STEP) {
    const to = Math.min(from + WINDOW, seq.length);
    await pass(seq, from, to, out);
    if (to === seq.length) break;
  }
  for (let i = 0; i < seq.length; i++) {
    if (!out.p[i]) out.p[i] = new Array(20).fill(0);
  }
  return out;
}

/**
 * Masked marginals: re-score `positions` with the residue there hidden.
 *
 * `score` leaves the wild-type residue in plain sight, and the model, being a
 * good one, mostly predicts it back. That is honest for "is this position
 * conserved" but useless for "what else would fit", which is the question a
 * substitution asks. Hiding the position and running again answers that one.
 *
 * One forward pass per position, so this is for the handful of residues a
 * failed domestication actually turns on, never for a whole protein.
 *
 * Returns [{ i, c, p }], skipping any position the tokenizer won't mask.
 */
export async function masked(protein, positions) {
  await ensure(() => {});
  if (maskId == null) throw new Error("this model's vocabulary has no <mask>");
  const seq = clean(protein);

  const out = [];
  for (const i of positions) {
    if (!(i >= 0 && i < seq.length)) continue;
    const from = around(i, seq.length);
    const to = Math.min(from + WINDOW, seq.length);

    // Tokenize the plain window and swap one id, rather than writing "<mask>"
    // into the text and trusting the tokenizer to recognise it. This way the
    // rows still line up with the residues one-for-one, which is the thing
    // that would otherwise go quietly wrong.
    const inputs = await tokenizer(seq.slice(from, to));
    const ids = inputs.input_ids.data;
    const at = i - from + 1; // past <cls>
    if (ids.length !== to - from + 2) {
      throw new Error(`expected ${to - from + 2} tokens for a ${to - from} residue window, got ${ids.length}`);
    }
    ids[at] = typeof ids[at] === "bigint" ? BigInt(maskId) : maskId;

    const { logits } = await model(inputs);
    const [, , V] = logits.dims;
    out.push({ i, ...distribution(logits.data, at * V) });
  }
  return out;
}
