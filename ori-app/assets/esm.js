// Protein scoring with ESM-2, in the tab.
//
// ESM-2 is a language model trained on ~65M natural protein sequences. Give it
// a protein and it says, for each position, which amino acid it expects there.
// Where it is certain, evolution has been keeping that residue fixed, so the
// position is load-bearing; where it is unsure, the position tolerates change.
// That is the whole signal: no structure prediction, no folding.
//
// The model is 33 MB and is fetched from the Hugging Face CDN the first time
// it's used, then kept in the browser's cache. The protein never leaves the
// machine — scoring runs here, in WebAssembly.
//
// Loaded by `protein.rs` through `document::eval`, which runs this as a module
// via dynamic import.

const MODEL = "Xenova/esm2_t12_35M_UR50D";
const LIB = "https://cdn.jsdelivr.net/npm/@huggingface/transformers@3.3.3";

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

/** Download and start the model. Safe to call repeatedly; loads once. */
export function ensure(onProgress) {
  if (ready) return ready;
  ready = (async () => {
    const { AutoTokenizer, AutoModelForMaskedLM, env } = await import(LIB);
    env.allowLocalModels = false;
    // Single-threaded: threads need cross-origin isolation, which would mean
    // serving Ori with COOP/COEP headers. Scoring is sub-second anyway.
    env.backends.onnx.wasm.numThreads = 1;

    // transformers.js reports progress per file; the 33 MB weights dominate,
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
  })();
  return ready;
}

/** One forward pass over `seq`; fills `out` for residues [from, to). */
async function pass(seq, from, to, out) {
  const inputs = await tokenizer(seq.slice(from, to));
  const { logits } = await model(inputs);
  const [, L, V] = logits.dims;
  const data = logits.data;

  // Token 0 is <cls>, so residue i of the window is at row i + 1.
  for (let i = from; i < to; i++) {
    const row = (i - from + 1) * V;
    if (row / V >= L) break;

    let max = -Infinity;
    for (const [v] of keep) {
      const x = data[row + v];
      if (x > max) max = x;
    }
    let sum = 0;
    const ps = [];
    for (const [v, aa] of keep) {
      const p = Math.exp(data[row + v] - max);
      sum += p;
      ps.push([aa, p]);
    }
    let H = 0;
    for (const p of ps) {
      p[1] /= sum;
      if (p[1] > 1e-9) H -= p[1] * Math.log2(p[1]);
    }
    ps.sort((a, b) => b[1] - a[1]);

    out.c[i] = Math.round((1 - H / LOG2_20) * 1000) / 1000;
    out.alt[i] = ps
      .slice(0, 3)
      .filter(([, p]) => p >= 0.01)
      .map(([aa, p]) => `${aa} ${Math.round(p * 100)}%`)
      .join("  ");
  }
}

/**
 * Score one protein.
 * Returns { c, alt }: per residue, how constrained the position is (0 = the
 * model has no expectation, 1 = it is certain), and the three residues it
 * considers most likely there.
 */
export async function score(protein) {
  await ensure(() => {});
  // The model knows the 20 standard amino acids; anything else (a stop codon
  // read through, an ambiguous base) becomes X rather than breaking the pass.
  const seq = protein.toUpperCase().replace(/[^ACDEFGHIKLMNPQRSTVWY]/g, "X");
  const out = { c: new Array(seq.length).fill(0), alt: new Array(seq.length).fill("") };
  if (!seq.length) return out;

  for (let from = 0; from < seq.length; from += STEP) {
    const to = Math.min(from + WINDOW, seq.length);
    await pass(seq, from, to, out);
    if (to === seq.length) break;
  }
  return out;
}
