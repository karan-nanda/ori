# The protein model Ori ships

Protein scoring runs ESM-2 in the page, through transformers.js. These files are served from Ori's
own origin, so scoring works offline and the page contacts no outside host.

They are ~55 MB and are **not committed**. After cloning, fetch them once:

```sh
python tools/fetch_protein_model.py          # fetch and verify
python tools/fetch_protein_model.py --check  # verify only
```

Every file is pinned to an exact URL and SHA-256 in that script, and a file that doesn't match is
refused. Without them Ori still works; protein scoring says the model isn't installed.

| File | What it is | Licence |
|---|---|---|
| `transformers.min.mjs` | transformers.js 3.3.3, Hugging Face | Apache-2.0 (`LICENSE-transformers.js.txt`) |
| `ort-wasm-simd-threaded.jsep.mjs`, `.wasm` | ONNX Runtime Web, compiled to WebAssembly, as distributed with transformers.js 3.3.3 | MIT, Microsoft |
| `models/Xenova/esm2_t12_35M_UR50D/` | ESM-2 (35M parameters), 8-bit quantised ONNX conversion by Xenova of `facebook/esm2_t12_35M_UR50D`, revision `545882457bbd444877c1acd8afd4a0b38b2a6a29` | MIT, Meta AI (facebookresearch/esm) |

ESM-2: Lin et al., "Evolutionary-scale prediction of atomic-level protein structure with a language
model", *Science* 379 (2023).
