"""Fetch the protein model Ori ships, so scoring needs no network at run time.

Protein scoring (assets/esm.js) runs ESM-2 through transformers.js. Until
2026-11-18 the page downloaded both from public CDNs the first time someone
turned scoring on. Now the files are served from Ori's own origin, out of
`ori-app/assets/protein/`, and this script is how they get there.

Every file is pinned: an exact URL (a fixed transformers.js version, a fixed
model revision) and the SHA-256 of its bytes. A file whose bytes don't match
is refused and not written, so a changed or tampered upstream file cannot
slip into a build. The files are ~55 MB, so they are not committed; run this
once after cloning, and again only if the pins change.

    python tools/fetch_protein_model.py            # fetch and verify
    python tools/fetch_protein_model.py --check    # verify what is there, fetch nothing
    python tools/fetch_protein_model.py --record   # print the hashes of the pinned URLs (to update pins)

Licences: transformers.js is Apache-2.0 (its LICENSE is fetched alongside);
ONNX Runtime Web, compiled into the two ort-wasm files, is MIT; the ESM-2
weights are MIT (Meta AI, facebookresearch/esm), converted to ONNX by Xenova.
See assets/protein/README.md.
"""
import hashlib
import os
import sys
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
DEST = os.path.normpath(os.path.join(HERE, "..", "ori-app", "assets", "protein"))

TRANSFORMERS = "https://cdn.jsdelivr.net/npm/@huggingface/transformers@3.3.3"
MODEL_REV = "545882457bbd444877c1acd8afd4a0b38b2a6a29"
MODEL = f"https://huggingface.co/Xenova/esm2_t12_35M_UR50D/resolve/{MODEL_REV}"
MODEL_DIR = "models/Xenova/esm2_t12_35M_UR50D"

# (path under assets/protein, URL, sha256)
FILES = [
    ("transformers.min.js", f"{TRANSFORMERS}/dist/transformers.min.js", "dae0903ce191c1bc5b54b6d4a06051a51673dcbe0d14bb216137e14108a98718"),
    ("ort-wasm-simd-threaded.jsep.mjs", f"{TRANSFORMERS}/dist/ort-wasm-simd-threaded.jsep.mjs", "2004e7fc76dd246901aaec08a7268cfb9832dcafa9e5a889b7f23f990ffe16ab"),
    ("ort-wasm-simd-threaded.jsep.wasm", f"{TRANSFORMERS}/dist/ort-wasm-simd-threaded.jsep.wasm", "d7de09721a4bbc4f3c8a8b8824da82475189bda7ebcfd9ac83e5b162a7d7d479"),
    ("LICENSE-transformers.js.txt", f"{TRANSFORMERS}/LICENSE", "cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30"),
    (f"{MODEL_DIR}/config.json", f"{MODEL}/config.json", "538a0a0354b82a0155409dd0a059102b7718d0aa1f30f195ed9977737bff39f1"),
    (f"{MODEL_DIR}/tokenizer.json", f"{MODEL}/tokenizer.json", "4baf831a6106761dd66d4a9776b8d6382d790f58c08dc25976f553d6c951e899"),
    (f"{MODEL_DIR}/tokenizer_config.json", f"{MODEL}/tokenizer_config.json", "f8487f6f24410837aff3a2d5d5cfc3150d5fac57930b6a67ff20f14dd875ed98"),
    # The weights' hash is also Hugging Face's own record of the file (its LFS oid
    # at MODEL_REV), checked independently on 2026-11-18.
    (f"{MODEL_DIR}/onnx/model_quantized.onnx", f"{MODEL}/onnx/model_quantized.onnx", "51ec3e06ce32759a584cefe9a5b8ddf6909974f56e2567976708261748518ee9"),
]


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "ori-fetch-protein-model"})
    with urllib.request.urlopen(req, timeout=300) as r:
        return r.read()


def main(argv):
    if "--record" in argv:
        for rel, url, _ in FILES:
            data = get(url)
            print(f'    ("{rel}", ..., "{sha256(data)}"),  # {len(data):,} bytes')
        return 0

    check_only = "--check" in argv
    bad = 0
    for rel, url, want in FILES:
        path = os.path.join(DEST, *rel.split("/"))
        if os.path.exists(path):
            with open(path, "rb") as f:
                if sha256(f.read()) == want:
                    print(f"ok       {rel}")
                    continue
            print(f"MISMATCH {rel} (on disk)")
            if check_only:
                bad += 1
                continue
        elif check_only:
            print(f"MISSING  {rel}")
            bad += 1
            continue
        data = get(url)
        got = sha256(data)
        if got != want:
            print(f"REFUSED  {rel}: sha256 {got}, pinned {want}")
            bad += 1
            continue
        os.makedirs(os.path.dirname(path), exist_ok=True)
        part = path + ".part"
        with open(part, "wb") as f:
            f.write(data)
        os.replace(part, path)
        print(f"fetched  {rel} ({len(data):,} bytes)")
    print("all files present and verified" if not bad else f"{bad} file(s) not right")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
