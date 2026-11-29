# Reference sequences

Third-party GenBank files, kept so that checks can run against sequence nobody here wrote.

They are **reference material for the test suite, not part of Ori**. Nothing in `ori-core` or
`ori-app` reads them at runtime; they are not shipped with the app, and they are not samples
offered to users. The samples a user can open live in `samples/`.

Why they are worth having: every fixture written alongside a parser shares one weakness — the
same person wrote both, so it cannot disagree with it. A real supplier's file can, and twice has.

## Where each came from

| File | Source | What it is for |
|---|---|---|
| `pDONR221.gb` | [Tol2kit](https://tol2kitkwan.genetics.utah.edu/index.php/PDONR221) (Kwan lab, University of Utah), item 218 | A real Gateway donor: `attP1`/`attP2`, `ccdB`, `kanR`. Drives the BP reaction in `gateway.rs`. |
| `pDestTol2pA2.gb` | [Tol2kit](https://tol2kitkwan.genetics.utah.edu/index.php/PDestTol2pA2), item 394 | A real Gateway destination, and a **MultiSite** one: `attR4`/`attR3`. Proves the refusal is right on real files. |
| The ten older vectors | NCBI, by accession (the filename) | Protein and codon checks; see `tools/prot_check.py`. |

The two Gateway files were downloaded from the Tol2kit's own published archives, which the Kwan
lab distributes for the plasmids it supplies. The plasmids themselves are Invitrogen/Thermo
products; these are the sequence records, used here only to test a reader.

## What they already caught

- **`pDestTol2pA2` writes its qualifiers unquoted** — `/label=attR4`, not `/label="attR4"`. That
  is legal GenBank, and a search for `/label="` finds nothing in the whole file. A fixture would
  have been written the quoted way, because that is the way the documentation shows it.
- **Its sites are numbered 3 and 4**, not 1 and 2, because MultiSite Gateway exists. A tool that
  assumed two sites per vector would be wrong about a vector people use every day.
- `attP2` in `pDONR221` is annotated on the **complement** strand while `attP1` is not, which is
  the ordinary convention and not a special case to be handled only when someone reports it.
