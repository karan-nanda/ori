# Security and privacy

For the person reviewing Ori before a team is allowed to use it.

Ori is a plasmid editor that runs as a web page or as a Windows desktop app. **There is no
server.** No account, no tenant, no database, no telemetry, no outbound request. Every sequence a
person opens is parsed and analysed on their own machine, and the files Ori keeps are ordinary
files in a folder their IT department already backs up.

Most of a vendor questionnaire asks how a service protects data it holds. Ori holds none, which
makes most of those questions answerable in a line. The ones that do not dissolve that way are
answered below in full, including the two places where the honest answer is a limit rather than a
control.

Everything here is a statement about code in this repository, and the sections are written so a
reviewer can check each one against it. The claims that could rot silently are held by tests —
see "How these claims are checked".

## The short answers

| Question | Answer |
|---|---|
| Where is our data stored? | On the machine running Ori. Nowhere else. |
| Who else can see it? | Whoever can read that folder, or that browser profile. Ori adds no other reader. |
| What does the application send over the network? | Nothing. The web page is allowed to contact its own origin and no other host, enforced by the browser. |
| Is data encrypted in transit? | There is no transit. Serve the page over HTTPS and the page itself is; the sequences never move. |
| Is data encrypted at rest? | Not by Ori. It writes plain GenBank text, deliberately — see "Where data lives". Use the disk encryption you already run (BitLocker). |
| Do you support SAML / OIDC / SCIM? | There is nothing to sign in to. See "Access control and single sign-on". |
| Where is it hosted? Which sub-processors? | Wherever you put the static files. None. |
| Is there an audit trail? | Yes, with one limit stated plainly — see "The audit trail". |
| Is there a DPA / is personal data processed? | Ori processes one personal field: the author name a user types, kept in their own history file. Nothing is transmitted. |
| Penetration test report? | None. No service is exposed to test. The attack surface is a static page and a local file parser. |
| SOC 2 / ISO 27001? | No. Both certify the operation of a service; there is no service. |
| Is the source auditable? | Yes. MIT, and the whole of the biology is 8 third-party crates. |

## Where data lives

| | Web | Desktop |
|---|---|---|
| Sequences being edited | In the tab's memory only | In the app's memory only |
| Library, history, author name | `localStorage` for that browser profile and origin | Files in `%APPDATA%\Ori` (`ori_core::store::data_dir`, overridable with `ORI_DATA_DIR`) |
| Exports | Download folder, chosen by the person | Chosen in a Save dialog |

The kept files are **the same GenBank text Ori exports**. That is a deliberate choice against a
database or an encrypted blob: a person can open, copy, diff, back up or email their library with
any tool they already have, and nothing they rely on is trapped behind this program continuing to
exist. The cost is that the file is readable by anything that can read the folder, which is the
same guarantee as every other document on that machine, and the same control — the filesystem's.

Writes are atomic and keep the previous copy (`ori_core::store`): the new text is written beside
the real file and renamed over it only once it is complete, and the version it replaced is kept
as `<name>.bak`. A crash, a full disk or a pulled plug mid-save cannot leave a person with less
than they had. "Nothing kept yet" and "could not read what was kept" are distinguished
everywhere, so a read failure never ends with an empty library saved over the only copy.

## What leaves the machine

Nothing. This is enforced rather than promised: the page carries a Content-Security-Policy
generated from `ori_core::privacy`, and the list of hosts outside its own origin that Ori may
contact is **empty**.

```
default-src 'self'; script-src 'self' 'unsafe-eval' 'wasm-unsafe-eval'; connect-src 'self' blob: data:; style-src 'self' 'unsafe-inline'; img-src 'self' blob: data:; font-src 'self' data:; worker-src 'self' blob:; object-src 'none'; base-uri 'none'; form-action 'none'
```

What that closes is the quiet route — `fetch`, `XMLHttpRequest`, beacons, websockets, and images
or fonts pointed at somebody else's server. What it does not close is a top-level navigation, and
`'unsafe-eval'` is there because the UI framework calls `new Function`. The module says so in its
own doc comment; a policy described as more than it is would be worse than none.

No HTTP client is linked into either build. Protein scoring, the one feature that ever fetched
anything, ships its model with Ori (`ori-app/assets/protein`, 59 MB, pinned by SHA-256 and
fetched once at setup by `tools/fetch_protein_model.py`), so scoring works with the network
unplugged.

## Access control and single sign-on

The question behind "do you support SSO" is usually one of three, and they have different
answers here:

- **Can we control who opens it?** Yes, with the controls you already run. Ori is a static page
  — put it behind whatever fronts your other internal pages — or an MSI you deploy through
  Intune or SCCM. The data is files, so read and write access to a team's library is the drive's
  permissions, administered by the people who already administer that drive.
- **Can we centrally deprovision someone?** Yes, by the same route: revoke their access to the
  folder, or remove the app. There is no account left behind holding a copy of anything, because
  there is no account.
- **Can we see Ori in our identity provider's inventory of applications?** No. It has no tenant
  to appear in, and adding SAML or SCIM would mean standing up the first server Ori has ever
  needed — which would also end the property above it, that nothing leaves the building. If this
  control is mandatory for your environment, say so: it is a product decision, not an oversight,
  and the trade should be made deliberately rather than quietly.

## Sharing between people

A team shares one GenBank file holding the library and its history, kept wherever that team
already keeps things — a network drive, a Dropbox folder, a git repository. Each person reads it,
merges it with their own copy, and writes it back. Nobody runs a service and nobody signs in
(`ori_core::sync`).

The merge is a pure function of the two sides and is tested for convergence: merging their copy
into mine and mine into theirs reaches the same answer, histories union rather than overwrite,
and when two copies disagree and neither can be dated, **both are kept** — an extra construct
called `pUC19_2` is a nuisance where a silently discarded one is a disaster. Nothing is ever
destroyed by a merge; a superseded copy stays in the history and can be restored.

## The audit trail, and what it does not prove

Every change to a construct in the library is recorded with what changed, when, and who — name,
timestamp, a description of the edit — and any revision can be restored.

**The limit, stated plainly: "who" is a name the user typed, and Ori verifies it against
nothing.** There is no server to verify it against. For an informal team that is exactly enough.
For a regulated workflow it is a label, not evidence, and it should not be presented to an
auditor as the second.

Making it evidence means signing revisions, which means keys, which means the first piece of
infrastructure Ori has ever required — and the same trade as SSO above, since it is also the
thing that would end "nothing leaves the building". If you need signed, attributable revisions,
that is a conversation to have before a trial, not after.

## The desktop app

- **Windows only** at present, shipped as an MSI (`dx bundle`), because biotech and pharma IT
  deploy through Intune and SCCM, which expect one. Installs per machine as "Ori"; the program is
  `ori-plasmid.exe`.
- **The UI is a WebView2 window** — the same Edge runtime Windows already ships and patches —
  loading local assets only. The Rust binary is the whole application; there is no bundled
  browser to patch separately.
- **No auto-update, no update check.** The app never calls out, which also means it will not tell
  you a new version exists. Deploy new versions the way you deploy everything else. The MSI
  upgrade code is pinned so a later version upgrades in place.
- **The installer is not code-signed.** Windows SmartScreen will warn on first run, and a
  reviewer should treat an unsigned installer accordingly. This is an open item (below), not a
  claim that signing does not matter.
- **Native file dialogs** are used for Save and Open, so the person always chooses where a file
  goes, and Windows records their choice in its own Recent list as it does for any program.

## Supply chain

- **MIT licensed**, source in this repository, `Cargo.lock` committed so a build is reproducible
  from pinned versions.
- **The biology depends on two crates.** `ori-core` — every parser, the enzyme catalogue, the
  thermodynamics, the gel model, all of it — names `gb-io` and `quick-xml`, and those pull in six
  more (`nom`, `memchr`, `itertools`, `either`, `circular`, `thiserror`): eight in total, which
  `cargo tree -p ori-core -e normal` prints in full. The file formats Ori reads are parsed by code
  a reviewer can finish reading.
- **The desktop build's tree is large** (around 670 crates) and almost all of it is the UI
  framework and the webview binding (Dioxus, wry, tao) and their platform plumbing. None of it is
  an HTTP client: `cargo tree -e normal -i reqwest` finds nothing in either build.
- **Ori's own code contains no `unsafe`.** Neither crate has a single `unsafe` block.
- **The protein model is pinned by hash**, not committed, and fetched once by a script that
  refuses a file whose SHA-256 does not match (`tools/fetch_protein_model.py`). It is ESM-2
  (Meta AI, MIT) run through transformers.js (Apache-2.0), both installed with Ori.

## How these claims are checked

Not by this document. The claims above that could become false without anyone noticing are held
by tests that fail when they do:

- `privacy::the_page_contacts_nothing_but_itself` — the outside-host list is empty and the policy
  admits nothing else. Adding a host back means editing that test, on purpose, with the reason
  written beside the host.
- `privacy::nothing_admits_the_whole_internet` — no directive admits a scheme or a wildcard, and
  nothing is admitted in clear text.
- `privacy::the_write_up_matches_the_code` — the policy text, the dependency list and the
  "no `unsafe`" claim **in this file** are compared against the code. A security write-up that
  has drifted from the program is worse than none, so this file cannot drift.
- `drive26.py` records every network request a real session makes, in a real browser.
- `drive32.py` runs protein scoring with every outside request refused, in the browser and in
  the desktop app, so the offline claim is checked by failing the network rather than by trusting
  the policy.

As of 2026-11-23: 445 tests in `ori-core`, 30 in `ori-app`, and 56 end-to-end browser scripts
driving the real application.

## What Ori does not claim

- No certification. No SOC 2, no ISO 27001, no penetration test report, and no audited SDLC.
- No encryption at rest of its own, no key management, no secrets.
- No verified identity on the audit trail (above).
- No central administration, inventory or policy enforcement.
- Not multi-tenant, because not tenanted.

If any of those is a hard requirement, Ori is the wrong shape for that requirement, and the right
time to find that out is now.

## Reporting a vulnerability

Report privately through GitHub's advisory form at
<https://github.com/karan-nanda/ori/security/advisories/new>, which is enabled on the repository.
It is private until an advisory is published, so a report does not disclose the issue by being
filed.

**There is still no response-time commitment, and this document will not invent one**: no named
contact, no acknowledgement window, no fix deadline. A channel that is read when someone gets to
it is worth saying plainly, because a stated SLA nobody is rostered to meet is worse than none.
That is the remaining half of open item 2 below.

What is worth reporting: anything that makes bytes leave the
machine; anything that makes Ori write outside its own data folder or the file a person chose; a
crafted GenBank, FASTA or `.dna` file that does more than fail to parse; and any way the audit
history can be altered without the change showing in it. Please include what you did, what
happened, and the version from Ori's About panel.

## Open items

Three, each needing a decision rather than code:

1. **Code signing.** An EV or OV certificate, and signing in the bundle step. Until then the MSI
   is unsigned and SmartScreen says so.
2. **A named security contact with a stated response time.** The channel itself now exists
   (GitHub private advisories, above); what is missing is a person answering to it and a window
   they are held to.
3. **Whether SSO and signed revisions are ever built**, which means deciding whether Ori keeps
   the no-server property that makes the rest of this document short.
