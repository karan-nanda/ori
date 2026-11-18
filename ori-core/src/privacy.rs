//! What the page is allowed to contact, written down once.
//!
//! Ori's promise is that a sequence never leaves the machine. Until now that was
//! true only because no code happened to send one. This module turns it into a
//! Content-Security-Policy the browser enforces: the page may fetch from its own
//! origin and from the hosts in [`OUTSIDE_HOSTS`], and from nowhere else, so a
//! future bug — or a dependency that phones home — is refused by the browser
//! rather than trusted to behave.
//!
//! The policy is a seatbelt, not a cage, and the doc comments should not claim
//! more. Dioxus runs `document::eval` through `new Function`, so scripts need
//! `'unsafe-eval'`, and the policy does nothing against a top-level navigation.
//! What it does close is the quiet route: `fetch`, `XMLHttpRequest`, beacons,
//! websockets, images and fonts pointed at somebody else's server.
//!
//! Since 2026-11-18 the list of outside hosts is **empty**: protein scoring,
//! the one feature that used to fetch from public CDNs, ships its model with
//! Ori (`ori-app/assets/protein`, `tools/fetch_protein_model.py`). The page may
//! contact its own origin and nothing else, and
//! `the_page_contacts_nothing_but_itself` holds it there. Adding a host back
//! means changing that test, on purpose, with the reason beside the host.

/// A host outside the page's own origin that Ori is allowed to contact, and why.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OutsideHost {
    /// A CSP host source: `https://` and a host, optionally a leading `*.`.
    pub source: &'static str,
    /// What is fetched from it, in words a reviewer can check.
    pub why: &'static str,
    /// Whether scripts may be loaded from it, not only data.
    pub scripts: bool,
}

/// Every host outside the page's origin Ori may contact, each with the reason.
///
/// Empty. It used to hold jsDelivr and Hugging Face (and the storage the hub
/// redirects to), all for protein scoring; that model now ships with Ori. The
/// type stays so that a host, if one is ever truly needed, is added the same
/// way — named, with its reason — and fails the test below until someone
/// decides it should.
pub const OUTSIDE_HOSTS: &[OutsideHost] = &[];

/// The policy as (directive, sources) pairs, in the order they are written.
pub fn directives() -> Vec<(&'static str, Vec<&'static str>)> {
    let outside: Vec<&str> = OUTSIDE_HOSTS.iter().map(|h| h.source).collect();
    let script_hosts: Vec<&str> = OUTSIDE_HOSTS.iter().filter(|h| h.scripts).map(|h| h.source).collect();

    let mut script = vec!["'self'", "'unsafe-eval'", "'wasm-unsafe-eval'"];
    script.extend(&script_hosts);
    // blob: and data: are the page's own bytes: exports are built as blobs,
    // and the map's PNG export draws an SVG blob into a canvas.
    let mut connect = vec!["'self'", "blob:", "data:"];
    connect.extend(&outside);

    vec![
        ("default-src", vec!["'self'"]),
        ("script-src", script),
        ("connect-src", connect),
        // Rust writes inline `style` attributes (the map's sizing, colours).
        ("style-src", vec!["'self'", "'unsafe-inline'"]),
        ("img-src", vec!["'self'", "blob:", "data:"]),
        ("font-src", vec!["'self'", "data:"]),
        ("worker-src", vec!["'self'", "blob:"]),
        ("object-src", vec!["'none'"]),
        ("base-uri", vec!["'none'"]),
        ("form-action", vec!["'none'"]),
    ]
}

/// The policy as the text of a `Content-Security-Policy` meta tag.
pub fn content_security_policy() -> String {
    directives()
        .into_iter()
        .map(|(d, s)| format!("{d} {}", s.join(" ")))
        .collect::<Vec<_>>()
        .join("; ")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sources(directive: &str) -> Vec<&'static str> {
        directives()
            .into_iter()
            .find(|(d, _)| *d == directive)
            .unwrap_or_else(|| panic!("no {directive}"))
            .1
    }

    /// Everything that can carry bytes off the machine names its hosts. A
    /// scheme-wide source (`https:`) or a bare `*` would admit every server on
    /// the internet and make the whole policy decoration.
    #[test]
    fn nothing_admits_the_whole_internet() {
        for (d, srcs) in directives() {
            for s in srcs {
                assert!(
                    !matches!(s, "*" | "http:" | "https:" | "ws:" | "wss:"),
                    "{d} admits {s}, which is every host there is"
                );
                assert!(!s.starts_with("http://"), "{d} admits {s} in clear text");
            }
        }
    }

    /// The directive that matters most: where the page's own code may send a
    /// request. It is our origin, our own blobs, and the listed hosts — nothing
    /// that is not written down in `OUTSIDE_HOSTS` with a reason beside it.
    #[test]
    fn data_goes_only_to_listed_hosts() {
        let listed: Vec<&str> = OUTSIDE_HOSTS.iter().map(|h| h.source).collect();
        for s in sources("connect-src") {
            assert!(
                matches!(s, "'self'" | "blob:" | "data:") || listed.contains(&s),
                "connect-src admits {s}, which OUTSIDE_HOSTS does not account for"
            );
        }
        for (d, srcs) in directives() {
            if d == "connect-src" || d == "script-src" {
                continue;
            }
            for s in srcs {
                assert!(!s.starts_with("https://"), "{d} reaches outside the page: {s}");
            }
        }
    }

    /// The fallback must be tight, since any directive left out inherits it.
    #[test]
    fn the_default_is_the_page_itself() {
        assert_eq!(sources("default-src"), vec!["'self'"]);
    }

    /// The other ways a page can post data: a form, a plugin, a rewritten base
    /// URL for relative links. Ori uses none of them.
    #[test]
    fn forms_plugins_and_base_are_shut() {
        assert_eq!(sources("form-action"), vec!["'none'"]);
        assert_eq!(sources("object-src"), vec!["'none'"]);
        assert_eq!(sources("base-uri"), vec!["'none'"]);
    }

    /// Only a host that must serve code may serve scripts. The model hub hands
    /// over weights, which are data; letting it serve scripts too would widen
    /// the policy for nothing.
    #[test]
    fn only_the_runtime_host_may_serve_scripts() {
        let script = sources("script-src");
        for h in OUTSIDE_HOSTS {
            assert_eq!(script.contains(&h.source), h.scripts, "{}", h.source);
        }
        assert!(OUTSIDE_HOSTS.iter().all(|h| h.source.starts_with("https://")));
        assert!(OUTSIDE_HOSTS.iter().all(|h| !h.why.is_empty()));
    }

    /// The promise in one assertion: the page may send requests to its own
    /// origin and to its own in-memory bytes, and nowhere else at all.
    #[test]
    fn the_page_contacts_nothing_but_itself() {
        assert!(OUTSIDE_HOSTS.is_empty(), "an outside host is back: {OUTSIDE_HOSTS:?}");
        assert_eq!(sources("connect-src"), vec!["'self'", "blob:", "data:"]);
        assert_eq!(sources("script-src"), vec!["'self'", "'unsafe-eval'", "'wasm-unsafe-eval'"]);
        assert!(!content_security_policy().contains("https://"));
    }

    #[test]
    fn the_text_is_what_a_browser_parses() {
        let p = content_security_policy();
        assert!(p.starts_with("default-src 'self'; script-src 'self'"));
        assert!(!p.contains(";;") && !p.ends_with(';'));
        assert_eq!(p.matches("; ").count(), directives().len() - 1);
    }
}
