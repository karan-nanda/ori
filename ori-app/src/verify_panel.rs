//! "Is my construct right?" — the traces come back, and Ori answers.
//!
//! This sits inside the Primers tab rather than a tab of its own, which is
//! where it belongs anyway: plan the walk, send the plate, read the traces
//! back. (The tab bar also only just fits seven, which is why the Library
//! holds two views behind a switch rather than taking an eighth.)
//!
//! The shape of the screen follows the shape of the claim. The verdict is
//! one line, large, and never hedged. Under it is what the verdict rests on
//! — the reads, the coverage, the differences — because a verdict a reviewer
//! cannot check is an opinion.

use dioxus::prelude::*;
use ori_core::ab1;
use ori_core::colonies;
use ori_core::plasmid::Strand;
use ori_core::record;
use ori_core::verify::{self, Difference, Effect, Outcome, Read, Verdict, Whose};

use crate::{Sel, use_ori};

/// Reads the user has handed over this session, with where each came from.
#[derive(Clone, PartialEq, Default)]
pub struct Reads {
    pub reads: Vec<Read>,
    /// The traces behind those reads, by read name, for the ones that came
    /// from a trace file and carry a picture. Kept beside the reads rather
    /// than inside them: the verdict is reached from the calls and their
    /// scores alone, and nothing in `ori_core::verify` should be able to
    /// reach the chromatogram at all.
    pub traces: Vec<(String, ab1::Trace)>,
    /// Files that could not be read at all, and why.
    pub refused: Vec<(String, String)>,
}

impl Reads {
    /// The same pile, narrowed to one colony's reads — traces and all, so
    /// looking at one colony shows its chromatograms and not the plate's.
    fn only(&self, keep: &[Read]) -> Reads {
        let names: Vec<&str> = keep.iter().map(|r| r.name.as_str()).collect();
        Reads {
            reads: keep.to_vec(),
            traces: self
                .traces
                .iter()
                .filter(|(n, _)| names.contains(&n.as_str()))
                .cloned()
                .collect(),
            refused: Vec::new(),
        }
    }
}

#[component]
pub fn VerifyView() -> Element {
    let ori = use_ori();
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let mut reads = use_signal(Reads::default);
    // A different molecule is a different question, so the traces go with it
    // rather than being silently checked against the wrong construct.
    use_effect(move || {
        ori.doc.read();
        reads.set(Reads::default());
    });

    let held = reads.read().clone();
    // A plate, not a tube. Sixteen files off eight colonies pooled into one
    // verdict is not a cautious answer, it is a meaningless one: the reads
    // disagree with each other, and the disagreement is the point. So when
    // the names say there is more than one colony here, that is the question
    // Ori answers — and it says which rule it grouped them by, with a way
    // back for a bench whose naming defeats it.
    let plate = colonies::group(&held.reads);
    let many = plate.len() > 1;
    let mut looking = use_signal(|| None::<String>);
    let mut together = use_signal(|| false);
    use_effect(move || {
        reads.read();
        looking.set(None);
        together.set(false);
    });

    let focus: Option<Reads> = if !many || together() {
        (!held.reads.is_empty()).then(|| held.clone())
    } else {
        looking()
            .and_then(|name| plate.iter().find(|c| c.name == name).cloned())
            .map(|c| held.only(&c.reads))
    };
    let verdict = focus.as_ref().map(|f| verify::verify(&p, &f.reads));
    let shown = focus.unwrap_or_default();

    rsx! {
        h3 { "Check it against its sequencing" }
        p { class: "muted small-text",
            "Add the .ab1 traces from this construct. Ori places each read, trims it by its own quality scores, and says whether the molecule is the one on screen — and where it is not."
        }

        label { class: "button primary",
            "Add traces…"
            input {
                r#type: "file",
                accept: ".ab1,.abi,.fasta,.fa,.seq,.txt",
                multiple: true,
                style: "display:none",
                onchange: move |e| {
                    let files = e.files();
                    spawn(async move {
                        let mut got = reads.peek().clone();
                        for f in files.into_iter() {
                            let name = f.name();
                            match f.read_bytes().await {
                                Err(err) => got.refused.push((name, err.to_string())),
                                Ok(bytes) => match read_one(&bytes, &name) {
                                    Ok((r, trace)) => {
                                        got.reads.retain(|old| old.name != r.name);
                                        got.traces.retain(|(n, _)| *n != r.name);
                                        if let Some(tr) = trace {
                                            got.traces.push((r.name.clone(), tr));
                                        }
                                        got.reads.push(r);
                                    }
                                    Err(why) => got.refused.push((name, why)),
                                },
                            }
                        }
                        reads.set(got);
                    });
                },
            }
        }
        if !held.reads.is_empty() {
            button {
                class: "ghost",
                onclick: move |_| reads.set(Reads::default()),
                "Clear"
            }
        }

        for (name , why) in held.refused.iter() {
            p { class: "warn small-text", "{name}: {why}" }
        }

        if many && !together() {
            if let Some(name) = looking() {
                button {
                    class: "linklike",
                    onclick: move |_| looking.set(None),
                    "\u{2190} all {plate.len()} colonies"
                }
                h4 { "{name}" }
            } else {
                Plate { picks: colonies::pick(&p, &plate), looking, together }
            }
        }

        if let Some(v) = verdict {
            VerdictBlock {
                verdict: v.clone(),
                name: p.name.clone(),
                len: p.len(),
                held: shown.clone(),
            }
            if v.outcome != Outcome::Confirmed {
                WhoseReads { reads: shown.reads.clone(), mine: p.name.clone() }
            }
            SaveRecord { verdict: v.clone(), reads: shown.reads.clone() }
            RecordInHistory { verdict: v }
        }
    }
}

/// The plate: every colony judged, best first, and one sentence above them
/// saying which to pick.
///
/// The sentence is the feature. A ranked list on its own quietly invites
/// somebody to take the top row, and the top row of a list of bad clones is
/// a bad clone — so [`colonies::advice`] names a colony only when there is
/// one worth naming, and says "none of these" when there is not.
#[component]
fn Plate(picks: Vec<colonies::Pick>, looking: Signal<Option<String>>, together: Signal<bool>) -> Element {
    let best = picks.first().cloned();
    let class = match best.as_ref().map(|b| b.grade) {
        Some(g) if g.is_usable() => "ok",
        Some(colonies::Grade::CleanSoFar { .. }) | None => "unsure",
        _ => "bad",
    };
    rsx! {
        div { class: "verdict {class}", "{picks.len()} colonies" }
        p { "{colonies::advice(&picks)}" }
        table { class: "list",
            thead {
                tr {
                    th { "Colony" }
                    th { class: "num", "Traces" }
                    th { "What Ori found" }
                }
            }
            tbody {
                for pick in picks.iter() {
                    PlateRow { pick: pick.clone(), looking }
                }
            }
        }
        p { class: "muted small-text",
            "Grouped by file name: everything before the last underscore or dash is taken as the colony. "
            "Ori shows the grouping rather than applying it quietly, because a bench whose files are named "
            "differently needs to be able to see that it guessed wrong."
        }
        div { class: "record-save",
            button {
                class: "ghost",
                title: "Place every read on the construct as though they all came from one tube",
                onclick: move |_| together.set(true),
                "These are all one tube — check them together"
            }
        }
    }
}

#[component]
fn PlateRow(pick: colonies::Pick, looking: Signal<Option<String>>) -> Element {
    let name = pick.colony.clone();
    let (word, class) = match pick.grade {
        colonies::Grade::Confirmed => ("confirmed", "checkmark ok"),
        colonies::Grade::SilentOnly { .. } => ("usable", "checkmark ok"),
        colonies::Grade::CleanSoFar { .. } => ("not confirmed", "muted"),
        colonies::Grade::Broken { .. } => ("broken", "warn"),
        colonies::Grade::NotThisConstruct => ("not this construct", "warn"),
    };
    rsx! {
        tr {
            td { class: "name",
                button {
                    class: "linklike",
                    title: "Look at this colony's reads, coverage and differences",
                    onclick: move |_| looking.set(Some(name.clone())),
                    "{pick.colony}"
                }
            }
            td { class: "num", "{pick.reads}" }
            td {
                span { class: "{class}", "{word}" }
                " · {pick.why()}"
            }
        }
    }
}

/// One file to one read, and the trace behind it where there is one. A trace
/// brings its quality scores; a FASTA or a pasted read does not, and must not
/// be treated as though it did.
pub fn read_one(bytes: &[u8], name: &str) -> Result<(Read, Option<ab1::Trace>), String> {
    if bytes.starts_with(b"ABIF") || name.to_ascii_lowercase().ends_with(".ab1") {
        return ab1::parse(bytes, name)
            .map(|t| (Read::from_trace(&t), Some(t)))
            .map_err(|e| e.to_string());
    }
    // A FASTA record, or just bases.
    let text = String::from_utf8_lossy(bytes);
    let body: String = text.lines().filter(|l| !l.starts_with('>')).collect::<Vec<_>>().join("");
    let label = text
        .lines()
        .find(|l| l.starts_with('>'))
        .map(|l| l.trim_start_matches('>').trim().to_string())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| name.to_string());
    let read = Read::plain(&label, body.as_bytes());
    if read.bases.len() < 20 {
        return Err("no sequence in this file".into());
    }
    Ok((read, None))
}

/// How much of a construct the reads have to cover before Ori will name it.
///
/// A tenth, because one primer walk covers a fraction of a plasmid on
/// purpose and demanding more would refuse the ordinary case — but not
/// nothing, because a construct the reads merely graze is not an answer, and
/// offering it as one would send somebody to relabel a tube on Ori's say-so.
const ENOUGH_TO_NAME: f64 = 0.10;

/// "Then what did I sequence?"
///
/// The bad verdict is the least informative one, and in a real lab it nearly
/// always has the same cause: the tube was not what the label said. A plate
/// column read off by one, two preps swapped at the bench, a glycerol stock
/// named by somebody who left. The team's whole library is a file Ori
/// already has, so the question is answerable in the same second the bad
/// news arrives — which turns a wasted plate into a five-minute correction.
///
/// Offered from any verdict that is not a clean confirmation, not only from
/// "nothing placed": a wrong tube that shares a backbone with the construct
/// on screen produces reads that partly land, and so looks exactly like a
/// construct that has gone wrong.
#[component]
fn WhoseReads(reads: Vec<Read>, mine: String) -> Element {
    let ori = use_ori();
    let mut searched = use_signal(|| false);
    if ori.library.read().is_empty() {
        return rsx! {
            p { class: "muted small-text",
                "Add your constructs to the Library and Ori can also tell you which one these reads are of."
            }
        };
    }
    if !searched() {
        return rsx! {
            div { class: "record-save",
                button {
                    class: "ghost",
                    title: "Place these reads on every construct in the library",
                    onclick: move |_| searched.set(true),
                    "Then what did I sequence? Search the library"
                }
            }
        };
    }
    let found: Vec<Whose> = {
        let lib = ori.library.read();
        verify::whose(lib.entries(), &reads, ENOUGH_TO_NAME)
    };
    rsx! {
        h4 { "What these reads are of" }
        if found.is_empty() {
            p { class: "muted small-text",
                "These reads do not land on anything in the library. Ori names only constructs they "
                "genuinely cover — sending somebody to relabel a tube on a guess is worse than saying nothing."
            }
        } else {
            table { class: "list",
                tbody {
                    for w in found.iter().take(5) {
                        tr {
                            td { class: "name", "{w.name}" }
                            td {
                                if w.verdict.outcome == Outcome::Confirmed {
                                    span { class: "checkmark ok", "confirmed · " }
                                }
                                "{(w.fraction() * 100.0).round() as i64}% covered"
                            }
                        }
                    }
                }
            }
            if found[0].verdict.outcome == Outcome::Confirmed && found[0].name != mine {
                p { class: "warn", "These are reads of {found[0].name}, not {mine}." }
            }
        }
    }
}

/// Put this check into the construct's own history.
///
/// The verdict says what is true today; the history says when anybody last
/// looked, and that is a different question with a different reader. For a
/// team that has to show its working, "checked on the 19th by K. Nanda,
/// confirmed" belongs on the construct's own timeline beside the edits that
/// made it — and in Ori that timeline is a file on their own drive, which is
/// the part no hosted editor can offer.
///
/// Recorded even when nothing about the molecule changed, because a check
/// that finds nothing changed is the ordinary good result, and a second
/// check next month is a second event even though it says the same thing.
#[component]
fn RecordInHistory(verdict: Verdict) -> Element {
    let ori = use_ori();
    let mut done = use_signal(|| false);
    // A new molecule is a different question, so the button comes back.
    use_effect(move || {
        ori.doc.read();
        done.set(false);
    });
    let who = ori.author.read().clone();
    rsx! {
        div { class: "record-save",
            button {
                class: "ghost",
                disabled: done(),
                title: "Add this check to the construct's history, with today's date and the name in the Library tab",
                onclick: move |_| {
                    let verdict = verdict.clone();
                    let Some(p) = ori.plasmid.peek().clone() else { return };
                    let note = verdict.history_note(p.len());
                    let what = note.first().cloned().unwrap_or_default();
                    ori.record_revision(move |h, who| {
                        h.record_check(who, "", &p, note);
                        true
                    });
                    done.set(true);
                    ori.notice.clone().set(Some(format!("Recorded in the history · {what}")));
                },
                if done() { "Recorded in the history" } else { "Record this check in the history" }
            }
            span { class: "muted small-text",
                if who.trim().is_empty() {
                    "Kept with the construct, dated. Put your name in the Library tab and it will be recorded too."
                } else {
                    "Kept with the construct, dated, under {who}. Ori does not verify the name."
                }
            }
        }
    }
}

/// The verdict as a file to keep.
///
/// A verdict on a screen settles an argument today; a team that has to show
/// an auditor needs it in something they can attach to a batch record. The
/// date is read from the browser's clock at the moment it is written rather
/// than when the traces were loaded, and the name is the one already used
/// for the version history: a record saying who checked it is worth having
/// even though — and the record says this itself — nobody verifies it.
#[component]
fn SaveRecord(verdict: Verdict, reads: Vec<Read>) -> Element {
    let ori = use_ori();
    rsx! {
        div { class: "record-save",
            button {
                class: "ghost",
                title: "A plain-text record of this check: what was read, what differed, and the standard it was judged by",
                onclick: move |_| {
                    let (verdict, reads) = (verdict.clone(), reads.clone());
                    spawn(async move {
                        let Some(p) = ori.plasmid.peek().clone() else { return };
                        let when = document::eval("return new Date().toISOString().replace('T', ' ').slice(0, 16)")
                            .join::<String>()
                            .await
                            .unwrap_or_default();
                        let who = ori.author.peek().clone();
                        let text = record::report(&p, &reads, &verdict, &when, &who);
                        let name = record::file_name(&p);
                        ori.offer(name, crate::save::Payload::Text(text), String::new(), |_| {});
                    });
                },
                "{crate::save::VERB} the record…"
            }
            span { class: "muted small-text",
                "Plain text: what was read, what differed, and the standard it was judged by."
            }
        }
    }
}

#[component]
fn VerdictBlock(verdict: Verdict, name: String, len: usize, held: Reads) -> Element {
    let ori = use_ori();
    let v = verdict;
    // Which difference the peaks are being shown for, if any.
    let mut peeking = use_signal(|| None::<usize>);
    // The verdict's own word, which is the first thing anybody reads.
    let (word, class) = match v.outcome {
        Outcome::Confirmed => ("Confirmed", "verdict ok"),
        Outcome::Differs => ("Differs from its design", "verdict bad"),
        Outcome::Incomplete => ("Not fully read", "verdict unsure"),
        Outcome::NothingPlaced => ("No read matches", "verdict unsure"),
    };
    let covered = v.covered();
    let both = v.confirmed_both_ways();
    let pct = |x: usize| (x as f64 * 100.0 / len.max(1) as f64).round() as usize;
    let confident: Vec<&Difference> = v.confident().collect();
    let doubtful = v.differences.len() - confident.len();

    rsx! {
        div { class: "{class}",
            strong { "{word}" }
            div { class: "small-text", "{v.summary(&name, len)}" }
        }

        h3 { "Coverage" }
        table { class: "list",
            tbody {
                tr {
                    td { "Read at all" }
                    td { class: "num", "{covered} / {len} bp" }
                    td { class: if covered == len { "num unique" } else { "num warn" }, "{pct(covered)}%" }
                }
                tr {
                    td {
                        title: "Read in both directions, so two traces had to agree — the standard a reviewer asks for",
                        "Read both ways"
                    }
                    td { class: "num", "{both} / {len} bp" }
                    td { class: "num muted", "{pct(both)}%" }
                }
            }
        }
        if !v.unread.is_empty() {
            p { class: "muted small-text",
                "Nobody read {v.unread.len()} stretch(es). Nothing disagreeing there is not the same as agreement."
            }
            div { class: "chips",
                for (a , b) in v.unread.iter().take(12).cloned() {
                    button {
                        class: "chip",
                        title: "Select this unread stretch",
                        onclick: move |_| {
                            ori.select(Sel::Region { start: a, end: b, label: "Unread".into() });
                        },
                        "{a + 1}..{b} ({b - a} bp)"
                    }
                }
            }
        }

        h3 { "Reads" }
        table { class: "list",
            tbody {
                for r in v.reads.iter().cloned() {
                    {
                        let placed = r.placed.clone();
                        let (where_, ident) = match &placed {
                            Some(pl) => (
                                format!(
                                    "{}..{} {}",
                                    pl.start + 1,
                                    pl.end,
                                    if pl.strand == Strand::Reverse { "←" } else { "→" },
                                ),
                                format!("{:.1}%", pl.identity * 100.0),
                            ),
                            None => ("not on this molecule".to_string(), "—".to_string()),
                        };
                        let note = match (&placed, r.unscored) {
                            (Some(_), true) => "no quality scores in the file".to_string(),
                            (Some(pl), false) => format!(
                                "mean Q{:.0} · {} bp trimmed",
                                pl.mean_quality.unwrap_or(0.0),
                                r.trimmed.0 + r.trimmed.1
                            ),
                            (None, _) => "a trace from another tube reads like this".to_string(),
                        };
                        let jump = placed.as_ref().map(|pl| (pl.start, pl.end));
                        rsx! {
                            tr {
                                class: if placed.is_none() { "muted" } else { "" },
                                title: "{note}",
                                onclick: move |_| {
                                    if let Some((a, b)) = jump {
                                        ori.select(Sel::Region { start: a, end: b, label: "Read".into() });
                                    }
                                },
                                td { class: "name", "{r.name}" }
                                td { class: "num muted", "{where_}" }
                                td { class: "num", "{ident}" }
                            }
                        }
                    }
                }
            }
        }

        if !v.differences.is_empty() {
            h3 { "Differences" }
            p { class: "muted small-text",
                "Confirmed by two reads, or by one at Q{verify::CONFIDENT_Q} or better. "
                if doubtful > 0 {
                    "{doubtful} more are shown but not counted: a single poor base disagreeing is a miscall more often than a mutation."
                }
            }
            table { class: "list",
                tbody {
                    for d in v.differences.iter().cloned() {
                        {
                            let at = d.at;
                            let span = (at, (at + d.len().max(1)) % len.max(1));
                            let sure = d.confident();
                            let breaks = d.effect.breaks_protein();
                            let what = describe(&d);
                            let effect = effect_words(&d.effect);
                            let seen = format!(
                                "{} read(s){}{}",
                                d.reads.len(),
                                d.best_quality.map(|q| format!(" · Q{q}")).unwrap_or_default(),
                                if d.both_strands { " · both strands" } else { "" },
                            );
                            rsx! {
                                tr {
                                    class: if !sure { "muted" } else { "" },
                                    title: "{d.reads.join(\", \")}",
                                    onclick: move |_| {
                                        ori.select(Sel::Region {
                                            start: span.0,
                                            end: span.1,
                                            label: "Difference".into(),
                                        });
                                        // Clicking it again closes it: the
                                        // strip is tall, and a reader who
                                        // has looked wants the list back.
                                        let open = *peeking.peek() == Some(at);
                                        peeking.set((!open).then_some(at));
                                    },
                                    td { class: "num", "{at + 1}" }
                                    td { class: "mono small-text", "{what}" }
                                    td {
                                        class: if breaks && sure { "warn" } else { "muted" },
                                        "{effect}"
                                    }
                                    td { class: "num muted small-text", "{seen}" }
                                }
                                if *peeking.read() == Some(at) {
                                    tr { class: "peek",
                                        td { colspan: "4",
                                            Chromatograms { at, held: held.clone(), witnesses: d.reads.clone() }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            p { class: "muted small-text",
                "Click a difference to see the peaks the call was made from."
            }
        }
    }
}

/// How many called bases either side of the one in question to draw. Enough
/// that the neighbours give the eye something to judge the middle against,
/// few enough that the peaks stay wide enough to read.
const PEEK_SPAN: usize = 5;

/// The traces behind one difference, from the reads that saw it.
///
/// This decides nothing: the verdict was reached before it was drawn. It is
/// here because a clean single peak under a disagreement means something
/// different from two peaks on top of each other, and no number says which
/// it was. It is the evidence a person checks with their own eyes, which is
/// the difference between being told and being shown.
#[component]
fn Chromatograms(at: usize, held: Reads, witnesses: Vec<String>) -> Element {
    let ori = use_ori();
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let mut panels = Vec::new();
    for name in &witnesses {
        let Some(read) = held.reads.iter().find(|r| &r.name == name) else { continue };
        let Some((_, trace)) = held.traces.iter().find(|(n, _)| n == name) else { continue };
        let Some((idx, strand)) = verify::base_at(&p, read, at) else { continue };
        let Some(w) = trace.window(idx, PEEK_SPAN) else { continue };
        panels.push((name.clone(), strand, idx, w));
    }
    if panels.is_empty() {
        return rsx! {
            p { class: "muted small-text",
                "No trace to show here: these reads came from a file without one — a FASTA, or a trace whose peak list did not match its calls."
            }
        };
    }
    rsx! {
        div { class: "chromas",
            for (name , strand , idx , w) in panels {
                div { class: "chroma",
                    div { class: "muted small-text",
                        "{name} · base {idx + 1} of the read"
                        if strand == Strand::Reverse {
                            " · reverse strand, so the trace reads the other way"
                        }
                    }
                    ChromaSvg { window: w, middle: idx }
                }
            }
        }
    }
}

/// One trace window as a drawing.
#[component]
fn ChromaSvg(window: ab1::Window, middle: usize) -> Element {
    let w = window;
    let n = w.channels[0].len().max(1);
    let (width, height) = (520.0f64, 90.0f64);
    let x = |i: usize| i as f64 * width / n as f64;
    let y = |v: i16| height - (v.max(0) as f64 / w.max as f64) * (height - 14.0);

    // One path per dye, thinned to about two points a pixel: a trace holds
    // more samples than the drawing has room for, and the extra ones cost
    // time and tell nobody anything.
    let step = (n / (width as usize * 2)).max(1);
    let paths: Vec<(String, String)> = (0..4)
        .map(|c| {
            let mut d = String::new();
            for i in (0..n).step_by(step) {
                d.push_str(if d.is_empty() { "M" } else { "L" });
                d.push_str(&format!("{:.1} {:.1} ", x(i), y(w.channels[c][i])));
            }
            (base_color(w.order[c]).to_string(), d)
        })
        .collect();
    let mark = w.bases.iter().find(|b| b.0 == middle).map(|b| b.1);

    rsx! {
        svg {
            class: "chroma-svg",
            view_box: "0 0 {width} {height}",
            preserve_aspect_ratio: "none",
            // The base in question is marked behind the peaks rather than on
            // them, so it says "this one" without hiding what it points at.
            if let Some(off) = mark {
                rect {
                    class: "chroma-mark",
                    x: "{x(off.saturating_sub(step * 6))}",
                    y: "0",
                    width: "{x(step * 12).max(6.0)}",
                    height: "{height}",
                }
            }
            for (color , d) in paths {
                path { class: "chroma-line", stroke: "{color}", d: "{d}" }
            }
            for (i , off , base , q) in w.bases.iter().cloned() {
                text {
                    class: if i == middle { "chroma-base here" } else { "chroma-base" },
                    x: "{x(off)}",
                    y: "11",
                    text_anchor: "middle",
                    fill: "{base_color(base)}",
                    // The score belongs on the letter: it is what decides
                    // whether this peak is worth believing. In SVG a tooltip
                    // is a child element, not an attribute.
                    title { "{quality_note(q)}" }
                    "{base as char}"
                }
            }
        }
    }
}

fn quality_note(q: Option<u8>) -> String {
    match q {
        Some(q) => format!("Q{q}"),
        None => "no score".to_string(),
    }
}

/// The colours sequencing software has used for decades. Keeping them is not
/// decoration: somebody who reads traces knows green is A at a glance, and a
/// palette invented here would make them read the letters instead.
fn base_color(b: u8) -> &'static str {
    match b.to_ascii_uppercase() {
        b'A' => "#2e9b57",
        b'C' => "#2f6fb0",
        b'G' => "#3a362e",
        b'T' => "#c0392b",
        _ => "#8a8580",
    }
}

/// The change itself, in the shortest honest form.
fn describe(d: &Difference) -> String {
    use ori_core::verify::Change;
    match &d.change {
        Change::Substitution { expected, found } => {
            format!("{}→{}", *expected as char, *found as char)
        }
        Change::Missing { bases } => format!("−{}", String::from_utf8_lossy(bases)),
        Change::Extra { bases } => format!("+{}", String::from_utf8_lossy(bases)),
    }
}

/// What it does, said the way somebody would say it.
fn effect_words(e: &Effect) -> String {
    match e {
        Effect::Bare => "outside every feature".into(),
        Effect::InFeature { label, kind } => format!("in {label} ({kind})"),
        Effect::Silent { gene, residue } => format!("silent in {gene} (codon {residue})"),
        Effect::Missense { gene, residue, from, to } => format!("{gene} {from}{residue}{to}"),
        Effect::Nonsense { gene, residue, from } => format!("{gene} {from}{residue}* — stops early"),
        Effect::Frameshift { gene, residue, shift } => {
            format!("frameshift in {gene} at codon {residue} ({shift:+})")
        }
        Effect::InFrameIndel { gene, residue, codons } => {
            format!("{} codon(s) {} in {gene} at {residue}", codons.abs(), if *codons < 0 { "lost" } else { "gained" })
        }
    }
}
