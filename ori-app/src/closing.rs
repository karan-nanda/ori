//! Closing the desktop window with unsaved edits asks first.
//!
//! In a browser, `onbeforeunload` (see `Ori::set_dirty`) makes the tab ask
//! before it closes. A desktop window ignores that, so until this module the
//! red ✕ dropped an edited construct without a word.
//!
//! Dioxus offers two things a close can do — close, or hide — and nothing that
//! cancels one. What it does offer is an event handler that runs *before* it
//! acts on the request. So: with nothing unsaved, the close goes through. With
//! unsaved edits, the handler switches the window to "hide", Ori shows itself
//! again straight away, and asks. Only a real answer closes it:
//!
//! - **Yes** — save, through the ordinary Save flow (`Ori::export`, so the Save
//!   dialog and all), and close only once a file has actually been written. A
//!   Save dialog cancelled half-way leaves Ori open with the edits intact.
//! - **No** — close without saving.
//! - **Cancel** — back to work.
//!
//! The library and history are not at stake: they are saved on every change
//! (see `kept`). Only the construct on screen can be unsaved.

use dioxus::desktop::tao::event::Event;
use dioxus::desktop::{WindowCloseBehaviour, WindowEvent, use_wry_event_handler, window};
use dioxus::prelude::*;
use rfd::{AsyncMessageDialog, MessageButtons, MessageDialogResult, MessageLevel};

use crate::{Ori, SaveAs, use_ori};

/// Mounted once, beside the app. Renders nothing.
#[component]
pub fn CloseGuard() -> Element {
    let ori = use_ori();
    // Raised by the handler, answered by the task below: the handler runs
    // inside the event loop and must not block it on a dialog.
    let mut asked = use_signal(|| false);

    use_wry_event_handler(move |event, _| {
        let Event::WindowEvent { event: WindowEvent::CloseRequested, window_id, .. } = event else { return };
        let win = window();
        if *window_id != win.id() {
            return;
        }
        // Any open construct, not only the one on screen: see Ori::any_dirty.
        if ori.any_dirty() {
            // Dioxus will act on this request as soon as the handler returns;
            // hiding is the only outcome that doesn't lose the edits.
            win.set_close_behavior(WindowCloseBehaviour::WindowHides);
            asked.set(true);
        } else {
            win.set_close_behavior(WindowCloseBehaviour::WindowCloses);
        }
    });

    use_effect(move || {
        if asked() {
            asked.set(false);
            spawn(ask(ori));
        }
    });

    rsx! {}
}

async fn ask(ori: Ori) {
    let win = window();
    win.set_visible(true);
    win.set_focus();

    // With several constructs open, the one that needs saving may not be
    // the one on screen, so the guard goes to it rather than asking about
    // the wrong molecule. Saving is one tab at a time: the window stays
    // open until there is nothing unsaved left anywhere.
    if !*ori.dirty.peek()
        && let Some(i) = ori.next_dirty_tab()
    {
        ori.switch_to(i);
    }
    let name = ori.plasmid.peek().as_ref().map(|p| p.name.clone()).unwrap_or_else(|| "this construct".into());
    let more = ori.next_dirty_tab().is_some();
    let answer = AsyncMessageDialog::new()
        .set_level(MessageLevel::Warning)
        .set_title("Ori")
        .set_description(format!(
            "Save the changes to {name} before closing?{}\n\nYes saves it to a file. No closes without saving. Cancel goes back.",
            if more { "\n\nAnother open construct has unsaved edits too, and will be asked about next." } else { "" }
        ))
        .set_buttons(MessageButtons::YesNoCancel)
        .set_parent(&*win.window)
        .show()
        .await;

    match answer {
        // Close once a file has been written, and only then: `export_then`
        // runs its closure on a real save, never on a cancelled Save dialog
        // or a failed write, so either of those leaves Ori open with the
        // edits intact.
        // Saved: close only when nothing else is unsaved anywhere,
        // otherwise come back and ask about the next one.
        MessageDialogResult::Yes => ori.export_then(SaveAs::GenBank, move |ori| {
            if ori.any_dirty() { show() } else { close() }
        }),
        MessageDialogResult::No => close(),
        _ => {}
    }
}

/// Back to the window, with something still unsaved in it.
fn show() {
    let win = window();
    win.set_visible(true);
    win.set_focus();
}

fn close() {
    let win = window();
    win.set_close_behavior(WindowCloseBehaviour::WindowCloses);
    win.close();
}
