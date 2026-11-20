//! ori-core: the analysis engine behind the Ori plasmid editor.
//! No UI code lives here, so everything is unit-tested on its own and
//! reusable from the web app, the desktop app, or a CLI.

pub mod align;
pub mod colonies;
pub mod compare;
pub mod ab1;
pub mod assembly;
pub mod digest;
pub mod dna;
pub mod domesticate;
pub mod edit;
pub mod enzymes;
pub mod excise;
pub mod find;
pub mod genbank;
pub mod history;
pub mod library;
pub mod ligate;
pub mod optimize;
pub mod orf;
pub mod orient;
pub mod plasmid;
pub mod primer;
pub mod privacy;
pub mod record;
pub mod sequencing;
pub mod silent;
pub mod snapgene;
pub mod stats;
pub mod store;
pub mod sync;
pub mod verify;
