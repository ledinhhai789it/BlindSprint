//! Backward-compatibility module.
//!
//! The whole implementation has moved to `blind_sprint.rs`.
//! This file only re-exports so that old code using `threshold_schnorr` keeps working.
pub use crate::blind_sprint::*;
