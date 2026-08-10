//! Running the external `thirdkind` program to draw trees as SVG.
//!
//! `thirdkind` is a separate command-line tool. Each caller builds its own
//! argument list, because the flags differ between species trees, gene trees and
//! reconciliations, but every caller then does the same three things: run the
//! command, check it succeeded, and read back the SVG file it wrote. That tail
//! lives here so the wording of the errors is identical whichever binding the
//! user came through.

use std::path::Path;
use std::process::Command;

use crate::error::RustreeError;

/// Run a prepared `thirdkind` command and return the SVG it wrote to `svg_path`.
///
/// The command is expected to already carry its input, output and flag
/// arguments. Errors distinguish the three ways this fails: the program is not
/// installed, the program ran but reported failure, or it succeeded but its
/// output file could not be read.
pub fn run(cmd: &mut Command, svg_path: &Path) -> Result<String, RustreeError> {
    let output = cmd.output().map_err(|e| {
        RustreeError::ExternalTool(format!(
            "Failed to run thirdkind. Is it installed? (`cargo install thirdkind`)\nError: {e}"
        ))
    })?;

    if !output.status.success() {
        let stderr = String::from_utf8_lossy(&output.stderr);
        return Err(RustreeError::ExternalTool(format!(
            "thirdkind failed: {stderr}"
        )));
    }

    std::fs::read_to_string(svg_path).map_err(|e| {
        RustreeError::ExternalTool(format!(
            "thirdkind reported success but its SVG output at {} could not be read: {e}",
            svg_path.display()
        ))
    })
}
