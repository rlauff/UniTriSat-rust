//! The `unitrisat` binary: parses the command line and runs it
//! ([`unitrisat_cli::cli`]).
//!
//! Exit status: 0 on success, 1 if a polytope failed or the run could not
//! go on, 2 for a usage error, 130 if Ctrl+C stopped the run.

#![forbid(unsafe_code)]
#![deny(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::todo,
    clippy::unimplemented,
    clippy::unreachable,
    clippy::disallowed_macros,
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::panic_in_result_fn,
    clippy::assertions_on_constants
)]

use std::{
    io::{self, IsTerminal as _, Write as _},
    process::ExitCode,
};
use unitrisat_cli::{
    cli::{Cli, execute_interactive},
    message::{self, Level},
};

fn main() -> ExitCode {
    message::install_panic_hook();
    // The hook has reported the panic.
    std::panic::catch_unwind(run).unwrap_or(ExitCode::FAILURE)
}

fn run() -> ExitCode {
    // Without threads, Rayon runs on this one instead of starting a pool.
    #[cfg(target_os = "emscripten")]
    if let Err(error) = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .use_current_thread()
        .build_global()
    {
        let _ = writeln!(io::stderr(), "error: {error}");
        return ExitCode::FAILURE;
    }
    let mut out = io::stdout();
    let mut err = io::stderr();
    let out_terminal = out.is_terminal();
    let err_terminal = err.is_terminal();
    let colour = message::colour(err_terminal);
    let cli = match Cli::try_parse_input_from(std::env::args_os()) {
        Ok(cli) => cli,
        Err(error) => {
            // Help and version requests are not errors (exit code 0).
            let _ = if error.use_stderr() {
                err.write_all(message::render_usage(&error, colour).as_bytes())
            } else {
                error.print()
            };
            return ExitCode::from(u8::try_from(error.exit_code()).unwrap_or(2));
        }
    };
    match execute_interactive(&cli, &mut out, &mut err, out_terminal, err_terminal) {
        Ok(tally) if tally.failed == 0 => ExitCode::SUCCESS,
        Ok(_) => ExitCode::FAILURE,
        Err(error) => {
            let text = message::render(Level::Error, &error.to_string(), colour);
            let _ = err.write_all(text.as_bytes());
            ExitCode::FAILURE
        }
    }
}
