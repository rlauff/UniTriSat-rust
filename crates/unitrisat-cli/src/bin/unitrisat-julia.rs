//! File-based compatibility bridge for the Julia package.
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

use clap::Parser;
use std::{
    io::{self, IsTerminal as _, Write as _},
    path::PathBuf,
    process::ExitCode,
};

use unitrisat_cli::message::{self, Level};

#[derive(Parser)]
#[command(about = "UniTriSat Julia compatibility bridge (JSON protocol 1)")]
struct Arguments {
    #[arg(long)]
    request: PathBuf,
    #[arg(long)]
    response: PathBuf,
}

fn main() -> ExitCode {
    message::install_panic_hook();
    // The hook has reported the panic.
    std::panic::catch_unwind(run).unwrap_or(ExitCode::FAILURE)
}

fn run() -> ExitCode {
    let arguments = match Arguments::try_parse() {
        Ok(arguments) => arguments,
        Err(error) => {
            let _ = error.print();
            return ExitCode::from(u8::try_from(error.exit_code()).unwrap_or(2));
        }
    };
    match unitrisat_cli::julia_bridge::execute_file(&arguments.request, &arguments.response) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            let mut err = io::stderr();
            let colour = message::colour(err.is_terminal());
            let text = message::render(Level::Error, &error.to_string(), colour);
            let _ = err.write_all(text.as_bytes());
            ExitCode::FAILURE
        }
    }
}
