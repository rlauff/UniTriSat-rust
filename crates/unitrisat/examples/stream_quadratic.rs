//! Stream every quadratic (regular and flag) triangulation of the unit cube
//! to a file in input coordinates, one line each, with its regularity
//! witness. Usage: `stream_quadratic [OUTPUT]` (default: standard output).

use std::{
    fmt::Write as _,
    io::{self, Write},
    ops::ControlFlow,
    sync::Mutex,
};
use unitrisat::{Goal, Search, Settings, families};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let vertices = families::hypercube(3)?;
    let settings = Settings::default()
        .with_goal(Goal::All)
        .with_regular(true)
        .with_flag(true);
    let sink: Box<dyn Write + Send> = match std::env::args_os().nth(1) {
        Some(path) => Box::new(io::BufWriter::new(std::fs::File::create(path)?)),
        None => Box::new(io::stdout()),
    };
    let out = Mutex::new(sink);
    let report = Search::new(&vertices, &settings)
        .for_each_target(|candidate| {
            let mut line = String::new();
            for simplex in candidate.triangulation().simplices() {
                let _ = write!(line, "{:?};", simplex.coordinates().collect::<Vec<_>>());
            }
            // Optional, and costs one extra LP for this triangulation only.
            if let Ok(Some(heights)) = candidate.triangulation().regularity_witness() {
                let _ = write!(line, " heights {:?}", heights.to_strings());
            }
            match writeln!(out.lock().unwrap_or_else(|e| e.into_inner()), "{line}") {
                Ok(()) => ControlFlow::Continue(()),
                // A failed write ends the search with `Outcome::Stopped`.
                Err(_) => ControlFlow::Break(()),
            }
        })
        .run()?;
    out.into_inner()
        .unwrap_or_else(|e| e.into_inner())
        .flush()?;
    eprintln!(
        "{:?}: {:?} quadratic triangulations",
        report.outcome, report.counts.quadratic
    );
    Ok(())
}
