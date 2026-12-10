//! Print progress events and stop the search from another thread after a
//! deadline (here a short one; a real program might stop on Ctrl+C).

use std::time::Duration;
use unitrisat::{Goal, Search, Settings, StopToken, families};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let vertices = families::hypercube(3)?;
    let settings = Settings::default().with_goal(Goal::All).with_regular(true);
    let stop = StopToken::new();
    let remote = stop.clone();
    std::thread::spawn(move || {
        std::thread::sleep(Duration::from_secs(60));
        remote.stop();
    });
    let report = Search::new(&vertices, &settings)
        .progress(|p| eprintln!("{p:?}"))
        .stop_token(&stop)
        .run()?;
    println!("{:?} {:?}", report.outcome, report.counts);
    Ok(())
}
