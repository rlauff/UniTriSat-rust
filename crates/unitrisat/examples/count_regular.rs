//! Count the regular triangulations of the unit cube. Nothing is retained;
//! the regularity LP runs only because `regular` is on.

use unitrisat::{Goal, Outcome, Search, Settings, families};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let vertices = families::hypercube(3)?;
    let settings = Settings::default().with_goal(Goal::All).with_regular(true);
    let report = Search::new(&vertices, &settings).run()?;
    let regular = report.counts.regular.unwrap_or(0);
    match report.outcome {
        Outcome::Complete => println!("exactly {regular} of {}", report.counts.triangulations),
        _ => println!("at least {regular}"),
    }
    Ok(())
}
