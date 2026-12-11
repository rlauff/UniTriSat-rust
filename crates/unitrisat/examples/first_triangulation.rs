//! Find one unimodular triangulation of the unit square and print its
//! simplices in input coordinates.

use unitrisat::{Matrix, Retain, Search, Settings};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
    let report = Search::new(&square, &Settings::default())
        .retain(Retain::First)
        .run()?;
    if let Some(t) = report.retained().next() {
        for simplex in t.simplices() {
            println!("{:?}", simplex.coordinates().collect::<Vec<_>>());
        }
    }
    Ok(())
}
