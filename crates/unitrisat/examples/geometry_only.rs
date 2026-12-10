//! Compute only the lattice points and unimodular simplices of a polytope,
//! then reuse the geometry for a search without recomputing it.

use unitrisat::{Geometry, Search, Settings, Simplices, families};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let vertices = families::hypercube(2)?;
    let geometry = Geometry::new(&vertices, Simplices::Unimodular)?;
    println!(
        "{} points, {} unimodular simplices",
        geometry.points().rows(),
        geometry.simplex_count()
    );
    for simplex in geometry.simplices() {
        println!("{}: {:?}", simplex.index(), simplex.points());
    }
    let report = Search::on(&geometry, &Settings::default()).run()?;
    println!("{:?}", report.outcome);
    Ok(())
}
