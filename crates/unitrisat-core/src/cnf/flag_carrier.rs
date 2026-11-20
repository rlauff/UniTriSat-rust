//! Level-two and level-three clique-carrier constraints of De Loera,
//! Ferroni, Morales and Rambau (arXiv:2606.11014, Sections 4.1–4.2).
//!
//! These are necessary conditions, not a complete flag encoding. In
//! particular, missing cliques of size four need an independent flag check.

use super::{Cnf, CnfError, MAX_VARIABLES};
use crate::matrix::Matrix;
use std::collections::{BTreeMap, BTreeSet};

// Bounds cover both levels, even though their fiber tables are built separately.
const MAX_MULTISETS: usize = 1_000_000;
const MAX_COORDINATES: usize = 4_000_000;
const MAX_EDGE_INCIDENCES: usize = 32_000_000;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Support {
    Vertex(u32),
    Edge([u32; 2]),
    Triangle([u32; 3]),
}

#[derive(Clone, Copy, Debug)]
enum Truth {
    Constant(bool),
    Literal(i32),
}

type Fibers = BTreeMap<Vec<i128>, BTreeSet<Support>>;

/// Adds level-two and level-three clique-carrier constraints to `cnf`.
///
/// `points` must contain the complete, distinct lattice-point set of the
/// polytope; `labels` describes candidate unimodular simplices, with `width`
/// labels per primary simplex variable. The caller must enforce the geometric
/// triangulation conditions and independently check flagness on each model.
/// These preconditions are not established by the carrier formula itself.
///
/// Every edge is equivalent to the disjunction of selected simplices that
/// contain it. Every sum of two or three points, with repetition, requires
/// exactly one distinct support to be a clique. Singleton supports are true,
/// including interior lattice points. Primary simplex variables are preserved.
///
/// Construction is deterministic and uses exact `i128` sums of `i64` inputs.
/// Cubic preprocessing is bounded to one million multisets, four million sum
/// coordinates, and 32 million simplex-edge incidences; exceeding a bound
/// returns [`CnfError::CarrierResourceLimit`] without weakening the formula.
pub fn with_flag_carriers(
    mut cnf: Cnf,
    labels: &[u32],
    width: usize,
    points: &Matrix,
) -> Result<Cnf, CnfError> {
    if width == 0
        || usize::try_from(cnf.simplex_variables)
            .ok()
            .and_then(|n| n.checked_mul(width))
            != Some(labels.len())
    {
        return Err(CnfError::FlagShape {
            labels: labels.len(),
            width,
            simplices: cnf.simplex_variables,
        });
    }
    check_resources(points.rows(), points.columns(), labels.len(), width)?;
    let mut distinct = BTreeMap::new();
    for (second, row) in points.iter_rows().enumerate() {
        if let Some(first) = distinct.insert(row, second) {
            return Err(CnfError::DuplicateCarrierPoint { first, second });
        }
    }
    let edges = edge_literals(&mut cnf, labels, width, points.rows())?;
    let mut triangles = BTreeMap::new();
    for level in [2, 3] {
        for supports in fibers(points, level).into_values() {
            let carriers = supports
                .into_iter()
                .map(|support| clique(&mut cnf, support, &edges, &mut triangles))
                .collect::<Result<Vec<_>, _>>()?;
            exactly_one(&mut cnf, &carriers)?;
        }
    }
    Ok(cnf)
}

fn check_resources(
    n: usize,
    dimension: usize,
    labels: usize,
    width: usize,
) -> Result<(), CnfError> {
    let pairs = n
        .checked_add(1)
        .and_then(|m| n.checked_mul(m))
        .map(|m| m / 2);
    let triples = n
        .checked_add(1)
        .and_then(|m| n.checked_mul(m))
        .and_then(|m| n.checked_add(2).and_then(|k| m.checked_mul(k)))
        .map(|m| m / 6);
    let multisets = pairs.and_then(|p| triples.and_then(|t| p.checked_add(t)));
    bounded(multisets, MAX_MULTISETS, "multisets")?;
    bounded(
        multisets.and_then(|m| m.checked_mul(dimension)),
        MAX_COORDINATES,
        "sum coordinates",
    )?;
    // S * width * (width - 1) / 2, with labels = S * width.
    bounded(
        labels.checked_mul(width.saturating_sub(1)).map(|n| n / 2),
        MAX_EDGE_INCIDENCES,
        "simplex-edge incidences",
    )
}

fn bounded(count: Option<usize>, limit: usize, resource: &'static str) -> Result<(), CnfError> {
    if count.is_none_or(|count| count > limit) {
        Err(CnfError::CarrierResourceLimit { resource, limit })
    } else {
        Ok(())
    }
}

fn fresh(cnf: &mut Cnf) -> Result<i32, CnfError> {
    let next = cnf
        .variables
        .checked_add(1)
        .filter(|&n| n <= MAX_VARIABLES)
        .ok_or(CnfError::TooManyVariables(
            (cnf.variables as usize).saturating_add(1),
        ))?;
    cnf.variables = next;
    i32::try_from(next).map_err(|_| CnfError::TooManyVariables(next as usize))
}

fn clause(cnf: &mut Cnf, literals: &[i32]) {
    cnf.literals.extend_from_slice(literals);
    cnf.end_clause();
}

fn edge_literals(
    cnf: &mut Cnf,
    labels: &[u32],
    width: usize,
    points: usize,
) -> Result<BTreeMap<[u32; 2], i32>, CnfError> {
    let mut supports: BTreeMap<[u32; 2], Vec<i32>> = BTreeMap::new();
    for (simplex, vertices) in (1_i32..).zip(labels.chunks_exact(width)) {
        let mut vertices = vertices.to_vec();
        vertices.sort_unstable();
        for &label in &vertices {
            if usize::try_from(label).map_or(true, |v| v >= points) {
                return Err(CnfError::FlagPoint { label, points });
            }
        }
        if let Some(pair) = vertices.windows(2).find(|pair| pair.first() == pair.last()) {
            return Err(CnfError::RepeatedPoint(pair.first().copied().unwrap_or(0)));
        }
        for (i, &u) in vertices.iter().enumerate() {
            for &v in vertices.iter().skip(i.saturating_add(1)) {
                supports.entry([u, v]).or_default().push(simplex);
            }
        }
    }
    let mut edges = BTreeMap::new();
    for (edge, support) in supports {
        let literal = if let [simplex] = support.as_slice() {
            *simplex
        } else {
            let literal = fresh(cnf)?;
            for &simplex in &support {
                clause(cnf, &[simplex.wrapping_neg(), literal]);
            }
            cnf.literals.push(literal.wrapping_neg());
            cnf.literals.extend(support);
            cnf.end_clause();
            literal
        };
        edges.insert(edge, literal);
    }
    Ok(edges)
}

#[allow(
    clippy::arithmetic_side_effects,
    reason = "sums of at most three i64 values fit i128"
)]
fn fibers(points: &Matrix, level: usize) -> Fibers {
    let rows: Vec<_> = points.iter_rows().collect();
    let mut fibers: Fibers = BTreeMap::new();
    for (i, a) in (0_u32..).zip(&rows) {
        for (j, b) in (0_u32..).zip(&rows).skip(i as usize) {
            if level == 2 {
                let sum = a
                    .iter()
                    .zip(*b)
                    .map(|(&a, &b)| i128::from(a) + i128::from(b))
                    .collect();
                let support = if i == j {
                    Support::Vertex(i)
                } else {
                    Support::Edge([i, j])
                };
                fibers.entry(sum).or_default().insert(support);
            } else {
                for (k, c) in (0_u32..).zip(&rows).skip(j as usize) {
                    let sum = a
                        .iter()
                        .zip(*b)
                        .zip(*c)
                        .map(|((&a, &b), &c)| i128::from(a) + i128::from(b) + i128::from(c))
                        .collect();
                    let support = if i == k {
                        Support::Vertex(i)
                    } else if i == j || j == k {
                        Support::Edge([i, k])
                    } else {
                        Support::Triangle([i, j, k])
                    };
                    fibers.entry(sum).or_default().insert(support);
                }
            }
        }
    }
    fibers
}

fn clique(
    cnf: &mut Cnf,
    support: Support,
    edges: &BTreeMap<[u32; 2], i32>,
    triangles: &mut BTreeMap<[u32; 3], i32>,
) -> Result<Truth, CnfError> {
    match support {
        Support::Vertex(_) => Ok(Truth::Constant(true)),
        Support::Edge(edge) => Ok(edges
            .get(&edge)
            .map_or(Truth::Constant(false), |&e| Truth::Literal(e))),
        Support::Triangle(vertices @ [a, b, c]) => {
            if let Some(&literal) = triangles.get(&vertices) {
                return Ok(Truth::Literal(literal));
            }
            let Some(mut literals) = [[a, b], [a, c], [b, c]]
                .into_iter()
                .map(|edge| edges.get(&edge).copied())
                .collect::<Option<Vec<_>>>()
            else {
                return Ok(Truth::Constant(false));
            };
            literals.sort_unstable();
            literals.dedup();
            let literal = if let [edge] = literals.as_slice() {
                *edge
            } else {
                let literal = fresh(cnf)?;
                for &edge in &literals {
                    clause(cnf, &[literal.wrapping_neg(), edge]);
                }
                cnf.literals.push(literal);
                cnf.literals
                    .extend(literals.iter().map(|edge| edge.wrapping_neg()));
                cnf.end_clause();
                literal
            };
            triangles.insert(vertices, literal);
            Ok(Truth::Literal(literal))
        }
    }
}

fn exactly_one(cnf: &mut Cnf, carriers: &[Truth]) -> Result<(), CnfError> {
    let truths = carriers
        .iter()
        .filter(|c| matches!(c, Truth::Constant(true)))
        .count();
    if truths > 1 {
        clause(cnf, &[]);
        return Ok(());
    }
    // Do not deduplicate literals: different supports may alias the same
    // simplex variable, and exactly-one must still count both supports.
    let literals: Vec<_> = carriers
        .iter()
        .filter_map(|c| match c {
            Truth::Literal(literal) => Some(*literal),
            Truth::Constant(_) => None,
        })
        .collect();
    if truths == 1 {
        for literal in literals {
            clause(cnf, &[literal.wrapping_neg()]);
        }
    } else {
        clause(cnf, &literals);
        if literals.len() <= 4 {
            for (i, &a) in literals.iter().enumerate() {
                for &b in literals.iter().skip(i.saturating_add(1)) {
                    clause(cnf, &[a.wrapping_neg(), b.wrapping_neg()]);
                }
            }
        } else if let Some((&first, rest)) = literals.split_first() {
            // Prefix ORs give linear at-most-one clauses and are uniquely
            // determined by the carrier values, even on unsatisfied fibers.
            let mut prefix = first;
            for (index, &literal) in rest.iter().enumerate() {
                clause(cnf, &[prefix.wrapping_neg(), literal.wrapping_neg()]);
                if index.saturating_add(1) < rest.len() {
                    let next = fresh(cnf)?;
                    clause(cnf, &[prefix.wrapping_neg(), next]);
                    clause(cnf, &[literal.wrapping_neg(), next]);
                    clause(cnf, &[next.wrapping_neg(), prefix, literal]);
                    prefix = next;
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests;
