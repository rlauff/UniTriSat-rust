//! Lexicographic prefix constraints for verified affine symmetries.

use super::{Cnf, CnfError, MAX_VARIABLES};
use crate::symmetry::Symmetries;

/// Adds lexicographic constraints on primary simplex assignments, with
/// `false < true`. Auxiliary variables follow all existing variables.
///
/// For each verified transformation g, require x <= g(x), possibly comparing
/// only an initial prefix. Every orbit's minimum satisfies all these
/// constraints simultaneously, so at least one member of each orbit survives.
/// Fixed positions can be omitted from comparison. Prefix equality variables
/// are defined in both directions and have a unique value for each x.
///
/// The caller must use the same point/simplex data as [`crate::symmetry::detect`]
/// and ensure any extra restrictions on primary assignments are invariant under
/// these affine symmetries. Apply this to the global triangulation formula,
/// before splitting into subproblems. It preserves existence of triangulations,
/// including regular and flag triangulations, but does not preserve their count.
pub fn with_symmetries(mut cnf: Cnf, symmetries: &Symmetries) -> Result<Cnf, CnfError> {
    if cnf.simplex_variables != symmetries.simplices {
        return Err(CnfError::SymmetryShape {
            expected: symmetries.simplices,
            actual: cnf.simplex_variables,
        });
    }
    for comparisons in &symmetries.comparisons {
        let mut prefix: Option<i32> = None;
        for (index, &(left, right)) in comparisons.iter().enumerate() {
            // Validated simplex indices fit the positive DIMACS range.
            let a = i32::try_from(left.saturating_add(1))
                .map_err(|_| CnfError::TooManySimplices(left as usize))?;
            let b = i32::try_from(right.saturating_add(1))
                .map_err(|_| CnfError::TooManySimplices(right as usize))?;
            // Previous equality implies a <= b.
            clause(&mut cnf, prefix, &[a.wrapping_neg(), b]);
            if index.saturating_add(1) == comparisons.len() {
                continue;
            }
            let next = cnf
                .variables
                .checked_add(1)
                .filter(|&v| v <= MAX_VARIABLES)
                .ok_or(CnfError::TooManyVariables(
                    (cnf.variables as usize).saturating_add(1),
                ))?;
            cnf.variables = next;
            let equal =
                i32::try_from(next).map_err(|_| CnfError::TooManyVariables(next as usize))?;
            // equal <=> (prefix && (a == b)); absent prefix is true.
            if let Some(previous) = prefix {
                clause(&mut cnf, None, &[equal.wrapping_neg(), previous]);
            }
            clause(&mut cnf, None, &[equal.wrapping_neg(), a.wrapping_neg(), b]);
            clause(&mut cnf, None, &[equal.wrapping_neg(), a, b.wrapping_neg()]);
            clause(&mut cnf, prefix, &[a, b, equal]);
            clause(
                &mut cnf,
                prefix,
                &[a.wrapping_neg(), b.wrapping_neg(), equal],
            );
            prefix = Some(equal);
        }
    }
    Ok(cnf)
}

fn clause(cnf: &mut Cnf, prefix: Option<i32>, literals: &[i32]) {
    if let Some(prefix) = prefix {
        cnf.literals.push(prefix.wrapping_neg());
    }
    cnf.literals.extend_from_slice(literals);
    cnf.end_clause();
}

#[cfg(test)]
mod tests;
