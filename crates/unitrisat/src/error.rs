//! The one error type of the crate.

use crate::settings::SettingsError;
use std::{any::Any, convert::Infallible, fmt};
use unitrisat_core::{
    cnf::CnfError,
    enumerate::EnumerateError,
    flag::FlagError,
    hull::HullError,
    intersect::IntersectError,
    lattice::{CentralError, FacesError, NearError, PointsError, ProjectionError, SimplicesError},
    quadratic::QuadraticError,
    regular::RegularError,
    solve::SolveError,
    symmetry::SymmetryError,
};

/// Why a search or geometry computation failed.
///
/// Following the standard library convention, the
/// [`Display`](fmt::Display) text names only the failing stage, for example
/// `hull`, `search` or `invalid settings`, and
/// [`source`](std::error::Error::source) returns the underlying cause, so
/// error reporters such as `anyhow` print each part once. To print the whole
/// message yourself, walk the chain (see the example). [`Error::kind`]
/// classifies the failure. Stopping a search early is not an error; see
/// [`Outcome`](crate::Outcome).
///
/// `Error` is `Send + Sync + 'static`, so it fits `Box<dyn std::error::Error
/// + Send + Sync>` and `anyhow::Error`.
///
/// # Examples
///
/// ```
/// use std::error::Error as _;
/// use unitrisat::{ErrorKind, Geometry, Matrix, Simplices};
/// let point = Matrix::new(2, vec![3, 4])?;
/// let error = Geometry::new(&point, Simplices::Unimodular).unwrap_err();
/// assert_eq!(error.kind(), ErrorKind::Input);
/// assert_eq!(error.to_string(), "projection");
/// // The full message: the stage, then each cause.
/// let mut message = error.to_string();
/// let mut cause = error.source();
/// while let Some(inner) = cause {
///     message = format!("{message}: {inner}");
///     cause = inner.source();
/// }
/// assert_eq!(message, "projection: the polytope is a single point");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct Error {
    kind: ErrorKind,
    inner: Box<Inner>,
}

/// The broad class of an [`Error`], for deciding how to react.
///
/// New kinds may be added in minor releases; match with a wildcard arm.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ErrorKind {
    /// Incompatible [`Settings`](crate::Settings); see [`Error::settings`].
    Settings,
    /// The input does not describe what the call needs: a polytope that is a
    /// single point, or simplex indices that are not increasing indices of
    /// the geometry's simplices.
    Input,
    /// The input is valid but outside the supported limits: intersection
    /// dimension 2 to 10 (not for [`Mode::Compact`](crate::Mode::Compact),
    /// which computes none and also takes dimension 1), at most 5120 points for flag checks, the solvers'
    /// variable limits, or coordinates too large for exact machine
    /// arithmetic.
    Unsupported,
    /// A native library (a SAT solver or cddlib) or the operating system
    /// failed.
    Backend,
    /// An internal invariant failed, or something panicked, including a user
    /// callback. Except for callback panics this is a bug.
    Internal,
}

/// The failure of one stage. The message is the stage name; the cause is
/// the source, except for the two variants without one.
#[derive(Debug, thiserror::Error)]
pub(crate) enum Inner {
    #[error("invalid settings")]
    Settings(#[from] SettingsError),
    #[error("projection")]
    Projection(#[from] ProjectionError),
    #[error("hull")]
    Hull(#[from] HullError),
    #[error("lattice points")]
    Points(#[from] PointsError),
    #[error("simplices")]
    Simplices(#[from] SimplicesError),
    #[error("short simplices")]
    Near(#[from] NearError),
    #[error("faces")]
    Faces(#[from] FacesError),
    #[error("intersections")]
    Intersect(#[from] IntersectError),
    #[error("formula")]
    Cnf(#[from] CnfError),
    #[error("symmetry")]
    Symmetry(#[from] SymmetryError),
    #[error("central simplices")]
    Central(#[from] CentralError),
    #[error("regularity")]
    Regular(#[from] RegularError),
    #[error("flagness")]
    Flag(#[from] FlagError),
    #[error("search")]
    Search(#[from] EnumerateError<Infallible>),
    #[error("search")]
    SearchRegular(#[from] EnumerateError<RegularError>),
    #[error("search")]
    SearchFlag(#[from] EnumerateError<FlagError>),
    #[error("search")]
    SearchQuadratic(#[from] EnumerateError<QuadraticError<RegularError>>),
    #[error("triangulation: {0}")]
    Triangulation(&'static str),
    #[error("panic: {0}")]
    Panic(String),
}

impl Error {
    /// The broad class of the failure.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        self.kind
    }

    /// The settings conflict, if this is an [`ErrorKind::Settings`] error.
    ///
    /// Every [`ErrorKind::Settings`] error has one, so this is `Some`
    /// exactly for that kind. Match on the [`SettingsError`] to explain the
    /// conflict or to fix the settings and retry.
    ///
    /// # Examples
    ///
    /// ```
    /// use unitrisat::{Matrix, Search, Settings, SettingsError};
    /// let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
    /// let settings = Settings::default().with_regular_learn(true);
    /// let error = Search::new(&square, &settings).run().unwrap_err();
    /// assert_eq!(error.settings(), Some(&SettingsError::RegularLearnRequiresRegular));
    /// // Fix the conflict and retry.
    /// let report = Search::new(&square, &settings.with_regular(true)).run()?;
    /// assert_eq!(report.counts.regular, Some(1));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[must_use]
    pub fn settings(&self) -> Option<&SettingsError> {
        match &*self.inner {
            Inner::Settings(error) => Some(error),
            _ => None,
        }
    }

    /// The error for a caught panic payload.
    pub(crate) fn panic(payload: &(dyn Any + Send)) -> Self {
        Inner::Panic(panic_message(payload)).into()
    }
}

impl From<Inner> for Error {
    fn from(inner: Inner) -> Self {
        Self {
            kind: inner.kind(),
            inner: Box::new(inner),
        }
    }
}

/// A settings conflict is an [`ErrorKind::Settings`] error.
impl From<SettingsError> for Error {
    fn from(error: SettingsError) -> Self {
        Inner::from(error).into()
    }
}

impl fmt::Debug for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Error")
            .field("kind", &self.kind)
            .field("message", &self.inner.to_string())
            .field("source", &std::error::Error::source(self))
            .finish()
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.inner, f)
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match &*self.inner {
            Inner::Settings(error) => Some(error),
            Inner::Projection(error) => Some(error),
            Inner::Hull(error) => Some(error),
            Inner::Points(error) => Some(error),
            Inner::Simplices(error) => Some(error),
            Inner::Near(error) => Some(error),
            Inner::Faces(error) => Some(error),
            Inner::Intersect(error) => Some(error),
            Inner::Cnf(error) => Some(error),
            Inner::Symmetry(error) => Some(error),
            Inner::Central(error) => Some(error),
            Inner::Regular(error) => Some(error),
            Inner::Flag(error) => Some(error),
            Inner::Search(error) => Some(error),
            Inner::SearchRegular(error) => Some(error),
            Inner::SearchFlag(error) => Some(error),
            Inner::SearchQuadratic(error) => Some(error),
            Inner::Triangulation(_) | Inner::Panic(_) => None,
        }
    }
}

/// The message of a panic payload.
pub(crate) fn panic_message(payload: &(dyn Any + Send)) -> String {
    payload
        .downcast_ref::<&str>()
        .map(|s| (*s).to_owned())
        .or_else(|| payload.downcast_ref::<String>().cloned())
        .unwrap_or_else(|| "no message".to_owned())
}

impl Inner {
    fn kind(&self) -> ErrorKind {
        use ErrorKind::{Backend, Input, Internal, Unsupported};
        match self {
            Self::Settings(_) => ErrorKind::Settings,
            Self::Projection(ProjectionError::Point) => Input,
            Self::Projection(ProjectionError::Overflow) => Unsupported,
            Self::Hull(HullError::Cdd(_)) => Backend,
            Self::Hull(HullError::NotFullDimensional) => Input,
            Self::Hull(HullError::Overflow) => Unsupported,
            Self::Points(PointsError::Overflow | PointsError::TooManyPoints) => Unsupported,
            Self::Simplices(SimplicesError::TooManyPoints(_))
            | Self::Near(NearError::Overflow | NearError::TooManyPoints(_)) => Unsupported,
            Self::Faces(FacesError::Overflow | FacesError::TooManyFaces(_)) => Unsupported,
            Self::Intersect(error) => intersect_kind(error),
            Self::Cnf(error) => cnf_kind(error),
            Self::Symmetry(SymmetryError::TooManySimplices(_)) => Unsupported,
            Self::Regular(error) => regular_kind(error),
            Self::Flag(error) => flag_kind(error),
            Self::Search(error) => search_kind(error, |never| match *never {}),
            Self::SearchRegular(error) => search_kind(error, regular_kind),
            Self::SearchFlag(error) => search_kind(error, flag_kind),
            Self::SearchQuadratic(error) => search_kind(error, |error| match error {
                QuadraticError::Flag(error) => flag_kind(error),
                QuadraticError::Regular(error) => regular_kind(error),
            }),
            Self::Triangulation(_) => Input,
            _ => Internal,
        }
    }
}

fn intersect_kind(error: &IntersectError) -> ErrorKind {
    match error {
        IntersectError::UnsupportedDimension(_)
        | IntersectError::CoordinateTooLarge { .. }
        | IntersectError::TooManySimplices(_) => ErrorKind::Unsupported,
        IntersectError::ThreadSpawn(_) => ErrorKind::Backend,
        _ => ErrorKind::Internal,
    }
}

fn cnf_kind(error: &CnfError) -> ErrorKind {
    match error {
        CnfError::TooManySimplices(_)
        | CnfError::TooManyVariables(_)
        | CnfError::CarrierResourceLimit { .. } => ErrorKind::Unsupported,
        _ => ErrorKind::Internal,
    }
}

fn regular_kind(error: &RegularError) -> ErrorKind {
    match error {
        RegularError::Cdd(_) | RegularError::Status(_) => ErrorKind::Backend,
        RegularError::NotATriangulation(_) | RegularError::UnknownSimplex(_) => ErrorKind::Input,
        _ => ErrorKind::Internal,
    }
}

fn flag_kind(error: &FlagError) -> ErrorKind {
    match error {
        FlagError::TooManyPoints(_) => ErrorKind::Unsupported,
        FlagError::UnknownSimplex(_) => ErrorKind::Input,
        _ => ErrorKind::Internal,
    }
}

fn solve_kind(error: &SolveError) -> ErrorKind {
    match error {
        SolveError::TooManyVariables(_)
        | SolveError::KissatUnsupported(_)
        | SolveError::KissatTooManyVariables(_) => ErrorKind::Unsupported,
        SolveError::Literal { .. } => ErrorKind::Internal,
        _ => ErrorKind::Backend,
    }
}

fn search_kind<E: std::error::Error + 'static>(
    error: &EnumerateError<E>,
    check: impl Fn(&E) -> ErrorKind,
) -> ErrorKind {
    match error {
        EnumerateError::Solve(error) => solve_kind(error),
        EnumerateError::Formula(error) => cnf_kind(error),
        EnumerateError::Intersect(error) => intersect_kind(error),
        EnumerateError::Check(error) => check(error),
        _ => ErrorKind::Internal,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::error::Error as _;

    #[test]
    fn kinds_messages_and_sources() {
        let settings = Error::from(SettingsError::RegularLearnRequiresRegular);
        assert_eq!(settings.kind(), ErrorKind::Settings);
        assert_eq!(
            settings.settings(),
            Some(&SettingsError::RegularLearnRequiresRegular)
        );
        assert!(settings.source().is_some());
        let point = Error::from(Inner::from(ProjectionError::Point));
        assert_eq!(point.kind(), ErrorKind::Input);
        assert_eq!(point.to_string(), "projection");
        assert_eq!(
            point.source().map(ToString::to_string).as_deref(),
            Some("the polytope is a single point")
        );
        assert_eq!(settings.to_string(), "invalid settings");
        assert!(point.settings().is_none());
        let unsupported = Error::from(Inner::from(IntersectError::UnsupportedDimension(11)));
        assert_eq!(unsupported.kind(), ErrorKind::Unsupported);
        let search = Error::from(Inner::from(EnumerateError::<RegularError>::Solve(
            SolveError::Inconclusive,
        )));
        assert_eq!(search.kind(), ErrorKind::Backend);
        assert_eq!(search.to_string(), "search");
        assert!(search.source().is_some());
        let check = Error::from(Inner::from(EnumerateError::<RegularError>::Check(
            RegularError::Internal,
        )));
        assert_eq!(check.kind(), ErrorKind::Internal);
        let panic = Error::panic(&"boom");
        assert_eq!(panic.kind(), ErrorKind::Internal);
        assert_eq!(panic.to_string(), "panic: boom");
        assert!(panic.source().is_none());
        assert_eq!(
            Error::panic(&String::from("owned")).to_string(),
            "panic: owned"
        );
        assert_eq!(Error::panic(&1_u8).to_string(), "panic: no message");
        assert!(format!("{panic:?}").contains("Internal"));
    }
}
