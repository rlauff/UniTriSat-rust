//! The lattice geometry of a polytope, and lazy per-triangulation checks.

use crate::{
    error::{Error, Inner},
    search::Progress,
    settings::Simplices,
};
use rug::{Integer, Rational};
use std::{
    fmt,
    panic::{self, AssertUnwindSafe},
};
use unitrisat_core::{
    flag::Flag,
    hull::{self, Facet},
    lattice::{self, Embedding, Faces},
    matrix::Matrix,
    regular::Regularity,
};

/// The lattice points and candidate simplices of a polytope: everything a
/// search needs before any SAT solving.
///
/// Building a `Geometry` projects the vertices to their affine hull,
/// computes the hull facets, every lattice point, every candidate simplex of
/// the requested [`Simplices`] kind and their faces. No formula is built and
/// no solver runs, so this is the way to get lattice points or simplex
/// counts alone. Reuse one geometry for several searches with
/// [`Search::on`](crate::Search::on); it is `Sync`, so they may run
/// concurrently.
///
/// Points are numbered from 0 in the order of [`Geometry::points`];
/// simplices from 0 in the order of [`Geometry::simplices`]. Triangulations
/// are increasing lists of simplex indices.
///
/// # Examples
///
/// ```
/// use unitrisat::{Geometry, Matrix, Simplices};
/// let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
/// let geometry = Geometry::new(&square, Simplices::Unimodular)?;
/// assert_eq!(geometry.points().rows(), 4);
/// assert_eq!(geometry.simplex_count(), 4); // the four unit triangles
/// for simplex in geometry.simplices() {
///     assert_eq!(simplex.points().len(), 3);
/// }
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone)]
pub struct Geometry {
    /// Lattice points in full-dimensional (projected) coordinates.
    projected: Matrix,
    /// Lattice points in input coordinates, if the polytope was projected.
    input: Option<Matrix>,
    /// Hull facets in projected coordinates.
    facets: Vec<Facet>,
    /// `width` increasing point labels per simplex.
    labels: Vec<u32>,
    faces: Faces,
    count: usize,
    kind: Simplices,
    /// Whether `labels` has every simplex of `kind`.
    complete: bool,
}

impl fmt::Debug for Geometry {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Geometry")
            .field("dimension", &self.dimension())
            .field("ambient_dimension", &self.ambient_dimension())
            .field("points", &self.projected.rows())
            .field("simplices", &self.count)
            .field("kind", &self.kind)
            .field("has_all_simplices", &self.complete)
            .finish_non_exhaustive()
    }
}

impl Geometry {
    /// Computes the geometry of the polytope with these vertices.
    ///
    /// One vertex per row, any number of columns; the vertices may span a
    /// lower-dimensional affine subspace, and points inside their convex
    /// hull are allowed. `simplices` selects the candidate simplices.
    ///
    /// # Errors
    ///
    /// - [`ErrorKind::Input`](crate::ErrorKind::Input) if the polytope is a
    ///   single point.
    /// - [`ErrorKind::Unsupported`](crate::ErrorKind::Unsupported) if it
    ///   exceeds the supported sizes or exact-arithmetic bounds.
    /// - [`ErrorKind::Backend`](crate::ErrorKind::Backend) if cddlib fails.
    ///
    /// # Examples
    ///
    /// A unit square drawn in the plane `z = 5` of `Z^3`:
    ///
    /// ```
    /// use unitrisat::{Geometry, Matrix, Simplices};
    /// let square = Matrix::new(3, vec![0, 0, 5, 1, 0, 5, 0, 1, 5, 1, 1, 5])?;
    /// let geometry = Geometry::new(&square, Simplices::Unimodular)?;
    /// assert_eq!((geometry.dimension(), geometry.ambient_dimension()), (2, 3));
    /// assert_eq!(geometry.simplex_count(), 4);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn new(vertices: &Matrix, simplices: Simplices) -> Result<Self, Error> {
        panic::catch_unwind(AssertUnwindSafe(|| {
            Self::build::<false>(vertices, simplices, &|| false, &mut |_| {})
        }))
        .map_err(|payload| Error::panic(payload.as_ref()))?
        // Never interrupted, so there is a geometry.
        .and_then(|geometry| geometry.ok_or(Inner::Points(lattice::PointsError::Empty)))
        .map_err(Error::from)
    }

    /// [`Self::new`], reporting the point and simplex counts as they are
    /// known when `PROGRESS` is set. If `interrupted` returned `true`: `None`
    /// while the lattice points were listed, and later a geometry without any
    /// simplex, which is not [`Self::has_all_simplices`].
    pub(crate) fn build<const PROGRESS: bool>(
        vertices: &Matrix,
        kind: Simplices,
        interrupted: &(dyn Fn() -> bool + Sync),
        observer: &mut impl FnMut(Progress),
    ) -> Result<Option<Self>, Inner> {
        let Some(mut geometry) =
            Self::without_candidates::<PROGRESS>(vertices, kind, interrupted, observer)?
        else {
            return Ok(None);
        };
        geometry.list_candidates::<PROGRESS>(interrupted, observer)?;
        Ok(Some(geometry))
    }

    /// Lists all simplices; none if `interrupted` returned `true`.
    pub(crate) fn list_candidates<const PROGRESS: bool>(
        &mut self,
        interrupted: &(dyn Fn() -> bool + Sync),
        observer: &mut impl FnMut(Progress),
    ) -> Result<(), Inner> {
        let kind = self.kind.to_core();
        let labels = lattice::simplices_until(&self.projected, kind, interrupted)?;
        if let Some(labels) = labels {
            self.set_candidates::<PROGRESS>(labels, true, interrupted, observer)?;
        }
        Ok(())
    }

    /// The polytope and its lattice points, with no candidate simplex yet;
    /// `None` if `interrupted` returned `true` while the points were listed.
    pub(crate) fn without_candidates<const PROGRESS: bool>(
        vertices: &Matrix,
        kind: Simplices,
        interrupted: &(dyn Fn() -> bool + Sync),
        observer: &mut impl FnMut(Progress),
    ) -> Result<Option<Self>, Inner> {
        let projected = lattice::project_to_full_dimension(vertices)?;
        let full = projected.as_ref().unwrap_or(vertices);
        let facets = hull::facets(full)?;
        let Some(points) = lattice::lattice_points_until(full, &facets, interrupted)? else {
            return Ok(None);
        };
        if PROGRESS {
            observer(Progress::Points {
                count: points.rows(),
            });
        }
        let faces = lattice::faces(&points, &facets, &[])?;
        // Mapped points lie in the bounding box of the input vertices, so
        // they cannot overflow.
        let input = match &projected {
            Some(projected) => Some(Embedding::new(vertices, projected)?.apply(&points)?),
            None => None,
        };
        Ok(Some(Self {
            projected: points,
            input,
            facets,
            labels: Vec::new(),
            faces,
            count: 0,
            kind,
            complete: false,
        }))
    }

    /// Replaces the candidate simplices by the ones with these point labels;
    /// `complete` if they are all of this kind. Leaves none and returns
    /// `false` if `interrupted` returned `true`.
    pub(crate) fn set_candidates<const PROGRESS: bool>(
        &mut self,
        labels: Vec<u32>,
        complete: bool,
        interrupted: &(dyn Fn() -> bool + Sync),
        observer: &mut impl FnMut(Progress),
    ) -> Result<bool, Inner> {
        self.clear_candidates()?;
        let count = labels.len().checked_div(self.width()).unwrap_or(0);
        if PROGRESS {
            observer(Progress::Simplices { count });
        }
        let faces = lattice::faces_until(&self.projected, &self.facets, &labels, interrupted)?;
        let Some(faces) = faces else {
            return Ok(false);
        };
        self.faces = faces;
        self.labels = labels;
        self.count = count;
        self.complete = complete;
        Ok(true)
    }

    /// Removes and frees the candidate simplices.
    pub(crate) fn clear_candidates(&mut self) -> Result<(), Inner> {
        self.labels = Vec::new();
        self.faces = lattice::faces(&self.projected, &self.facets, &[])?;
        self.count = 0;
        self.complete = false;
        Ok(())
    }

    /// The affine dimension of the polytope: the number of columns of
    /// [`Self::projected_points`]. Each simplex has `dimension() + 1`
    /// vertices.
    #[must_use]
    pub fn dimension(&self) -> usize {
        self.projected.columns()
    }

    /// The number of input coordinates: the number of columns of
    /// [`Self::points`].
    #[must_use]
    pub fn ambient_dimension(&self) -> usize {
        self.points().columns()
    }

    /// The lattice points of the polytope in input coordinates, one per row.
    /// Row `i` is point `i` of [`Simplex::points`].
    #[must_use]
    pub fn points(&self) -> &Matrix {
        self.input.as_ref().unwrap_or(&self.projected)
    }

    /// The lattice points in the full-dimensional coordinates the search
    /// works in, one per row, in the order of [`Self::points`]. Equal to
    /// [`Self::points`] for a full-dimensional polytope; otherwise integral
    /// coordinates of the lattice of the polytope's affine hull.
    #[must_use]
    pub fn projected_points(&self) -> &Matrix {
        &self.projected
    }

    /// The facets of the polytope, as inequalities `normal · x <= bound` in
    /// the coordinates of [`Self::projected_points`].
    ///
    /// Each normal points outwards and is primitive: its entries are coprime
    /// integers, so each facet has exactly one representation, and `bound`
    /// equals `normal · v` for every vertex `v` of the facet. A point `x`
    /// lies in the polytope exactly when it satisfies every inequality, and
    /// on its boundary exactly when it satisfies one of them with equality.
    /// The facets come in no particular order.
    ///
    /// For a full-dimensional polytope the projected coordinates are the
    /// input coordinates ([`Self::points`]). For a lower-dimensional one,
    /// they are the coordinates of its affine hull, and row `i` of
    /// [`Self::projected_points`] is the same point as row `i` of
    /// [`Self::points`]; test points by their index.
    ///
    /// # Examples
    ///
    /// Boundary and interior points of a triangle:
    ///
    /// ```
    /// use unitrisat::{Geometry, Matrix, Simplices};
    /// let triangle = Matrix::new(2, vec![0, 0, 3, 0, 0, 3])?;
    /// let geometry = Geometry::new(&triangle, Simplices::Unimodular)?;
    /// assert_eq!(geometry.facets().len(), 3);
    /// let interior = geometry
    ///     .projected_points()
    ///     .iter_rows()
    ///     .filter(|point| {
    ///         geometry.facets().all(|(normal, bound)| {
    ///             normal.iter().zip(*point).map(|(a, x)| a * x).sum::<i64>() < bound
    ///         })
    ///     })
    ///     .count();
    /// assert_eq!(interior, 1); // (1, 1)
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn facets(&self) -> impl ExactSizeIterator<Item = (&[i64], i64)> + '_ {
        self.facets
            .iter()
            .map(|facet| (facet.normal.as_slice(), facet.bound))
    }

    /// The kind of simplices this geometry was built for.
    #[must_use]
    pub fn simplices_kind(&self) -> Simplices {
        self.kind
    }

    /// Whether the candidate simplices are all simplices of
    /// [`Self::simplices_kind`] in the polytope.
    ///
    /// Always `true` for a geometry from [`Geometry::new`]. `false` for the
    /// geometry in the report of a first-target search that ended with a
    /// restricted candidate set, of any search that ended without a candidate
    /// set ([`Mode::Auto`]),
    /// or of a search stopped while listing the simplices: that geometry
    /// resolves the reported triangulations, but cannot be searched again
    /// ([`SettingsError::PartialGeometry`]).
    ///
    /// [`Mode::Auto`]: crate::Mode::Auto
    /// [`SettingsError::PartialGeometry`]: crate::SettingsError::PartialGeometry
    #[must_use]
    pub fn has_all_simplices(&self) -> bool {
        self.complete
    }

    /// The number of candidate simplices. After a
    /// search of [`Mode::Auto`](crate::Mode::Auto), that of
    /// the last set searched, unless [`Self::has_all_simplices`].
    #[must_use]
    pub fn simplex_count(&self) -> usize {
        self.count
    }

    /// The simplex with this index, if there is one.
    #[must_use]
    pub fn simplex(&self, index: u32) -> Option<Simplex<'_>> {
        let width = self.width();
        let start = usize::try_from(index).ok()?.checked_mul(width)?;
        let points = self.labels.get(start..start.checked_add(width)?)?;
        Some(Simplex {
            geometry: self,
            index,
            points,
        })
    }

    /// Every candidate simplex, by increasing index.
    #[must_use]
    pub fn simplices(&self) -> impl ExactSizeIterator<Item = Simplex<'_>> {
        self.labels
            .chunks_exact(self.width())
            .enumerate()
            .map(move |(index, points)| Simplex {
                geometry: self,
                // At most u32::MAX simplices: their indices are SAT variables.
                index: u32::try_from(index).unwrap_or(u32::MAX),
                points,
            })
    }

    /// The triangulation made of these simplices, for its lazy checks.
    ///
    /// Use it to check triangulations stored earlier, for example
    /// [`Report::triangulations`](crate::Report::triangulations) of a search
    /// on this geometry. Checks only that the indices are strictly
    /// increasing simplex indices, not that the simplices really
    /// triangulate the polytope; the properties of a set that is not a
    /// triangulation are meaningless.
    ///
    /// # Errors
    ///
    /// [`ErrorKind::Input`](crate::ErrorKind::Input) if an index is out of
    /// range or the indices are not strictly increasing.
    ///
    /// # Examples
    ///
    /// ```
    /// use unitrisat::{Geometry, Matrix, Simplices};
    /// let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
    /// let geometry = Geometry::new(&square, Simplices::Unimodular)?;
    /// // Two triangles sharing a diagonal of the square.
    /// let indices: Vec<u32> = geometry
    ///     .simplices()
    ///     .filter(|s| !s.points().contains(&0) || !s.points().contains(&3))
    ///     .map(|s| s.index())
    ///     .take(2)
    ///     .collect();
    /// assert!(geometry.triangulation(&indices).is_ok());
    /// assert!(geometry.triangulation(&[1, 0]).is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn triangulation<'g>(
        &'g self,
        simplex_indices: &'g [u32],
    ) -> Result<Triangulation<'g>, Error> {
        let increasing = simplex_indices.windows(2).all(|pair| match pair {
            [a, b] => a < b,
            _ => false,
        });
        if !increasing {
            return Err(Inner::Triangulation("simplex indices must be strictly increasing").into());
        }
        if simplex_indices
            .last()
            .is_some_and(|&last| usize::try_from(last).map_or(true, |l| l >= self.count))
        {
            return Err(Inner::Triangulation("simplex index out of range").into());
        }
        Ok(Triangulation {
            geometry: self,
            indices: simplex_indices,
        })
    }

    /// Simplex `index`, without vertices if there is no such simplex (the
    /// crate only asks for validated indices).
    fn simplex_or_empty(&self, index: u32) -> Simplex<'_> {
        self.simplex(index).unwrap_or(Simplex {
            geometry: self,
            index,
            points: &[],
        })
    }

    /// Points per simplex: the dimension plus one.
    fn width(&self) -> usize {
        self.projected.columns().saturating_add(1)
    }

    /// The row of point `label` in input coordinates.
    fn point(&self, label: u32) -> &[i64] {
        let points = self.points();
        let columns = points.columns();
        usize::try_from(label)
            .ok()
            .and_then(|l| l.checked_mul(columns))
            .and_then(|start| points.values().get(start..start.checked_add(columns)?))
            .unwrap_or(&[])
    }

    /// The flat simplex labels.
    pub(crate) fn labels(&self) -> &[u32] {
        &self.labels
    }

    /// The faces of the simplices.
    pub(crate) fn faces(&self) -> &Faces {
        &self.faces
    }

    /// The hull facets in projected coordinates, as the core type.
    pub(crate) fn hull_facets(&self) -> &[Facet] {
        &self.facets
    }

    /// The regularity test, without re-validating the geometry.
    pub(crate) fn regularity(&self) -> Regularity<'_> {
        Regularity::new_trusted(&self.projected, &self.labels, &self.faces)
    }

    /// The flag test, without re-validating the geometry.
    pub(crate) fn flag(&self) -> Result<Flag<'_>, Inner> {
        Ok(Flag::new_trusted(
            &self.labels,
            self.width(),
            self.projected.rows(),
        )?)
    }
}

/// One candidate simplex of a [`Geometry`]: an index and its vertices.
#[derive(Clone, Copy)]
pub struct Simplex<'g> {
    geometry: &'g Geometry,
    index: u32,
    points: &'g [u32],
}

impl fmt::Debug for Simplex<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Simplex")
            .field("index", &self.index)
            .field("points", &self.points)
            .finish()
    }
}

impl<'g> Simplex<'g> {
    /// The index of the simplex in its geometry.
    #[must_use]
    pub fn index(&self) -> u32 {
        self.index
    }

    /// Its vertices as increasing point indices into
    /// [`Geometry::points`]: dimension plus one of them.
    #[must_use]
    pub fn points(&self) -> &'g [u32] {
        self.points
    }

    /// The coordinates of its vertices in input coordinates, in the order of
    /// [`Self::points`].
    #[must_use]
    pub fn coordinates(&self) -> impl ExactSizeIterator<Item = &'g [i64]> + 'g {
        let geometry = self.geometry;
        self.points.iter().map(move |&label| geometry.point(label))
    }
}

/// A set of simplices of a [`Geometry`], normally a triangulation, with lazy
/// checks of its properties.
///
/// Every check runs only when called, on this triangulation only:
/// [`Self::is_flag`] walks the faces of the complex, and
/// [`Self::is_regular`] and [`Self::regularity_witness`] each solve one
/// exact LP. Nothing is cached; store the answer if you need it twice.
///
/// Get one from a visitor ([`Candidate::triangulation`]), from
/// [`Report::retained`], or from [`Geometry::triangulation`].
///
/// [`Candidate::triangulation`]: crate::Candidate::triangulation
/// [`Report::retained`]: crate::Report::retained
#[derive(Clone, Copy)]
pub struct Triangulation<'g> {
    geometry: &'g Geometry,
    indices: &'g [u32],
}

impl fmt::Debug for Triangulation<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("Triangulation").field(&self.indices).finish()
    }
}

impl<'g> Triangulation<'g> {
    /// Built by the crate from indices it knows to be valid.
    pub(crate) fn trusted(geometry: &'g Geometry, indices: &'g [u32]) -> Self {
        Self { geometry, indices }
    }

    /// Its simplices as strictly increasing simplex indices.
    #[must_use]
    pub fn simplex_indices(&self) -> &'g [u32] {
        self.indices
    }

    /// Its simplices.
    #[must_use]
    pub fn simplices(&self) -> impl ExactSizeIterator<Item = Simplex<'g>> + 'g {
        let geometry = self.geometry;
        self.indices
            .iter()
            .map(move |&index| geometry.simplex_or_empty(index))
    }

    /// The geometry its simplices belong to.
    #[must_use]
    pub fn geometry(&self) -> &'g Geometry {
        self.geometry
    }

    /// The simplex indices as an owned vector, to keep after a visitor call.
    #[must_use]
    pub fn to_vec(&self) -> Vec<u32> {
        self.indices.to_vec()
    }

    /// Whether the triangulation is flag: every clique of its edge graph is
    /// a face. Computed now, combinatorially, without an LP.
    ///
    /// # Errors
    ///
    /// [`ErrorKind::Unsupported`](crate::ErrorKind::Unsupported) for more
    /// than 5120 lattice points.
    ///
    /// # Examples
    ///
    /// ```
    /// use unitrisat::{Geometry, Simplices, families};
    /// let geometry = Geometry::new(&families::hypercube(2)?, Simplices::Unimodular)?;
    /// let diagonal = geometry.simplices().find(|s| s.points() == [0, 1, 3]).unwrap();
    /// let other = geometry.simplices().find(|s| s.points() == [0, 2, 3]).unwrap();
    /// let indices = [diagonal.index(), other.index()];
    /// let t = geometry.triangulation(&indices)?;
    /// assert!(t.is_flag()?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn is_flag(&self) -> Result<bool, Error> {
        Ok(self
            .geometry
            .flag()?
            .is_flag(self.indices)
            .map_err(Inner::from)?)
    }

    /// Whether the triangulation is regular: induced by lifting its vertices
    /// to some heights and projecting the lower hull. Solves one exact LP
    /// over GMP rationals.
    ///
    /// Use [`Self::regularity_witness`] instead to also get the heights.
    ///
    /// # Errors
    ///
    /// [`ErrorKind::Input`](crate::ErrorKind::Input) if the simplices are not
    /// a triangulation (a face in more than two simplices),
    /// [`ErrorKind::Backend`](crate::ErrorKind::Backend) if cddlib fails.
    ///
    /// # Examples
    ///
    /// ```
    /// use unitrisat::{Matrix, Retain, Search, Settings, Goal};
    /// let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
    /// let settings = Settings::default().with_goal(Goal::All);
    /// let report = Search::new(&square, &settings).retain(Retain::All).run()?;
    /// for t in report.retained() {
    ///     assert!(t.is_regular()?); // both triangulations of a square are
    /// }
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn is_regular(&self) -> Result<bool, Error> {
        Ok(self
            .geometry
            .regularity()
            .is_regular(self.indices)
            .map_err(Inner::from)?)
    }

    /// Heights that induce this triangulation, or `None` if it is not
    /// regular. Solves the same single exact LP as [`Self::is_regular`] and
    /// returns its verified solution as [`Heights`].
    ///
    /// # Errors
    ///
    /// As [`Self::is_regular`].
    ///
    /// # Examples
    ///
    /// ```
    /// use unitrisat::{Matrix, Retain, Search, Settings};
    /// let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
    /// let report = Search::new(&square, &Settings::default()).retain(Retain::First).run()?;
    /// let t = report.retained().next().ok_or("no triangulation")?;
    /// let heights = t.regularity_witness()?.ok_or("not regular")?;
    /// assert_eq!(heights.len(), 4);
    /// let exact = heights.to_i64().ok_or("heights exceed i64")?;
    /// assert!(exact.iter().all(Option::is_some)); // every point is a vertex
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn regularity_witness(&self) -> Result<Option<Heights>, Error> {
        let witness = self
            .geometry
            .regularity()
            .witness(self.indices)
            .map_err(Inner::from)?;
        Ok(witness.map(|heights| Heights::new(self.geometry.projected.rows(), heights)))
    }
}

/// Exact integer heights, one per lattice point, that induce a regular
/// triangulation; from [`Triangulation::regularity_witness`] or
/// [`Report::heights`](crate::Report::heights).
///
/// Lift every vertex `p` of the triangulation to `(p, h(p))`: the lower
/// faces of the convex hull of the lifted points project to exactly the
/// simplices of the triangulation. Entry `i` belongs to point `i` of
/// [`Geometry::points`].
///
/// - **`None` entries:** points that are not vertices of the triangulation
///   have no height; any sufficiently large height works for them.
/// - **Scaling:** an LP solution is rational. It is multiplied by the
///   least common multiple of its denominators and divided by the greatest
///   common divisor of the results, so the heights are coprime integers.
///   Heights inducing a triangulation are never unique (adding an affine
///   function or scaling by a positive factor keeps them valid); these are
///   one verified choice.
/// - **Size:** they can exceed `i64`. [`Self::to_i64`] returns `None` then;
///   [`Self::to_strings`] is always exact.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Heights {
    heights: Vec<Option<Integer>>,
}

impl Heights {
    /// Scales rational heights by `(label, height)` to coprime integers.
    #[allow(
        clippy::arithmetic_side_effects,
        reason = "rug integers cannot overflow"
    )]
    pub(crate) fn new(points: usize, rational: Vec<(u32, Rational)>) -> Self {
        let denominators = rational
            .iter()
            .fold(Integer::from(1), |lcm, (_, h)| lcm.lcm(h.denom()));
        let mut heights: Vec<Option<Integer>> = vec![None; points];
        let mut gcd = Integer::new();
        for (label, height) in rational {
            let (numerator, denominator) = height.into_numer_denom();
            let value = numerator * Integer::from(&denominators / &denominator);
            gcd.gcd_mut(&value);
            if let Some(slot) = usize::try_from(label).ok().and_then(|l| heights.get_mut(l)) {
                *slot = Some(value);
            }
        }
        if gcd > 1 {
            for height in heights.iter_mut().flatten() {
                height.div_exact_mut(&gcd);
            }
        }
        Self { heights }
    }

    /// Heights of all points, scaled to coprime integers.
    #[allow(
        clippy::arithmetic_side_effects,
        reason = "rug integers cannot overflow; the divisor is above 1"
    )]
    pub(crate) fn of_all(mut heights: Vec<Integer>) -> Self {
        let gcd = heights
            .iter()
            .fold(Integer::new(), |gcd, height| gcd.gcd(height));
        if gcd > 1 {
            for height in &mut heights {
                height.div_exact_mut(&gcd);
            }
        }
        Self {
            heights: heights.into_iter().map(Some).collect(),
        }
    }

    /// The number of lattice points, with or without a height.
    #[must_use]
    pub fn len(&self) -> usize {
        self.heights.len()
    }

    /// Whether there are no lattice points at all.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.heights.is_empty()
    }

    /// The heights as `i64`, or `None` if one does not fit.
    #[must_use]
    pub fn to_i64(&self) -> Option<Vec<Option<i64>>> {
        self.heights
            .iter()
            .map(|height| match height {
                Some(height) => height.to_i64().map(Some),
                None => Some(None),
            })
            .collect()
    }

    /// The heights as exact decimal strings.
    #[must_use]
    pub fn to_strings(&self) -> Vec<Option<String>> {
        self.heights
            .iter()
            .map(|height| height.as_ref().map(Integer::to_string))
            .collect()
    }
}
