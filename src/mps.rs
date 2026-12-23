//! MPS reader.
//!
//! Parses linear MPS and quadratic QPS into a [`Problem`]. The reader tries
//! whitespace-separated fields, then fixed columns for names containing spaces.
//!
//! The first `N` row defines the objective. Later `N` rows are ignored.
//! A right-hand side on the objective row is the negated objective offset.
//! A negative `UP` bound changes the default lower bound from zero to `-∞`.
//!
//! Use paired `'INTORG'` and `'INTEND'` markers or `BV`, `LI`, and `UI` bounds
//! to declare integer columns. An integer column without explicit bounds is
//! binary. A `BV` declaration supplies both bounds and must stand alone.
//!
//! An `INDICATORS` line `IF row column value` makes a constraint row hold
//! only while a binary column equals `value`, 0 or 1. The row is free in the
//! parsed problem, and its bounds move to [`MpsModel::indicators`].

use core::fmt;
use std::collections::HashMap;

use crate::Settings;
use crate::pdlp::milp::{Indicator, MilpError, MilpSolution, solve_milp_with_indicators};
use crate::problem::{Bounds, Problem, ProblemError};
use crate::scalar::Dot;
use crate::sparse::{Csr, SparseError};

/// A problem read from MPS text, with the names the text gave its parts.
#[derive(Debug, Clone, PartialEq)]
pub struct MpsModel {
    /// The `NAME` of the model; empty when absent.
    pub name: String,
    /// The continuous problem. Integrality and indicator conditions are
    /// recorded separately; see [`integer_columns`](Self::integer_columns)
    /// and [`indicators`](Self::indicators).
    pub problem: Problem,
    /// Name of every constraint row, in row order.
    pub row_names: Vec<String>,
    /// Name of every column, in column order.
    pub column_names: Vec<String>,
    /// Columns declared integer. A continuous solve treats the model as its
    /// continuous relaxation.
    pub integer_columns: Vec<usize>,
    /// Rows that hold only while a binary column takes one value, in
    /// `INDICATORS` order. Each such row is free in [`problem`](Self::problem),
    /// so a solve that ignores them sees a relaxation.
    pub indicators: Vec<Indicator>,
}

impl MpsModel {
    /// Solves the linear model with all declared integer columns and indicators.
    ///
    /// # Errors
    ///
    /// Returns the errors of [`solve_milp_with_indicators`], including
    /// unsupported quadratic models and unbounded conditional rows.
    ///
    /// # Examples
    ///
    /// ```
    /// use jkopt::{Settings, parse_mps};
    /// let model = parse_mps("NAME gate
    /// ROWS
    ///  N obj
    ///  L cap
    /// COLUMNS
    ///  x obj -1 cap 1
    ///  z obj 4
    /// RHS
    ///  r cap 1
    /// BOUNDS
    ///  UP b x 3
    ///  BV b z
    /// INDICATORS
    ///  IF cap z 0
    /// ENDATA")?;
    /// let answer = model.solve_milp(Settings::default(), 100)?;
    /// assert_eq!(answer.incumbent.unwrap().x, [1., 0.]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn solve_milp(
        &self,
        settings: Settings,
        node_limit: u64,
    ) -> Result<MilpSolution, MilpError> {
        solve_milp_with_indicators(
            &self.problem,
            &self.integer_columns,
            &self.indicators,
            settings,
            node_limit,
        )
    }
}

/// Why MPS text could not be parsed.
#[derive(Debug, Clone, PartialEq)]
pub struct MpsError {
    /// One-based line number, or zero when the error concerns the whole text.
    pub line: usize,
    /// What went wrong.
    pub kind: MpsErrorKind,
}

/// The kinds of MPS parse failure.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MpsErrorKind {
    /// A data line appeared before any section header.
    DataOutsideSection,
    /// A section this reader does not handle, such as `QUADOBJ` or `SOS`.
    UnsupportedSection(String),
    /// A line has the wrong number of fields for its section.
    MalformedLine,
    /// An integer marker is unknown, unpaired or nested.
    InvalidIntegerMarker,
    /// A binary declaration competes with another bound on the same column.
    ConflictingBinaryBound(String),
    /// An `INDICATORS` line is not `IF` with a constraint row, a column and 0 or 1.
    InvalidIndicator,
    /// An indicator column is not an integer column with bounds within `[0, 1]`.
    NonBinaryIndicator(String),
    /// A field that should be a number is not one.
    InvalidNumber(String),
    /// A row type other than `N`, `E`, `L`, `G`.
    UnknownRowType(String),
    /// A bound type this reader does not handle, such as `SC`.
    UnsupportedBoundType(String),
    /// A row or column name is declared twice.
    DuplicateName(String),
    /// A row is referenced but was never declared in `ROWS`.
    UnknownRow(String),
    /// A column is referenced but was never declared in `COLUMNS`.
    UnknownColumn(String),
    /// The text has no `N` row to use as the objective.
    MissingObjective,
    /// The text supplies more than one quadratic objective section.
    DuplicateQuadraticObjective,
    /// A `QUADOBJ` entry is above the declared lower triangle.
    OutsideQuadraticTriangle,
    /// The parsed data does not form a valid matrix.
    Matrix(SparseError),
    /// The parsed data does not form a valid problem.
    Problem(ProblemError),
}

impl fmt::Display for MpsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.line > 0 {
            write!(f, "line {}: ", self.line)?;
        }

        match &self.kind {
            MpsErrorKind::DataOutsideSection => f.write_str("data line before any section"),
            MpsErrorKind::UnsupportedSection(name) => write!(f, "unsupported section {name}"),
            MpsErrorKind::MalformedLine => f.write_str("wrong number of fields"),
            MpsErrorKind::InvalidIntegerMarker => {
                f.write_str("expected paired INTORG and INTEND markers")
            }
            MpsErrorKind::ConflictingBinaryBound(name) => {
                write!(f, "binary column {name:?} has another bound")
            }
            MpsErrorKind::InvalidIndicator => {
                f.write_str("expected IF <constraint row> <column> <0|1>")
            }
            MpsErrorKind::NonBinaryIndicator(name) => {
                write!(f, "indicator column {name:?} is not binary")
            }
            MpsErrorKind::InvalidNumber(text) => write!(f, "{text:?} is not a number"),
            MpsErrorKind::UnknownRowType(text) => write!(f, "unknown row type {text:?}"),
            MpsErrorKind::UnsupportedBoundType(text) => {
                write!(f, "unsupported bound type {text:?}")
            }
            MpsErrorKind::DuplicateName(name) => write!(f, "name {name:?} is declared twice"),
            MpsErrorKind::UnknownRow(name) => write!(f, "row {name:?} is not declared"),
            MpsErrorKind::UnknownColumn(name) => write!(f, "column {name:?} is not declared"),
            MpsErrorKind::MissingObjective => f.write_str("no objective row"),
            MpsErrorKind::DuplicateQuadraticObjective => {
                f.write_str("more than one quadratic objective section")
            }
            MpsErrorKind::OutsideQuadraticTriangle => {
                f.write_str("QUADOBJ entry is outside the lower triangle")
            }
            MpsErrorKind::Matrix(error) => write!(f, "{error}"),
            MpsErrorKind::Problem(error) => write!(f, "{error}"),
        }
    }
}

impl std::error::Error for MpsError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match &self.kind {
            MpsErrorKind::Matrix(error) => Some(error),
            MpsErrorKind::Problem(error) => Some(error),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Section {
    Name,
    ObjSense,
    Rows,
    Columns,
    Rhs,
    Ranges,
    Bounds,
    Quadratic(QuadraticStorage),
    Indicators,
    /// `OBJSENSE` written inside `ROWS` by some writers; tolerated and skipped.
    Ignored,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum QuadraticStorage {
    LowerTriangle,
    Full,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ModelFormat {
    Mps,
    Qps,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum RowKind {
    Equal,
    AtMost,
    AtLeast,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum BoundKind {
    Default,
    Explicit,
    Binary,
}

/// Where a declared row name points.
#[derive(Clone, Copy)]
enum RowRef {
    Objective,
    Constraint(usize),
    /// A free row after the first; its entries are dropped.
    Dropped,
}

#[derive(Default)]
struct Builder {
    name: String,
    maximize: bool,
    rows: HashMap<String, RowRef>,
    has_objective: bool,
    row_names: Vec<String>,
    row_kinds: Vec<RowKind>,
    rhs: Vec<f64>,
    ranges: Vec<Option<f64>>,
    columns: HashMap<String, usize>,
    column_names: Vec<String>,
    objective: Vec<Dot>,
    offset: f64,
    lower: Vec<f64>,
    upper: Vec<f64>,
    integer: Vec<bool>,
    bound_kind: Vec<BoundKind>,
    entries: Vec<(usize, usize, f64)>,
    quadratic: Option<Vec<(usize, usize, f64)>>,
    integer_start: Option<usize>,
    /// Constraint row, column and value of each `INDICATORS` line.
    indicators: Vec<(usize, usize, bool)>,
}

/// Parses MPS text into a model. The continuous relaxation lives in
/// [`MpsModel::problem`]. [`MpsModel::integer_columns`] lists the zero-based
/// indices of all binary and general integer variables in column order.
///
/// # Errors
///
/// Returns an [`MpsError`] naming the line and the reason when the text is
/// not valid MPS, uses a section or bound type outside the linear subset
/// (quadratic terms, SOS sets, semi-continuous bounds), or describes an
/// invalid problem such as a variable whose lower bound exceeds its upper
/// bound.
///
/// # Examples
///
/// ```
/// let text = "\
/// NAME          tiny
/// ROWS
///  N  cost
///  L  cap
/// COLUMNS
///     x         cost      -1.0   cap        1.0
///     y         cost      -2.0   cap        1.0
/// RHS
///     rhs       cap        4.0
/// ENDATA
/// ";
/// let model = jkopt::parse_mps(text)?;
/// assert_eq!(model.name, "tiny");
/// assert_eq!(model.column_names, ["x", "y"]);
/// assert_eq!(model.problem.row_bounds().upper(), [4.0]);
/// # Ok::<(), jkopt::MpsError>(())
/// ```
pub fn parse_mps(text: &str) -> Result<MpsModel, MpsError> {
    parse(text, ModelFormat::Mps)
}

/// Parses QPS, the MPS extension for a quadratic objective.
///
/// `QUADOBJ` contains the lower triangle in column order, and `QMATRIX`
/// contains the full symmetric matrix. The objective contribution is
/// `0.5 * xᵀQx`. A file without either section describes a linear program.
///
/// # Examples
/// ```
/// let text = "NAME qp\nROWS\n N cost\nCOLUMNS\n x cost -2\nQUADOBJ\n x x 4\nENDATA\n";
/// let model = jkopt::parse_qps(text)?;
/// assert_eq!(model.problem.objective_value(&[2.0]), 4.0);
/// # Ok::<(), jkopt::MpsError>(())
/// ```
///
/// # Errors
/// Returns a [`MpsError`] if a quadratic entry references an undeclared
/// column, the matrix encoding is invalid, or the input violates the
/// supported MPS syntax.
pub fn parse_qps(text: &str) -> Result<MpsModel, MpsError> {
    parse(text, ModelFormat::Qps)
}

fn parse(text: &str, format: ModelFormat) -> Result<MpsModel, MpsError> {
    // Whitespace splitting reads free format and almost all fixed-format
    // files. A file that fails this way may be fixed format with spaces
    // inside names, so it gets one more reading by column position.
    parse_with(text, format, |line| line.split_whitespace().collect())
        .or_else(|error| parse_with(text, format, fixed_fields).map_err(|_| error))
}

/// Splits a data line at the column positions of fixed-format MPS.
fn fixed_fields(line: &str) -> Vec<&str> {
    const FIELDS: [(usize, usize); 6] = [(1, 3), (4, 12), (14, 22), (24, 36), (39, 47), (49, 61)];
    FIELDS
        .iter()
        .filter_map(|&(start, end)| line.get(start.min(line.len())..end.min(line.len())))
        .map(str::trim)
        .filter(|field| !field.is_empty())
        .collect()
}

fn parse_with<'a>(
    text: &'a str,
    format: ModelFormat,
    data_fields: impl Fn(&'a str) -> Vec<&'a str>,
) -> Result<MpsModel, MpsError> {
    let mut builder = Builder::default();
    let mut section = None;

    for (number, line) in text.lines().enumerate() {
        let at = |kind| MpsError {
            line: number + 1,
            kind,
        };

        if line.starts_with('*') || line.trim().is_empty() {
            continue;
        }
        if !line.starts_with(char::is_whitespace) {
            builder.check_integer_block_closed()?;

            let fields: Vec<&str> = line.split_whitespace().collect();
            let header = fields[0].to_ascii_uppercase();
            section = Some(match header.as_str() {
                "NAME" => {
                    builder.name = fields.get(1).copied().unwrap_or_default().to_owned();
                    Section::Name
                }
                "OBJSENSE" => {
                    if let Some(sense) = fields.get(1) {
                        builder.set_sense(sense).map_err(at)?;
                    }
                    Section::ObjSense
                }
                "ROWS" => Section::Rows,
                "COLUMNS" => Section::Columns,
                "RHS" => Section::Rhs,
                "RANGES" => Section::Ranges,
                "BOUNDS" => Section::Bounds,
                "INDICATORS" => Section::Indicators,
                "QUADOBJ" if format == ModelFormat::Qps => {
                    builder.start_quadratic().map_err(at)?;
                    Section::Quadratic(QuadraticStorage::LowerTriangle)
                }
                "QMATRIX" if format == ModelFormat::Qps => {
                    builder.start_quadratic().map_err(at)?;
                    Section::Quadratic(QuadraticStorage::Full)
                }
                "OBJSENSEMAX" => {
                    builder.maximize = true;
                    Section::Ignored
                }
                "ENDATA" => break,
                _ => return Err(at(MpsErrorKind::UnsupportedSection(header))),
            });
            continue;
        }
        let fields = data_fields(line);

        if fields.is_empty() {
            return Err(at(MpsErrorKind::MalformedLine));
        }

        match section {
            None | Some(Section::Name) => return Err(at(MpsErrorKind::DataOutsideSection)),
            Some(Section::Ignored) => {}
            Some(Section::ObjSense) => builder.set_sense(fields[0]).map_err(at)?,
            Some(Section::Rows) => builder.row(&fields).map_err(at)?,
            Some(Section::Columns) => builder.column(&fields, number + 1).map_err(at)?,
            Some(Section::Rhs) => builder.rhs_or_range(&fields, false).map_err(at)?,
            Some(Section::Ranges) => builder.rhs_or_range(&fields, true).map_err(at)?,
            Some(Section::Bounds) => builder.bound(&fields).map_err(at)?,
            Some(Section::Indicators) => builder.indicator(&fields).map_err(at)?,
            Some(Section::Quadratic(storage)) => {
                builder.quadratic_entry(&fields, storage).map_err(at)?;
            }
        }
    }

    builder.check_integer_block_closed()?;

    builder.finish().map_err(|kind| MpsError { line: 0, kind })
}

fn number(text: &str) -> Result<f64, MpsErrorKind> {
    text.parse::<f64>()
        .or_else(|_| text.replace(['D', 'd'], "E").parse::<f64>())
        .map_err(|_| MpsErrorKind::InvalidNumber(text.to_owned()))
}

/// Splits `[set] name value [name value]` lines, whose set name is optional.
fn name_value_pairs<'a>(fields: &'a [&'a str]) -> Result<&'a [&'a str], MpsErrorKind> {
    match fields.len() {
        2 | 4 => Ok(fields),
        3 | 5 => Ok(&fields[1..]),
        _ => Err(MpsErrorKind::MalformedLine),
    }
}

impl Builder {
    fn start_quadratic(&mut self) -> Result<(), MpsErrorKind> {
        if self.quadratic.is_some() {
            return Err(MpsErrorKind::DuplicateQuadraticObjective);
        }
        self.quadratic = Some(Vec::new());
        Ok(())
    }

    fn quadratic_entry(
        &mut self,
        fields: &[&str],
        storage: QuadraticStorage,
    ) -> Result<(), MpsErrorKind> {
        if fields.len() != 3 && fields.len() != 5 {
            return Err(MpsErrorKind::MalformedLine);
        }

        let column = |name: &str| {
            self.columns
                .get(name)
                .copied()
                .ok_or_else(|| MpsErrorKind::UnknownColumn(name.to_owned()))
        };
        let col = column(fields[0])?;
        let matrix = self.quadratic.as_mut().expect("quadratic section is open");

        for &[name, value] in fields[1..].as_chunks::<2>().0 {
            let row = column(name)?;
            let coefficient = number(value)?;

            if storage == QuadraticStorage::LowerTriangle && row < col {
                return Err(MpsErrorKind::OutsideQuadraticTriangle);
            }
            matrix.push((row, col, coefficient));

            if storage == QuadraticStorage::LowerTriangle && row != col {
                matrix.push((col, row, coefficient));
            }
        }
        Ok(())
    }

    fn set_sense(&mut self, text: &str) -> Result<(), MpsErrorKind> {
        match text.to_ascii_uppercase().as_str() {
            "MAX" | "MAXIMIZE" => self.maximize = true,
            "MIN" | "MINIMIZE" => self.maximize = false,
            _ => return Err(MpsErrorKind::MalformedLine),
        }
        Ok(())
    }

    fn row(&mut self, fields: &[&str]) -> Result<(), MpsErrorKind> {
        let &[kind, name] = fields else {
            return Err(MpsErrorKind::MalformedLine);
        };
        let target = match kind.to_ascii_uppercase().as_str() {
            "N" if self.has_objective => RowRef::Dropped,
            "N" => {
                self.has_objective = true;
                RowRef::Objective
            }
            other => {
                let kind = match other {
                    "E" => RowKind::Equal,
                    "L" => RowKind::AtMost,
                    "G" => RowKind::AtLeast,
                    _ => return Err(MpsErrorKind::UnknownRowType(kind.to_owned())),
                };

                self.row_names.push(name.to_owned());
                self.row_kinds.push(kind);
                self.rhs.push(0.0);
                self.ranges.push(None);
                RowRef::Constraint(self.row_kinds.len() - 1)
            }
        };

        if self.rows.insert(name.to_owned(), target).is_some() {
            return Err(MpsErrorKind::DuplicateName(name.to_owned()));
        }
        Ok(())
    }

    fn row_ref(&self, name: &str) -> Result<RowRef, MpsErrorKind> {
        self.rows
            .get(name)
            .copied()
            .ok_or_else(|| MpsErrorKind::UnknownRow(name.to_owned()))
    }

    fn check_integer_block_closed(&self) -> Result<(), MpsError> {
        if let Some(line) = self.integer_start {
            return Err(MpsError {
                line,
                kind: MpsErrorKind::InvalidIntegerMarker,
            });
        }
        Ok(())
    }

    fn column(&mut self, fields: &[&str], line: usize) -> Result<(), MpsErrorKind> {
        if let [_, marker, rest @ ..] = fields
            && marker.eq_ignore_ascii_case("'MARKER'")
        {
            self.integer_start = match (self.integer_start, rest) {
                (None, [kind]) if kind.eq_ignore_ascii_case("'INTORG'") => Some(line),
                (Some(_), [kind]) if kind.eq_ignore_ascii_case("'INTEND'") => None,
                _ => return Err(MpsErrorKind::InvalidIntegerMarker),
            };
            return Ok(());
        }
        if fields.len() != 3 && fields.len() != 5 {
            return Err(MpsErrorKind::MalformedLine);
        }
        let name = fields[0];
        let integer = self.integer_start.is_some();
        // Entries of one column are contiguous, so only the latest column can match.
        let col = if self.column_names.last().is_some_and(|last| last == name) {
            let col = self.column_names.len() - 1;

            if self.integer[col] != integer {
                return Err(MpsErrorKind::DuplicateName(name.to_owned()));
            }
            col
        } else {
            let col = self.column_names.len();

            if self.columns.insert(name.to_owned(), col).is_some() {
                return Err(MpsErrorKind::DuplicateName(name.to_owned()));
            }
            self.column_names.push(name.to_owned());
            self.objective.push(Dot::default());
            self.lower.push(0.0);
            self.upper.push(f64::INFINITY);
            self.integer.push(integer);
            self.bound_kind.push(BoundKind::Default);

            col
        };

        for &[row, value] in fields[1..].as_chunks::<2>().0 {
            let value = number(value)?;

            match self.row_ref(row)? {
                RowRef::Objective => self.objective[col].accumulate(1., value),
                RowRef::Constraint(row) => self.entries.push((row, col, value)),
                RowRef::Dropped => {}
            }
        }
        Ok(())
    }

    fn rhs_or_range(&mut self, fields: &[&str], is_range: bool) -> Result<(), MpsErrorKind> {
        for &[row, value] in name_value_pairs(fields)?.as_chunks::<2>().0 {
            let value = number(value)?;

            match self.row_ref(row)? {
                RowRef::Constraint(row) if is_range => self.ranges[row] = Some(value),
                RowRef::Constraint(row) => self.rhs[row] = value,
                RowRef::Objective if !is_range => self.offset = -value,
                RowRef::Objective | RowRef::Dropped => {}
            }
        }
        Ok(())
    }

    fn bound(&mut self, fields: &[&str]) -> Result<(), MpsErrorKind> {
        let kind = fields[0].to_ascii_uppercase();
        let takes_value = !matches!(kind.as_str(), "FR" | "MI" | "PL" | "BV");
        let rest = &fields[1..];
        // The bound-set name is optional; a value is present unless the type forbids it.
        let (name, value) = match (takes_value, rest) {
            (true, [_, name, value] | [name, value]) => (*name, number(value)?),
            (false, [_, name] | [name]) => (*name, 0.0),
            // Some writers add a redundant value to `BV`, `FR`, `MI` and `PL` lines.
            (false, [_, name, _]) => (*name, 0.0),
            _ => return Err(MpsErrorKind::MalformedLine),
        };
        let &col = self
            .columns
            .get(name)
            .ok_or_else(|| MpsErrorKind::UnknownColumn(name.to_owned()))?;

        let previous = self.bound_kind[col];

        if previous == BoundKind::Binary || (kind == "BV" && previous != BoundKind::Default) {
            return Err(MpsErrorKind::ConflictingBinaryBound(name.to_owned()));
        }
        match kind.as_str() {
            "UP" | "UI" => {
                if value < 0.0 && previous == BoundKind::Default {
                    self.lower[col] = f64::NEG_INFINITY;
                }
                self.upper[col] = value;
            }
            "LO" | "LI" => self.lower[col] = value,
            "FX" => {
                self.lower[col] = value;
                self.upper[col] = value;
            }
            "FR" => {
                self.lower[col] = f64::NEG_INFINITY;
                self.upper[col] = f64::INFINITY;
            }
            "MI" => self.lower[col] = f64::NEG_INFINITY,
            "PL" => self.upper[col] = f64::INFINITY,
            "BV" => {
                self.lower[col] = 0.0;
                self.upper[col] = 1.0;
            }
            _ => return Err(MpsErrorKind::UnsupportedBoundType(fields[0].to_owned())),
        }

        if matches!(kind.as_str(), "BV" | "LI" | "UI") {
            self.integer[col] = true;
        }

        self.bound_kind[col] = if kind == "BV" {
            BoundKind::Binary
        } else {
            BoundKind::Explicit
        };
        Ok(())
    }

    fn indicator(&mut self, fields: &[&str]) -> Result<(), MpsErrorKind> {
        let &[kind, row, column, value] = fields else {
            return Err(MpsErrorKind::MalformedLine);
        };
        let row = self.row_ref(row)?;
        let &col = self
            .columns
            .get(column)
            .ok_or_else(|| MpsErrorKind::UnknownColumn(column.to_owned()))?;

        let value = number(value)?;

        let RowRef::Constraint(row) = row else {
            return Err(MpsErrorKind::InvalidIndicator);
        };

        if !kind.eq_ignore_ascii_case("IF") || (value != 0.0 && value != 1.0) {
            return Err(MpsErrorKind::InvalidIndicator);
        }
        self.indicators.push((row, col, value == 1.0));
        Ok(())
    }

    fn finish(mut self) -> Result<MpsModel, MpsErrorKind> {
        if !self.has_objective {
            return Err(MpsErrorKind::MissingObjective);
        }
        for col in 0..self.column_names.len() {
            if self.integer[col] && self.bound_kind[col] == BoundKind::Default {
                self.upper[col] = 1.0;
            }
        }
        let mut row_lower = Vec::with_capacity(self.rhs.len());
        let mut row_upper = Vec::with_capacity(self.rhs.len());

        for ((&kind, &rhs), &range) in self.row_kinds.iter().zip(&self.rhs).zip(&self.ranges) {
            let (lower, upper) = match (kind, range) {
                (RowKind::Equal, None) => (rhs, rhs),
                (RowKind::Equal, Some(range)) if range < 0.0 => (rhs + range, rhs),
                (RowKind::Equal, Some(range)) => (rhs, rhs + range),
                (RowKind::AtMost, None) => (f64::NEG_INFINITY, rhs),
                (RowKind::AtMost, Some(range)) => (rhs - range.abs(), rhs),
                (RowKind::AtLeast, None) => (rhs, f64::INFINITY),
                (RowKind::AtLeast, Some(range)) => (rhs, rhs + range.abs()),
            };
            row_lower.push(lower);
            row_upper.push(upper);
        }
        let constraints =
            Csr::from_triplets(self.row_names.len(), self.column_names.len(), self.entries)
                .map_err(MpsErrorKind::Matrix)?;

        // Validate every row, then move the bounds of indicator rows to their indicators.
        let rows = Bounds::new(row_lower, row_upper).map_err(MpsErrorKind::Problem)?;
        let mut indicators = Vec::with_capacity(self.indicators.len());

        for (row, column, value) in self.indicators {
            if !self.integer[column] || self.lower[column] < 0.0 || self.upper[column] > 1.0 {
                let name = self.column_names[column].clone();
                return Err(MpsErrorKind::NonBinaryIndicator(name));
            }

            indicators.push(Indicator {
                row,
                column,
                value,
                lower: rows.lower()[row],
                upper: rows.upper()[row],
            });
        }
        let (mut row_lower, mut row_upper) = (rows.lower().to_vec(), rows.upper().to_vec());

        for indicator in &indicators {
            row_lower[indicator.row] = f64::NEG_INFINITY;
            row_upper[indicator.row] = f64::INFINITY;
        }
        let rows = Bounds::new(row_lower, row_upper).map_err(MpsErrorKind::Problem)?;
        let vars = Bounds::new(self.lower, self.upper).map_err(MpsErrorKind::Problem)?;
        let build = if self.maximize {
            Problem::maximize
        } else {
            Problem::minimize
        };

        let objective = self.objective.into_iter().map(Dot::value).collect();
        let mut problem = build(objective, constraints, rows, vars)
            .and_then(|problem| problem.with_offset(self.offset))
            .map_err(MpsErrorKind::Problem)?;

        if let Some(entries) = self.quadratic {
            let columns = self.column_names.len();
            let quadratic =
                Csr::from_triplets(columns, columns, entries).map_err(MpsErrorKind::Matrix)?;
            problem = problem
                .with_quadratic(quadratic)
                .map_err(MpsErrorKind::Problem)?;
        }

        let integer_columns = (0..self.column_names.len())
            .filter(|&col| self.integer[col])
            .collect();

        Ok(MpsModel {
            name: self.name,
            problem,
            row_names: self.row_names,
            column_names: self.column_names,
            integer_columns,
            indicators,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::Sense;

    const INF: f64 = f64::INFINITY;

    const FEATURES: &str = "\
* a comment
NAME          features
OBJSENSE
    MAX
ROWS
 N  obj
 N  ignored
 E  eq
 L  le
 G  ge
 E  eqneg
COLUMNS
    x         obj        1.0   eq         1.0
    x         le         2.0   ignored    9.0
    MARKER                 'MARKER'                 'INTORG'
    b         obj        1.0   ge         1.0
    i         ge         3.0
    MARKER                 'MARKER'                 'INTEND'
    y         eqneg      1.0D+00   le     1.0
    z         obj       -1.0
    w         obj        2.5
RHS
    rhs       obj       -7.0   eq         5.0
    rhs       le         8.0   ge         2.0
RANGES
    rng       eq         3.0   le         4.0
    rng       ge         1.5   eqneg     -2.0
BOUNDS
 UP bnd       x          4.0
 UP bnd       y         -1.0
 FR bnd       z
 LI bnd       i          2.0
 MI bnd       w
 FX           w          6.0
ENDATA
";

    #[test]
    fn every_supported_construct_maps_to_bounded_form() {
        let model = parse_mps(FEATURES).unwrap();
        let problem = &model.problem;
        assert_eq!(model.name, "features");
        assert_eq!(problem.sense(), Sense::Maximize);
        assert_eq!(problem.offset(), 7.0);
        assert_eq!(model.row_names, ["eq", "le", "ge", "eqneg"]);
        assert_eq!(model.column_names, ["x", "b", "i", "y", "z", "w"]);
        assert_eq!(problem.objective(), [1.0, 1.0, 0.0, 0.0, -1.0, 2.5]);
        assert_eq!(problem.row_bounds().lower(), [5.0, 4.0, 2.0, -2.0]);
        assert_eq!(problem.row_bounds().upper(), [8.0, 8.0, 3.5, 0.0]);
        assert_eq!(
            problem.var_bounds().lower(),
            [0.0, 0.0, 2.0, -INF, -INF, 6.0]
        );
        assert_eq!(
            problem.var_bounds().upper(),
            [4.0, 1.0, INF, -1.0, INF, 6.0]
        );
        assert_eq!(model.integer_columns, [1, 2]);
        assert_eq!(problem.constraints().nnz(), 6);
        assert_eq!(
            problem.constraints().row(1),
            (&[0_u32, 3][..], &[2.0, 1.0][..])
        );
    }

    #[test]
    fn duplicate_costs_and_rows_retain_the_small_term() {
        let model = parse_mps(
            "NAME test
ROWS
 N OBJ
 L LIM
COLUMNS
 X OBJ 1e16 LIM 1e16
 X OBJ -1 LIM 1
 X OBJ -1e16 LIM -1e16
RHS
 R LIM 0
BOUNDS
 BV B X
ENDATA",
        )
        .unwrap();
        assert_eq!(model.problem.constraints().values(), [1.]);
        assert_eq!(model.problem.objective(), [-1.]);
    }

    #[test]
    fn integer_markers_and_bounds_agree_in_both_readers() {
        let text = "ROWS
 N cost
COLUMNS
 m 'MARKER' 'INTORG'
 x cost 1
 y cost 1
 m 'MARKER' 'INTEND'
 z cost 1
 m 'MARKER' 'INTORG'
 w cost 1
 m 'MARKER' 'INTEND'
 b cost 1
 i cost 1
 j cost 1
BOUNDS
 LO bound y 2
 UP bound w 5
 BV bound b
 LI bound i -3
 UI bound i 6
 UI bound j 4
ENDATA
";
        let model = parse_mps(text).unwrap();
        assert_eq!(model, parse_qps(text).unwrap());
        assert_eq!(model.integer_columns, [0, 1, 3, 4, 5, 6]);
        assert_eq!(
            model.problem.var_bounds().lower(),
            [0.0, 2.0, 0.0, 0.0, 0.0, -3.0, 0.0]
        );
        assert_eq!(
            model.problem.var_bounds().upper(),
            [1.0, INF, INF, 5.0, 1.0, 6.0, 4.0]
        );
    }

    #[test]
    fn rejects_ambiguous_or_unsupported_domains() {
        let prefix = "ROWS\n N cost\nCOLUMNS\n x cost 1\n";
        let unclosed = format!("{prefix} m 'MARKER' 'INTORG'\n y cost 1\n");
        assert_eq!(
            parse_mps(&unclosed).unwrap_err(),
            MpsError {
                line: 5,
                kind: MpsErrorKind::InvalidIntegerMarker,
            }
        );

        for suffix in [
            " m 'MARKER' 'INTEND'\n",
            " m 'MARKER' 'INTOR'\n",
            " m 'MARKER' 'INTORG'\n y cost 1\n m 'MARKER' 'INTORG'\n m 'MARKER' 'INTEND'\n",
            " m 'MARKER' 'INTORG'\n y cost 1\nRHS\n",
            " m 'MARKER' 'INTORG'\n x cost 1\n m 'MARKER' 'INTEND'\n",
            "BOUNDS\n BV b x\n UP b x 2\n",
            "BOUNDS\n FX b x 1\n BV b x\n",
            "BOUNDS\n SC b x 5\n",
            "BOUNDS\n SI b x 5\n",
            "SOS\n",
        ] {
            let input = format!("{prefix}{suffix}ENDATA\n");
            assert!(parse_mps(&input).is_err(), "{suffix}");
            assert!(parse_qps(&input).is_err(), "{suffix}");
        }
    }

    #[test]
    fn indicator_rows_leave_their_bounds_to_the_indicators() {
        let text = "ROWS
 N cost
 L cap
 E pin
 G floor
COLUMNS
 x cost 1 cap 1
 x pin 1 floor 1
 m 'MARKER' 'INTORG'
 z cost 1
 m 'MARKER' 'INTEND'
RHS
 rhs cap 4 pin 2
 rhs floor 1
RANGES
 rng pin 3
INDICATORS
 IF cap z 0
 IF pin z 1
ENDATA
";
        let model = parse_mps(text).unwrap();
        assert_eq!(model, parse_qps(text).unwrap());
        assert_eq!(
            model.indicators,
            [
                Indicator {
                    row: 0,
                    column: 1,
                    value: false,
                    lower: -INF,
                    upper: 4.0,
                },
                Indicator {
                    row: 1,
                    column: 1,
                    value: true,
                    lower: 2.0,
                    upper: 5.0,
                },
            ]
        );
        assert_eq!(model.problem.row_bounds().lower(), [-INF, -INF, 1.0]);
        assert_eq!(model.problem.row_bounds().upper(), [INF, INF, INF]);
        assert_eq!(model.problem.constraints().nnz(), 3);
    }

    #[test]
    fn indicators_need_a_constraint_row_and_a_binary_column() {
        let prefix = "ROWS\n N cost\n L cap\nCOLUMNS\n x cost 1 cap 1\n m 'MARKER' 'INTORG'\n z cost 1\n i cost 1\n m 'MARKER' 'INTEND'\nBOUNDS\n UP b i 2\nINDICATORS\n";
        let kind = |line: &str| {
            parse_mps(&format!("{prefix}{line}\nENDATA\n"))
                .unwrap_err()
                .kind
        };
        assert_eq!(
            kind(" IF cap x 1"),
            MpsErrorKind::NonBinaryIndicator("x".to_owned())
        );
        assert_eq!(
            kind(" IF cap i 1"),
            MpsErrorKind::NonBinaryIndicator("i".to_owned())
        );

        for line in [" IF cost z 1", " IF cap z 2", " ON cap z 1"] {
            assert_eq!(kind(line), MpsErrorKind::InvalidIndicator, "{line}");
        }

        assert_eq!(
            kind(" IF nope z 1"),
            MpsErrorKind::UnknownRow("nope".to_owned())
        );
        assert_eq!(kind(" IF cap z"), MpsErrorKind::MalformedLine);
    }

    #[test]
    fn fixed_format_names_may_contain_spaces() {
        let line = |fields: [&str; 6]| {
            let [kind, a, b, x, c, y] = fields;
            format!(" {kind:<2} {a:<8}  {b:<8}  {x:>12}   {c:<8}  {y:>12}\n")
        };
        let text = [
            "NAME          spaces\nROWS\n".to_owned(),
            line(["N", "COST", "", "", "", ""]),
            line(["L", "ROW 1", "", "", "", ""]),
            "COLUMNS\n".to_owned(),
            line(["", "COL A", "COST", "1.0", "ROW 1", "2.0"]),
            "RHS\n".to_owned(),
            line(["", "", "ROW 1", "4.0", "", ""]),
            "BOUNDS\n".to_owned(),
            line(["UP", "", "COL A", "3.0", "", ""]),
            "ENDATA\n".to_owned(),
        ]
        .concat();
        let model = parse_mps(&text).unwrap();
        assert_eq!(model.row_names, ["ROW 1"]);
        assert_eq!(model.column_names, ["COL A"]);
        assert_eq!(model.problem.row_bounds().upper(), [4.0]);
        assert_eq!(model.problem.var_bounds().upper(), [3.0]);
        assert_eq!(model.problem.constraints().values(), [2.0]);
    }

    #[test]
    fn quadratic_formats_give_the_same_objective() {
        let mps = "ROWS\n N cost\nCOLUMNS\n x cost 1\n y cost 2\nRHS\n rhs cost -3\n";
        let triangle = format!("{mps}QUADOBJ\n x x 4 y 2\n y y 6\nENDATA\n");

        let full = format!("{mps}QMATRIX\n x x 4 y 2\n y x 2 y 6\nENDATA\n");
        let problem = parse_qps(&triangle).unwrap().problem;
        assert_eq!(problem, parse_qps(&full).unwrap().problem);
        assert_eq!(problem.objective_value(&[2.0, 3.0]), 58.0);
        assert!(matches!(
            parse_mps(&triangle).unwrap_err().kind,
            MpsErrorKind::UnsupportedSection(_)
        ));
    }

    #[test]
    fn quadratic_entries_must_name_columns_in_the_declared_triangle() {
        let mps = "ROWS\n N cost\nCOLUMNS\n x cost 1\n y cost 2\nQUADOBJ\n";
        let unknown = format!("{mps} x z 2\nENDATA\n");
        assert_eq!(
            parse_qps(&unknown).unwrap_err(),
            MpsError {
                line: 7,
                kind: MpsErrorKind::UnknownColumn("z".to_owned()),
            }
        );
        let wrong_triangle = format!("{mps} y x 2\nENDATA\n");
        assert_eq!(
            parse_qps(&wrong_triangle).unwrap_err(),
            MpsError {
                line: 7,
                kind: MpsErrorKind::OutsideQuadraticTriangle,
            }
        );
    }

    #[test]
    fn errors_name_the_line() {
        let unknown_row = "ROWS\n N obj\nCOLUMNS\n    x  nope  1.0\nENDATA\n";
        assert_eq!(
            parse_mps(unknown_row),
            Err(MpsError {
                line: 4,
                kind: MpsErrorKind::UnknownRow("nope".to_owned())
            })
        );
        let quadratic = "ROWS\n N obj\nQUADOBJ\nENDATA\n";
        assert!(matches!(
            parse_mps(quadratic),
            Err(MpsError {
                line: 3,
                kind: MpsErrorKind::UnsupportedSection(_)
            })
        ));
        let no_objective = "ROWS\n L c\nENDATA\n";
        assert_eq!(
            parse_mps(no_objective).unwrap_err().kind,
            MpsErrorKind::MissingObjective
        );
        let inverted =
            "ROWS\n N obj\nCOLUMNS\n    x  obj  1.0\nBOUNDS\n LO b x 2\n UP b x 1\nENDATA\n";
        assert!(matches!(
            parse_mps(inverted).unwrap_err().kind,
            MpsErrorKind::Problem(ProblemError::InvalidBounds { index: 0, .. })
        ));
    }
}
