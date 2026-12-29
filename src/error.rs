//! Errors.
//!
//! Inputs are validated once, when a model is compiled or changed between
//! steps, so the time step runs without checks. A control that needs a model of
//! some shape checks it and says why it cannot run: the exact draws (a
//! dyad-independent model) and the separable step (a dyad-independent
//! persistence model).

use std::fmt;

/// An input that is refused: by compiling a model, by one of its setters, by
/// [`step`](crate::CompiledStergm::step) or
/// [`calibrate`](crate::CompiledStergm::calibrate), or by a spec's methods.
///
/// More variants may come: match with a wildcard arm.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Error {
    /// No attribute of that name, or one the model does not read.
    UnknownAttribute(String),
    /// An attribute the model reads that was not given.
    MissingAttribute(String),
    /// An attribute's column given twice.
    DuplicateAttribute(String),
    /// An attribute's column of the wrong kind: codes for a numeric
    /// attribute, or values for a categorical one.
    AttributeKind {
        /// Attribute name.
        name: String,
        /// What the attribute takes: `"codes"` or `"values"`.
        expected: &'static str,
    },
    /// An edge given twice.
    DuplicateEdge(crate::Dyad),
    /// An attribute's codes or values are not one per node of the
    /// population.
    AttributeLength {
        /// Attribute name.
        name: String,
        /// Number of nodes.
        expected: usize,
        /// Number of codes or values given.
        found: usize,
    },
    /// An attribute code at or above its number of levels.
    CodeOutOfRange {
        /// Attribute name.
        name: String,
        /// Node with the bad code.
        node: usize,
        /// The code.
        code: u32,
        /// Number of levels of the attribute.
        levels: u32,
    },
    /// Coefficients and statistics differ in number.
    CoefLength {
        /// Statistics of the model.
        expected: usize,
        /// Coefficients given.
        found: usize,
    },
    /// A coefficient that is NaN, +Inf, or finite and beyond ±2^32 (-Inf is a
    /// structural zero).
    InvalidCoef {
        /// Zero-based index of the coefficient.
        index: usize,
        /// Its value.
        value: f64,
    },
    /// A -Inf coefficient on a statistic that an added edge can lower
    /// (`isolates`, or `nodecov` when two nodes' values sum to less than 0):
    /// use a large negative finite coefficient instead.
    StructuralZero {
        /// Zero-based index of the coefficient.
        index: usize,
    },
    /// Persistence coefficients for a model without persistence, or the reverse.
    PersistenceMismatch,
    /// An exact draw needs a dyad-independent model.
    NotDyadIndependent,
    /// A control setting out of its range.
    InvalidControl(&'static str),
    /// A model or setting this method cannot handle: why.
    Unsupported(&'static str),
    /// A node id outside the network.
    InvalidNode(u32),
    /// A dyad from a node (its id) to itself: a network has no self-loop.
    SelfLoop(u32),
    /// A population of fewer than 2 nodes (the number given): it has no dyad,
    /// so there is no network to simulate.
    TooFewNodes(u32),
    /// A numeric attribute value that is NaN or infinite.
    NonFiniteValue {
        /// Attribute name.
        name: String,
        /// Node with the bad value.
        node: usize,
    },
    /// A numeric attribute value beyond ±2^32: divide the attribute's values by
    /// k and multiply each of its coefficients, in both models, by k (k^pow for
    /// `absdiff`).
    ValueOutOfRange {
        /// Attribute name.
        name: String,
        /// Node with the bad value.
        node: usize,
        /// The value.
        value: f64,
    },
    /// An `absdiff` whose change between its attribute's smallest and largest
    /// values passes 2^128: divide the attribute's values by k and multiply each
    /// of its coefficients, in both models, by k (k^pow for `absdiff`).
    AbsDiffOutOfRange {
        /// Attribute name.
        name: String,
        /// The term's power.
        pow: f64,
    },
    /// The exact draw by node types reads categorical attributes only.
    NumericAttributes,
    /// A model spec that does not describe a model (`spec::ModelSpec::validate`).
    InvalidSpec(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownAttribute(name) => write!(f, "unknown attribute `{name}`"),
            Self::MissingAttribute(name) => write!(f, "attribute `{name}` is missing"),
            Self::DuplicateAttribute(name) => write!(f, "attribute `{name}` given twice"),
            Self::AttributeKind { name, expected } => {
                write!(f, "attribute `{name}`: expected {expected}")
            }
            Self::DuplicateEdge(d) => write!(f, "edge {d} given twice"),
            Self::AttributeLength {
                name,
                expected,
                found,
            } => {
                write!(f, "attribute `{name}`: {found} values for {expected} nodes")
            }
            Self::CodeOutOfRange {
                name,
                node,
                code,
                levels,
            } => {
                write!(
                    f,
                    "attribute `{name}`: node {node} has code {code}, above its {levels} levels"
                )
            }
            Self::CoefLength { expected, found } => {
                write!(f, "{found} coefficients for {expected} statistics")
            }
            Self::InvalidCoef { index, value } if value.is_finite() => write!(
                f,
                "coefficient at index {index} (0 is first) is {value:e}: finite coefficients are at most 2^32 (4294967296) in magnitude; on a numeric attribute, multiply the attribute's values by k and divide each of its coefficients, in both models, by k (k^pow for absdiff)"
            ),
            Self::InvalidCoef { index, value } => write!(
                f,
                "coefficient at index {index} (0 is first) is {value}: coefficients are finite or -Inf (structural zeros)"
            ),
            Self::StructuralZero { index } => write!(
                f,
                "coefficient at index {index} (0 is first) is -Inf on a statistic that an added edge can lower: use a large negative finite coefficient instead"
            ),
            Self::PersistenceMismatch => {
                write!(
                    f,
                    "persistence coefficients must be given exactly when the model has persistence"
                )
            }
            Self::NotDyadIndependent => write!(f, "an exact draw needs a dyad-independent model"),
            Self::InvalidControl(what) => write!(f, "invalid control: {what}"),
            Self::Unsupported(why) => write!(f, "unsupported: {why}"),
            Self::InvalidNode(node) => write!(f, "node id {node} outside the network"),
            Self::SelfLoop(node) => write!(f, "self-loop at node {node}: a dyad joins two nodes"),
            Self::TooFewNodes(n) => write!(
                f,
                "{n} nodes: a model needs at least 2 (a dyad) to have a network"
            ),
            Self::NonFiniteValue { name, node } => {
                write!(f, "attribute `{name}`: node {node} has a non-finite value")
            }
            Self::ValueOutOfRange { name, node, value } => write!(
                f,
                "attribute `{name}`: node {node} has value {value:e}, beyond 2^32 (4294967296) in magnitude; divide the attribute's values by k and multiply each of its coefficients, in both models, by k (k^pow for absdiff)"
            ),
            Self::AbsDiffOutOfRange { name, pow } => write!(
                f,
                "attribute `{name}`: absdiff with pow {pow} can change by more than 2^128; divide the attribute's values by k and multiply each of its coefficients, in both models, by k (k^pow for absdiff)"
            ),
            Self::NumericAttributes => write!(
                f,
                "the exact draw by node types needs categorical attributes only; draw by thinning instead"
            ),
            Self::InvalidSpec(message) => write!(f, "invalid model spec: {message}"),
        }
    }
}

impl std::error::Error for Error {}
