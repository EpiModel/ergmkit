//! Errors.
//!
//! Inputs are validated once, when a model is compiled or changed between
//! steps, so the time step runs without checks. A control that needs a model of
//! some shape checks it and says why it cannot run: the exact draws (a
//! dyad-independent model) and the separable step (a dyad-independent
//! persistence model).

use std::fmt;

/// An invalid input to one of the checked constructors.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// No attribute of that name, or one the model does not read.
    UnknownAttribute(String),
    /// An attribute the model reads that was not given.
    MissingAttribute(String),
    /// An edge given twice.
    DuplicateEdge(crate::Dyad),
    /// An attribute's codes do not cover the population.
    AttributeLength {
        /// Attribute name.
        name: String,
        /// Number of nodes.
        expected: usize,
        /// Number of codes given.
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
    /// A coefficient that is NaN or +Inf (-Inf is a structural zero).
    InvalidCoef {
        /// Position of the coefficient.
        index: usize,
        /// Its value.
        value: f64,
    },
    /// Persistence coefficients for a model without persistence, or the reverse.
    PersistenceMismatch,
    /// An exact draw needs a dyad-independent model.
    NotDyadIndependent,
    /// A control setting out of its range.
    InvalidControl(&'static str),
    /// Inputs that do not fit together: what is wrong.
    InvalidInput(&'static str),
    /// A model or setting this method cannot handle: why.
    Unsupported(&'static str),
    /// A node id outside the network, or repeated.
    InvalidNode(u32),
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
            Self::DuplicateEdge(d) => {
                let (i, j) = d.nodes();
                write!(f, "edge ({i}, {j}) given twice")
            }
            Self::AttributeLength {
                name,
                expected,
                found,
            } => {
                write!(
                    f,
                    "attribute `{name}` has {found} codes for {expected} nodes"
                )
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
            Self::InvalidCoef { index, value } => write!(
                f,
                "coefficient {index} is {value}: coefficients are finite or -Inf (structural zeros)"
            ),
            Self::PersistenceMismatch => {
                write!(
                    f,
                    "persistence coefficients must be given exactly when the model has persistence"
                )
            }
            Self::NotDyadIndependent => write!(f, "an exact draw needs a dyad-independent model"),
            Self::InvalidControl(what) => write!(f, "invalid control: {what}"),
            Self::InvalidInput(what) => write!(f, "invalid input: {what}"),
            Self::Unsupported(why) => write!(f, "unsupported: {why}"),
            Self::InvalidNode(node) => write!(f, "invalid or repeated node id {node}"),
            Self::TooFewNodes(n) => write!(
                f,
                "{n} nodes: a model needs at least 2 (a dyad) to have a network"
            ),
            Self::NonFiniteValue { name, node } => {
                write!(f, "attribute `{name}`: node {node} has a non-finite value")
            }
            Self::NumericAttributes => write!(
                f,
                "the exact draw by node types needs categorical attributes only; draw by thinning instead"
            ),
            Self::InvalidSpec(message) => write!(f, "invalid model spec: {message}"),
        }
    }
}

impl std::error::Error for Error {}
