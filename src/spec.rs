//! Models as data: the language-agnostic description that bindings build and
//! the crate compiles into a model.
//!
//! A [`ModelSpec`] lists the terms of a model ([`TermSpec`]) and the attributes
//! they read ([`AttributeSpec`]), each categorical attribute with its levels in
//! code order, so that every binding codes the nodes the same way. An R formula
//! or a Python dict becomes a spec; with the `serde` feature a spec is also
//! JSON:
//!
//! ```json
//! {"ergmkit": 1,
//!  "attributes": [{"name": "race", "levels": ["B", "H", "W"]}, {"name": "age", "numeric": true}],
//!  "terms": [{"term": "edges"}, {"term": "nodefactor", "attr": "race"}, {"term": "absdiff", "attr": "age"}]}
//! ```
//!
//! `examples/spec-example.json` is the reference example of the format, with
//! every term (the README documents it).
//!
//! A spec is the only way to define a model: [`CompiledStergm`](crate::CompiledStergm)
//! compiles specs with their coefficients and the nodes' attributes, and
//! [`ModelSpec::change_stats`] evaluates a spec's statistics on a network.
//!
//! A spec keeps every level of every term (ergm's `levels = TRUE`), so it does
//! not depend on which levels a fit dropped. [`ModelSpec::names`] gives ergm's
//! names of its statistics, and [`ModelSpec::coef_index`] matches a fit's
//! coefficient names to them; the statistics the fit dropped get 0.
//!
//! `blocks` are structural zeros between levels of an attribute (ergm's
//! `blocks()` constraint). The model gets them as a `nodemix` term with fixed
//! coefficients, -Inf on the blocked pairs and 0 elsewhere; they are not among
//! the spec's statistics.

#[cfg(all(test, feature = "serde"))]
use crate::Coefs;
use crate::compile::term::{
    AbsDiff, DegRange, Edges, Isolates, NetworkView, NodeCov, NodeFactor, NodeMatch, NodeMix,
};
use crate::network::Network;
use crate::{Attributes, Categorical, Dyad, Error, Model};
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// The format version of [`ModelSpec`].
pub const SPEC_VERSION: u32 = 1;

/// A model: its terms, the attributes they read, and its structural zeros.
///
/// With the `serde` feature, deserializing checks the format only (the fields,
/// each term's own arguments), not the model: a spec read from JSON is
/// validated when it is used ([`validate`](Self::validate), which every other
/// method and [`CompiledStergm::new`](crate::CompiledStergm::new) call first).
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(deny_unknown_fields)
)]
pub struct ModelSpec {
    /// The format version, [`SPEC_VERSION`] (`"ergmkit"` in JSON).
    #[cfg_attr(feature = "serde", serde(rename = "ergmkit"))]
    pub version: u32,
    /// The attributes the terms and blocks read: their names, by which their
    /// values are given, and the levels of the categorical ones.
    pub attributes: Vec<AttributeSpec>,
    /// The terms, in the order of the statistics.
    pub terms: Vec<TermSpec>,
    /// Structural zeros between levels of an attribute.
    #[cfg_attr(
        feature = "serde",
        serde(default, skip_serializing_if = "Vec::is_empty")
    )]
    pub blocks: Vec<BlockSpec>,
}

/// An attribute: categorical, with the labels of its levels in code order, or
/// numeric.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(deny_unknown_fields)
)]
pub struct AttributeSpec {
    /// The attribute's name, as the terms name it.
    pub name: String,
    /// The labels of the levels: a node with code k has level `levels[k]`.
    /// Empty for a numeric attribute.
    #[cfg_attr(
        feature = "serde",
        serde(default, skip_serializing_if = "Vec::is_empty")
    )]
    pub levels: Vec<String>,
    /// A numeric attribute (`nodecov`, `absdiff`), given as values, not codes.
    #[cfg_attr(
        feature = "serde",
        serde(default, skip_serializing_if = "std::ops::Not::not")
    )]
    pub numeric: bool,
}

impl AttributeSpec {
    /// A categorical attribute with these levels, in code order.
    #[must_use]
    pub fn categorical(name: impl Into<String>, levels: &[impl AsRef<str>]) -> Self {
        Self {
            name: name.into(),
            levels: levels.iter().map(|l| l.as_ref().to_owned()).collect(),
            numeric: false,
        }
    }

    /// A numeric attribute.
    #[must_use]
    pub fn numeric(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            levels: Vec::new(),
            numeric: true,
        }
    }
}

/// A term, every level kept. Its statistics are those of the ergm term in the
/// comment, in ergm's order.
///
/// The terms with arguments have a constructor each
/// ([`nodematch`](Self::nodematch), [`absdiff`](Self::absdiff), ...). More
/// terms may come: match with a wildcard arm.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(try_from = "RawTerm", into = "RawTerm")
)]
#[non_exhaustive]
pub enum TermSpec {
    /// `edges`.
    Edges,
    /// `nodematch(attr)`; `nodematch(attr, diff = TRUE, levels = TRUE)`; or,
    /// with `levels` (and `diff = FALSE`), `nodematch(attr, levels = <those>)`:
    /// one statistic, the matches on those levels.
    NodeMatch {
        /// The categorical attribute.
        attr: String,
        /// One statistic per level.
        diff: bool,
        /// The levels whose matches count (labels), with `diff = FALSE`.
        levels: Option<Vec<String>>,
    },
    /// `nodefactor(attr, levels = TRUE)`.
    NodeFactor {
        /// The categorical attribute.
        attr: String,
    },
    /// `nodemix(attr, levels2 = TRUE)`.
    NodeMix {
        /// The categorical attribute.
        attr: String,
    },
    /// `nodecov(attr)`.
    NodeCov {
        /// The numeric attribute.
        attr: String,
    },
    /// `absdiff(attr, pow)`.
    AbsDiff {
        /// The numeric attribute.
        attr: String,
        /// The power of the absolute difference (1 by default).
        pow: f64,
    },
    /// `concurrent`.
    Concurrent,
    /// `degrange(from)`, with `to = Inf`.
    DegRange {
        /// The smallest degree counted, at least 1.
        from: u32,
    },
    /// `isolates`.
    Isolates,
}

impl TermSpec {
    /// `nodematch(attr)`: one statistic, the matches on any level.
    #[must_use]
    pub fn nodematch(attr: impl Into<String>) -> Self {
        Self::NodeMatch {
            attr: attr.into(),
            diff: false,
            levels: None,
        }
    }

    /// `nodematch(attr, diff = TRUE)`: one statistic per level.
    #[must_use]
    pub fn nodematch_diff(attr: impl Into<String>) -> Self {
        Self::NodeMatch {
            attr: attr.into(),
            diff: true,
            levels: None,
        }
    }

    /// `nodematch(attr, levels = <levels>)`: one statistic, the matches on
    /// those levels (labels).
    #[must_use]
    pub fn nodematch_among(attr: impl Into<String>, levels: &[impl AsRef<str>]) -> Self {
        Self::NodeMatch {
            attr: attr.into(),
            diff: false,
            levels: Some(levels.iter().map(|l| l.as_ref().to_owned()).collect()),
        }
    }

    /// `nodefactor(attr)`, every level kept.
    #[must_use]
    pub fn nodefactor(attr: impl Into<String>) -> Self {
        Self::NodeFactor { attr: attr.into() }
    }

    /// `nodemix(attr)`, every pair of levels kept.
    #[must_use]
    pub fn nodemix(attr: impl Into<String>) -> Self {
        Self::NodeMix { attr: attr.into() }
    }

    /// `nodecov(attr)`.
    #[must_use]
    pub fn nodecov(attr: impl Into<String>) -> Self {
        Self::NodeCov { attr: attr.into() }
    }

    /// `absdiff(attr, pow)`; `pow` is 1 for ergm's default.
    #[must_use]
    pub fn absdiff(attr: impl Into<String>, pow: f64) -> Self {
        Self::AbsDiff {
            attr: attr.into(),
            pow,
        }
    }

    /// `degrange(from)`, with `to = Inf`; `from` at least 1.
    #[must_use]
    pub fn degrange(from: u32) -> Self {
        Self::DegRange { from }
    }
}

/// A term as JSON writes it: `{"term": "nodematch", "attr": "race", "diff": true}`.
/// Each term takes only its own fields, so a misspelt or unsupported argument
/// is an error, not ignored.
#[cfg(feature = "serde")]
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawTerm {
    term: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    attr: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    diff: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    levels: Option<Vec<String>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pow: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    from: Option<u32>,
}

#[cfg(feature = "serde")]
impl TryFrom<RawTerm> for TermSpec {
    type Error = String;

    fn try_from(raw: RawTerm) -> Result<Self, String> {
        let RawTerm {
            term,
            attr,
            diff,
            levels,
            pow,
            from,
        } = raw;
        let given = [
            ("attr", attr.is_some()),
            ("diff", diff.is_some()),
            ("levels", levels.is_some()),
        ];
        let mut given = given
            .into_iter()
            .chain([("pow", pow.is_some()), ("from", from.is_some())]);
        let allowed: &[&str] = match term.as_str() {
            "edges" | "concurrent" | "isolates" => &[],
            "nodematch" => &["attr", "diff", "levels"],
            "nodefactor" | "nodemix" | "nodecov" => &["attr"],
            "absdiff" => &["attr", "pow"],
            "degrange" => &["from"],
            _ => return Err(format!("unsupported term `{term}`")),
        };
        if let Some((field, _)) = given.find(|&(f, set)| set && !allowed.contains(&f)) {
            return Err(format!("term `{term}` takes no `{field}`"));
        }
        let attr = || {
            attr.clone()
                .ok_or_else(|| format!("term `{term}` needs `attr`"))
        };
        Ok(match term.as_str() {
            "edges" => Self::Edges,
            "concurrent" => Self::Concurrent,
            "isolates" => Self::Isolates,
            "nodematch" => Self::NodeMatch {
                attr: attr()?,
                diff: diff.unwrap_or(false),
                levels,
            },
            "nodefactor" => Self::NodeFactor { attr: attr()? },
            "nodemix" => Self::NodeMix { attr: attr()? },
            "nodecov" => Self::NodeCov { attr: attr()? },
            "absdiff" => Self::AbsDiff {
                attr: attr()?,
                pow: pow.unwrap_or(1.0),
            },
            _ => Self::DegRange {
                from: from.ok_or("term `degrange` needs `from`")?,
            },
        })
    }
}

#[cfg(feature = "serde")]
impl From<TermSpec> for RawTerm {
    #[allow(clippy::float_cmp)] // pow 1 is ergm's default, written as ergm tests it (`pow != 1`)
    fn from(t: TermSpec) -> Self {
        let raw = |term: &str| Self {
            term: term.to_owned(),
            attr: None,
            diff: None,
            levels: None,
            pow: None,
            from: None,
        };
        match t {
            TermSpec::Edges => raw("edges"),
            TermSpec::Concurrent => raw("concurrent"),
            TermSpec::Isolates => raw("isolates"),
            TermSpec::NodeMatch { attr, diff, levels } => Self {
                attr: Some(attr),
                diff: diff.then_some(true),
                levels,
                ..raw("nodematch")
            },
            TermSpec::NodeFactor { attr } => Self {
                attr: Some(attr),
                ..raw("nodefactor")
            },
            TermSpec::NodeMix { attr } => Self {
                attr: Some(attr),
                ..raw("nodemix")
            },
            TermSpec::NodeCov { attr } => Self {
                attr: Some(attr),
                ..raw("nodecov")
            },
            TermSpec::AbsDiff { attr, pow } => Self {
                attr: Some(attr),
                pow: (pow != 1.0).then_some(pow),
                ..raw("absdiff")
            },
            TermSpec::DegRange { from } => Self {
                from: Some(from),
                ..raw("degrange")
            },
        }
    }
}

/// Structural zeros: no edge between a node of level `a` and one of level `b`,
/// for each pair `[a, b]` (unordered).
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(deny_unknown_fields)
)]
pub struct BlockSpec {
    /// The categorical attribute.
    pub attr: String,
    /// The blocked pairs of levels (labels).
    pub pairs: Vec<[String; 2]>,
}

/// Node attributes by name, one column per attribute.
pub type Columns = Vec<(String, AttributeColumn)>;

/// The values of one attribute for every node: codes into the spec's levels for
/// a categorical attribute, values for a numeric one.
#[derive(Clone, Debug, PartialEq)]
pub enum AttributeColumn {
    /// Codes into the attribute's levels.
    Codes(Vec<u32>),
    /// Values of a numeric attribute.
    Values(Vec<f64>),
}

fn invalid(message: String) -> Error {
    Error::InvalidSpec(message)
}

impl ModelSpec {
    /// A spec of the current version, without blocks.
    pub fn new(attributes: Vec<AttributeSpec>, terms: Vec<TermSpec>) -> Self {
        Self {
            version: SPEC_VERSION,
            attributes,
            terms,
            blocks: Vec::new(),
        }
    }

    /// Checks the spec: the version; unique attribute names and levels; every
    /// term and block reading an attribute of the right kind; `nodematch`
    /// levels among the attribute's; a finite `absdiff` power; `degrange` from
    /// 1. Every other method checks it first.
    ///
    /// # Errors
    ///
    /// [`Error::InvalidSpec`] naming the problem.
    pub fn validate(&self) -> Result<(), Error> {
        if self.version != SPEC_VERSION {
            return Err(invalid(format!(
                "spec version {}, expected {SPEC_VERSION}",
                self.version
            )));
        }
        for (i, a) in self.attributes.iter().enumerate() {
            if self.attributes[..i].iter().any(|b| b.name == a.name) {
                return Err(invalid(format!("attribute `{}` given twice", a.name)));
            }
            if a.numeric && !a.levels.is_empty() {
                return Err(invalid(format!(
                    "numeric attribute `{}` has levels",
                    a.name
                )));
            }
            if !a.numeric && a.levels.is_empty() {
                return Err(invalid(format!(
                    "categorical attribute `{}` has no levels",
                    a.name
                )));
            }
            if u32::try_from(a.levels.len()).is_err() {
                return Err(invalid(format!(
                    "attribute `{}` has too many levels",
                    a.name
                )));
            }
            for (k, l) in a.levels.iter().enumerate() {
                if a.levels[..k].contains(l) {
                    return Err(invalid(format!(
                        "attribute `{}`: level `{l}` given twice",
                        a.name
                    )));
                }
            }
        }
        for t in &self.terms {
            match t {
                TermSpec::Edges | TermSpec::Concurrent | TermSpec::Isolates => {}
                TermSpec::NodeMatch { attr, diff, levels } => {
                    self.categorical(attr)?;
                    if let Some(levels) = levels {
                        if *diff {
                            return Err(invalid(format!(
                                "nodematch(`{attr}`): `levels` with `diff = TRUE` (keep every level instead)"
                            )));
                        }
                        let codes = self.codes(attr, levels)?;
                        if let Some(k) = codes.iter().position(|&c| c >= 64) {
                            return Err(invalid(format!(
                                "nodematch(`{attr}`): level `{}` is not among the attribute's \
                                 first 64 levels, where the chosen levels must be",
                                levels[k]
                            )));
                        }
                    }
                }
                TermSpec::NodeFactor { attr } | TermSpec::NodeMix { attr } => {
                    self.categorical(attr)?;
                }
                TermSpec::NodeCov { attr } => self.numeric(attr)?,
                TermSpec::AbsDiff { attr, pow } => {
                    self.numeric(attr)?;
                    // a negative power makes equal values an infinite
                    // statistic: |0|^pow = +Inf, and NaN where its coefficient
                    // is 0
                    if !(pow.is_finite() && *pow >= 0.0) {
                        return Err(invalid(format!(
                            "absdiff(`{attr}`): pow {pow}, not a finite number of 0 or more"
                        )));
                    }
                }
                TermSpec::DegRange { from } => {
                    if *from == 0 {
                        return Err(invalid(
                            "degrange(from = 0) is constant: use from >= 1".to_owned(),
                        ));
                    }
                }
            }
        }
        for b in &self.blocks {
            self.categorical(&b.attr)?;
            for [x, y] in &b.pairs {
                self.codes(&b.attr, &[x.clone(), y.clone()])?;
            }
        }
        Ok(())
    }

    fn attribute(&self, name: &str) -> Result<&AttributeSpec, Error> {
        self.attributes
            .iter()
            .find(|a| a.name == name)
            .ok_or_else(|| {
                invalid(format!(
                    "attribute `{name}` is not in the spec's attributes"
                ))
            })
    }

    fn categorical(&self, name: &str) -> Result<&[String], Error> {
        let a = self.attribute(name)?;
        if a.numeric {
            return Err(invalid(format!(
                "attribute `{name}` is numeric; the term needs a categorical one"
            )));
        }
        Ok(&a.levels)
    }

    fn numeric(&self, name: &str) -> Result<(), Error> {
        if self.attribute(name)?.numeric {
            Ok(())
        } else {
            Err(invalid(format!(
                "attribute `{name}` is categorical; the term needs a numeric one"
            )))
        }
    }

    /// The codes of `labels` among the levels of `attr`.
    fn codes(&self, attr: &str, labels: &[String]) -> Result<Vec<u32>, Error> {
        let levels = self.categorical(attr)?;
        labels
            .iter()
            .map(|l| {
                levels
                    .iter()
                    .position(|m| m == l)
                    .map(|k| k as u32)
                    .ok_or_else(|| invalid(format!("attribute `{attr}` has no level `{l}`")))
            })
            .collect()
    }

    /// ergm's names of the statistics, in order: `edges`, `nodematch.race`,
    /// `nodematch.race.B`, `nodefactor.race.B`, `mix.race.B.W`, `nodecov.age`,
    /// `absdiff.age` (`absdiff2.age` for `pow = 2`), `concurrent`, `deg3+`,
    /// `isolates`.
    ///
    /// # Errors
    ///
    /// If the spec is invalid ([`validate`](Self::validate)).
    #[allow(clippy::float_cmp)] // ergm names `absdiff` by `pow != 1`, exactly
    pub fn names(&self) -> Result<Vec<String>, Error> {
        self.validate()?;
        let mut names = Vec::new();
        for t in &self.terms {
            match t {
                TermSpec::Edges => names.push("edges".to_owned()),
                TermSpec::NodeMatch {
                    attr, diff: true, ..
                } => {
                    names.extend(
                        self.categorical(attr)?
                            .iter()
                            .map(|l| format!("nodematch.{attr}.{l}")),
                    );
                }
                TermSpec::NodeMatch {
                    attr, diff: false, ..
                } => names.push(format!("nodematch.{attr}")),
                TermSpec::NodeFactor { attr } => {
                    names.extend(
                        self.categorical(attr)?
                            .iter()
                            .map(|l| format!("nodefactor.{attr}.{l}")),
                    );
                }
                TermSpec::NodeMix { attr } => {
                    let levels = self.categorical(attr)?;
                    for (b, lb) in levels.iter().enumerate() {
                        names.extend(
                            levels[..=b]
                                .iter()
                                .map(|la| format!("mix.{attr}.{la}.{lb}")),
                        );
                    }
                }
                TermSpec::NodeCov { attr } => names.push(format!("nodecov.{attr}")),
                TermSpec::AbsDiff { attr, pow } => {
                    let p = if *pow == 1.0 {
                        String::new()
                    } else {
                        r_number(*pow)
                    };
                    names.push(format!("absdiff{p}.{attr}"));
                }
                TermSpec::Concurrent => names.push("concurrent".to_owned()),
                TermSpec::DegRange { from } => names.push(format!("deg{from}+")),
                TermSpec::Isolates => names.push("isolates".to_owned()),
            }
        }
        Ok(names)
    }

    /// The number of statistics of `term`, the number of names
    /// [`names`](Self::names) gives it.
    fn n_stats_of(&self, term: &TermSpec) -> Result<usize, Error> {
        Ok(match term {
            TermSpec::NodeMatch {
                attr, diff: true, ..
            }
            | TermSpec::NodeFactor { attr } => self.categorical(attr)?.len(),
            TermSpec::NodeMix { attr } => {
                let k = self.categorical(attr)?.len();
                k * (k + 1) / 2
            }
            TermSpec::Edges
            | TermSpec::NodeMatch { diff: false, .. }
            | TermSpec::NodeCov { .. }
            | TermSpec::AbsDiff { .. }
            | TermSpec::Concurrent
            | TermSpec::DegRange { .. }
            | TermSpec::Isolates => 1,
        })
    }

    /// The number of statistics.
    ///
    /// # Errors
    ///
    /// If the spec is invalid.
    pub fn n_stats(&self) -> Result<usize, Error> {
        self.validate()?;
        self.terms.iter().map(|t| self.n_stats_of(t)).sum()
    }

    /// The position among the spec's statistics of each coefficient name of a
    /// fit (ergm's names; `offset(...)` is stripped). A fit names a subset of
    /// the statistics: those it dropped get no position, and their
    /// coefficient is 0.
    ///
    /// # Errors
    ///
    /// If the spec is invalid; or [`Error::CoefNames`] if a name matches no
    /// statistic, several, or is given twice.
    pub fn coef_index(&self, coef_names: &[impl AsRef<str>]) -> Result<Vec<usize>, Error> {
        index_among(&self.names()?, coef_names)
    }

    /// The coefficient vector of the spec's statistics from a fit's named
    /// coefficients: see [`coef_index`](Self::coef_index).
    ///
    /// # Errors
    ///
    /// As [`coef_index`](Self::coef_index), or [`Error::CoefNames`] if names
    /// and values differ in number.
    pub fn coefs_by_name(
        &self,
        coef_names: &[impl AsRef<str>],
        values: &[f64],
    ) -> Result<Vec<f64>, Error> {
        if coef_names.len() != values.len() {
            return Err(Error::CoefNames(format!(
                "{} names for {} values",
                coef_names.len(),
                values.len()
            )));
        }
        let names = self.names()?;
        let index = index_among(&names, coef_names)?;
        let mut out = vec![0.0; names.len()];
        for (&i, &v) in index.iter().zip(values) {
            out[i] = v;
        }
        Ok(out)
    }

    /// The change statistics of `dyads` on the network of `edges` (distinct
    /// dyads) on `n_nodes` nodes with attributes `columns` (by name, every
    /// attribute of the spec): with the dyad as an edge minus without, one row
    /// of [`n_stats`](Self::n_stats) values per dyad, rows one after the other.
    ///
    /// # Errors
    ///
    /// If the spec is invalid; as [`CompiledStergm::new`](crate::CompiledStergm::new)
    /// for the attributes and edges; or a dyad outside the network
    /// ([`Error::InvalidNode`]) or from a node to itself ([`Error::SelfLoop`]).
    pub fn change_stats(
        &self,
        n_nodes: u32,
        columns: Columns,
        edges: &[Dyad],
        dyads: &[Dyad],
    ) -> Result<Vec<f64>, Error> {
        let n_stats = self.n_stats()?;
        let attributes = attribute_table(&[self], n_nodes as usize, columns)?;
        let model = self.build(&attributes)?;
        let mut network = Network::checked(n_nodes, edges.iter().copied())?;
        for d in dyads {
            if d.low() == d.high() {
                return Err(Error::SelfLoop(d.high()));
            }
            if d.high() >= n_nodes {
                return Err(Error::InvalidNode(d.high()));
            }
        }
        network.track_degrees();
        let view = NetworkView {
            degrees: network.degrees().unwrap_or(&[]),
            attributes: &attributes,
        };
        let mut out = Vec::with_capacity(dyads.len() * n_stats);
        let mut row = vec![0.0; model.len()];
        for &d in dyads {
            row.fill(0.0);
            model.add_change(&view, d, network.contains(d), &mut row);
            out.extend_from_slice(&row[..n_stats]);
        }
        Ok(out)
    }

    /// The model, on attributes made by [`attribute_table`]: the terms, then
    /// one `nodemix` per block.
    ///
    /// # Errors
    ///
    /// If the spec is invalid, or `attributes` lacks one of the spec's
    /// attributes or has another number of levels.
    pub(crate) fn build(&self, attributes: &Attributes) -> Result<Model, Error> {
        self.validate()?;
        let cat = |name: &str| -> Result<Categorical, Error> {
            let c = attributes.get_categorical(name)?;
            if c.levels as usize == self.categorical(name)?.len() {
                Ok(c)
            } else {
                Err(invalid(format!(
                    "attribute `{name}` has {} levels, the spec another number",
                    c.levels
                )))
            }
        };
        let mut model = Model::new();
        for t in &self.terms {
            model = match t {
                TermSpec::Edges => model.with(Edges),
                TermSpec::NodeMatch {
                    attr, diff: true, ..
                } => model.with(NodeMatch::diff(cat(attr)?)),
                TermSpec::NodeMatch {
                    attr,
                    diff: false,
                    levels: None,
                } => model.with(NodeMatch::new(cat(attr)?)),
                TermSpec::NodeMatch {
                    attr,
                    diff: false,
                    levels: Some(levels),
                } => model.with(NodeMatch::among(cat(attr)?, &self.codes(attr, levels)?)),
                TermSpec::NodeFactor { attr } => model.with(NodeFactor::new(cat(attr)?)),
                TermSpec::NodeMix { attr } => model.with(NodeMix::new(cat(attr)?)),
                TermSpec::NodeCov { attr } => {
                    model.with(NodeCov::new(attributes.get_numeric(attr)?))
                }
                TermSpec::AbsDiff { attr, pow } => {
                    model.with(AbsDiff::new(attributes.get_numeric(attr)?, *pow))
                }
                TermSpec::Concurrent => model.with(DegRange::concurrent()),
                TermSpec::DegRange { from } => model.with(DegRange::at_least(*from)),
                TermSpec::Isolates => model.with(Isolates),
            };
        }
        for b in &self.blocks {
            model = model.with(NodeMix::new(cat(&b.attr)?));
        }
        Ok(model)
    }

    /// The decomposition of the linear predictor of the spec's model with
    /// coefficients `values` (one per statistic): which part each term goes
    /// to, and the node types of its table. It needs no population.
    ///
    /// # Errors
    ///
    /// As [`build`](Self::build) and [`coefs`](Self::coefs).
    #[cfg(all(test, feature = "serde"))]
    pub(crate) fn eta_decomposition(
        &self,
        values: &[f64],
    ) -> Result<crate::compile::parts::EtaDecomposition, Error> {
        let columns = self
            .attributes
            .iter()
            .map(|a| {
                let column = if a.numeric {
                    AttributeColumn::Values(Vec::new())
                } else {
                    AttributeColumn::Codes(Vec::new())
                };
                (a.name.clone(), column)
            })
            .collect();
        let table = attribute_table(&[self], 0, columns)?;
        let model = self.build(&table)?;
        let coefs = self.coefs(&model, values)?;
        Ok(crate::compile::parts::EtaDecomposition::new(
            &model, &table, &coefs,
        ))
    }

    /// The coefficients of `model` (made by [`build`](Self::build)) from those
    /// of the spec's statistics, the blocks' fixed coefficients appended.
    ///
    /// # Errors
    ///
    /// If the spec is invalid, or as [`Coefs::new`] (lengths, NaN, +Inf).
    #[cfg(all(test, feature = "serde"))]
    pub(crate) fn coefs(&self, model: &Model, values: &[f64]) -> Result<Coefs, Error> {
        Coefs::new(model, &self.model_coefs(values)?)
    }

    /// The coefficient vector of the model [`build`](Self::build) makes: those
    /// of the spec's statistics, then the blocks' (-Inf on the blocked pairs, 0
    /// elsewhere). For `StergmModel::coefs`.
    ///
    /// # Errors
    ///
    /// If the spec is invalid, or `values` is not one per statistic.
    pub(crate) fn model_coefs(&self, values: &[f64]) -> Result<Vec<f64>, Error> {
        let n = self.n_stats()?;
        if values.len() != n {
            return Err(Error::CoefLength {
                expected: n,
                found: values.len(),
            });
        }
        let mut all = values.to_vec();
        for b in &self.blocks {
            let k = self.categorical(&b.attr)?.len();
            let mut cells = vec![0.0; k * (k + 1) / 2];
            for [x, y] in &b.pairs {
                let c = self.codes(&b.attr, &[x.clone(), y.clone()])?;
                let (lo, hi) = (c[0].min(c[1]) as usize, c[0].max(c[1]) as usize);
                cells[hi * (hi + 1) / 2 + lo] = f64::NEG_INFINITY;
            }
            all.extend(cells);
        }
        Ok(all)
    }
}

/// The attribute table of `n_nodes` nodes for the models of `specs`, from
/// `columns` by name: every attribute of the specs, in order of first
/// appearance (an attribute in two specs must be the same in both).
///
/// # Errors
///
/// If a spec is invalid; two specs differ on an attribute; a column is given
/// twice ([`Error::DuplicateAttribute`]), is missing
/// ([`Error::MissingAttribute`]), is not read by the specs
/// ([`Error::UnknownAttribute`]), or has the wrong kind
/// ([`Error::AttributeKind`]); or as
/// `Attributes::insert_categorical` and `Attributes::insert_numeric`
/// (lengths, codes out of range, values not finite).
pub(crate) fn attribute_table(
    specs: &[&ModelSpec],
    n_nodes: usize,
    columns: Columns,
) -> Result<Attributes, Error> {
    let mut declared: Vec<&AttributeSpec> = Vec::new();
    for spec in specs {
        spec.validate()?;
        for a in &spec.attributes {
            match declared.iter().find(|b| b.name == a.name) {
                Some(b) if *b != a => {
                    return Err(invalid(format!(
                        "attribute `{}` differs between the specs",
                        a.name
                    )));
                }
                Some(_) => {}
                None => declared.push(a),
            }
        }
    }
    let mut given = GivenColumns::new(columns, |name| declared.iter().any(|a| a.name == name))?;
    let mut attributes = Attributes::new(n_nodes);
    for a in declared {
        if a.numeric {
            attributes.insert_numeric(&a.name, given.values(&a.name, false)?)?;
        } else {
            attributes.insert_categorical(
                &a.name,
                a.levels.len() as u32,
                given.codes(&a.name, false)?,
            )?;
        }
    }
    Ok(attributes)
}

/// Columns given by name, each taken once by the attribute that reads it: the
/// one intake of [`Columns`], for a population and for arrivals.
pub(crate) struct GivenColumns(HashMap<String, AttributeColumn>);

impl GivenColumns {
    /// `columns` by name, each an attribute that `known` says is read.
    ///
    /// # Errors
    ///
    /// [`Error::UnknownAttribute`] for a column that is not read,
    /// [`Error::DuplicateAttribute`] for one given twice.
    pub(crate) fn new(columns: Columns, known: impl Fn(&str) -> bool) -> Result<Self, Error> {
        let mut given = HashMap::with_capacity(columns.len());
        for (name, column) in columns {
            if !known(&name) {
                return Err(Error::UnknownAttribute(name));
            }
            if given.contains_key(&name) {
                return Err(Error::DuplicateAttribute(name));
            }
            given.insert(name, column);
        }
        Ok(Self(given))
    }

    /// The column of attribute `name`; an empty one made by `empty` if it
    /// was not given and is `optional` (no node to describe).
    fn take(
        &mut self,
        name: &str,
        optional: bool,
        empty: fn() -> AttributeColumn,
    ) -> Result<AttributeColumn, Error> {
        match self.0.remove(name) {
            Some(column) => Ok(column),
            None if optional => Ok(empty()),
            None => Err(Error::MissingAttribute(name.to_owned())),
        }
    }

    /// The codes of the categorical attribute `name`; none if the column was
    /// not given and is `optional`.
    ///
    /// # Errors
    ///
    /// [`Error::MissingAttribute`], or [`Error::AttributeKind`] for values.
    pub(crate) fn codes(&mut self, name: &str, optional: bool) -> Result<Vec<u32>, Error> {
        match self.take(name, optional, || AttributeColumn::Codes(Vec::new()))? {
            AttributeColumn::Codes(codes) => Ok(codes),
            AttributeColumn::Values(_) => Err(Error::AttributeKind {
                name: name.to_owned(),
                expected: "codes",
            }),
        }
    }

    /// The values of the numeric attribute `name`; none if the column was not
    /// given and is `optional`.
    ///
    /// # Errors
    ///
    /// [`Error::MissingAttribute`], or [`Error::AttributeKind`] for codes.
    pub(crate) fn values(&mut self, name: &str, optional: bool) -> Result<Vec<f64>, Error> {
        match self.take(name, optional, || AttributeColumn::Values(Vec::new()))? {
            AttributeColumn::Values(values) => Ok(values),
            AttributeColumn::Codes(_) => Err(Error::AttributeKind {
                name: name.to_owned(),
                expected: "values",
            }),
        }
    }
}

/// The positions among the statistics `names` of the coefficient names
/// `coef_names` ([`ModelSpec::coef_index`]).
fn index_among(names: &[String], coef_names: &[impl AsRef<str>]) -> Result<Vec<usize>, Error> {
    let mut position: HashMap<&str, Option<usize>> = HashMap::new();
    for (i, name) in names.iter().enumerate() {
        position
            .entry(name.as_str())
            .and_modify(|p| *p = None)
            .or_insert(Some(i));
    }
    let mut index: Vec<usize> = Vec::with_capacity(coef_names.len());
    for given in coef_names {
        let given = given.as_ref();
        let name = given
            .strip_prefix("offset(")
            .and_then(|s| s.strip_suffix(')'))
            .unwrap_or(given);
        let i = match position.get(name) {
            Some(Some(i)) => *i,
            Some(None) => {
                return Err(Error::CoefNames(format!(
                    "`{given}` matches several statistics"
                )));
            }
            None => {
                return Err(Error::CoefNames(format!(
                    "`{given}` matches no statistic of the model ({})",
                    names.join(", ")
                )));
            }
        };
        if index.contains(&i) {
            return Err(Error::CoefNames(format!("`{given}` given twice")));
        }
        index.push(i);
    }
    Ok(index)
}

/// A number as R's `as.character()` writes it (15 significant digits, `%g`
/// style), for ergm's names (`absdiff2.age`, `absdiff0.5.age`).
#[allow(clippy::float_cmp)] // an integer value is written without decimals, as R does
pub(crate) fn r_number(x: f64) -> String {
    if x == x.trunc() && x.abs() < 1e15 {
        return format!("{x:.0}");
    }
    let sci = format!("{x:.14e}");
    let (mantissa, exp) = sci.split_once('e').unwrap_or((&sci, "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    let mantissa = mantissa.trim_end_matches('0').trim_end_matches('.');
    if (-4..15).contains(&exp) {
        let digits = usize::try_from(14 - exp).unwrap_or(0);
        let fixed = format!("{x:.digits$}");
        fixed.trim_end_matches('0').trim_end_matches('.').to_owned()
    } else {
        format!(
            "{mantissa}e{}{:02}",
            if exp < 0 { "-" } else { "+" },
            exp.abs()
        )
    }
}

#[cfg(test)]
mod tests {
    use super::r_number;

    #[test]
    fn numbers_as_r_writes_them() {
        for (x, r) in [
            (2.0, "2"),
            (0.5, "0.5"),
            (1.5, "1.5"),
            (0.25, "0.25"),
            (1.0 / 3.0, "0.333333333333333"),
        ] {
            assert_eq!(r_number(x), r);
        }
        assert_eq!(r_number(1e-20), "1e-20");
        assert_eq!(r_number(0.001), "0.001");
        assert_eq!(r_number(1e-5), "1e-05");
    }
}
