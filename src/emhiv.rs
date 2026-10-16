//! The models of EpiModelHIV-p's three networks.
//!
//! The formulas of the `EpiModelHIV` template (`R/A-networks/model_*.R`), with
//! every level kept: the coefficients of the levels a fit drops are 0. The
//! statistics are in the order of these formulas, the C engine's `emhiv_*`
//! models.
//!
//! Attributes, as codes in sorted level order: `age.grp` (5 levels), `race`
//! (3), `role.class` (3), `risk.grp` (5), and the degree attributes
//! `deg.casl` (4), `deg.main` (3) and `deg.tot` (4).

use crate::term::{DegRange, Edges, NodeFactor, NodeMatch};
use crate::{Attributes, Error, Model, StergmModel};

/// Main and casual: `~ edges + nodematch("age.grp", diff = TRUE) +
/// nodefactor("age.grp") + nodematch("race") + nodefactor("race") +
/// nodefactor(<degree attribute>) + concurrent + degrange(from = <from>) +
/// nodematch("role.class", diff = TRUE)`.
fn ongoing(attrs: &Attributes, degree_attr: &str, from: u32) -> Result<Model, Error> {
    let age = attrs.get("age.grp")?;
    let race = attrs.get("race")?;
    let degree = attrs.get(degree_attr)?;
    let role = attrs.get("role.class")?;
    Ok(Model::new()
        .with(Edges)
        .with(NodeMatch::diff(age))
        .with(NodeFactor::new(age))
        .with(NodeMatch::new(race))
        .with(NodeFactor::new(race))
        .with(NodeFactor::new(degree))
        .with(DegRange::concurrent())
        .with(DegRange::from(from))
        .with(NodeMatch::diff(role)))
}

/// The main network's formation model: degree attribute `deg.casl`,
/// `degrange(from = 3)`. 24 statistics.
///
/// # Errors
///
/// If an attribute the model reads is missing.
pub fn main_formation(attrs: &Attributes) -> Result<Model, Error> {
    ongoing(attrs, "deg.casl", 3)
}

/// The casual network's formation model: degree attribute `deg.main`,
/// `degrange(from = 4)`. 23 statistics.
///
/// # Errors
///
/// If an attribute the model reads is missing.
pub fn casual_formation(attrs: &Attributes) -> Result<Model, Error> {
    ongoing(attrs, "deg.main", 4)
}

/// The one-off network's formation model: `~ edges + nodematch("age.grp") +
/// nodefactor("age.grp") + nodematch("race") + nodefactor("race") +
/// nodefactor("risk.grp") + nodefactor("deg.tot") + nodematch("role.class",
/// diff = TRUE)`. 23 statistics, all dyad-independent.
///
/// # Errors
///
/// If an attribute the model reads is missing.
pub fn one_off_formation(attrs: &Attributes) -> Result<Model, Error> {
    let age = attrs.get("age.grp")?;
    let race = attrs.get("race")?;
    let role = attrs.get("role.class")?;
    Ok(Model::new()
        .with(Edges)
        .with(NodeMatch::new(age))
        .with(NodeFactor::new(age))
        .with(NodeMatch::new(race))
        .with(NodeFactor::new(race))
        .with(NodeFactor::new(attrs.get("risk.grp")?))
        .with(NodeFactor::new(attrs.get("deg.tot")?))
        .with(NodeMatch::diff(role)))
}

/// The dissolution model of main and casual, for `Persist()`:
/// `~ offset(edges) + offset(nodematch("age.grp", diff = TRUE))`. 6
/// statistics.
///
/// # Errors
///
/// If an attribute the model reads is missing.
pub fn agemix_persistence(attrs: &Attributes) -> Result<Model, Error> {
    let age = attrs.get("age.grp")?;
    Ok(Model::new().with(Edges).with(NodeMatch::diff(age)))
}

/// The main network's STERGM.
///
/// # Errors
///
/// If an attribute the model reads is missing.
pub fn main(attrs: &Attributes) -> Result<StergmModel, Error> {
    Ok(StergmModel { formation: main_formation(attrs)?, persistence: Some(agemix_persistence(attrs)?) })
}

/// The casual network's STERGM.
///
/// # Errors
///
/// If an attribute the model reads is missing.
pub fn casual(attrs: &Attributes) -> Result<StergmModel, Error> {
    Ok(StergmModel { formation: casual_formation(attrs)?, persistence: Some(agemix_persistence(attrs)?) })
}

/// The one-off network: duration 1, the formation model alone.
///
/// # Errors
///
/// If an attribute the model reads is missing.
pub fn one_off(attrs: &Attributes) -> Result<StergmModel, Error> {
    Ok(StergmModel { formation: one_off_formation(attrs)?, persistence: None })
}
