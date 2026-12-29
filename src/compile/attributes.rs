//! Node attributes.
//!
//! Two kinds of columns: categorical (per node, a code in `0..levels`) and
//! numeric (per node, a value within ±2^32, such as age). Terms refer to a column
//! through a [`Categorical`] or a [`Numeric`] handle, resolved by name once
//! when the model is built.

use super::MAX_INPUT_MAGNITUDE;
use crate::Error;

/// Position of a categorical column in an [`Attributes`] table.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct CategoricalId(usize);

/// A categorical attribute: its column and its number of levels.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Categorical {
    /// The column.
    pub id: CategoricalId,
    /// Number of levels: codes are `0..levels`.
    pub levels: u32,
}

/// Position of a numeric column in an [`Attributes`] table.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct NumericId(usize);

/// A numeric attribute: its column among the numeric ones.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Numeric {
    /// The column.
    pub id: NumericId,
}

/// A categorical attribute: its name, its number of levels, one code per node.
#[derive(Clone, Debug)]
struct CategoricalColumn {
    name: String,
    levels: u32,
    codes: Vec<u32>,
}

/// A numeric attribute: its name, one value per node, and the smallest and
/// largest values of its population.
#[derive(Clone, Debug)]
struct NumericColumn {
    name: String,
    values: Vec<f64>,
    range: (f64, f64),
}

/// The attributes of the nodes `0..n_nodes`.
#[derive(Clone, Debug, Default)]
pub(crate) struct Attributes {
    n_nodes: usize,
    categorical: Vec<CategoricalColumn>,
    numeric: Vec<NumericColumn>,
}

impl Attributes {
    /// A table for `n_nodes` nodes, without columns.
    pub fn new(n_nodes: usize) -> Self {
        Self {
            n_nodes,
            categorical: Vec::new(),
            numeric: Vec::new(),
        }
    }

    /// Number of nodes.
    pub fn n_nodes(&self) -> usize {
        self.n_nodes
    }

    /// Adds the categorical attribute `name`, with `levels` levels and one
    /// code per node.
    ///
    /// # Errors
    ///
    /// If there is not one code per node, or a code is `levels` or more.
    pub fn insert_categorical(
        &mut self,
        name: &str,
        levels: u32,
        codes: Vec<u32>,
    ) -> Result<Categorical, Error> {
        check_codes(name, levels, &codes, self.n_nodes)?;
        let column = CategoricalColumn {
            name: name.to_owned(),
            levels,
            codes,
        };
        let index = append(&mut self.categorical, column, |c| &c.name);
        Ok(Categorical {
            id: CategoricalId(index),
            levels,
        })
    }

    /// The attribute `name`.
    ///
    /// # Errors
    ///
    /// If there is no such attribute.
    pub fn get_categorical(&self, name: &str) -> Result<Categorical, Error> {
        self.categorical
            .iter()
            .enumerate()
            .find(|(_, c)| c.name == name)
            .map(|(i, c)| Categorical {
                id: CategoricalId(i),
                levels: c.levels,
            })
            .ok_or_else(|| Error::UnknownAttribute(name.to_owned()))
    }

    /// Adds the numeric attribute `name`, one value within ±2^32 per node.
    ///
    /// # Errors
    ///
    /// If there is not one value per node, or a value is not finite or is
    /// beyond ±2^32.
    pub fn insert_numeric(&mut self, name: &str, values: Vec<f64>) -> Result<Numeric, Error> {
        let range = check_values(name, &values, self.n_nodes)?;
        let index = append(
            &mut self.numeric,
            NumericColumn {
                name: name.to_owned(),
                values,
                range,
            },
            |c| &c.name,
        );
        Ok(Numeric {
            id: NumericId(index),
        })
    }

    /// The numeric attribute `name`.
    ///
    /// # Errors
    ///
    /// If there is no such numeric attribute.
    pub fn get_numeric(&self, name: &str) -> Result<Numeric, Error> {
        self.numeric
            .iter()
            .position(|c| c.name == name)
            .map(|i| Numeric { id: NumericId(i) })
            .ok_or_else(|| Error::UnknownAttribute(name.to_owned()))
    }

    /// The values of a numeric column.
    pub fn values(&self, id: NumericId) -> &[f64] {
        &self.numeric[id.0].values
    }

    /// The smallest and largest values of a numeric column's population, kept
    /// so that reading them does not scan the nodes.
    pub fn range(&self, id: NumericId) -> (f64, f64) {
        self.numeric[id.0].range
    }

    /// The name of a column.
    pub fn name(&self, id: CategoricalId) -> &str {
        &self.categorical[id.0].name
    }

    /// The number of levels of a column.
    pub fn levels(&self, id: CategoricalId) -> u32 {
        self.categorical[id.0].levels
    }

    /// The codes of a column.
    pub fn codes(&self, id: CategoricalId) -> &[u32] {
        &self.categorical[id.0].codes
    }

    /// A table with this one's columns (names, levels, ranges) for `n_nodes`
    /// nodes, every code and value 0.
    pub(crate) fn with_nodes(&self, n_nodes: usize) -> Self {
        let categorical = self
            .categorical
            .iter()
            .map(|c| CategoricalColumn {
                name: c.name.clone(),
                levels: c.levels,
                codes: vec![0; n_nodes],
            })
            .collect();
        let numeric = self
            .numeric
            .iter()
            .map(|c| NumericColumn {
                name: c.name.clone(),
                values: vec![0.0; n_nodes],
                range: c.range,
            })
            .collect();
        Self {
            n_nodes,
            categorical,
            numeric,
        }
    }

    /// Sets the code of `node` in the column `id`, a code in range.
    pub(crate) fn set_code(&mut self, id: CategoricalId, node: usize, code: u32) {
        let column = &mut self.categorical[id.0];
        debug_assert!(code < column.levels, "a code in range");
        column.codes[node] = code;
    }

    /// Node `node` takes the codes and values of `from_node` of `from`, a
    /// table with the same columns.
    pub(crate) fn copy_node(&mut self, node: usize, from: &Self, from_node: usize) {
        debug_assert_eq!(self.categorical.len(), from.categorical.len());
        debug_assert_eq!(self.numeric.len(), from.numeric.len());
        for (column, from) in self.categorical.iter_mut().zip(&from.categorical) {
            column.codes[node] = from.codes[from_node];
        }
        for (column, from) in self.numeric.iter_mut().zip(&from.numeric) {
            column.values[node] = from.values[from_node];
        }
    }
}

/// The codes of categorical attribute `name` (`levels` levels), checked:
/// `expected` of them, each below `levels`.
fn check_codes(name: &str, levels: u32, codes: &[u32], expected: usize) -> Result<(), Error> {
    if codes.len() != expected {
        return Err(Error::AttributeLength {
            name: name.to_owned(),
            expected,
            found: codes.len(),
        });
    }
    if let Some((k, &code)) = codes.iter().enumerate().find(|&(_, &c)| c >= levels) {
        return Err(Error::CodeOutOfRange {
            name: name.to_owned(),
            node: k,
            code,
            levels,
        });
    }
    Ok(())
}

/// The values of numeric attribute `name`, checked: `expected` of them, all
/// within ±2^32. Returns the smallest and the largest.
fn check_values(name: &str, values: &[f64], expected: usize) -> Result<(f64, f64), Error> {
    if values.len() != expected {
        return Err(Error::AttributeLength {
            name: name.to_owned(),
            expected,
            found: values.len(),
        });
    }
    let (mut smallest, mut largest) = (f64::INFINITY, f64::NEG_INFINITY);
    for (node, &v) in values.iter().enumerate() {
        if !v.is_finite() {
            return Err(Error::NonFiniteValue {
                name: name.to_owned(),
                node,
            });
        }
        if v.abs() > MAX_INPUT_MAGNITUDE {
            return Err(Error::ValueOutOfRange {
                name: name.to_owned(),
                node,
                value: v,
            });
        }
        (smallest, largest) = (smallest.min(v), largest.max(v));
    }
    Ok((smallest, largest))
}

/// Appends `column` to `columns`, whose names it does not share: its position.
fn append<T>(columns: &mut Vec<T>, column: T, name: impl Fn(&T) -> &str) -> usize {
    debug_assert!(
        columns.iter().all(|c| name(c) != name(&column)),
        "one column per name"
    );
    columns.push(column);
    columns.len() - 1
}
