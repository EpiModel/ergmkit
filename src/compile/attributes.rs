//! Node attributes.
//!
//! Two kinds of columns: categorical (per node, a code in `0..levels`) and
//! numeric (per node, a finite value, such as age). Terms refer to a column
//! through a [`Categorical`] or a [`Numeric`] handle, resolved by name once
//! when the model is built.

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

/// A numeric attribute: its name, one value per node.
#[derive(Clone, Debug)]
struct NumericColumn {
    name: String,
    values: Vec<f64>,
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

    /// Adds (or replaces) the categorical attribute `name`, with `levels`
    /// levels and one code per node.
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
        check_codes(name, levels, &codes, self.n_nodes, 0)?;
        let column = CategoricalColumn {
            name: name.to_owned(),
            levels,
            codes,
        };
        let index = upsert(&mut self.categorical, column, |c| &c.name);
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

    /// Replaces the codes of an attribute (e.g. a degree attribute between
    /// time steps), keeping its levels.
    ///
    /// # Errors
    ///
    /// As [`insert_categorical`](Self::insert_categorical).
    pub fn set_codes(&mut self, attribute: Categorical, codes: Vec<u32>) -> Result<(), Error> {
        let column = &self.categorical[attribute.id.0];
        check_codes(&column.name, column.levels, &codes, self.n_nodes, 0)?;
        self.categorical[attribute.id.0].codes = codes;
        Ok(())
    }

    /// Adds (or replaces) the numeric attribute `name`, one finite value per
    /// node.
    ///
    /// # Errors
    ///
    /// If there is not one value per node, or a value is not finite.
    pub fn insert_numeric(&mut self, name: &str, values: Vec<f64>) -> Result<Numeric, Error> {
        check_values(name, &values, self.n_nodes, 0)?;
        let index = upsert(
            &mut self.numeric,
            NumericColumn {
                name: name.to_owned(),
                values,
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

    /// The names of the categorical columns, in the table's order.
    pub fn categorical_names(&self) -> Vec<&str> {
        self.categorical.iter().map(|c| c.name.as_str()).collect()
    }

    /// The names of the numeric columns, in the table's order.
    pub fn numeric_names(&self) -> Vec<&str> {
        self.numeric.iter().map(|c| c.name.as_str()).collect()
    }

    /// Sets the codes of some nodes of a categorical column.
    ///
    /// # Errors
    ///
    /// If `nodes` and `codes` differ in length, a node is outside the table or
    /// a code is out of range (then nothing changes).
    pub fn set_codes_at(
        &mut self,
        attribute: Categorical,
        nodes: &[u32],
        codes: &[u32],
    ) -> Result<(), Error> {
        let column = &self.categorical[attribute.id.0];
        if nodes.len() != codes.len() {
            return Err(Error::AttributeLength {
                name: column.name.clone(),
                expected: nodes.len(),
                found: codes.len(),
            });
        }
        if let Some(&v) = nodes.iter().find(|&&v| v as usize >= self.n_nodes) {
            return Err(Error::InvalidNode(v));
        }
        if let Some((k, &code)) = codes.iter().enumerate().find(|&(_, &c)| c >= column.levels) {
            let (name, levels) = (column.name.clone(), column.levels);
            return Err(Error::CodeOutOfRange {
                name,
                node: nodes[k] as usize,
                code,
                levels,
            });
        }
        let column = &mut self.categorical[attribute.id.0];
        for (&v, &c) in nodes.iter().zip(codes) {
            column.codes[v as usize] = c;
        }
        Ok(())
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

    /// The code of `node`.
    #[inline]
    pub fn code(&self, id: CategoricalId, node: u32) -> u32 {
        self.categorical[id.0].codes[node as usize]
    }

    /// Appends `n_new` nodes: for each categorical column, in order, the new
    /// nodes' codes; for each numeric column, their values.
    ///
    /// # Errors
    ///
    /// If a column's length differs from `n_new`, or a code or value is out of
    /// range (then nothing changes).
    ///
    /// # Panics
    ///
    /// If the columns differ in number from the table's: the caller takes
    /// them from the table's own names (`CompiledStergm::arrivals`).
    pub fn push_nodes(
        &mut self,
        n_new: usize,
        codes: &[Vec<u32>],
        values: &[Vec<f64>],
    ) -> Result<(), Error> {
        assert!(
            codes.len() == self.categorical.len() && values.len() == self.numeric.len(),
            "new nodes: one column per attribute of the table"
        );
        for (column, new) in self.categorical.iter().zip(codes) {
            check_codes(&column.name, column.levels, new, n_new, self.n_nodes)?;
        }
        for (column, new) in self.numeric.iter().zip(values) {
            check_values(&column.name, new, n_new, self.n_nodes)?;
        }
        for (column, new) in self.categorical.iter_mut().zip(codes) {
            column.codes.extend_from_slice(new);
        }
        for (column, new) in self.numeric.iter_mut().zip(values) {
            column.values.extend_from_slice(new);
        }
        self.n_nodes += n_new;
        Ok(())
    }

    /// A table with this one's columns (names, levels) for `n_nodes` nodes,
    /// every code and value 0.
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

    /// A table with the same columns, for the nodes `nodes` of this one
    /// (node `k` of the result is node `nodes[k]` here).
    #[must_use]
    pub fn subset(&self, nodes: &[u32]) -> Self {
        let categorical = self
            .categorical
            .iter()
            .map(|c| CategoricalColumn {
                name: c.name.clone(),
                levels: c.levels,
                codes: nodes.iter().map(|&v| c.codes[v as usize]).collect(),
            })
            .collect();
        let numeric = self
            .numeric
            .iter()
            .map(|c| NumericColumn {
                name: c.name.clone(),
                values: nodes.iter().map(|&v| c.values[v as usize]).collect(),
            })
            .collect();
        Self {
            n_nodes: nodes.len(),
            categorical,
            numeric,
        }
    }
}

/// The codes of categorical attribute `name` (`levels` levels), checked:
/// `expected` of them, each below `levels`; errors number the nodes from
/// `first_node`.
fn check_codes(
    name: &str,
    levels: u32,
    codes: &[u32],
    expected: usize,
    first_node: usize,
) -> Result<(), Error> {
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
            node: first_node + k,
            code,
            levels,
        });
    }
    Ok(())
}

/// The values of numeric attribute `name`, checked: `expected` of them, all
/// finite; errors number the nodes from `first_node`.
fn check_values(
    name: &str,
    values: &[f64],
    expected: usize,
    first_node: usize,
) -> Result<(), Error> {
    if values.len() != expected {
        return Err(Error::AttributeLength {
            name: name.to_owned(),
            expected,
            found: values.len(),
        });
    }
    if let Some(k) = values.iter().position(|v| !v.is_finite()) {
        return Err(Error::NonFiniteValue {
            name: name.to_owned(),
            node: first_node + k,
        });
    }
    Ok(())
}

/// Replaces the column of `columns` with `column`'s name, or appends it: its
/// position.
fn upsert<T>(columns: &mut Vec<T>, column: T, name: impl Fn(&T) -> &str) -> usize {
    if let Some(i) = columns.iter().position(|c| name(c) == name(&column)) {
        columns[i] = column;
        i
    } else {
        columns.push(column);
        columns.len() - 1
    }
}
