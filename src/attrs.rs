//! Node attributes.
//!
//! Two kinds of columns: categorical (per node, a code in `0..levels`) and
//! numeric (per node, a finite value, such as age). Terms refer to a column
//! through a [`Categorical`] or a [`Numeric`] handle, resolved by name once
//! when the model is built.

use crate::Error;

/// Position of a column in an [`Attributes`] table.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct AttrId(usize);

/// A categorical attribute: its column and its number of levels.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Categorical {
    /// The column.
    pub id: AttrId,
    /// Number of levels: codes are `0..levels`.
    pub levels: u32,
}

/// A numeric attribute: its column among the numeric ones.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Numeric {
    /// The column.
    pub id: NumId,
}

/// Position of a numeric column in an [`Attributes`] table.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct NumId(usize);

#[derive(Clone, Debug)]
struct Column {
    name: String,
    levels: u32,
    codes: Vec<u32>,
}

#[derive(Clone, Debug)]
struct NumColumn {
    name: String,
    values: Vec<f64>,
}

/// The attributes of the nodes `0..n_nodes`.
#[derive(Clone, Debug, Default)]
pub struct Attributes {
    n_nodes: usize,
    columns: Vec<Column>,
    numeric: Vec<NumColumn>,
}

impl Attributes {
    /// A table for `n_nodes` nodes, without columns.
    pub fn new(n_nodes: usize) -> Self {
        Self { n_nodes, columns: Vec::new(), numeric: Vec::new() }
    }

    /// Number of nodes.
    pub fn n_nodes(&self) -> usize {
        self.n_nodes
    }

    fn check(&self, name: &str, levels: u32, codes: &[u32]) -> Result<(), Error> {
        if codes.len() != self.n_nodes {
            return Err(Error::AttributeLength {
                name: name.to_owned(),
                expected: self.n_nodes,
                found: codes.len(),
            });
        }
        if let Some((node, &code)) = codes.iter().enumerate().find(|&(_, &c)| c >= levels) {
            return Err(Error::CodeOutOfRange { name: name.to_owned(), node, code, levels });
        }
        Ok(())
    }

    /// Adds (or replaces) the categorical attribute `name`, with `levels`
    /// levels and one code per node.
    ///
    /// # Errors
    ///
    /// If there is not one code per node, or a code is `levels` or more.
    pub fn insert(&mut self, name: &str, levels: u32, codes: Vec<u32>) -> Result<Categorical, Error> {
        self.check(name, levels, &codes)?;
        let column = Column { name: name.to_owned(), levels, codes };
        let index = if let Some(i) = self.columns.iter().position(|c| c.name == name) {
            self.columns[i] = column;
            i
        } else {
            self.columns.push(column);
            self.columns.len() - 1
        };
        Ok(Categorical { id: AttrId(index), levels })
    }

    /// The attribute `name`.
    ///
    /// # Errors
    ///
    /// If there is no such attribute.
    pub fn get(&self, name: &str) -> Result<Categorical, Error> {
        self.columns
            .iter()
            .position(|c| c.name == name)
            .map(|i| Categorical { id: AttrId(i), levels: self.columns[i].levels })
            .ok_or_else(|| Error::UnknownAttribute(name.to_owned()))
    }

    /// Replaces the codes of an attribute (e.g. a degree attribute between
    /// time steps), keeping its levels.
    ///
    /// # Errors
    ///
    /// As [`insert`](Self::insert).
    pub fn set_codes(&mut self, attr: Categorical, codes: Vec<u32>) -> Result<(), Error> {
        let column = &self.columns[attr.id.0];
        self.check(&column.name, column.levels, &codes)?;
        self.columns[attr.id.0].codes = codes;
        Ok(())
    }

    /// Adds (or replaces) the numeric attribute `name`, one finite value per
    /// node.
    ///
    /// # Errors
    ///
    /// If there is not one value per node, or a value is not finite.
    pub fn insert_numeric(&mut self, name: &str, values: Vec<f64>) -> Result<Numeric, Error> {
        if values.len() != self.n_nodes {
            return Err(Error::AttributeLength {
                name: name.to_owned(),
                expected: self.n_nodes,
                found: values.len(),
            });
        }
        if let Some(node) = values.iter().position(|v| !v.is_finite()) {
            return Err(Error::NonFiniteValue { name: name.to_owned(), node });
        }
        let column = NumColumn { name: name.to_owned(), values };
        let index = if let Some(i) = self.numeric.iter().position(|c| c.name == name) {
            self.numeric[i] = column;
            i
        } else {
            self.numeric.push(column);
            self.numeric.len() - 1
        };
        Ok(Numeric { id: NumId(index) })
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
            .map(|i| Numeric { id: NumId(i) })
            .ok_or_else(|| Error::UnknownAttribute(name.to_owned()))
    }

    /// The values of a numeric column.
    pub fn values(&self, id: NumId) -> &[f64] {
        &self.numeric[id.0].values
    }

    /// The name of a numeric column.
    pub fn numeric_name(&self, id: NumId) -> &str {
        &self.numeric[id.0].name
    }

    /// The names of the categorical columns, in the table's order.
    pub fn categorical_names(&self) -> Vec<&str> {
        self.columns.iter().map(|c| c.name.as_str()).collect()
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
    pub fn set_codes_at(&mut self, attr: Categorical, nodes: &[u32], codes: &[u32]) -> Result<(), Error> {
        let column = &self.columns[attr.id.0];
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
            return Err(Error::CodeOutOfRange { name, node: nodes[k] as usize, code, levels });
        }
        let column = &mut self.columns[attr.id.0];
        for (&v, &c) in nodes.iter().zip(codes) {
            column.codes[v as usize] = c;
        }
        Ok(())
    }

    /// The name of a column.
    pub fn name(&self, id: AttrId) -> &str {
        &self.columns[id.0].name
    }

    /// The number of levels of a column.
    pub fn levels(&self, id: AttrId) -> u32 {
        self.columns[id.0].levels
    }

    /// The codes of a column.
    pub fn codes(&self, id: AttrId) -> &[u32] {
        &self.columns[id.0].codes
    }

    /// The code of `node`.
    #[inline]
    pub fn code(&self, id: AttrId, node: u32) -> u32 {
        self.columns[id.0].codes[node as usize]
    }

    /// Appends nodes: for each categorical column, in order, the new nodes'
    /// codes; for each numeric column, their values.
    ///
    /// # Errors
    ///
    /// If the columns differ in number from the table's, or in length from each
    /// other, or a code or value is out of range (then nothing changes).
    pub fn push_nodes(&mut self, codes: &[Vec<u32>], values: &[Vec<f64>]) -> Result<(), Error> {
        let n_new = codes.first().map(Vec::len).or_else(|| values.first().map(Vec::len)).unwrap_or(0);
        if codes.len() != self.columns.len() || values.len() != self.numeric.len() {
            return Err(Error::AttributeLength {
                name: "(new nodes)".to_owned(),
                expected: self.columns.len() + self.numeric.len(),
                found: codes.len() + values.len(),
            });
        }
        for (column, new) in self.columns.iter().zip(codes) {
            if new.len() != n_new {
                return Err(Error::AttributeLength {
                    name: column.name.clone(),
                    expected: n_new,
                    found: new.len(),
                });
            }
            if let Some((k, &code)) = new.iter().enumerate().find(|&(_, &c)| c >= column.levels) {
                let (name, levels) = (column.name.clone(), column.levels);
                return Err(Error::CodeOutOfRange { name, node: self.n_nodes + k, code, levels });
            }
        }
        for (column, new) in self.numeric.iter().zip(values) {
            if new.len() != n_new {
                return Err(Error::AttributeLength {
                    name: column.name.clone(),
                    expected: n_new,
                    found: new.len(),
                });
            }
            if let Some(k) = new.iter().position(|v| !v.is_finite()) {
                return Err(Error::NonFiniteValue { name: column.name.clone(), node: self.n_nodes + k });
            }
        }
        for (column, new) in self.columns.iter_mut().zip(codes) {
            column.codes.extend_from_slice(new);
        }
        for (column, new) in self.numeric.iter_mut().zip(values) {
            column.values.extend_from_slice(new);
        }
        self.n_nodes += n_new;
        Ok(())
    }

    /// A table with this one's columns (names, levels) for `n_nodes` nodes, the
    /// codes from `code(column, node)` and the numeric values 0.
    pub(crate) fn with_nodes(&self, n_nodes: usize, code: impl Fn(AttrId, usize) -> u32) -> Self {
        let columns = self
            .columns
            .iter()
            .enumerate()
            .map(|(i, c)| Column {
                name: c.name.clone(),
                levels: c.levels,
                codes: (0..n_nodes).map(|v| code(AttrId(i), v)).collect(),
            })
            .collect();
        let numeric = self
            .numeric
            .iter()
            .map(|c| NumColumn { name: c.name.clone(), values: vec![0.0; n_nodes] })
            .collect();
        Self { n_nodes, columns, numeric }
    }

    /// A table with the same columns, for the nodes `nodes` of this one
    /// (node `k` of the result is node `nodes[k]` here).
    #[must_use]
    pub fn subset(&self, nodes: &[u32]) -> Self {
        let columns = self
            .columns
            .iter()
            .map(|c| Column {
                name: c.name.clone(),
                levels: c.levels,
                codes: nodes.iter().map(|&v| c.codes[v as usize]).collect(),
            })
            .collect();
        let numeric = self
            .numeric
            .iter()
            .map(|c| NumColumn {
                name: c.name.clone(),
                values: nodes.iter().map(|&v| c.values[v as usize]).collect(),
            })
            .collect();
        Self { n_nodes: nodes.len(), columns, numeric }
    }
}
