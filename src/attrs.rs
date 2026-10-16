//! Node attributes.
//!
//! Categorical attributes only for now: per node, a code in `0..levels`.
//! Terms refer to a column through a [`Categorical`] handle, resolved by name
//! once when the model is built. Numeric attributes would be another column
//! kind with their own handle type (see the crate's `DESIGN.md`).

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

#[derive(Clone, Debug)]
struct Column {
    name: String,
    levels: u32,
    codes: Vec<u32>,
}

/// The attributes of the nodes `0..n_nodes`.
#[derive(Clone, Debug, Default)]
pub struct Attributes {
    n_nodes: usize,
    columns: Vec<Column>,
}

impl Attributes {
    /// A table for `n_nodes` nodes, without columns.
    pub fn new(n_nodes: usize) -> Self {
        Self { n_nodes, columns: Vec::new() }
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
        Self { n_nodes: nodes.len(), columns }
    }
}
