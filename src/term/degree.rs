//! Degree terms.

use super::{Context, Term};
use crate::{Attributes, Dyad};

/// ergm's `isolates`: the number of nodes of degree 0.
#[derive(Clone, Copy, Debug, Default)]
pub struct Isolates;

impl Term for Isolates {
    fn len(&self) -> usize {
        1
    }

    /// Adding the dyad takes each end of degree 0 without it out of the
    /// isolates: degree 1 now if the dyad is an edge, 0 if not.
    fn add_change(&self, ctx: &Context<'_>, dyad: Dyad, is_edge: bool, out: &mut [f64]) {
        let at = u32::from(is_edge);
        let (i, j) = dyad.nodes();
        for node in [i, j] {
            if ctx.degrees[node as usize] == at {
                out[0] -= 1.0;
            }
        }
    }

    fn is_dyad_independent(&self) -> bool {
        false
    }

    fn labels(&self, _: &Attributes) -> Vec<String> {
        vec!["isolates".to_owned()]
    }
}

/// ergm's `degrange(from)`: the number of nodes of degree `from` or more.
/// `concurrent` is `degrange(from = 2)`.
#[derive(Clone, Copy, Debug)]
pub struct DegRange {
    from: u32,
}

impl DegRange {
    /// `degrange(from)`.
    ///
    /// # Panics
    ///
    /// If `from` is 0 (the statistic would be constant).
    pub fn from(from: u32) -> Self {
        assert!(from >= 1, "degrange(from = 0) is constant");
        Self { from }
    }

    /// ergm's `concurrent`: nodes of degree 2 or more.
    pub fn concurrent() -> Self {
        Self::from(2)
    }
}

impl Term for DegRange {
    fn len(&self) -> usize {
        1
    }

    /// A node counts when the dyad moves its degree across `from`: degree
    /// `from` with the dyad, so `from` now if the dyad is an edge and
    /// `from - 1` if not.
    fn add_change(&self, ctx: &Context<'_>, dyad: Dyad, is_edge: bool, out: &mut [f64]) {
        let at = if is_edge { self.from } else { self.from - 1 };
        let (i, j) = dyad.nodes();
        for node in [i, j] {
            if ctx.degrees[node as usize] == at {
                out[0] += 1.0;
            }
        }
    }

    fn is_dyad_independent(&self) -> bool {
        false
    }

    fn labels(&self, _: &Attributes) -> Vec<String> {
        if self.from == 2 { vec!["concurrent".to_owned()] } else { vec![format!("deg{}+", self.from)] }
    }
}
