//! Proposals of the within-step chain.

use super::DynNet;
use crate::{Dyad, Error, Rng};

/// A proposed toggle and its proposal ratio.
#[derive(Clone, Copy, Debug)]
pub struct Toggle {
    /// The dyad.
    pub dyad: Dyad,
    /// Whether it is an edge of y (the toggle removes it).
    pub in_network: bool,
    /// Whether it was toggled earlier in the step (y xor y0).
    pub in_discord: bool,
    /// log q(y | y') / q(y' | y).
    pub logratio: f64,
}

impl Toggle {
    /// Whether the dyad is an edge of y0: an edge of y not toggled, or a
    /// non-edge of y that was.
    pub fn in_y0(&self) -> bool {
        self.in_network != self.in_discord
    }
}

/// A Metropolis-Hastings proposal for the within-step chain.
pub trait Proposal {
    /// Proposes a toggle of `dn`'s current network.
    fn propose(&self, dn: &DynNet, rng: &mut Rng) -> Toggle;
}

/// tergm's `discordTNT` (tergm `MH_discordTNT`): with probability
/// `discordance_fraction`, a dyad toggled earlier in the step; otherwise TNT
/// (tie / no tie: half the time an edge, half the time any dyad).
#[derive(Clone, Copy, Debug)]
pub struct DiscordTnt {
    discordance_fraction: f64,
}

impl DiscordTnt {
    /// `discordTNT` with `discordance_fraction` in [0, 1). 0 is plain TNT, as
    /// EpiModel uses for duration-1 networks.
    ///
    /// # Errors
    ///
    /// If `discordance_fraction` is outside [0, 1).
    pub fn new(discordance_fraction: f64) -> Result<Self, Error> {
        if !(0.0..1.0).contains(&discordance_fraction) {
            return Err(Error::InvalidControl("discordance_fraction must be in [0, 1)"));
        }
        Ok(Self { discordance_fraction })
    }
}

impl Proposal for DiscordTnt {
    // The draws and the arithmetic are in a fixed order: the recorded chains
    // (tests/golden.rs) depend on it.
    fn propose(&self, dn: &DynNet, rng: &mut Rng) -> Toggle {
        let (nw, discord) = (&dn.y, &dn.discord);
        let df = self.discordance_fraction;
        let nedges = nw.n_edges() as f64;
        let nddyads = discord.n_edges() as f64;
        let ndyads = f64::from(nw.n_nodes()) * (f64::from(nw.n_nodes()) - 1.0) / 2.0;

        let (dyad, in_network, in_discord) = if discord.n_edges() == 0 || rng.unif() < 1.0 - df {
            let (dyad, in_network) = if nw.n_edges() == 0 || rng.unif() < 0.5 {
                let dyad = nw.random_dyad(rng);
                (dyad, nw.contains(dyad))
            } else {
                (nw.random_edge(rng), true)
            };
            (dyad, in_network, discord.contains(dyad))
        } else {
            let dyad = discord.random_edge(rng);
            (dyad, nw.contains(dyad), true)
        };

        let forward_discord = if in_discord { 1.0 / nddyads } else { 0.0 };
        let backward_discord = if in_discord { 0.0 } else { 1.0 / (1.0 + nddyads) };
        let forward_network = if in_network {
            0.5 / nedges + 0.5 / ndyads
        } else if nw.n_edges() == 0 {
            1.0 / ndyads
        } else {
            0.5 / ndyads
        };
        let backward_network = if in_network {
            if nw.n_edges() == 1 { 1.0 / ndyads } else { 0.5 / ndyads }
        } else {
            0.5 / (nedges + 1.0) + 0.5 / ndyads
        };
        let forward = if discord.n_edges() == 0 {
            forward_network
        } else {
            df * forward_discord + (1.0 - df) * forward_network
        };
        let backward = if discord.n_edges() == 1 && in_discord {
            backward_network
        } else {
            df * backward_discord + (1.0 - df) * backward_network
        };
        Toggle { dyad, in_network, in_discord, logratio: (backward / forward).ln() }
    }
}

/// TNT on the non-edges of y0 alone: the formation chain of a separable step
/// ([`DynNet::step_separable`]), which runs before any persistence draw, so
/// that the discord set is the edges formed in the step. Half the time a formed
/// edge, half the time a dyad drawn uniformly among the non-edges of y0 (formed
/// or not); the ratio is TNT's, on that subspace.
pub(crate) struct FormationTnt;

impl Proposal for FormationTnt {
    fn propose(&self, dn: &DynNet, rng: &mut Rng) -> Toggle {
        let (nw, formed) = (&dn.y, &dn.discord);
        let n = f64::from(nw.n_nodes());
        let n_formed = formed.n_edges() as f64;
        let ndyads = n * (n - 1.0) / 2.0 - (nw.n_edges() - formed.n_edges()) as f64;
        if ndyads < 1.0 {
            // every dyad is an edge of y0: nothing to form
            return Toggle {
                dyad: nw.random_dyad(rng),
                in_network: true,
                in_discord: false,
                logratio: f64::NEG_INFINITY,
            };
        }
        let (dyad, in_network) = if formed.n_edges() == 0 || rng.unif() < 0.5 {
            loop {
                let dyad = nw.random_dyad(rng);
                let in_network = nw.contains(dyad);
                if !in_network || formed.contains(dyad) {
                    break (dyad, in_network);
                }
            }
        } else {
            (formed.random_edge(rng), true)
        };
        let forward = if in_network {
            0.5 / n_formed + 0.5 / ndyads
        } else if formed.n_edges() == 0 {
            1.0 / ndyads
        } else {
            0.5 / ndyads
        };
        let backward = if in_network {
            if formed.n_edges() == 1 { 1.0 / ndyads } else { 0.5 / ndyads }
        } else {
            0.5 / (n_formed + 1.0) + 0.5 / ndyads
        };
        Toggle { dyad, in_network, in_discord: in_network, logratio: (backward / forward).ln() }
    }
}
