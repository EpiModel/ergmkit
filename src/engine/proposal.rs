//! Proposals of the within-step chain.

use super::DynamicNetwork;
use crate::{Dyad, Error};
use rand::{Rng, RngExt};

/// A proposed toggle and its proposal ratio.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Toggle {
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
pub(crate) trait Proposal {
    /// Proposes a toggle of `dynamic_network`'s current network.
    fn propose(&self, dynamic_network: &DynamicNetwork, rng: &mut (impl Rng + ?Sized)) -> Toggle;
}

/// TNT's probabilities of proposing a toggle forward and back, on `n_dyads`
/// dyads of which `n_edges` are edges: half the time an edge, half the time any
/// dyad (always a dyad without edges).
fn tnt_probs(in_network: bool, n_edges: usize, n_dyads: f64) -> (f64, f64) {
    let edges = n_edges as f64;
    let forward = if in_network {
        0.5 / edges + 0.5 / n_dyads
    } else if n_edges == 0 {
        1.0 / n_dyads
    } else {
        0.5 / n_dyads
    };
    let backward = if in_network {
        if n_edges == 1 {
            1.0 / n_dyads
        } else {
            0.5 / n_dyads
        }
    } else {
        0.5 / (edges + 1.0) + 0.5 / n_dyads
    };
    (forward, backward)
}

/// tergm's `discordTNT` (tergm `MH_discordTNT`): with probability
/// `discordance_fraction`, a dyad toggled earlier in the step; otherwise TNT
/// (tie / no tie: half the time an edge, half the time any dyad).
#[derive(Clone, Copy, Debug)]
pub(crate) struct DiscordTnt {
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
            return Err(Error::InvalidControl(
                "discordance_fraction must be in [0, 1)",
            ));
        }
        Ok(Self {
            discordance_fraction,
        })
    }
}

impl Proposal for DiscordTnt {
    // The draws and the arithmetic are in a fixed order: the recorded chains
    // (src/tests/golden.rs) depend on it.
    fn propose(&self, dynamic_network: &DynamicNetwork, rng: &mut (impl Rng + ?Sized)) -> Toggle {
        let (y, discord) = (&dynamic_network.y, &dynamic_network.discord);
        let discordance_fraction = self.discordance_fraction;
        let n_discord_dyads = discord.n_edges() as f64;
        let n_dyads = f64::from(y.n_nodes()) * (f64::from(y.n_nodes()) - 1.0) / 2.0;

        let (dyad, in_network, in_discord) =
            if discord.n_edges() == 0 || rng.random_bool(1.0 - discordance_fraction) {
                let (dyad, in_network) = if y.n_edges() == 0 || rng.random_bool(0.5) {
                    let dyad = y.random_dyad(rng);
                    (dyad, y.contains(dyad))
                } else {
                    (y.random_edge(rng), true)
                };
                (dyad, in_network, discord.contains(dyad))
            } else {
                let dyad = discord.random_edge(rng);
                (dyad, y.contains(dyad), true)
            };

        let forward_discord = if in_discord {
            1.0 / n_discord_dyads
        } else {
            0.0
        };
        let backward_discord = if in_discord {
            0.0
        } else {
            1.0 / (1.0 + n_discord_dyads)
        };
        let (forward_network, backward_network) = tnt_probs(in_network, y.n_edges(), n_dyads);
        let forward = if discord.n_edges() == 0 {
            forward_network
        } else {
            discordance_fraction * forward_discord + (1.0 - discordance_fraction) * forward_network
        };
        let backward = if discord.n_edges() == 1 && in_discord {
            backward_network
        } else {
            discordance_fraction * backward_discord
                + (1.0 - discordance_fraction) * backward_network
        };
        Toggle {
            dyad,
            in_network,
            in_discord,
            logratio: (backward / forward).ln(),
        }
    }
}

/// TNT on the non-edges of y0 alone: the formation chain of a separable step
/// ([`DynamicNetwork::step_separable`]), which runs before any persistence
/// draw, so that the discord set is the edges formed in the step. Half the time
/// a formed edge, half the time a dyad drawn uniformly among the non-edges of
/// y0 (formed or not); the ratio is TNT's, on that subspace. y0 must have a
/// non-edge: the step runs no chain otherwise.
#[derive(Clone, Copy, Debug)]
pub(crate) struct FormationTnt;

impl Proposal for FormationTnt {
    // The draws and the arithmetic are in a fixed order, as `DiscordTnt`'s:
    // the same seed gives the same chain.
    fn propose(&self, dynamic_network: &DynamicNetwork, rng: &mut (impl Rng + ?Sized)) -> Toggle {
        let (y, formed) = (&dynamic_network.y, &dynamic_network.discord);
        let n = f64::from(y.n_nodes());
        let n_y0_non_edges = n * (n - 1.0) / 2.0 - (y.n_edges() - formed.n_edges()) as f64;
        debug_assert!(
            n_y0_non_edges >= 1.0,
            "every dyad is an edge of y0: nothing to form"
        );
        let (dyad, in_network) = if formed.n_edges() == 0 || rng.random_bool(0.5) {
            loop {
                let dyad = y.random_dyad(rng);
                let in_network = y.contains(dyad);
                if !in_network || formed.contains(dyad) {
                    break (dyad, in_network);
                }
            }
        } else {
            (formed.random_edge(rng), true)
        };
        let (forward, backward) = tnt_probs(in_network, formed.n_edges(), n_y0_non_edges);
        Toggle {
            dyad,
            in_network,
            in_discord: in_network,
            logratio: (backward / forward).ln(),
        }
    }
}
