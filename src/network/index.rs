//! The index from dyad to position in a network's edge array.
//!
//! Open addressing with linear probing, the key and the position in one slot
//! (a probe run reads adjacent memory), a load factor of at most 1/2, deletion
//! by backward shift (no tombstones). Key 0 marks an empty slot: no dyad has
//! key 0 (see [`Dyad::key`](crate::Dyad)).

/// A key and its position, packed into 12 bytes rather than 16 with padding.
#[derive(Clone, Copy, Debug, Default)]
#[repr(C, packed(4))]
struct Slot {
    key: u64,
    position: u32,
}

#[derive(Clone, Debug)]
pub(crate) struct EdgeIndex {
    slots: Vec<Slot>,
    mask: usize,
    /// The number of keys.
    len: usize,
}

/// The fewest slots of an index: small networks never grow it.
const MIN_SLOTS: usize = 16;

/// Slots per key, at least: a load factor of at most 1/2 keeps the probe
/// runs short.
const SLOTS_PER_KEY: usize = 2;

/// The murmur3 finalizer's first half: enough to spread dyad keys.
fn home(key: u64, mask: usize) -> usize {
    let mut k = key;
    k ^= k >> 33;
    k = k.wrapping_mul(0xff51_afd7_ed55_8ccd);
    k ^= k >> 33;
    (k as usize) & mask
}

impl EdgeIndex {
    /// An index sized for `capacity` edges without growing.
    pub(crate) fn with_capacity(capacity: usize) -> Self {
        let n = (SLOTS_PER_KEY * capacity)
            .next_power_of_two()
            .max(MIN_SLOTS);
        Self {
            slots: vec![Slot::default(); n],
            mask: n - 1,
            len: 0,
        }
    }

    fn find(&self, key: u64) -> Option<usize> {
        let mut i = home(key, self.mask);
        while self.slots[i].key != 0 {
            if self.slots[i].key == key {
                return Some(i);
            }
            i = (i + 1) & self.mask;
        }
        None
    }

    /// The position of `key` in the edge array.
    pub(crate) fn get(&self, key: u64) -> Option<u32> {
        self.find(key).map(|i| self.slots[i].position)
    }

    fn insert_raw(slots: &mut [Slot], mask: usize, key: u64, position: u32) {
        let mut i = home(key, mask);
        while slots[i].key != 0 {
            i = (i + 1) & mask;
        }
        slots[i] = Slot { key, position };
    }

    /// Adds `key` (not present) at `position`, growing first if the key
    /// would take the load factor above 1/2.
    pub(crate) fn insert(&mut self, key: u64, position: u32) {
        self.len += 1;
        if SLOTS_PER_KEY * self.len > self.slots.len() {
            self.grow();
        }
        Self::insert_raw(&mut self.slots, self.mask, key, position);
    }

    /// Adds `key` at `position` unless it is present: false, and no change of
    /// the keys, if it is.
    pub(crate) fn insert_absent(&mut self, key: u64, position: u32) -> bool {
        if SLOTS_PER_KEY * (self.len + 1) > self.slots.len() {
            self.grow();
        }
        let mut i = home(key, self.mask);
        while self.slots[i].key != 0 {
            if self.slots[i].key == key {
                return false;
            }
            i = (i + 1) & self.mask;
        }
        self.slots[i] = Slot { key, position };
        self.len += 1;
        true
    }

    fn grow(&mut self) {
        let n = 2 * self.slots.len();
        let old = std::mem::replace(&mut self.slots, vec![Slot::default(); n]);
        self.mask = n - 1;
        for slot in old.into_iter().filter(|s| s.key != 0) {
            Self::insert_raw(&mut self.slots, self.mask, slot.key, slot.position);
        }
    }

    /// Removes `key` and returns its position, or `None` if absent. Empties
    /// its slot, then shifts back the entries of the probe run whose home
    /// slot is not cyclically in (i, j].
    pub(crate) fn remove(&mut self, key: u64) -> Option<u32> {
        let mut i = self.find(key)?;
        let position = self.slots[i].position;
        let mut j = (i + 1) & self.mask;
        while self.slots[j].key != 0 {
            let h = home(self.slots[j].key, self.mask);
            let stays = if i <= j {
                i < h && h <= j
            } else {
                i < h || h <= j
            };
            if !stays {
                self.slots[i] = self.slots[j];
                i = j;
            }
            j = (j + 1) & self.mask;
        }
        self.slots[i].key = 0;
        self.len -= 1;
        Some(position)
    }

    /// Records that `key` (present) moved to `position`.
    pub(crate) fn set_position(&mut self, key: u64, position: u32) {
        let i = self.find(key).expect("set_position: key present");
        self.slots[i].position = position;
    }

    pub(crate) fn clear(&mut self) {
        self.slots.fill(Slot::default());
        self.len = 0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn insert_absent_adds_only_new_keys_and_grows() {
        let mut index = EdgeIndex::with_capacity(0);
        let n_fitting = u32::try_from(MIN_SLOTS / SLOTS_PER_KEY).unwrap();
        for position in 0..n_fitting {
            assert!(index.insert_absent(u64::from(position) + 1, position));
        }
        assert_eq!(index.slots.len(), MIN_SLOTS);
        assert!(index.insert_absent(u64::from(n_fitting) + 1, n_fitting));
        assert_eq!(index.slots.len(), 2 * MIN_SLOTS);
        assert!(!index.insert_absent(1, n_fitting + 1));
        let colliding_key = (u64::from(n_fitting) + 2..u64::MAX)
            .find(|&key| home(key, index.mask) == home(1, index.mask))
            .unwrap();
        assert!(index.insert_absent(colliding_key, n_fitting + 1));
        assert!(!index.insert_absent(colliding_key, n_fitting + 2));
        assert_eq!(index.get(colliding_key), Some(n_fitting + 1));
        assert_eq!(index.len, n_fitting as usize + 2);
        for position in 0..=n_fitting {
            assert_eq!(index.get(u64::from(position) + 1), Some(position));
        }
    }
}
