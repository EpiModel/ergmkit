//! The index from dyad to position in a network's edge array.
//!
//! Open addressing with linear probing, the key and the position in one slot
//! (one cache line per probe run), a load factor of at most 1/2, deletion by
//! backward shift (no tombstones). Key 0 marks an empty slot: no dyad has key
//! 0 (see [`Dyad::key`](crate::Dyad)).

#[derive(Clone, Copy, Debug, Default)]
struct Slot {
    key: u64,
    position: u32,
}

#[derive(Clone, Debug)]
pub(crate) struct EdgeIndex {
    slots: Vec<Slot>,
    mask: usize,
}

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
        let n = (2 * capacity).next_power_of_two().max(16);
        Self {
            slots: vec![Slot::default(); n],
            mask: n - 1,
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

    /// Adds `key` (not present) at `position`; `n_keys` is the number of
    /// keys once added, to keep the load factor at most 1/2.
    pub(crate) fn insert(&mut self, key: u64, position: u32, n_keys: usize) {
        if 2 * n_keys > self.slots.len() {
            self.grow();
        }
        Self::insert_raw(&mut self.slots, self.mask, key, position);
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
        Some(position)
    }

    /// Records that `key` (present) moved to `position`.
    pub(crate) fn set_position(&mut self, key: u64, position: u32) {
        let i = self.find(key).expect("set_position: key present");
        self.slots[i].position = position;
    }

    pub(crate) fn clear(&mut self) {
        self.slots.fill(Slot::default());
    }
}
