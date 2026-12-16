//! R's subject resampling: `set.seed(seed); sample.int(n, n, replace = TRUE)`.
//! R 3.6 and later, default generator (Mersenne-Twister) and default sample kind ("Rejection").

const N: usize = 624;
const M: usize = 397;

pub struct RSampler {
    mt: [u32; N],
    mti: usize,
}

impl RSampler {
    pub fn new() -> Self {
        RSampler { mt: [0; N], mti: N }
    }

    /// set.seed(seed)
    pub fn seed(&mut self, seed: u32) {
        let mut s = seed;
        for _ in 0..50 {
            s = s.wrapping_mul(69069).wrapping_add(1);
        }
        s = s.wrapping_mul(69069).wrapping_add(1); // R keeps the position in this first value
        for j in 0..N {
            s = s.wrapping_mul(69069).wrapping_add(1);
            self.mt[j] = s;
        }
        self.mti = N;
    }

    fn next_u32(&mut self) -> u32 {
        if self.mti >= N {
            let mag = |y: u32| if y & 1 == 1 { 0x9908_b0df } else { 0 };
            for k in 0..N - M {
                let y = (self.mt[k] & 0x8000_0000) | (self.mt[k + 1] & 0x7fff_ffff);
                self.mt[k] = self.mt[k + M] ^ (y >> 1) ^ mag(y);
            }
            for k in N - M..N - 1 {
                let y = (self.mt[k] & 0x8000_0000) | (self.mt[k + 1] & 0x7fff_ffff);
                self.mt[k] = self.mt[k + M - N] ^ (y >> 1) ^ mag(y);
            }
            let y = (self.mt[N - 1] & 0x8000_0000) | (self.mt[0] & 0x7fff_ffff);
            self.mt[N - 1] = self.mt[M - 1] ^ (y >> 1) ^ mag(y);
            self.mti = 0;
        }
        let mut y = self.mt[self.mti];
        self.mti += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^ (y >> 18)
    }

    /// One value of sample.int(n, ., replace = TRUE), from 0 to n - 1.
    pub fn index(&mut self, n: u64) -> u64 {
        let bits = if n > 1 { 64 - (n - 1).leading_zeros() } else { 0 };
        let mask = if bits < 64 { (1u64 << bits) - 1 } else { u64::MAX };
        loop {
            let mut v: u64 = 0;
            let mut done = 0;
            while done <= bits {
                v = v.wrapping_mul(65536).wrapping_add((self.next_u32() >> 16) as u64);
                done += 16;
            }
            v &= mask;
            if v < n {
                return v;
            }
        }
    }

    /// How many times each of n subjects is drawn in n draws, after set.seed(seed).
    pub fn counts(&mut self, seed: u32, counts: &mut [f64]) {
        self.seed(seed);
        counts.fill(0.0);
        let n = counts.len() as u64;
        for _ in 0..n {
            counts[self.index(n) as usize] += 1.0;
        }
    }
}
