//! When a Huffman tree comes out deeper than DEFLATE allows, `gen_bitlen` shortens codes it has
//! already assigned. Some of them get longer while others get shorter, so zlib adds a negative
//! difference to opt_len through unsigned C arithmetic that wraps. A debug build must not panic
//! there, and the stream must still inflate back to its input.

use std::io::Read;

#[test]
fn trees_deeper_than_the_limit_are_shortened_without_overflow() {
    let mut s: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut rnd = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        s
    };
    // Random alphabets whose symbol weights are powers of two over a wide range. Trial 101 is the
    // first one whose tree needs shortening in a way that subtracts. Run the trials before it too,
    // so the random sequence stays the same.
    for trial in 0..=101u64 {
        let k = 2 + (rnd() % 255) as usize;
        let w: Vec<u64> = (0..k).map(|_| 1u64 << (rnd() % 22)).collect();
        let total: u64 = w.iter().sum();
        let len = 200 + (rnd() % 30000) as usize;
        let data: Vec<u8> = (0..len)
            .map(|_| {
                let mut r = rnd() % total;
                w.iter()
                    .position(|&x| {
                        if r < x {
                            true
                        } else {
                            r -= x;
                            false
                        }
                    })
                    .unwrap() as u8
            })
            .collect();
        let level = 1 + (rnd() % 9) as usize;
        let compressed = gkl_deflate::deflate(&data, level);
        let mut out = Vec::new();
        flate2::read::DeflateDecoder::new(&compressed[..])
            .read_to_end(&mut out)
            .unwrap();
        assert_eq!(out, data, "trial {trial}, level {level}");
    }
}
