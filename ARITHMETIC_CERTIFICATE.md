# Arithmetic certificate for crossover builds

The benchmark code uses a **maximum-over-the-run** parameter, not the current
sample size.  Every initialization state and every intermediate active sample
must satisfy `n <= N_max`.

## Default 16K profile

The default build certifies

- `N_max = 16400`, which covers insertion from 16384 to 16385 and fixed-size
  replacement at 16384;
- target x-block size `B <= 127`;
- persistent block/tree size at most `2B+1 <= 255` (the +1 is the state just
  before an overfull block is split).

A merge may temporarily concatenate more records in a scratch `vector<Record>`,
but no moment aggregate is built over that concatenated scratch vector.  If the
combined size is at most `2B`, one block is built; otherwise it is split before
new trees are built.

For a subtree of `s <= 255` records, each rank lies in `[1,N_max]`.  Therefore:

| quantity | worst-case bound | storage |
|---|---:|---:|
| degree 0/1 subtree moments | `255 * 16400 = 4,182,000 < 2^32` | `uint32_t` |
| degree 2 subtree moments | `255 * 16400^2 = 68,584,800,000 < 2^64` | `uint64_t` |
| degree 3 subtree moments | `255 * 16400^3 = 1,124,790,720,000,000 < 2^64` | `uint64_t` |
| degree 4 `a^2 b^2` moment | `255 * 16400^4 = 18,446,567,808,000,000,000 < 2^64` | `uint64_t` |

The degree-4 bound remains below `2^64-1` by 176,265,709,551,615.
Translation formulas are evaluated in signed 128-bit arithmetic before
narrowing to these certified stored fields.

Layer caches are not stored in the block-vector type.  They use signed
`__int128` for `(Q_i,R_i,U_i)`; global `(Q,R,U)` and the cleared BCov numerator
also use signed `__int128`.  Crude bounds are `Q_i <= N_max^3`,
`R_i <= N_max^4`, `U_i <= N_max^5`, and globally `Q <= N_max^4`,
`R <= N_max^5`, `U <= N_max^6`, all far below `2^127` for this profile.

Ranks use `uint16_t`.  Lazy tags use `int32_t`.  A lazy tag is a net rank
translation between a stored rank and its current rank.  Since both are always
in `[1,N_max]`, its magnitude is at most `N_max-1`, independent of the current
epoch size or the history of prior epochs.

## Optional 32K profile

Configure with

```bash
cmake -S . -B build32 -DCMAKE_BUILD_TYPE=Release -DBCOV_PROFILE_32K=ON
```

This certifies `N_max=32768`, removes the `B<=127` cap, and stores only the
single degree-4 block moment in unsigned 128-bit.  At `B=182`, the persistent
pre-split size is at most 365; degree-3 block sums are still below `2^64`, while
the degree-4 sum is stored in 128 bits.  Layer/global caches and translation
intermediates remain signed 128-bit.

The 32K profile is intended only as a conditional extension after the 16K pilot
shows a favorable time/memory trend.
