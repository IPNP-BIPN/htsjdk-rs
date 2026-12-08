# 0053: Code taken from the JDK's implementation is rewritten from behaviour

Status: accepted, 2026-12-08. Sibling of 0014.

## Context

A provenance audit (2026-12-07) found two places in this repository that reproduced OpenJDK
source, which is GPL2, inside an MIT crate:

- `jmath::math::round` was the JDK's `Math.round(double)` body line for line, with the JDK's
  internal constant names.
- `htsjdk-cram`'s substitution matrix carried a copy of the JDK sort's small-array path, under the
  JDK's private method names.

`tools/audit/provenance.py` missed the second because it read only the first source after
"Ported from".

## Decision

Both are replaced by code written from the behaviour below, by an implementer who was given this
record and the callers, and not the old bodies or any JDK source. Old and new were compared
outside the repository before the old code was deleted: 100,000,022 `round` inputs (special
values, ties and their neighbours, random bit patterns) and 14,754,584 sort runs (every comparator
table over four elements from every starting order, plus random tables up to nine elements) gave
identical results. No committed test uses the old code as an oracle: they check measured Java
values, an exact integer computation of the rounding, and a stable sort under total orders.

### `Math.round(double)`

The contract is the one the Java 17 Javadoc states: the closest `long` to the argument, ties
rounding toward positive infinity. NaN gives 0. An argument at or below `Long.MIN_VALUE`, negative
infinity included, gives `Long.MIN_VALUE`; at or above `Long.MAX_VALUE`, positive infinity
included, gives `Long.MAX_VALUE`.

The answer must be decided on the exact value, never on a sum that has already been rounded:
`floor(x + 0.5)` answers 1 for `0.49999999999999994`, the double just below one half, whose
closest long is 0. Measured witnesses (htsjdk-vcf golden and jmath tests): `0.49999999999999994`
gives 0, `-1.5` gives -1, `-2.5` gives -2, `0.5` gives 1.

### Sorting the four substitutes of a base

The comparator is not a total order (a frequency difference that is a non-zero multiple of 2^32
compares equal, measured: 27 and 75 in the module's tests), so the result depends on which
comparisons the sort makes, and it has to be the algorithm `java.util.Arrays.sort` documents as its
origin: Tim Peters' list sort, described in CPython's `Objects/listsort.txt`. Below its merge
threshold, which a four-element array always is, that algorithm does two things:

1. **Find the leading run.** If the second element is strictly less than the first, the run is
   strictly descending: extend it while each next element is strictly less than its predecessor,
   then reverse it in place. Otherwise the run is non-descending: extend it while each next element
   is not strictly less than its predecessor.
2. **Binary insertion** of each remaining element, left to right, into the sorted prefix before
   it: search `[lo, hi)` = `[0, i)`; while `lo < hi`, take `mid = (lo + hi) / 2` rounded down;
   if the element is strictly less than the one at `mid`, `hi = mid`, otherwise `lo = mid + 1`.
   Insert at `lo`, after every element it is not less than, which keeps the sort stable.

"Strictly less" means the comparator returns `Less`; nothing else is consulted.

## Consequences

- `provenance.py` now reads every source named in a "Ported from" claim, and flags a comment that
  says it transcribes, or follows step for step, anything under `java.*`.
- Java PR: does not apply. The change removes JDK-derived code from the Rust port; htsjdk calls
  the JDK directly.
- The withdrawn `exp.rs` (0014) is still in this repository's history and release tags. Whether to
  rewrite history is a separate decision.
