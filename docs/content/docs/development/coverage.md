---
weight: 20
---
# Code coverage and mutation testing

Both need the tools from the nix dev shell (`nix develop`), and are run from the root of the repository.

## Coverage

```bash
cargo testmap run
```

[cargo-testmap](https://github.com/TyberiusPrime/cargo-testmap) runs every test on its own, and
writes an HTML report that says for each line which tests cover it:
`target/testmap/report/index.html` (or in your `CARGO_TARGET_DIR`).

The index lists the files, worst coverage first. Click on a count (*uncovered*, *unique*, …) to jump
to the first such line, and press space for the next one.

Useful options:

```bash
cargo testmap run -p fastqrab-io               # one crate
cargo testmap run --filter 'parse_'            # only the tests matching a regex
cargo testmap run --single-file coverage.html  # the report as one file
```

Lines covered by 10 or more tests count as covered, but don't list their tests.
Change that with `--threshold`.

### Excluding lines

Some lines are legitimately unreachable, or only reachable in error conditions that are impractical
to trigger in tests. Mark them, so they don't count as uncovered:

```rust
None => return Ok(false), // cov:excl-line

// cov:excl-start
impl fmt::Display for InternalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:?}", self)
    }
}
// cov:excl-stop
```

- **Excluded** (`cov:excl-line`, `cov:excl-start` … `cov:excl-stop`): not expected to be covered. If a
  test does reach the line, the report shows it as *excluded but covered*: the marker is probably wrong.
  Lines with `unreachable!` are excluded automatically.
- **Ignored** (`cov:ignore-line`, `cov:ignore-start` … `cov:ignore-stop`): may or may not be covered,
  for example depending on timing. Lines with `panic!`, `.unwrap()`, `.expect(`, `todo!` and
  `unimplemented!` are ignored automatically.

The start and stop lines themselves belong to the region.

Use exclusions **sparingly**, and only for code that genuinely cannot be covered. Do **not** exclude code
just because it is hard to test. If a branch is hard to reach, that is a signal to either write a targeted
test or reconsider the design.

## Mutation testing

```bash
dev/scripts/run_mutants.sh
```

[cargo-mutants](https://mutants.rs) changes the code in small ways, and runs the tests on each change.
A change no test notices is a *missed* mutant: the code is run, but nothing checks what it does.
Arguments are passed on, for example `-f fastqrab-io/src/io/reads.rs` for a single file, or
`--shard 1/20` for a part of them.

`mutants.out/missed_filtered.txt` lists the missed mutants, except those you marked:

- `#[mutants::skip]` on a function: it isn't mutated at all.
- `//mutants::skip` at the end of the line, or alone on the next one: the mutants of that line are
  filtered from the list. Say why.

It also lists the superfluous `//mutants::skip` comments, whose line has no missed mutant. That is only
meaningful after a full run.
