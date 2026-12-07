# 0017: Stage rules, a firefly spinner and fewer warnings in the console

- Status: Accepted (written after the work; presentation only)
- Date: 2026-12-07

## Feature
A run opened with a pandas mixed-type warning, a duplicate "exact match" notice, a pandas parser warning from
TransitFit and a dynesty warning about `walks` with a slice sampler, none about the user's run. In a terminal it
now draws a rule between stages and a small flickering firefly while it waits for a server, and leaves those four out.

## Scientific basis
None: presentation, no method. No paper applies.

## Acceptance test (written after the work)
In a pseudo-terminal the spinner draws, the archive messages print above it, and there is no error; in a pipe, a log
or a test nothing is added to the output, so parity is unchanged; each of the four warnings is left out and any other
warning still shows. All checked (below).

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Draw only on a terminal; `NO_COLOR` and `FIREFLY_PLAIN` turn it off | Logs and what programs read stay plain text, and the parity tests compare stdout | Always drawing |
| `waiting` is **re-entrant**: a spinner inside a spinner does nothing, and the spinner is released when the block fails | The archives are read inside one spinner and downloaded inside another; two live displays raise an error in some versions of `rich`, which is not pinned (15.0.0 here accepts it) | Relying on the installed version |
| The console is `rich`'s own (`get_console()`) | A spinner and the `rich.print` calls made while it runs share one display | A second Console |
| Leave out four warnings by category and message, only inside `firefly()`, `priors()` and `mast()` | They say nothing about the run; any other warning still shows. The dynesty one is true but harmless: Firefly passes both `walks` and `slices` and the unused one is ignored; fixing it by passing `None` would change the options handed to TransitFit and so the parity comparison | Silencing all warnings; changing the options |
| Drop the `warnings.warn` in front of the printed closest-match notice | The notice was printed in full and also raised as a UserWarning that printed it again with a file name | Keeping both |
| The glyphs are ✦ ✧ and a middle dot | There is no firefly emoji; these draw in any terminal font | An emoji |

## Expected behaviour
See Feature. `FIREFLY_PLAIN=1` or `NO_COLOR=1` gives the old plain output in a terminal.

## Verification
`tests/test_console.py` (13 tests): rules drawn on a terminal and not on a pipe, the two environment switches, the
spinner running, nested spinners starting one display, the spinner released after an error, the four warnings
filtered and others kept, the filters not outliving the block, the closest-match notice printed once, `priors()` and
`mast()` quiet with their signatures kept. Each guard and filter was broken in turn and failed a test. **A real
pseudo-terminal run** (`_auto_input_check` and `priors()` with an empty cache, so the archives downloaded): the
spinner drew, no error, no dtype warning from `priors()`. 281 tests and 54 parity pass.
**Independent or regression:** behaviour checks on the code, not on data.

## What would make this wrong
A terminal that renders the glyphs badly, or a `rich` version that handles the spinner differently from 15.0.0;
`FIREFLY_PLAIN` is the escape. The first real run to log the filtered warnings (run C) should show none of the four.
