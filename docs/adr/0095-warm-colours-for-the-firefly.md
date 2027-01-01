# 0095: The firefly and its status line cycle through white, yellow, orange and red

- Status: Accepted
- Date: 2027-01-01

## Feature
The owner asks (2027-01-01) that the stars of the banner and the colours of the console cycle between white, yellow, orange and red, and that the text of the status line changes from left to right, slowly, as the Claude terminal's does.

## Scientific basis
None: how the console and a picture look.

## Acceptance test (written before the work)
1. The owner approves a preview of the banner and of the status line before they are merged.
2. The status line says the same words as before; its colour at a point moves to the right with time and returns after one period; a log, a pipe and `NO_COLOR` are as before.
3. The quick tests and the slow tests of the terminal pass.

## Decisions
- **The warm status line is an option, `FIREFLY_COLOURS=warm`, and the earlier look is the default** (the owner, 2027-01-01, after seeing 0.78.0, which made it the default). The banner keeps the warm colours.
- One palette, in `console/flicker.py`: white, yellow, orange, red and back to white, with darker shades for a light terminal.
- **Status line:** each character takes the palette at its place less the time, so that the colours move right; one round takes 8 s. The text is no longer made bold and dim by each flash, which was fast. The star keeps flashing, in the colour at its place.
- **Banner:** each star drifts through the palette in 12 s, later the further right it is. The glow follows the colour by a mask, as a gradient's own colours cannot.
- The rules between stages, and printed lines, keep their colours.

## Expected behaviour
As above, on a terminal which shows colour.

## Verification
Tests of the colour function and of the line; the preview.

## Results (2027-01-01)
These were met for 0.78.0. With 0.79.0 the same holds with `FIREFLY_COLOURS=warm`, and without it the line is as before 0.78.0, by the earlier tests, which are restored.

1. **Met.** The owner approved a preview of both ("Yes that's fine, looks good").
2. **Met,** by `tests/test_console_colour.py`: the words are as before, a colour moves one place to the right in each 1/6 s and returns after 8 s.
3. **Met.** The console tests, with those in a real terminal, passed once its reading of the raw output left out the colour codes, which now stand between the letters; the Linux checks run the quick tests.

## What would make this wrong
A terminal with few colours shows the gradient in steps.
