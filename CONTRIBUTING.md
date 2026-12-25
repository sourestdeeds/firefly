# Contributing to Firefly

Contributions of any size are welcome, including reports of a planet which was not fitted correctly.

## Asking a question or reporting a problem

Please [open an issue](https://github.com/sourestdeeds/firefly/issues). To allow the problem to be reproduced, include:

- The version of Firefly, given by `import firefly; print(firefly.__version__)`, along with that of Python and the operating system.
- The name of the planet, and the full call to `firefly()`.
- The output in the console, from the first line. If an error occurred, include the `Traceback`.

If a fit finished but the values appear to be wrong, first see [checking a fit](https://sourestdeeds.github.io/firefly/checking-a-fit.html) and
[the known limitations](https://sourestdeeds.github.io/firefly/limitations.html). In the issue, include the values which were expected and the paper they are
from, the verdict, and the density plot.

Firefly is maintained by one person, so a reply may take some time.

## Suggesting a feature

Open an issue which describes what it would be used for, before writing any code. The [roadmap](https://sourestdeeds.github.io/firefly/roadmap.html) lists what is
planned, and the [design decisions](https://sourestdeeds.github.io/firefly/design-decisions.html) include ideas which were tested and not adopted.

## Making a change

1. Create a fork, and clone it.
2. Install Firefly and the tools for testing in a new environment:

   ```bash
   pip install -e .
   pip install pytest pyte
   ```

3. Create a branch, and make the change. A correction should include a test which fails without it.
4. Run the tests:

   ```bash
   python -m pytest tests -m 'not slow'     # around 5 minutes
   ```

5. If the change affects the user, update the documentation and add a line to `CHANGELOG.md`, under "Unreleased".
6. Open a pull request, stating what was tested and what was not.

The same tests are run automatically for each pull request. Changes to how a planet is fitted must also be compared with published values, as described in
[development](https://sourestdeeds.github.io/firefly/development.html), which also covers the structure of the code and how to add a telescope.

The files in `firefly/transitfit/` are a copy of [TransitFit](https://github.com/SPEARNET/TransitFit), and should not be edited here.

If AI tools were used to write a change, please say so in the pull request, and check the result yourself before opening it.

## Licence

Firefly is released under the GPL-3.0 licence, and contributions are accepted under the same terms. Please be considerate to others when taking part.
