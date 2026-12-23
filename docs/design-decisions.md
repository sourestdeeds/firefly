# Design decisions

Each feature in Firefly begins with an architecture decision record (ADR), which describes what the feature is, the published work it is based on, and the
reasons for each choice. It also states how the feature will be tested, and what counts as a success. This is written before the tests are run, so that the
outcome cannot influence the criteria. If a criterion later proves to be a poor choice, it is still recorded as failed, along with the reason.

All of the records are listed below with their status. Those marked as Proposed are not included in the code, which at the time of writing are ADRs 0040, 0041
and 0042. This page describes version {{ release }}, and future plans are given in [the roadmap](roadmap.md).

```{toctree}
:maxdepth: 1
:glob:

adr/README
adr/0*
```
