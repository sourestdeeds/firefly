# Design decisions

Every feature starts as an architecture decision record (ADR): what the feature is, which decisions were made and why,
the published work it rests on, and the acceptance test, written **before** the runs that decide it. A criterion that
turns out to be a poor yardstick is recorded as failed with the reason beside it, not rewritten.

The index below lists every record with its status. **A record marked Proposed describes work that is not (or not
yet) in the released code**: ADRs 0040, 0041 and 0042 at the time of writing. The version of the code this site
describes is {{ release }} (see [the roadmap](roadmap.md) for what is next).

```{toctree}
:maxdepth: 1
:glob:

adr/README
adr/0*
```
