# R6 terminal-memory resource audit

Run `python resources.py` and `python check.py`. The inputs describe two separate basis experiments. Wires are counted for one basis configuration. The union bound accounts for both. The distance-51 row requires 18.4 billion additional modeled wires and ten more extraction rounds. These are mathematical resource estimates under the R6 assumptions.

The audit accepts the sealed R6 summary scope with exact rational arithmetic; matched d41 rows must have the same supplied circuit and graph hashes and finite component, with improved tails. It rejects forged target flags, inconsistent ratios, changed resource ordering, malformed hashes, axis decompositions and floating-point substitutions. `check.py` exercises 17 adverse controls. This validates summary arithmetic and internal identities, not the underlying referenced proof artifacts or a physical device.
