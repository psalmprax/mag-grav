# MAG-GRAV — unified research platform

This integration preserves the R4.1 mathematical and numerical research baseline and the bounded-force metrology implementation. All included measurement examples are synthetic. Neither component establishes gravity modification, inertial mass reduction, or reactionless propulsion.

## Primary objective — SELF-LIFT

[SELF-LIFT requirements and inverse-physics benchmark](self_lift/README.md): self-contained lift-off, stable hovering and safe return through onboard changes of physical state, without external manufactured equipment or expelled reaction mass. This is a research target, not a demonstrated technology.

## Research components

- [MAG-GRAV OMEGA](omega/README.md): consolidated mechanism registry, inverse screening, scoped evidence, discovery controls and integrated benchmarks.

- [R4.1 physics documentation](README_r41.md): covariant interactions, disformal screening, collective resonance and inherited simulation modules.
- [EDFI external dynamic field inversion](edfi/README.md): conventional induction reference benchmarks and external force research roadmap.
- [Q-CERT quantum certification engine](self_lift/QUANTUM_ENGINE.md): R4.7 capabilities, API, use cases, limitations and roadmap.
- [Bounded-force metrology](METROLOGY_README.md): exact contrasts, minimax certificates, reference transfer, paired uncertainty and replication checks.
- [Research master](RESEARCH_MASTER.md) and [EXPLORER roadmap](EXPLORER_ROADMAP.md): inherited research scope, limitations and scientific blockers.

The physics models generate conditional predictions; the metrology tools evaluate observations under explicitly declared assumptions. A calibrated source/probe model, independently established artifact bounds and real replication data are still required to connect them scientifically.

## Reproduction

```sh
python -m pip install -r requirements.txt
python verify_unified.py
```

The unified runner executes the original physics regression runner the metrology tests and the SELF-LIFT tests. Either suite failing causes a nonzero exit. Existing historical results and verification logs are preserved; they are not evidence of a physical breakthrough. `python verify_logs.py` checks every preserved log against `log_manifest.json`, which also records which logs are separate runs of the same suite and not copies.

## Integration provenance

- Original R4.1 baseline commit: `007abb78496199bd06fcda46389ad1d9cb171c56` (local Git bundle).
- Original metrology feature commit: `61a14244d7a91022f8607f99aeabbc21fd711831`.
- Both original READMEs are preserved under the links above. All other inherited source, test, example and research files retain their original paths.
