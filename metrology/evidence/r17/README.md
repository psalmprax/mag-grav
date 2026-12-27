# R15/R17 scoped validation receipts

Source and tests are committed with this directory. The R17 exact synthetic
model-uncertainty receipt archive is reproducible with
`python -m metrology.benchmark_model_union`; decompress the gzip file for
all per-record certificates. The archived replay independently checks those
certificates without invoking the optimizer. R15 aggregate summaries reproduce
the earlier exact synthetic studies and full independent replay counts; the
full R15 benchmark/ablation outputs are regenerable from the included scripts.

`test-results.json` is the latest local standalone test receipt; the pristine
patch receipt is from the independently restored stage + cumulative patch.
Hosted CI is separate and not represented as a successful run. Draft #4
was not merged; the audit file enumerates its statically discovered tests,
not execution results. No physical apparatus or real-world effect is tested.
