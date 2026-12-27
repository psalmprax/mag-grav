# AXIOM-QDC R3 — abstract fault-tolerant resource co-design

`omega/omega_qdc_fault_tolerant.py` schedules native gates subject to graph connectivity, wire occupancy and magic-state factory delivery, and estimates a surface-code-style distance/qubit/time proxy under explicit model parameters. APEDP checks the complete schedule independently. Logical circuit alternatives and routing layouts are compared in AXIOM-LOOP, rather than optimizing T count in isolation.

Run `pytest tests/test_omega_qdc_fault_tolerant.py` with the pinned research builds. See AXIOM-LOOP's `docs/AXIOM_QDC_R3.md` for six modeled topology/factory profiles. This is not a calibrated device model, actual hardware benchmarking, a surface-code layout compiler, or a physical scientific discovery.
