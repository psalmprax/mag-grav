# MAG-GRAV integration recovery

Restore the missing OMEGA and ARTCOG modules and their focused tests from
`64643a1648293ba57446ee2964f1706c29e26676`. The stage metrology and
unified physics suites retain their existing code. Invalid material names
are rejected before importing the optional ASE package. The research CI
job also runs the restored test modules with ASE available.

Local checks on the combined tree passed all 27 restored tests with Python
3.13 and all 74 metrology tests with Python 3.12. This restores the imports
used by AXIOM-LOOP and provides no new physical validation.
