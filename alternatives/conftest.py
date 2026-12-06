# Keeps `pytest .` from collecting the ALTERNATIVE overlay's test files. They only make
# sense inside the scratch copy built by alternatives/category_rules/run_alt.py, where
# the overlay's modules replace the repo's.
collect_ignore_glob = ["category_rules/overlay/*"]
