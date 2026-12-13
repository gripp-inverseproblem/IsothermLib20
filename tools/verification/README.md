# Quantitative verification

Compares the uptake and the analytical concentration derivative of every model
with independent reference solutions computed in 160-digit arithmetic
(mpmath). Each reference equation is transcribed from the scientific manual,
not from the C++ source.

```sh
pip install mpmath
g++ -std=c++20 -O2 -I src tools/verification/verify_driver.cpp -o verify_driver
python3 tools/verification/verify_reference.py ./verify_driver > results.json
python3 tools/verification/verify_tables.py results.json
```

The last step writes `verification_points.csv` (every point),
`verification_summary.tex` (summary by equation type) and
`verification_models.tex` (maximum errors per model).
