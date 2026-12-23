# Contributing to Fluent DPM Kit

Contributions — new UDF lint rules, Fluent CFF `.dat.h5` audit checks, PyFluent version shims, and canonical two-phase test cases — are very welcome!

## Local Setup

```bash
git clone https://github.com/UHEARME/fluent-dpm-kit.git
cd fluent-dpm-kit
pip install -e ".[dev]"
python -m unittest discover -s tests -v
```

## Guidelines

1. Keep all unit tests 100% offline (synthetic HDF5/transcript/mesh fixtures; no commercial license required in CI).
2. Never commit proprietary geometries, unpublished simulation datasets, or site-specific HPC credentials.
3. Ensure every C UDF template under `templates/udf/` passes `fluent-dpm lint-udf` with zero errors and zero warnings.
