# Documentation

From the repository root, install the documentation dependencies, generate the
detector reference, and build the HTML pages:

```bash
python -m pip install '.[docs]'
python docs/generate_includes.py
python -m sphinx -b html docs/source docs/build/html
```

The generated detector include and plots are build artifacts and are not source
documentation.
