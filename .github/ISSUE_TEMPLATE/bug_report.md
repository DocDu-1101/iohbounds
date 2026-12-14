---
name: Bug report
about: A result that looks wrong, an error, or a crash
labels: bug
---

**Never include patient data**, not even a few readings or counts from a real database.
Please reproduce the problem with made-up readings (see `iohbounds.synth`, the tests and
`examples/data/` for how).

**What happened**


**What you expected** (if you can, the hand-worked value and its arithmetic)


**Minimal example**

```python
from iohbounds import make_readings, exposure, Rule

```

**Versions**: iohbounds `python -c "import iohbounds; print(iohbounds.__version__)"`, Python, NumPy, operating system.
