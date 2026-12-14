# Contributing

Thank you for your interest. Bug reports, questions and suggestions are welcome as GitHub issues; pull requests are welcome too.

- **Never include patient data** in an issue, a pull request, a test or an example, not even a few readings or summary counts from a real database. Reproduce problems with made-up readings (see `iohbounds.synth` and the tests for how).
- Please add a test for every change in behaviour. Where possible, write the expected value as a small hand-worked case with its arithmetic in a comment.
- Run `pytest` before opening a pull request. Continuous integration runs the tests on Python 3.10 to 3.13.
- Keep the core dependency to NumPy.

## Development setup

```bash
python -m venv .venv && . .venv/bin/activate
pip install -e ".[test]"
pytest
```

## Use of AI tools

Parts of this code base were written with the help of an AI coding assistant (Claude, Anthropic) under the maintainer's direction; every change is reviewed, tested and accepted by the maintainer, who is responsible for it. Commits written with AI help say so in the commit message. Contributors who use AI tools are asked to say so in their pull request.
