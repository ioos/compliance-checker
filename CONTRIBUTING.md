# Contributing to IOOS Compliance Checker

Thank you for your interest in contributing to IOOS Compliance Checker!

## Getting Started

1. Fork the repository and clone your fork:
   ```bash
   git clone https://github.com/<your-username>/compliance-checker.git
   cd compliance-checker
   ```
2. Create an editable install with test dependencies (using `conda`, `uv`, or `venv`):
   ```bash
   pip install -e ".[test]"
   ```
   See the [Development wiki](https://github.com/ioos/compliance-checker/wiki/Development) for architecture notes on Check Suites and `TestCtx`.

## Running Tests

Run the test suite with `pytest`:

```bash
pytest
```

For targeted CF or ACDD checks while iterating:

```bash
pytest compliance_checker/tests/test_cf.py
```

## Pull Request Guidelines

- Open an issue or check existing issues before starting large changes.
- Keep pull requests focused, include regression tests for bug fixes, and ensure existing tests pass.
- Write clear commit messages and PR descriptions explaining *why* the change is needed.

## AI / LLM Usage Disclosure

If you used an AI coding assistant or LLM while preparing code, tests, or documentation:

- Review, test, and understand every line in your diff before opening a PR.
- Disclose the tool's usage in your PR description (and/or via a `Co-Authored-By:` trailer in commit messages).

## Security Disclosures

Please **do not** report security vulnerabilities in public GitHub issues. Use GitHub's private vulnerability reporting on this repository (Security → Advisories) or contact the IOOS maintainers directly.
