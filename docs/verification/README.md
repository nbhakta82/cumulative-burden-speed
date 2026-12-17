# Independent verification

Reports of the second AI agent (OpenAI gpt-6.2-sol) and the builder's response, in order:

1. [sol-verification.md](sol-verification.md): first report
2. [sol-reverification.md](sol-reverification.md): re-check after the first fixes
3. [sol-reverification-2.md](sol-reverification-2.md): check of four items after the second fixes
4. [builder-response.md](builder-response.md): what was done about each finding, and what was not

The reports are kept as written. They quote file paths and line numbers as the project was laid out when they were
written: `bench/test_compare.py` and `bench/test_robustness.py` are now in `tests/`, the check scripts are in `checks/`,
and the documents that were in `results/` are in `docs/`. The fixes made after the third report have not been
re-checked by the verifier.
