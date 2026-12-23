# Building and testing pytraj

`.github/workflows/copilot-setup-steps.yml` has the full build recipe (system packages,
`libcpptraj`, Python venv). Copilot cloud agent runs it automatically; elsewhere, follow
its steps by hand.

- Set `CPPTRAJHOME` (cpptraj checkout) and `PYTHONPATH` (this repo) in every new shell.
- Don't use `pip-requirements.txt` for development: it pins an old Cython.
- Rebuild after editing `.pyx` or `.pxd` files: `python setup.py build_ext -i`
- Run related tests from `tests/`, e.g. `cd tests && pytest test_actionlist.py`. Leave the full suite to CI.
  CI skips `test_actionlist.py`, so run it locally when you change `ActionList`.
- Don't commit build outputs (`*.so`, generated `*.cpp`, `pytraj/version.py`) or test artifacts.
