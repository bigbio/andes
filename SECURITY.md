# Security policy

## Reporting a vulnerability

Please report vulnerabilities privately through GitHub's private vulnerability reporting: open the
**Security** tab of [bigbio/andes](https://github.com/bigbio/andes/security) and choose
**Report a vulnerability**. Do not open a public issue or pull request for it.

Say which version or commit is affected, what an attacker needs, what happens, and, if you can, how to
reproduce it.

## Scope

In scope:

- the `andes` binary and the crates of this repository, including what they do with untrusted spectra,
  sequence databases, SDRF, configuration and model files;
- the release archives, the container image built from the `Dockerfile` and the GitHub Actions workflows.

A vulnerability in a third-party dependency is in scope when andes reaches the affected code; otherwise
report it to that project. Wrong scientific results that no attacker is needed for are ordinary bugs:
please open an issue.
