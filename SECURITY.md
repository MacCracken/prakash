# Security Policy

## Supported Versions

| Version | Supported |
|---|---|
| Latest 2.x release (the Cyrius library, `dist/prakash.cyr` / `dist/prakash-fft.cyr` / `dist/prakash-ai.cyr`) | ✅ Fixes ship as a patch of the current minor |
| Earlier 2.x releases | ❌ Upgrade to the latest: `docs/guides/upgrading.md` lists what moves |
| 1.x (the Rust crate) | ❌ Frozen; it receives no fixes, security or otherwise |

## Reporting a Vulnerability

If you discover a security vulnerability in prakash, please report it
responsibly through **GitHub Security Advisories**:

1. Go to the [Security tab](../../security/advisories) of this repository.
2. Click **"Report a vulnerability"**.
3. Fill in the details and submit.

**Do not open a public issue for security vulnerabilities.**

## Response Timeline

| Action | Target |
|---|---|
| Acknowledgement | Within **48 hours** |
| Initial assessment | Within **5 business days** |
| Fix for critical severity | Within **14 days** |
| Fix for high severity | Within **30 days** |
| Fix for moderate/low severity | Next scheduled release |

## Scope

This policy covers the `prakash` library and its bundled API (`dist/prakash.cyr`
/ `dist/prakash-ai.cyr`). Vulnerabilities in dependencies should be reported to
the respective upstream projects (and flagged here if they affect prakash users).

## Disclosure

We follow coordinated disclosure. Once a fix is released, we will publish a
security advisory crediting the reporter (unless anonymity is requested).
