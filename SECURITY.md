# Security & Credential Policy

## API Keys & Fred LLM Credentials

- **Never** commit API keys, bearer tokens, `.env` files, or credentials into git, `.nkl` sequence files, `.nklplan.toml` plans, or `configs/llm_profiles.toml`.
- Fred resolves OpenAI-compatible API keys strictly from the OS keyring (`keyring`) or environment variables (such as `NUKLAIN_API_KEY`).
- All execution records captured by `ExecutionRecorder` pass through `redact_secrets()` to scrub `api_key`, `authorization`, `token`, `secret`, and `password` fields before persistence.

## Local Daemon IPC & Remote Connectors

- `nuklain-daemon` binds strictly to `127.0.0.1` and requires an ephemeral per-session bearer token for HTTP/WebSocket requests.
- Remote biological connectors validate TLS certificates, enforce configurable rate limits in `configs/connectors/endpoints.toml`, and support offline test fixtures.

## Local Test Data Confidentiality

- `Examples/` is excluded by `.gitignore` and skipped by packaging and release workflows. Automated checks in `scripts/check_attribution_and_docs.py` verify that no filenames or stems from local `Examples/` leak into tracked repository files.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
