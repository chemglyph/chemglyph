# Publishing ChemGlyph to the official MCP registry

Status: published. `io.github.random-orbit/chemglyph` version `0.4.0` is the
latest entry in the official registry (verified via the public v0 API on
2026-12-29).
The registry is in preview; its flow may change.

## What already exists

- `server.json` at the repo root declares the server as a PyPI package
  (`registryType: pypi`, identifier `chemglyph`) with stdio transport.
- The README contains the ownership marker
  `<!-- mcp-name: io.github.random-orbit/chemglyph -->`. The registry checks
  for this string in the published PyPI description, so it must ship in a
  PyPI release.
- The registry entry must be republished by hand after each PyPI release,
  because GitHub Actions in the `chemglyph` organization cannot
  authenticate for the `io.github.random-orbit` namespace.

## Steps

1. Release to PyPI first. Bump the version in `pyproject.toml`,
   `src/chemglyph/__init__.py`, and both fields of `server.json`, then push
   the tag `vX.Y.Z`. The Release workflow (`.github/workflows/release.yml`)
   checks that all versions agree, builds, and publishes through PyPI
   trusted publishing. No upload token is created or shared.

2. Install the publisher CLI (Homebrew or the release binary):

   ```bash
   brew install mcp-publisher
   ```

3. Log in with the GitHub account that owns the repository. This is a
   device-code flow: run the command, open the printed URL in any browser,
   enter the printed code, and authorize.

   ```bash
   mcp-publisher login github
   ```

4. Validate and publish from the repository root:

   ```bash
   mcp-publisher validate
   mcp-publisher publish
   ```

## Notes

- GitHub auth grants the `io.github.random-orbit/*` namespace. Publishing
  under `io.github.chemglyph/*` instead would require the authenticated
  account to be an Owner of the chemglyph GitHub organization.
- If the `validate` step rejects a field, adjust `server.json` against the
  schema URL in it and re-validate.
- Registry entries host metadata only; the actual install stays
  `pip install chemglyph`.
- The registry no longer accepts the `gh` CLI's token (`-token "$(gh auth
  token)"` fails with 401), so the device-code login is needed. It saves its
  session in `~/.config/mcp-publisher/`; `mcp-publisher logout` clears it.
