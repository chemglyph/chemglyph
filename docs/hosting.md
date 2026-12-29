# The hosted server

`python -m chemglyph.hosted` serves ChemGlyph as a remote MCP server at
`/mcp`, for AI apps that run in the browser and cannot start a local program.
It has no accounts. `/` explains how to connect and `/privacy` what happens
to the data.

## How it differs from the local server

- Figures come back in the chat with download links (PNG, SVG, PDF, CDXML).
  A link contains the whole request, compressed; opening it draws the figure
  again. So the server stores nothing.
- There is no access log, because the links in it would show what people
  drew, and the drawing processes have no output, because RDKit prints
  structures it cannot read. `tests/test_hosted.py` checks both.
- Drawings run in separate processes. One that takes longer than 20 seconds
  or more than 2 GB is stopped, and the server goes on.
- Structures are limited to about 300 atoms and schemes to 12 steps.

## Settings

| Variable | Default | |
|---|---|---|
| `PORT` | 8080 | |
| `CHEMGLYPH_PUBLIC_URL` | `http://localhost:PORT` | the address used in links |
| `CHEMGLYPH_WORKERS` | 2 | drawings at the same time, about 200 MB each |
| `CHEMGLYPH_TIMEOUT` | 20 | seconds per drawing |
| `CHEMGLYPH_RATE` | 600 | requests a minute from one address; users of claude.ai share a few addresses, so this cannot be a limit per person |
| `CHEMGLYPH_ONLINE` | off, on in the container | look names up in PubChem |

## Deployment on Fly.io

`fly.toml` describes one small machine (1 GB) that sleeps when idle, which
bounds the monthly cost. To set it up once:

1. Create a Fly.io account with a payment method.
2. In its dashboard, open Tokens under Organization and create an
   organization token.
3. In the GitHub repository, open Settings, Secrets and variables, Actions,
   and add the token as the repository secret `FLY_API_TOKEN`.

Then run the Deploy workflow from the Actions tab for each new version.

## Listing in Claude's connector directory

The directory takes remote servers through claude.ai/directory/manage. It
asks for a title and a read-only or destructive annotation on each tool, a
privacy policy, and documentation; the server has all of these.
